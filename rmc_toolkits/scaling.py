# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Tsung-Han Yang

"""Automatic scale/offset determination for total-scattering S(Q).

Replaces the classic stog "try again" manual loop with a minimizer inside a
self-consistent Fourier-filter loop. The correction model is the affine map

    ``S_corr(Q) = a * S_meas(Q) + b``            (multiply convention; the
                                                  classic stog input's
                                                  yoffset/yscale map to
                                                  ``a = 1/yscale, b = yoffset``)

fitted against two physics targets (Keen 2001):

- C1 — high-Q asymptote: ``S_corr -> 1`` over a tail window (Eq. 21).
- C2 — low-r density limit: the transformed ``g_corr(r) -> 0`` below the
  closest interatomic approach (Eqs. 15/29 in g-space).

Both residual blocks are affine in ``(a, b)`` because the sine transform is
linear in the data, so each inner fit is a closed-form linear least-squares
solve. The outer loop alternates fitting with the Fourier filter (whose
subtraction term is held fixed during each fit) until ``(a, b)`` converge.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import Any, Callable

import numpy as np

from .transforms import (
    enforce_low_r,
    fourier_filter,
    fq_to_gpdf,
    gk_to_dr,
    g_to_gk,
    low_q_correction_basis,
    sq_to_fk,
    sq_to_fq,
)


#: Gap between the detected first-shell onset and the top of the automatic
#: low-r fit window (``r_fit_window`` hi = ``r0 - R0_WINDOW_MARGIN``) — also the
#: margin of the automatic low-r enforcement cutoff.
R0_WINDOW_MARGIN = 0.25
#: Narrowest low-r fit window :func:`autoscale` places on its own (A).
MIN_AUTO_WINDOW = 0.1
#: Trial window widths above ``lo`` used to locate the first shell (A).
START_WINDOW_WIDTHS = (0.3, 1.0)
#: Two first-shell onsets closer than this (A) are the same shell: a refit
#: confirms the onset its window was built from when it re-detects it this close.
ONSET_TOLERANCE = 0.15
#: Most refits :func:`autoscale` spends confirming first-shell candidates.
MAX_WINDOW_REFITS = 4
#: Number densities (atoms/A^3) :func:`estimate_rho0` may return: liquid Cs
#: (~0.0085) to beyond diamond (0.176), with margin on both sides.
RHO0_PHYSICAL_RANGE = (0.005, 0.25)
#: Seed of :func:`estimate_rho0` when no density source exists (CLI, page).
RHO0_SEED = 0.05
#: Width (A^-1) of the low-Q head the Faber-Ziman Q->0 extrapolation is fitted on.
FZ_FIT_WIDTH = 1.0
#: Largest relative standard error of a_fz (from S_meas(0) - level) for which
#: the Faber-Ziman amplitude is reported as reliable (|denominator| >= 5 sigma).
FZ_REL_SE_MAX = 0.2
#: Relative rounding slack of the <b^2> >= <b>^2 (Cauchy-Schwarz) check: a
#: single-element sample has <b^2> = <b>^2 exactly, i.e. S(0) = 0.
B_SQ_RTOL = 1.0e-9
#: :func:`scale_pull_estimate` from which the CLI warns about the scale.
SCALE_PULL_WARN = 0.02
#: Relative difference of the robust and the plain scale from which the CLI warns.
PLAIN_FIT_TOLERANCE = 0.05


def validate_enforcement(cutoff: float, peak_rmin: float, peak_rmax: float, *, rmax: float) -> None:
    """Refuse an explicit low-r enforcement that cannot mean what it says.

    ``cutoff`` must be finite, >= 0 and below ``rmax`` (at or beyond it the
    whole RMC G(r) would be replaced by -<b>^2), and the kept first-peak window
    ``[peak_rmin, peak_rmax]`` finite with ``peak_rmin <= peak_rmax``. A NaN
    cutoff used to be reported as applied while nothing was enforced. Called
    by the CLI, the API and (as ``validateEnforcement`` in autoScale.js) the
    page's worker before any computation.
    """
    if not (np.isfinite(cutoff) and cutoff >= 0):
        raise ValueError(f"enforcement cutoff must be finite and >= 0, got {cutoff}")
    if not cutoff < rmax:
        raise ValueError(
            f"enforcement cutoff {cutoff:g} must be below rmax {rmax:g}: it would "
            "replace the whole G(r)"
        )
    if not (np.isfinite(peak_rmin) and np.isfinite(peak_rmax) and peak_rmin <= peak_rmax):
        raise ValueError(
            f"first-peak window must be finite with rmin <= rmax, got [{peak_rmin}, {peak_rmax}]"
        )


@dataclass(frozen=True)
class ScalingConfig:
    """Parameters for the auto-scaling pipeline.

    ``b_avg_sq`` is ``<b>^2 = (sum_i c_i b_i)^2`` in barns — the classic stog
    input's "Faber-Ziman coefficient" line. ``b_sq_avg`` is the *different*
    number ``<b^2> = sum_i c_i b_i^2`` (Keen Eq. 14 Q->0 limit). The two must
    come from one source (same radiation, same units): ``b_sq_avg < b_avg_sq``
    — an S(0) = 1 - <b^2>/<b>^2 > 0 no composition can have (Cauchy-Schwarz) —
    raises ``ValueError``.

    ``low_q_correction`` defaults on: measured data always omit ``[0, Qmin]``,
    and without the analytic correction that omission biases the fitted scale
    (8% on the synthetic benchmark vs 0.3% with it). The correction
    extrapolates S(Q) linearly to ``s0_target`` at Q = 0; ``s0_target=None``
    (default) resolves to the composition-derived Keen Eq. 21 limit
    ``1 - <b^2>/<b>^2`` when ``b_sq_avg`` is supplied, else to the pystog
    solid-state 0 — for negative-b compositions (Mn3Sn: S(0) ~ -12) the
    composition-aware target removes an O(1) low-r bias. Disable the
    correction only for strict classic-stog parity. ``lorch=True``
    additionally damps termination ripples and speeds loop convergence at the
    cost of real-space resolution.

    Scope note: the fit recovers the *true* scale only for data that can
    satisfy the physics targets (well-reduced, low enough Qmin). Data missing
    structure below Qmin violate the absolute sum rules; the fit still
    converges and minimizes unphysical low-r content, but a smooth low-Q
    deficiency is generically ABSORBED into a biased scale with all residual
    diagnostics clean — there is no internal signature that certifies the
    absolute scale. :func:`diagnostics_summary`'s ``density_limit_satisfied``
    is one-sided (False proves non-recoverability; True does not prove
    correctness); validate the absolute scale externally whenever Qmin is not
    small. ``c2_bins > 0`` switches C2 from pointwise residuals to binned mean
    levels; pointwise (default) is the stable choice on ripple-heavy data.

    ``c1_mode`` selects the fit architecture. ``"sweep"`` (default) first
    determines the high-Q level by the criterion-driven two-sided window
    search (:func:`level_sweep`) and ties the offset to it (``b = 1 - a *
    level``), leaving the density limit a single amplitude dof — the
    "shift by the level, then scale" decomposition; ``fit_offset`` is
    superseded in this mode. ``"joint"`` is the original 2-dof fit (and the
    fallback when no statistically flat window exists).

    ``amplitude_criterion`` selects what pins the overall amplitude once the
    level anchors the offset. ``"density"`` (default) fits it against the
    low-r density limit (C2). ``"fz"`` instead sets it from the Q->0
    Faber-Ziman limit (Keen Eq. 21) via :func:`amplitude_from_fz_limit` — the
    "subtract the high-Q level, scale Q=0 onto S(0) = 1 - <b^2>/<b>^2, shift
    the level back to 1" procedure. It needs ``b_sq_avg``, requires
    ``c1_mode="sweep"`` (no level, no anchor), involves no self-consistent
    loop (the criterion is filter-independent), and inherits the caveat that
    a long Qmin -> 0 extrapolation owns the whole scale; the density-limit
    residuals in :func:`diagnostics_summary` then act as the independent
    cross-check.

    Robustness controls: ``robust`` (default on) runs a Huber IRLS loop over
    the joint fit so isolated outliers cannot drag the closed-form solution;
    per-point ``sigma`` (pass to :func:`autoscale`) 1/sigma-weights the high-Q
    rows. ``despike`` (OFF by default) drops narrow rolling-median outliers
    from the input before any transform — measured to restore clean recovery
    under detector-glitch spikes (which otherwise ring through the transform
    into the C2 window, a channel IRLS cannot reject) — but it also flags real
    Bragg maxima on crystalline data (12% of points on the 59438 benchmark),
    so enable it only for glitch-type contamination and check the reported
    ``n_despiked``. ``c1_slope_nuisance`` (experimental) adds a linear tail
    term absorbing f(Q)/Placzek-like drift in the C1 level estimate; a drift
    spanning the whole Q range also enters through the transform, which this
    does not correct.
    """

    qmin: float
    qmax: float
    rho0: float
    b_avg_sq: float
    b_sq_avg: float | None = None
    r_cutoff: float = 1.0
    r0: float | None = None
    fit_offset: bool = True
    q_tail_frac: float = 0.15
    r_fit_min: float | None = None
    r_fit_max: float | None = None
    rmax: float = 50.0
    nr: int = 5000
    lorch: bool = False
    low_q_correction: bool = True
    c2_weight: float = 1.0
    c2_bins: int = 0
    robust: bool = True
    c1_mode: str = "sweep"
    amplitude_criterion: str = "density"
    s0_target: float | None = None
    c1_slope_nuisance: bool = False
    despike: bool = False
    despike_window: int = 7
    despike_nsigma: float = 6.0
    max_iter: int = 50
    tol: float = 1.0e-6
    enforce_cutoff: float | None = None

    def __post_init__(self) -> None:
        if self.c1_mode not in ("sweep", "joint"):
            raise ValueError(f"c1_mode must be 'sweep' or 'joint', got {self.c1_mode!r}")
        if self.amplitude_criterion not in ("density", "fz"):
            raise ValueError(
                "amplitude_criterion must be 'density' or 'fz', "
                f"got {self.amplitude_criterion!r}"
            )
        if self.amplitude_criterion == "fz":
            if self.b_sq_avg is None:
                raise ValueError("amplitude_criterion='fz' requires b_sq_avg (<b^2>)")
            if self.c1_mode != "sweep":
                raise ValueError(
                    "amplitude_criterion='fz' requires c1_mode='sweep' "
                    "(the measured level anchors the offset)"
                )
        if not np.isfinite(self.rho0) or self.rho0 <= 0:
            raise ValueError(f"rho0 must be finite and positive, got {self.rho0}")
        if not np.isfinite(self.b_avg_sq) or self.b_avg_sq <= 0:
            raise ValueError(f"b_avg_sq must be finite and positive, got {self.b_avg_sq}")
        if self.b_sq_avg is not None:
            if not np.isfinite(self.b_sq_avg) or self.b_sq_avg <= 0:
                raise ValueError(f"b_sq_avg must be finite and positive, got {self.b_sq_avg}")
            if self.b_sq_avg < self.b_avg_sq * (1.0 - B_SQ_RTOL):
                raise ValueError(
                    f"<b^2> = {self.b_sq_avg:.6g} barn is smaller than <b>^2 = "
                    f"{self.b_avg_sq:.6g} barn, so S(0) = 1 - <b^2>/<b>^2 = "
                    f"{1.0 - self.b_sq_avg / self.b_avg_sq:.4g} > 0, which is impossible "
                    "(<b^2> >= <b>^2, Cauchy-Schwarz): the two coefficients must come "
                    "from the same source (same radiation and units) — e.g. normalized "
                    "x-ray data need <b>^2 = 1 with <b^2> = <Z^2>/<Z>^2, not a neutron "
                    "composition's <b^2>"
                )
        # NaN passes `qmax <= qmin`, and a negative qmin shifted the fit.
        if not np.isfinite(self.qmin) or self.qmin < 0:
            raise ValueError(f"qmin must be finite and >= 0, got {self.qmin}")
        if not np.isfinite(self.qmax):
            raise ValueError(f"qmax must be finite, got {self.qmax}")
        if self.qmax <= self.qmin:
            raise ValueError("qmax must exceed qmin")
        if int(self.nr) != self.nr or self.nr <= 0:
            raise ValueError(f"nr must be a positive integer, got {self.nr}")
        if not np.isfinite(self.rmax) or self.rmax <= 0:
            raise ValueError(f"rmax must be finite and positive, got {self.rmax}")
        # r_cutoff = 0 is "no Fourier filter"; a negative one used to move the
        # fit window below r = 0 and return a converged a = 0.026 on FeCoSn.
        if not np.isfinite(self.r_cutoff) or self.r_cutoff < 0:
            raise ValueError(f"r_cutoff must be finite and >= 0, got {self.r_cutoff}")
        for name in ("r0", "r_fit_min", "r_fit_max"):
            value = getattr(self, name)
            if value is not None and not np.isfinite(value):
                raise ValueError(f"{name} must be finite, got {value}")
        if self.r_fit_min is not None and self.r_fit_min < 0:
            raise ValueError(f"r_fit_min must be >= 0, got {self.r_fit_min}")

    @property
    def effective_s0_target(self) -> float:
        """S(0) used by the omitted-low-Q extrapolation (see class docstring)."""
        if self.s0_target is not None:
            return float(self.s0_target)
        if self.b_sq_avg is not None:
            return 1.0 - float(self.b_sq_avg) / float(self.b_avg_sq)
        return 0.0

    @property
    def r_grid(self) -> np.ndarray:
        step = self.rmax / self.nr
        return np.arange(1, self.nr + 1) * step

    @property
    def q_tail_min(self) -> float:
        return self.qmax - self.q_tail_frac * (self.qmax - self.qmin)

    @property
    def r_fit_window(self) -> tuple[float, float]:
        lo = self.r_fit_min if self.r_fit_min is not None else self.r_cutoff + 0.2
        if self.r_fit_max is not None:
            hi = self.r_fit_max
        elif self.r0 is not None:
            hi = self.r0 - R0_WINDOW_MARGIN
        else:
            hi = lo + 1.0
        if hi <= lo:
            raise ValueError(f"empty low-r fit window [{lo}, {hi}]")
        return lo, hi


@dataclass(frozen=True)
class ScalingResult:
    """Auto-scaling outcome: fitted correction, arrays, and diagnostics.

    All arrays live on ``q`` / ``r``. ``gk``/``d_r``/``fk`` are the
    RMCProfile-ready functions; ``gk_enforced``/``d_r_enforced`` additionally
    apply the classic stog low-r replacement when ``enforce_cutoff`` is set.
    ``low_r_rms`` is the honest, *pre*-enforcement residual of ``g_filtered``
    against 0 over the fit window.
    """

    a: float
    b: float
    converged: bool
    iterations: int
    history: tuple[tuple[float, float, float], ...]
    q: np.ndarray
    sq_scaled: np.ndarray
    sq_filtered: np.ndarray
    sq_ft: np.ndarray
    r: np.ndarray
    g_filtered: np.ndarray
    gk: np.ndarray
    d_r: np.ndarray
    fk: np.ndarray
    gk_enforced: np.ndarray | None
    d_r_enforced: np.ndarray | None
    low_r_rms: float
    c1_tail_mean: float
    sweep: LevelSweepResult | None
    a_fz: float | None
    provenance: dict[str, Any] = field(repr=False)


def _bin_means(
    col_a: np.ndarray, col_b: np.ndarray, rhs: np.ndarray, n_bins: int
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Average LSQ rows over contiguous bins, weighted by sqrt(bin size)."""
    edges = np.linspace(0, col_a.size, min(n_bins, col_a.size) + 1).astype(int)
    out_a, out_b, out_rhs = [], [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        if hi <= lo:
            continue
        weight = np.sqrt(hi - lo)
        out_a.append(weight * col_a[lo:hi].mean())
        out_b.append(weight * col_b[lo:hi].mean())
        out_rhs.append(weight * rhs[lo:hi].mean())
    return np.asarray(out_a), np.asarray(out_b), np.asarray(out_rhs)


def _fit_windows(q: np.ndarray, r: np.ndarray, config: ScalingConfig):
    tail = q >= config.q_tail_min
    lo, hi = config.r_fit_window
    window = (r >= lo) & (r <= hi)
    if tail.sum() < 2 or window.sum() < 2:
        raise ValueError("fit windows contain fewer than 2 points")
    return tail, window


@dataclass(frozen=True)
class LevelSweepResult:
    """Outcome of the two-sided high-Q level sweep.

    ``level`` is the asymptote of the *measured* S(Q) over the optimal window
    ``(q_lo, q_hi)``; ``level_uncertainty`` is the spread of the level across
    every admissible window (the honest error bar the community question asks
    for). ``asymptote_found`` is False when no window has a statistically-zero
    slope — the data never reach a trustworthy asymptotic regime.
    """

    level: float
    level_uncertainty: float
    q_lo: float
    q_hi: float
    slope: float
    slope_sigma: float
    asymptote_found: bool
    n_admissible: int


def level_sweep(
    q: np.ndarray,
    sq: np.ndarray,
    *,
    min_width: float = 3.0,
    n_grid: int = 80,
    slope_nsigma: float = 2.0,
) -> LevelSweepResult:
    """Determine the high-Q level of S(Q) by a criterion-driven window search.

    Answers "what is high enough Q?" without hand-set tolerances: every
    candidate window ``[Q1, Q2]`` (both edges swept on an ``n_grid`` grid,
    width >= ``min_width``) gets an OLS line fit in O(1) via prefix sums. A
    window is **admissible** iff its slope is statistically zero given the
    fit's own residual noise (``|slope| < slope_nsigma * sigma_slope``) — the
    data define "flat", not a tolerance. Among admissible windows the one
    with the smallest predicted level variance wins (longest, quietest
    stretch); the level spread across all admissible windows is returned as
    the uncertainty. End-of-range artifacts (detector rolloff, dead tails)
    exclude themselves because any window touching them fails admissibility.
    """
    q = np.asarray(q, dtype=float)
    sq = np.asarray(sq, dtype=float)
    finite = np.isfinite(q) & np.isfinite(sq)
    q, sq = q[finite], sq[finite]
    if q.size < 32:
        raise ValueError("level_sweep needs at least 32 finite points")

    # Prefix sums for O(1) per-window OLS of y = c0 + c1*q.
    ones = np.concatenate([[0.0], np.cumsum(np.ones_like(q))])
    sum_q = np.concatenate([[0.0], np.cumsum(q)])
    sum_q2 = np.concatenate([[0.0], np.cumsum(q * q)])
    sum_y = np.concatenate([[0.0], np.cumsum(sq)])
    sum_qy = np.concatenate([[0.0], np.cumsum(q * sq)])
    sum_y2 = np.concatenate([[0.0], np.cumsum(sq * sq)])

    edges = np.unique(np.linspace(0, q.size - 1, n_grid).astype(int))
    best = None
    admissible_levels: list[float] = []

    for ii, i in enumerate(edges[:-1]):
        for j in edges[ii + 1 :]:
            if q[j] - q[i] < min_width:
                continue
            n = ones[j + 1] - ones[i]
            sq_sum = sum_q[j + 1] - sum_q[i]
            sq2 = sum_q2[j + 1] - sum_q2[i]
            sy = sum_y[j + 1] - sum_y[i]
            sqy = sum_qy[j + 1] - sum_qy[i]
            sy2 = sum_y2[j + 1] - sum_y2[i]
            det = n * sq2 - sq_sum * sq_sum
            if det <= 0 or n < 24:
                continue
            slope = (n * sqy - sq_sum * sy) / det
            intercept = (sq2 * sy - sq_sum * sqy) / det
            # Residual variance and standard errors.
            rss = sy2 - intercept * sy - slope * sqy
            dof = n - 2
            sigma2 = max(rss / dof, 0.0)
            var_slope = sigma2 * n / det
            qbar = sq_sum / n
            # Level = fitted value at the window centre; its variance.
            level = intercept + slope * qbar
            var_level = sigma2 / n
            slope_sigma = np.sqrt(max(var_slope, 1e-30))
            if abs(slope) < slope_nsigma * slope_sigma:
                admissible_levels.append(level)
                score = var_level
                if best is None or score < best[0]:
                    best = (score, level, q[i], q[j], slope, slope_sigma)

    if best is None:
        # No statistically flat window: report the least-sloped one honestly.
        return LevelSweepResult(
            level=float(np.median(sq[q >= q.max() - min_width])),
            level_uncertainty=float("nan"),
            q_lo=float(q.max() - min_width),
            q_hi=float(q.max()),
            slope=float("nan"),
            slope_sigma=float("nan"),
            asymptote_found=False,
            n_admissible=0,
        )
    _, level, q_lo, q_hi, slope, slope_sigma = best
    return LevelSweepResult(
        level=float(level),
        level_uncertainty=float(np.std(admissible_levels)),
        q_lo=float(q_lo),
        q_hi=float(q_hi),
        slope=float(slope),
        slope_sigma=float(slope_sigma),
        asymptote_found=True,
        n_admissible=len(admissible_levels),
    )


def first_shell_candidates(
    r: np.ndarray,
    g: np.ndarray,
    qmax: float,
    *,
    search_min: float = 1.0,
    search_max: float = 6.0,
    fraction: float = 0.35,
    floor: float = 0.5,
    prominence: float = 2.0,
    major: float = 0.5,
    strong_prominence: float = 4.0,
) -> list[float]:
    """Onsets of the shell-like features of g(r), in increasing r.

    A shell is a feature of g(r) that stands out of the ripple field below it —
    of either sign: |g| is used because below the first shell g -> 0 and a
    shell departs from that level whatever the sign of its Faber-Ziman weight
    (a weak or *inverted* first shell — Ti-O in titanates, Mn-Sn in Mn3Sn — is
    routinely smaller than the second shell, so the tallest feature is not the
    first shell).

    The local maxima of |g| in ``[search_min + 2 pi / qmax, search_max]`` are
    scanned upward (the first termination-ripple period above ``search_min``
    is a reference zone only, so every candidate has at least one ripple crest
    below it to be judged against). Each has a *lobe start* — the nearest
    local minimum of |g| to its left (a sign change of g is one) — and a
    *ripple level* ``ripple = max |g|`` over ``[search_min, lobe start]``, the
    field it must stand out of. A maximum is a shell when ``|g| >= floor`` and
    either

    - ``|g| >= strong_prominence * ripple`` (it towers over everything below
      it, however weak it is next to later shells), or
    - ``|g| >= prominence * ripple`` and ``|g| >= major * max|g|`` over the
      search range (a major feature that clearly exceeds the ripples).

    Peak/ripple ratios rather than absolute thresholds, because the physical
    shells and the sub-r0 truncation ripples both scale with the fitted
    amplitude. The margins (4x, or 2x at half the range maximum) are set by
    real missing-low-Q data: the sub-shell ripple lobes of the Mn3Sn POWGEN
    runs reach 2.9x their own ripple field at up to 44 % of the maximum, while
    their inverted Mn-Sn first shell is 2.1-3.9x at 82-100 %. A shell's onset
    is taken on its own flank: walk left from its maximum until |g| drops to
    ``max(floor, fraction * |g_peak|)`` and take the next grid point. A shell
    whose flank reaches below ``search_min`` is not separable from the
    reference zone: the scan stops there (it inflates the ripple level of
    everything above it anyway). Onsets are returned strictly increasing (a
    maximum whose flank walk lands at or below an earlier onset belongs to that
    feature).
    """
    r = np.asarray(r, dtype=float)
    a = np.abs(np.asarray(g, dtype=float))
    selection = np.where((r >= search_min) & (r <= search_max))[0]
    if selection.size < 3:
        return []
    first, last = int(selection[0]), int(selection[-1])
    global_max = float(a[first : last + 1].max())
    if global_max < floor:
        return []
    # Reference zone: one termination-ripple period above the search start is
    # never a candidate, so every candidate's ripple field holds >= one crest.
    zone_end = float(search_min) + (2.0 * np.pi / float(qmax) if qmax > 0 else 0.0)
    onsets: list[float] = []
    for index in range(first + 1, last):
        peak = a[index]
        if r[index] < zone_end or peak < floor:
            continue
        if not (peak >= a[index - 1] and peak > a[index + 1]):
            continue
        start = index
        while start > first and a[start - 1] < a[start]:
            start -= 1
        ripple = float(a[first : start + 1].max())
        if not (
            peak >= strong_prominence * ripple
            or (peak >= prominence * ripple and peak >= major * global_max)
        ):
            continue
        level = max(floor, fraction * peak)
        onset = index
        while onset > first and a[onset] > level:
            onset -= 1
        if a[onset] > level:
            break  # the flank reaches below the search range: not separable
        value = float(r[onset + 1])
        if not onsets or value > onsets[-1]:
            onsets.append(value)
    return onsets


def detect_first_peak_onset(
    r: np.ndarray,
    g: np.ndarray,
    qmax: float,
    *,
    search_min: float = 1.0,
    search_max: float = 6.0,
    fraction: float = 0.35,
    floor: float = 0.5,
    prominence: float = 2.0,
    major: float = 0.5,
    strong_prominence: float = 4.0,
) -> float | None:
    """Data-derived closest-approach r0: the rising flank of the FIRST shell.

    The first entry of :func:`first_shell_candidates` (same parameters): the
    smallest-r feature of g(r) that stands out of the ripple field below it,
    of either sign — not the tallest feature in the range. Returns None when
    no maximum qualifies, or when the first qualifying shell's flank reaches
    below ``search_min`` (not separable from the reference zone).
    """
    onsets = first_shell_candidates(
        r, g, qmax, search_min=search_min, search_max=search_max,
        fraction=fraction, floor=floor, prominence=prominence, major=major,
        strong_prominence=strong_prominence,
    )
    return onsets[0] if onsets else None


def first_shell_foot(r: np.ndarray, g: np.ndarray, onset: float) -> float:
    """Foot of the first shell: walk left from ``onset`` down its rising flank.

    From the grid point at ``onset`` (a point on the shell's flank, e.g. from
    :func:`detect_first_peak_onset`), step left while |g| keeps decreasing and
    g keeps the shell's sign. The walk stops at the first local minimum of |g|
    (returned) or where g changes sign (the point just across the zero
    crossing is returned, so the whole same-sign lobe lies above it).
    """
    r = np.asarray(r, dtype=float)
    g = np.asarray(g, dtype=float)
    a = np.abs(g)
    index = int(np.argmin(np.abs(r - float(onset))))
    sign = np.sign(g[index])
    while index > 0:
        if np.sign(g[index - 1]) != sign:
            return float(r[index - 1])
        if a[index - 1] >= a[index]:
            break
        index -= 1
    return float(r[index])


def auto_enforcement_cutoff(
    r: np.ndarray,
    g: np.ndarray,
    config: ScalingConfig,
    onset: float | None = None,
) -> float | None:
    """Automatic low-r enforcement cutoff: at the foot of the first shell.

    The classic enforcement zeroes g (G_K = -<b>^2) for every ``r <=
    cutoff`` in the RMCProfile files, so an automatic cutoff must sit below
    the first shell's rising flank — never on it (the detected onset is ~35 %
    up the flank; enforcing there deleted 6-9 % of the first-shell pair
    density). With ``anchor`` = the first-shell onset, capped at a pinned
    ``config.r0`` (a user / MINIMUM_DISTANCES / stog.inp closest approach is
    never overridden upward), the cutoff is
    ``min(first_shell_foot(anchor), anchor - R0_WINDOW_MARGIN)``: below the
    whole flank, and never above the top of the region the density-limit
    fit itself treats as g = 0. ``onset`` defaults to
    :func:`detect_first_peak_onset` on ``g``. Returns None when there is
    neither a detected shell nor a pinned ``r0`` to anchor it.
    """
    if onset is None:
        onset = detect_first_peak_onset(
            r, g, config.qmax, search_min=config.r_cutoff + 0.3
        )
    anchor = onset
    if config.r0 is not None:
        anchor = float(config.r0) if anchor is None else min(float(anchor), float(config.r0))
    if anchor is None:
        return None
    foot = first_shell_foot(r, g, anchor)
    return float(min(foot, float(anchor) - R0_WINDOW_MARGIN))


_HUBER_C = 1.345  # 95% Gaussian efficiency


def _huber_weights(residuals: np.ndarray) -> np.ndarray:
    """Huber IRLS weights with a MAD scale (1 inside the core, down-weighted tails).

    ``w = psi(r) / r = min(1, c s / |r|)``. A weighted least-squares solve
    minimises ``sum w r^2``, so the IRLS passes scale each row (and its rhs)
    by ``sqrt(w)``: the fixed point then solves ``sum psi(r_i) x_i = 0`` with
    Huber's psi, the M-estimator ``c = 1.345`` gives 95 % Gaussian efficiency
    for. (Before 0.6.0 the rows were scaled by ``w``, an effective weight ``w^2``
    and a redescending psi.)
    """
    med = np.median(residuals)
    scale = 1.4826 * np.median(np.abs(residuals - med))
    if scale <= 1e-14:
        return np.ones_like(residuals)
    z = np.abs(residuals) / scale
    return np.minimum(1.0, _HUBER_C / np.maximum(z, 1e-14))


def _tail_weights(sigma: np.ndarray, tail: np.ndarray) -> np.ndarray:
    """1/sigma weights of the C1 rows, normalised to mean 1."""
    weights = 1.0 / np.clip(sigma[tail], 1e-12, None)
    return weights / weights.mean()


def _solve_affine(
    q: np.ndarray,
    sq: np.ndarray,
    delta_sq: np.ndarray,
    r: np.ndarray,
    tail: np.ndarray,
    window: np.ndarray,
    config: ScalingConfig,
    sigma: np.ndarray | None = None,
    level: float | None = None,
) -> tuple[float, float]:
    """Closed-form (IRLS-)LSQ for ``S_eff = a*sq + b - delta_sq`` against C1 and C2.

    C1 rows: ``a*sq + b - delta_sq - 1 = 0`` on the tail window, optionally
    1/sigma-weighted, optionally with a slope-nuisance column ``m*(Q - Qbar)``
    that absorbs a linear tail drift (x-ray f(Q) residuals, Placzek leftovers)
    so it cannot bias the level.
    C2 rows: ``g_eff(r) = 0`` on the low-r window, where the transform of the
    affine ``S_eff`` decomposes into precomputed basis transforms.

    With ``config.robust`` (default), a short Huber IRLS loop re-weights rows
    per block (C1 and C2 scaled by their own MAD; rows scaled by ``sqrt(w)``,
    see :func:`_huber_weights`) so residual Bragg spikes or ripple bursts
    cannot drag the closed-form solution.
    """
    rw = r[window]
    # Basis transforms on the fit window only (cheap: len(rw) outputs). The
    # omitted-low-Q correction is folded in analytically below — computing it
    # inside each basis transform would multiply-count its constant term.
    g_data = fq_to_gpdf(q, sq_to_fq(q, sq), rw, lorch=config.lorch)
    g_one = fq_to_gpdf(q, q, rw, lorch=config.lorch)  # transform of Q*1 (offset)
    g_delta = fq_to_gpdf(q, q * delta_sq, rw, lorch=config.lorch)  # filter (fixed)
    # G_PDF[a*sq + b - delta - 1] = a*(g_data + g_one) + b*g_one - g_delta - g_one
    # Low-Q correction (affine in S_eff(qmin) = a*sq[0] + b - delta[0]):
    #   + coef_s0*(a*sq[0] + b - delta[0]) - const
    if config.low_q_correction:
        coef_s0, const = low_q_correction_basis(
            q, rw, lorch=config.lorch, s0_target=config.effective_s0_target
        )
    else:
        coef_s0 = const = np.zeros_like(rw)
    denom = 4.0 * np.pi * config.rho0 * rw
    w2 = np.sqrt(config.c2_weight)

    col_a_c1 = sq[tail].copy()
    col_b_c1 = np.ones(int(tail.sum()))
    rhs_c1 = 1.0 + delta_sq[tail]
    q_tail = q[tail]
    col_m_c1 = q_tail - q_tail.mean()  # slope-nuisance basis (C1 rows only)
    if sigma is not None:
        w_sig = _tail_weights(sigma, tail)
        col_a_c1 = col_a_c1 * w_sig
        col_b_c1 = col_b_c1 * w_sig
        col_m_c1 = col_m_c1 * w_sig
        rhs_c1 = rhs_c1 * w_sig

    col_a_c2 = w2 * (g_data + g_one + coef_s0 * sq[0]) / denom
    col_b_c2 = w2 * (g_one + coef_s0) / denom
    rhs_c2 = w2 * (
        (g_delta + g_one + coef_s0 * delta_sq[0] + const) / denom - 1.0
    )

    if config.c2_bins > 0:
        # Fit binned mean *levels* rather than every ripple point (the classic
        # "level matching" criterion). Pointwise residuals let the solver shrink
        # termination ripples by shrinking the scale — averaging removes that
        # bias while the bins keep enough shape to pin both a and b.
        col_a_c2, col_b_c2, rhs_c2 = _bin_means(
            col_a_c2, col_b_c2, rhs_c2, config.c2_bins
        )

    n1 = col_a_c1.size
    stacked_a = np.concatenate([col_a_c1, col_a_c2])
    stacked_b = np.concatenate([col_b_c1, col_b_c2])
    rhs = np.concatenate([rhs_c1, rhs_c2])

    if level is not None:
        # Sweep-anchored mode: the offset is tied to the measured asymptote,
        # b = 1 - a*level, leaving a single amplitude dof (the user's
        # "shift by the level, then scale" decomposition).
        columns = [stacked_a - level * stacked_b]
        rhs = rhs - stacked_b
    else:
        columns = [stacked_a]
        if config.fit_offset:
            columns.append(stacked_b)
    if config.c1_slope_nuisance:
        columns.append(np.concatenate([col_m_c1, np.zeros_like(col_a_c2)]))
    design = np.column_stack(columns)

    solution, *_ = np.linalg.lstsq(design, rhs, rcond=None)
    if config.robust:
        for _ in range(3):
            residuals = design @ solution - rhs
            weights = np.ones_like(rhs)
            weights[:n1] = _huber_weights(residuals[:n1])
            if rhs.size - n1 >= 4:
                weights[n1:] = _huber_weights(residuals[n1:])
            root = np.sqrt(weights)
            solution, *_ = np.linalg.lstsq(
                design * root[:, np.newaxis], rhs * root, rcond=None
            )
    a = float(solution[0])
    if level is not None:
        b = 1.0 - a * float(level)
    elif config.fit_offset:
        b = float(solution[1])
    else:
        b = 0.0
    return a, b


def _pipeline(
    q: np.ndarray,
    sq_scaled: np.ndarray,
    config: ScalingConfig,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Fourier filter of the scaled data on the configured r grid."""
    return fourier_filter(
        q,
        sq_scaled,
        config.r_grid,
        rho0=config.rho0,
        cutoff=config.r_cutoff,
        lorch=config.lorch,
        low_q_correction=config.low_q_correction,
        s0_target=config.effective_s0_target,
    )


def _low_r_rms(r: np.ndarray, g_filtered: np.ndarray, config: ScalingConfig) -> float:
    lo, hi = config.r_fit_window
    window = (r >= lo) & (r <= hi)
    return float(np.sqrt(np.mean(g_filtered[window] ** 2)))


def _intercept_se(
    q_centered: np.ndarray, q_mean: float, used: np.ndarray, residuals: np.ndarray
) -> float:
    """Huber sandwich standard error of the head fit's Q = 0 intercept.

    The final solve of the IRLS head fit weights each squared residual by its
    Huber weight ``u`` (rows scaled by ``sqrt(u)``, weights from the previous
    iterate), so it solves ``sum psi(r_i) d_i = 0`` with ``psi(r) = u r``:
    Huber's psi, ``r`` inside the core and ``c s sign(r)`` beyond it, whence
    ``psi' = 1`` inside and ``0`` outside. Huber's covariance (Huber 1981,
    Eq. 7.10; statsmodels RLM ``'H1'``)::

        K^2 [sum psi^2 / (n - p)] / mean(psi')^2 (D^T D)^-1,
        K = 1 + (p / n) var(psi') / mean(psi')^2

    is calibrated against the scatter of the intercept (Gaussian, Student-t
    and spiked heads, tests/test_stog_b_fz_se_calibration.py), where the naive
    weighted-LSQ error was 0.77-0.90 of it. ``D = [1, Q - mean Q]`` so
    ``(D^T D)^-1`` is diagonal. A head with no row inside the core
    (``mean(psi') = 0``) leaves the intercept unidentified: the error is
    infinite.
    """
    n, p = q_centered.size, 2
    inlier = used >= 1.0
    psi = used * residuals
    dpsi = np.where(inlier, 1.0, 0.0)
    mean_dpsi = float(np.mean(dpsi))
    if not mean_dpsi > 0.0:
        return float("inf")
    k = 1.0 + (p / n) * float(np.var(dpsi)) / mean_dpsi**2
    sigma2 = k * k * float(np.sum(psi * psi)) / max(n - p, 1) / mean_dpsi**2
    # [1, -q_mean] (D^T D)^-1 [1, -q_mean]^T with sum(q_centered) = 0.
    quad = 1.0 / n + q_mean * q_mean / float(np.sum(q_centered * q_centered))
    return float(np.sqrt(max(sigma2 * quad, 0.0)))


def fz_limit_fit(
    q: np.ndarray,
    sq: np.ndarray,
    level: float,
    config: ScalingConfig,
    *,
    fit_width: float = FZ_FIT_WIDTH,
    level_uncertainty: float = 0.0,
) -> dict[str, Any] | None:
    """The Q->0 Faber-Ziman amplitude with its conditioning.

    ``a_fz = (s0_target - 1) / (S_meas(0) - level)`` (see
    :func:`amplitude_from_fz_limit`). The denominator is a difference of two
    measured numbers that can nearly cancel, so the Huber head fit also
    returns the standard error of its Q = 0 intercept (Huber's sandwich,
    :func:`_intercept_se`), combined in quadrature with the level's
    uncertainty (``level_uncertainty``, the level sweep's spread) into
    ``denominator_se`` and the relative error ``a_fz_rel_se`` of ``a_fz``
    (= ``denominator_se / |denominator|``). ``reliable`` is False when that
    exceeds :data:`FZ_REL_SE_MAX` — the head (e.g. Bragg-contaminated
    crystalline data) cannot pin S_meas(0) against the level: on the Mn3Sn
    59438 run a_fz = 54-108 at Qmin 0.82-1.02 with a 29-50 % relative error, and
    309 (145 %) at Qmin 1.05 (the 300 K run: 8.9-11.2, 7-12 %). The flag is
    statistical — necessary, not sufficient: a systematic head bias below the
    threshold (55537: 9 -> 4-6 at 11-20 %, 54139: 16 -> 28 at 10-23 %, Qmin
    0.82-1.08) still needs the a_fz-vs-Qmin stability and concordance
    cross-checks. Returns None when ``b_sq_avg`` is missing, the head has < 8
    points, or the denominator vanishes.
    """
    if config.b_sq_avg is None:
        return None
    s0_target = 1.0 - config.b_sq_avg / config.b_avg_sq
    head = q <= q[0] + fit_width
    if head.sum() < 8:
        return None
    q_head, s_head = q[head], sq[head]
    q_mean = q_head.mean()
    design = np.column_stack([np.ones_like(q_head), q_head - q_mean])
    weights = np.ones_like(q_head)
    solution = np.array([np.median(s_head), 0.0])
    used = weights
    for _ in range(4):
        used = weights
        root = np.sqrt(used)
        solution, *_ = np.linalg.lstsq(
            design * root[:, np.newaxis], s_head * root, rcond=None
        )
        residuals = design @ solution - s_head
        weights = _huber_weights(residuals)
    s_meas_0 = float(solution[0] - solution[1] * q_mean)  # value at Q = 0
    denom = s_meas_0 - level
    if abs(denom) < 1e-9:
        return None
    s_meas_0_se = _intercept_se(q_head - q_mean, q_mean, used, residuals)
    level_se = float(level_uncertainty) if np.isfinite(level_uncertainty) else 0.0
    denom_se = float(np.hypot(s_meas_0_se, level_se))
    rel_se = denom_se / abs(denom)
    return {
        "a_fz": float((s0_target - 1.0) / denom),
        "s_meas_0": s_meas_0,
        "s_meas_0_se": s_meas_0_se,
        "level": float(level),
        "level_uncertainty": level_se,
        "denominator": float(denom),
        "denominator_se": denom_se,
        "a_fz_rel_se": float(rel_se),
        "reliable": bool(rel_se <= FZ_REL_SE_MAX),
        "fit_width": float(fit_width),
    }


def amplitude_from_fz_limit(
    q: np.ndarray,
    sq: np.ndarray,
    level: float,
    config: ScalingConfig,
    *,
    fit_width: float = FZ_FIT_WIDTH,
) -> float | None:
    """Independent amplitude estimate from the Q->0 Faber-Ziman limit.

    With the level-anchored model ``S_corr = a (S_meas - level) + 1``, Keen
    Eq. 21 fixes ``S_corr(0) = 1 - <b^2>/<b>^2``, so
    ``a_fz = (s0_target - 1) / (S_meas(0) - level)`` where ``S_meas(0)`` is a
    robust linear extrapolation of the first ``fit_width`` of measured data.
    Requires ``config.b_sq_avg``; returns None when unavailable or the
    extrapolation is degenerate. The number alone says nothing about how well
    the head pins S_meas(0) against the level — :func:`fz_limit_fit` returns
    its relative standard error and a ``reliable`` flag (reported as
    ``a_fz_rel_se`` / ``a_fz_reliable`` by :func:`diagnostics_summary`); long
    extrapolations (Qmin >> fit_width) and Bragg-contaminated heads are the
    usual culprits.
    """
    fit = fz_limit_fit(q, sq, level, config, fit_width=fit_width)
    return None if fit is None else fit["a_fz"]


def _despike_mask(sq: np.ndarray, window: int, nsigma: float) -> np.ndarray:
    """Keep-mask dropping narrow outliers vs a rolling median (glitch removal)."""
    from numpy.lib.stride_tricks import sliding_window_view

    pad = window // 2
    padded = np.pad(sq, pad, mode="edge")
    median = np.median(sliding_window_view(padded, window), axis=1)
    residual = sq - median
    mad = 1.4826 * np.median(np.abs(residual))
    return np.abs(residual) <= nsigma * max(mad, 1e-12)


def _ascending_order(q: np.ndarray) -> np.ndarray:
    """Index order that sorts the (finite, cropped) ``q`` ascending — or raise.

    A file in descending Q (e.g. Q = 2 pi/d kept in d order) is simply read
    backwards, and non-overlapping segments in any order (banks written high-Q
    first) are sorted. Duplicate Q values, and segments whose Q ranges overlap
    (several detector banks concatenated, or rows out of order inside a run),
    have no single S(Q) to sort into and raise ``ValueError``: merge them first.
    """
    steps = np.diff(q)
    if np.all(steps > 0):
        return np.arange(q.size)
    order = np.argsort(q, kind="stable")
    repeated = np.diff(q[order]) == 0
    if np.any(repeated):
        value = float(q[order][1:][repeated][0])
        raise ValueError(
            f"S(Q) has duplicate Q values (e.g. Q = {value:.6g} A^-1 appears more "
            "than once) inside [qmin, qmax]: merge or rebin the data (several "
            "detector banks?) into one S(Q) before scaling"
        )
    # Read against the majority direction, then split into ascending runs.
    index = np.arange(q.size)
    if np.count_nonzero(steps < 0) > np.count_nonzero(steps > 0):
        index = index[::-1]
    runs = np.split(index, np.where(np.diff(q[index]) < 0)[0] + 1)
    spans = sorted((float(q[run[0]]), float(q[run[-1]])) for run in runs)
    for (lo1, hi1), (lo2, hi2) in zip(spans, spans[1:]):
        if lo2 < hi1:
            raise ValueError(
                "S(Q) rows are not in one monotonic Q order: segments overlap in Q "
                f"([{lo1:.6g}, {hi1:.6g}] and [{lo2:.6g}, {hi2:.6g}] A^-1) — typically "
                "several detector banks concatenated, or rows out of order; merge "
                "them into one monotonic S(Q) before scaling"
            )
    return order


def crop_sq(
    q: np.ndarray,
    sq: np.ndarray,
    config: ScalingConfig,
    sigma: np.ndarray | None = None,
):
    """Crop to ``(0, qmax]`` ∩ ``[qmin, qmax]``, dropping non-finite rows.

    ``Q <= 0`` rows are dropped unconditionally: the S(Q) conversions divide
    by Q, and the analytic low-Q correction already models the omitted
    ``[0, Qmin]`` range, so a Q = 0 point carries no usable information.
    The kept rows are returned in ascending Q (a descending file, or
    non-overlapping segments in any order, are sorted — the transforms'
    trapezoid rule needs an increasing grid); duplicate Q values or segments
    whose Q ranges overlap raise ``ValueError`` (see :func:`_ascending_order`).
    The optional despike runs on the sorted data.
    Returns ``(q, sq, sigma)`` with ``sigma`` cropped alongside (or ``None``).
    """
    q = np.asarray(q, dtype=float)
    sq = np.asarray(sq, dtype=float)
    keep = (
        np.isfinite(q)
        & np.isfinite(sq)
        & (q > 0)
        & (q >= config.qmin - 1e-12)
        & (q <= config.qmax + 1e-12)
    )
    if keep.sum() < 16:
        raise ValueError("fewer than 16 usable S(Q) points after cropping")
    q, sq = q[keep], sq[keep]
    if sigma is not None:
        sigma = np.asarray(sigma, dtype=float)[keep]
    order = _ascending_order(q)
    q, sq = q[order], sq[order]
    if sigma is not None:
        sigma = sigma[order]
    if config.despike:
        keep2 = _despike_mask(sq, config.despike_window, config.despike_nsigma)
        q, sq = q[keep2], sq[keep2]
        if sigma is not None:
            sigma = sigma[keep2]
    return q, sq, sigma


def alias_limit(q: np.ndarray) -> float:
    """Largest r the trapezoid sine transform resolves: ``pi / max(dQ)``.

    On a grid ``Q_i = Q_0 + i dQ`` the kernel ``sin(Q_i r)`` at
    ``r' = 2 pi/dQ - r`` differs from the one at ``r`` only by sign (up to the
    constant phase), so G(r) beyond ``pi/dQ`` is a negated mirror image of the
    structure below it (a shell at 20 A reappears inverted at 42.8 A for
    dQ = 0.1). On a non-uniform grid the coarsest step sets the limit: beyond
    ``pi/dQ`` a step's trapezoid chord no longer follows ``sin(Q r)``. A
    log-binned grid (dQ/Q = 0.004 to Q = 30) fails beyond 26 A although its
    median step gives 203 A, and the gaps despiking leaves (0.13 wide on the
    Mn3Sn 59438 run) corrupt G(r) beyond 24 A (25-40 % rms). ``dQ`` is taken
    over the (cropped, despiked) grid that is transformed.
    """
    q = np.asarray(q, dtype=float)
    if q.size < 2:
        return float("inf")
    return float(np.pi / np.max(np.diff(q)))


def scale_pipeline(
    q: np.ndarray,
    sq: np.ndarray,
    config: ScalingConfig,
    a: float,
    b: float,
    *,
    converged: bool = True,
    iterations: int = 0,
    history: tuple[tuple[float, float, float], ...] = (),
    sweep: LevelSweepResult | None = None,
    a_fz: float | None = None,
) -> ScalingResult:
    """Run the fixed-(a, b) pipeline: scale, filter, convert, (optionally) enforce.

    This is the manual-mode entry point (classic stog parity) and the final
    stage of :func:`autoscale`.
    """
    n_despiked = 0
    if config.despike:
        q_ref, _, _ = crop_sq(q, sq, replace(config, despike=False))
        n_despiked = int(q_ref.size)
    q, sq, _ = crop_sq(q, sq, config)
    if config.despike:
        n_despiked -= int(q.size)
    r = config.r_grid
    sq_scaled = a * sq + b
    sq_filtered, sq_ft, g_filtered = _pipeline(q, sq_scaled, config)

    gk = g_to_gk(g_filtered, config.b_avg_sq)
    d_r = gk_to_dr(r, gk, config.rho0)
    fk = sq_to_fk(sq_filtered, config.b_avg_sq)

    gk_enforced = d_r_enforced = None
    if config.enforce_cutoff is not None:
        gk_enforced = enforce_low_r(
            r, gk, cutoff=config.enforce_cutoff, b_avg_sq=config.b_avg_sq
        )
        d_r_enforced = gk_to_dr(r, gk_enforced, config.rho0)

    tail, _ = _fit_windows(q, r, config)
    r_alias = alias_limit(q)
    provenance = {
        "model": "S_corr = a*S_meas + b",
        "mode": "manual",
        "a": a,
        "b": b,
        "config": {
            key: getattr(config, key)
            for key in (
                "qmin", "qmax", "rho0", "b_avg_sq", "b_sq_avg", "r_cutoff", "r0",
                "fit_offset", "q_tail_frac", "rmax", "nr", "lorch",
                "low_q_correction", "c2_weight", "c2_bins", "robust",
                "c1_mode", "amplitude_criterion", "s0_target",
                "c1_slope_nuisance", "despike", "despike_window",
                "despike_nsigma", "max_iter", "tol", "enforce_cutoff",
            )
        },
        "q_tail_window": [config.q_tail_min, float(q[-1])],  # the data can end before qmax
        "r_fit_window": list(config.r_fit_window),
        "n_q_points": int(q.size),
        "n_despiked": n_despiked,
        "r_alias_limit": r_alias,
    }
    return ScalingResult(
        a=a,
        b=b,
        converged=converged,
        iterations=iterations,
        history=history,
        q=q,
        sq_scaled=sq_scaled,
        sq_filtered=sq_filtered,
        sq_ft=sq_ft,
        r=r,
        g_filtered=g_filtered,
        gk=gk,
        d_r=d_r,
        fk=fk,
        gk_enforced=gk_enforced,
        d_r_enforced=d_r_enforced,
        low_r_rms=_low_r_rms(r, g_filtered, config),
        c1_tail_mean=float(sq_filtered[tail].mean()),
        sweep=sweep,
        a_fz=a_fz,
        provenance=provenance,
    )


def _detect_onset(result: ScalingResult, config: ScalingConfig) -> float | None:
    """First-shell onset of a result's filtered g(r), searched above r_cutoff + 0.3."""
    return detect_first_peak_onset(
        result.r, result.g_filtered, config.qmax,
        search_min=config.r_cutoff + 0.3,
    )


def _shell_candidates(result: ScalingResult, config: ScalingConfig) -> list[float]:
    """All shell onsets of a result's filtered g(r), searched above r_cutoff + 0.3."""
    return first_shell_candidates(
        result.r, result.g_filtered, config.qmax,
        search_min=config.r_cutoff + 0.3,
    )


def _near(value: float, onsets: list[float]) -> bool:
    return any(abs(value - other) <= ONSET_TOLERANCE for other in onsets)


def _cutoff_advice(onset: float, config: ScalingConfig) -> str:
    """How to make room for a low-r window below a first shell at ``onset``."""
    if config.r_fit_min is not None:
        return f"lower r_fit_min below {onset - R0_WINDOW_MARGIN - MIN_AUTO_WINDOW:.2f} A"
    target = np.floor((onset - R0_WINDOW_MARGIN - MIN_AUTO_WINDOW - 0.2) / 0.05) * 0.05
    return f"lower r_cutoff to <= {target:.2f} A"


def autoscale(
    q: np.ndarray,
    sq: np.ndarray,
    config: ScalingConfig,
    sigma: np.ndarray | None = None,
) -> ScalingResult:
    """Self-consistent (a, b) determination; see the module docstring.

    Runs the single-pass fit (:func:`_autoscale_pass`); ``sigma``
    (per-point uncertainties, e.g. the data file's third column) weights the
    high-Q C1 rows by 1/sigma.

    **Low-r window placement.** The C2 rows force g = 0 on the window, so the
    window must lie below the first coordination shell. When the caller pins
    neither ``r0`` nor ``r_fit_max`` (the composition + Q-window workflow), the
    window is located from the data instead of assumed:

    1. two trial fits on ``[lo, lo + w]`` for ``w`` in :data:`START_WINDOW_WIDTHS`
       (a narrow window below any bond longer than ~1.75 A, and the historic
       ``lo + 1.0`` one, which averages the large low-r ripples of
       missing-low-Q data) each propose shell onsets
       (:func:`first_shell_candidates`) — whatever the sign of the trial's
       scale, because where a shell sits does not depend on it;
    2. the smallest untried onset ``c`` is refitted on ``[lo, c - 0.25]``. A
       refit with a non-physical scale ``a <= 0`` stops the search with a
       ``ValueError`` (the low-r region cannot be modelled as g = 0 below
       ``c``: if ``c`` is the first shell no window above it can be right).
       Otherwise the refit's own g(r) is searched again: its first shell
       within :data:`ONSET_TOLERANCE` of ``c`` **confirms** ``c``; a lower
       one is tried next (the refit uncovered it); none, or only higher ones,
       mean ``c`` was a feature of the trial's scale, not a shell — ``c`` is
       dropped (and ignored by later confirmations) and the next onset is
       tried. At most :data:`MAX_WINDOW_REFITS` refits run;
    3. a confirmed onset that leaves less than :data:`MIN_AUTO_WINDOW` above
       ``lo``, no confirmable onset, or an exhausted refit budget raise a
       ``ValueError`` that explains what to change (lower ``r_cutoff`` /
       ``r_fit_min`` only when a shell is confirmed that close; otherwise pin
       ``r0`` / ``r_fit_max``) — a fit across the first shell, or one with
       ``a <= 0``, is never returned.

    The result's provenance carries ``r0_detected`` — the confirmed onset the
    window was built from (``r_fit_window`` hi = ``r0_detected - 0.25``) — and
    ``window_refined``. A pinned density-limit window (``r0`` or
    ``r_fit_max``) narrower than :data:`MIN_AUTO_WINDOW` raises. With a pinned
    window, or with
    ``amplitude_criterion="fz"`` (whose amplitude does not depend on the
    window), one pass runs and detection only annotates the result (the fz
    diagnostic window is still refined when the shell leaves room for it).
    """
    lo = config.r_fit_window[0]
    if config.r0 is not None or config.r_fit_max is not None:
        if config.amplitude_criterion == "density":
            _require_pinned_window(config)
        result = _autoscale_pass(q, sq, config, sigma)
        onset = _detect_onset(result, config)
        if onset is not None:
            result.provenance["r0_detected"] = float(onset)
        return result

    if config.amplitude_criterion == "fz":
        result = _autoscale_pass(q, sq, config, sigma)
        onset = _detect_onset(result, config)
        if onset is None:
            return result
        if onset - R0_WINDOW_MARGIN - lo < MIN_AUTO_WINDOW:
            result.provenance["r0_detected"] = float(onset)
            return result
        refined = _autoscale_pass(q, sq, replace(config, r0=float(onset)), sigma)
        refined.provenance["r0_detected"] = float(onset)
        refined.provenance["window_refined"] = True
        return refined

    return _place_low_r_window(
        lambda trial_config: _autoscale_pass(q, sq, trial_config, sigma), config
    )


def _require_pinned_window(config: ScalingConfig) -> None:
    """Refuse a pinned density-limit window narrower than :data:`MIN_AUTO_WINDOW`.

    The same floor the automatic placement uses: a window of a few r points
    is set by one truncation ripple, not by the g = 0 region (FeCoSn 199 K:
    0.01-0.05 A windows gave scales 11-43 % low, reported converged).
    """
    lo, hi = config.r_fit_window
    if hi - lo < MIN_AUTO_WINDOW:
        raise ValueError(
            f"autoscale: the pinned low-r fit window [{lo:g}, {hi:g}] A is narrower "
            f"than {MIN_AUTO_WINDOW:g} A, too few r points to fit the density limit "
            "(one truncation ripple sets the scale). Widen it: lower r_cutoff / "
            "r_fit_min, or raise r0 / r_fit_max"
        )


def _place_low_r_window(
    run_pass: Callable[[ScalingConfig], ScalingResult], config: ScalingConfig
) -> ScalingResult:
    """Locate the first shell and fit below it (steps 1-3 of :func:`autoscale`).

    ``run_pass(config)`` runs one fit pass for a trial / refit configuration;
    it is a parameter so the placement logic can be exercised on scripted
    passes (tests, and the JS port's parity fixture).
    """
    lo = config.r_fit_window[0]
    pool: list[float] = []

    def propose(onsets: list[float]) -> None:
        for value in onsets:
            if not _near(value, pool):
                pool.append(float(value))

    failures: list[ValueError] = []
    trial_scales: list[float] = []
    for width in START_WINDOW_WIDTHS:
        try:
            trial = run_pass(replace(config, r_fit_max=lo + width))
        except ValueError as exc:  # e.g. a trial window with < 2 r points
            failures.append(exc)
            continue
        trial_scales.append(float(trial.a))
        propose(_shell_candidates(trial, config))
    if len(failures) == len(START_WINDOW_WIDTHS):
        raise failures[-1]  # the data cannot be fitted at all: report why

    fixes = "Set r0 (the closest interatomic approach) or r_fit_max"
    refits: dict[float, tuple[ScalingResult, list[float]]] = {}
    dropped: list[float] = []  # onsets their own refit no longer shows
    while True:
        live = [value for value in pool if not _near(value, dropped)]
        if not live:
            break
        onset = min(live)
        room = onset - R0_WINDOW_MARGIN - lo
        if onset not in refits:
            if len(refits) >= MAX_WINDOW_REFITS:
                raise ValueError(
                    "autoscale: no first-shell onset was confirmed within "
                    f"{MAX_WINDOW_REFITS} refits of the low-r window (tried "
                    + ", ".join(f"{value:.2f}" for value in sorted(refits))
                    + f" A). {fixes}"
                )
            try:
                refined = run_pass(replace(config, r0=onset))
            except ValueError as exc:
                if room >= MIN_AUTO_WINDOW:
                    raise
                raise ValueError(
                    f"autoscale: a shell-like feature starts at {onset:.2f} A, too "
                    f"close to the fit-window start {lo:g} A to place or verify a "
                    f"low-r window below it ({exc}). If it is the first "
                    "coordination shell (a bond that short), "
                    f"{_cutoff_advice(onset, config)}; otherwise {fixes[0].lower()}{fixes[1:]}"
                ) from exc
            if not refined.a > 0:
                where = (
                    f"the narrow window [{lo:g}, {onset - R0_WINDOW_MARGIN:.2f}] A"
                    if room < MIN_AUTO_WINDOW
                    else f"[{lo:g}, {onset - R0_WINDOW_MARGIN:.2f}] A"
                )
                raise ValueError(
                    "autoscale: the density-limit fit below the first-shell "
                    f"candidate at {onset:.2f} A gives a non-physical scale "
                    f"(a = {refined.a:.4g} on {where}): the low-r region cannot "
                    "be modelled as g = 0 there, so no automatic window is "
                    "trustworthy (typical of data missing structure below Qmin, "
                    f"where the density limit is degenerate). {fixes}, or use "
                    "the Faber-Ziman Q->0 amplitude criterion "
                    "(amplitude_criterion='fz', CLI --amplitude fz) when the "
                    "composition is known"
                )
            found = _shell_candidates(refined, config)
            refits[onset] = (refined, found)
            propose(found)
        refined, found = refits[onset]
        found = [value for value in found if not _near(value, dropped)]
        if found and abs(found[0] - onset) <= ONSET_TOLERANCE:
            if room < MIN_AUTO_WINDOW:
                advice = _cutoff_advice(onset, config)
                raise ValueError(
                    f"autoscale: the first coordination shell starts at {onset:.2f} A, "
                    f"leaving no low-r fit window between {lo:g} A and "
                    f"{onset - R0_WINDOW_MARGIN:.2f} A (onset - {R0_WINDOW_MARGIN:g}); a "
                    "window across the shell would force it to zero and bias the "
                    f"scale. {advice[0].upper() + advice[1:]}, or set r0 / r_fit_max"
                )
            refined.provenance["r0_detected"] = float(onset)
            refined.provenance["window_refined"] = True
            return refined
        if found and found[0] < onset - ONSET_TOLERANCE:
            continue  # the refit uncovered a lower shell: it is tried next
        dropped.append(onset)

    tried = (
        "; onsets not confirmed by their own refit: "
        + ", ".join(f"{value:.2f}" for value in dropped)
        + " A"
        if dropped
        else ""
    )
    raise ValueError(
        "autoscale: could not locate the first coordination shell in the "
        f"data (trial low-r windows [{lo:g}, {lo + START_WINDOW_WIDTHS[0]:g}] "
        f"and [{lo:g}, {lo + START_WINDOW_WIDTHS[-1]:g}] A, scales a = "
        + ", ".join(f"{value:.3g}" for value in trial_scales)
        + f"{tried}; no shell stands out of the ripples and survives a refit "
        "below it), so the density-limit window cannot be placed below it. "
        f"{fixes}; if the first bond is shorter than ~{lo + 0.55:.1f} A, also "
        f"lower r_cutoff (now {config.r_cutoff:g} A)"
    )


def _autoscale_pass(
    q: np.ndarray,
    sq: np.ndarray,
    config: ScalingConfig,
    sigma: np.ndarray | None = None,
) -> ScalingResult:
    # scale_pipeline crops (and despikes) its input itself, so it gets the RAW
    # arrays: handing it the already-despiked ones despiked twice, and the
    # written files and n_despiked then described a smaller point set than the
    # one fitted (JS parity: autoscalePass passes qIn/sqIn).
    q_raw, sq_raw = q, sq
    q, sq, sigma = crop_sq(q, sq, config, sigma)
    r = config.r_grid
    tail, window = _fit_windows(q, r, config)

    sweep: LevelSweepResult | None = None
    level: float | None = None
    if config.c1_mode == "sweep":
        sweep = level_sweep(q, sq)
        if sweep.asymptote_found:
            level = sweep.level

    if config.amplitude_criterion == "fz":
        # "Subtract the level, pin Q->0 on the Faber-Ziman limit, shift the
        # level back to 1": a single closed-form amplitude, no loop — the
        # criterion does not involve the Fourier filter.
        if level is None:
            raise ValueError(
                "amplitude_criterion='fz': level_sweep found no statistically "
                "flat high-Q window, so there is no measured level to anchor; "
                "inspect the tail or use the density-limit fit"
            )
        fz_fit = fz_limit_fit(
            q, sq, level, config, level_uncertainty=sweep.level_uncertainty
        )
        a_fz = None if fz_fit is None else fz_fit["a_fz"]
        if a_fz is None or not np.isfinite(a_fz) or a_fz <= 0:
            raise ValueError(
                "amplitude_criterion='fz': the Q->0 extrapolation is "
                f"degenerate (a_fz={a_fz}); the data head cannot support the "
                "Faber-Ziman limit"
            )
        result = scale_pipeline(
            q_raw,
            sq_raw,
            config,
            float(a_fz),
            float(1.0 - a_fz * level),
            converged=True,
            iterations=0,
            sweep=sweep,
            a_fz=float(a_fz),
        )
        result.provenance["mode"] = "auto"
        result.provenance["c1_mode_effective"] = "sweep"
        result.provenance["level_sweep"] = _sweep_provenance(sweep)
        result.provenance["fz_limit"] = fz_fit
        return result

    delta_sq = np.zeros_like(q)
    a_prev = b_prev = np.inf
    a = 1.0
    b = 0.0
    history: list[tuple[float, float, float]] = []
    converged = False
    iterations = 0

    for iterations in range(1, config.max_iter + 1):
        a, b = _solve_affine(q, sq, delta_sq, r, tail, window, config, sigma, level)
        sq_scaled = a * sq + b
        _, sq_ft, g_filtered = _pipeline(q, sq_scaled, config)
        delta_sq = sq_ft - 1.0
        history.append((a, b, _low_r_rms(r, g_filtered, config)))
        if abs(a - a_prev) <= config.tol * max(1.0, abs(a)) and abs(
            b - b_prev
        ) <= config.tol * max(1.0, abs(b)):
            converged = True
            break
        a_prev, b_prev = a, b

    # A non-physical scale is a failed fit however stable the iteration was:
    # never report it as converged (the CLI and the API refuse to write it).
    fit_failure = None
    if not (np.isfinite(a) and a > 0):
        converged = False
        lo, hi = config.r_fit_window
        fit_failure = (
            f"non-physical scale a = {a:.6g} (a <= 0): the density-limit fit "
            "cannot describe these data as a*S + b with a positive scale on the "
            f"low-r window [{lo:.4g}, {hi:.4g}] A"
        )

    a_fz = fz_fit = None
    if level is not None:
        fz_fit = fz_limit_fit(
            q, sq, level, config, level_uncertainty=sweep.level_uncertainty
        )
        a_fz = None if fz_fit is None else fz_fit["a_fz"]

    result = scale_pipeline(
        q_raw,
        sq_raw,
        config,
        a,
        b,
        converged=converged,
        iterations=iterations,
        history=tuple(history),
        sweep=sweep,
        a_fz=a_fz,
    )
    result.provenance["mode"] = "auto"
    result.provenance["c1_mode_effective"] = "sweep" if level is not None else "joint"
    result.provenance["fit_failure"] = fit_failure
    result.provenance["fz_limit"] = fz_fit
    if sweep is not None:
        result.provenance["level_sweep"] = _sweep_provenance(sweep)
    return result


def scale_pull_estimate(
    result: ScalingResult, config: ScalingConfig, sigma: np.ndarray | None = None
) -> float | None:
    """Rough fraction by which noise and cut-off ripples pull the fitted scale down.

    The density-limit fit solves ``a C = R`` for one amplitude, with ``C`` built
    from the measured S(Q). Whatever in ``C`` is not the ideal signal adds its
    square to ``sum C^2`` and, on average, little to ``sum C R``, so it lowers
    ``a`` (regression dilution). The rows' own residuals measure it::

        E = [sum_tail h w^2 (S_filtered - 1)^2 + sum_window h g_filtered^2] / sum_window h

    ``h`` are the Huber weights of these residuals (1 without ``robust``), so a
    row the robust fit sets aside is set aside here too; ``w`` are the fit's
    1/sigma weights (1 without ``sigma``, which must be the column
    :func:`crop_sq` returns, on ``result.q``). The low-r rows fit
    ``g - 1 = -1``, hence the divisor. It is an expected pull, not a correction:
    one data set also scatters either way, and a wrong density or structure
    missing below Qmin leaves no trace in it.

    None where it does not apply or was not tested: a fit that did not converge,
    a fixed (a, b), the Faber-Ziman amplitude, a fixed offset without a level
    (the high-Q rows then fit 1, not 0), a window reaching into the Fourier
    filter's range (the filter removes the residuals there), ``despike`` (the
    removed points move the scale by themselves), and the C2 weight, binning and
    slope options.
    """
    if (
        result.provenance.get("mode") != "auto"
        or not result.converged
        or config.amplitude_criterion != "density"
        or (result.provenance["c1_mode_effective"] == "joint" and not config.fit_offset)
        or rows_below_filter_cutoff(result)[0] > 0
        or config.c2_weight != 1.0
        or config.c2_bins > 0
        or config.c1_slope_nuisance
        or config.despike
    ):
        return None
    tail = result.q >= result.provenance["q_tail_window"][0]
    lo, hi = result.provenance["r_fit_window"]
    low_r = result.g_filtered[(result.r >= lo) & (result.r <= hi)]
    high_q = result.sq_filtered[tail] - 1.0
    if sigma is not None:
        high_q = high_q * _tail_weights(sigma, tail)
    h_tail, h_low_r = np.ones_like(high_q), np.ones_like(low_r)
    if config.robust:
        h_tail = _huber_weights(high_q)
        if low_r.size >= 4:  # as in _solve_affine
            h_low_r = _huber_weights(low_r)
    squares = np.sum(h_tail * high_q**2) + np.sum(h_low_r * low_r**2)
    estimate = float(squares / np.sum(h_low_r))
    return estimate if np.isfinite(estimate) else None


def rows_below_filter_cutoff(result: ScalingResult) -> tuple[int, np.ndarray]:
    """How many low-r rows of the fit lie below the Fourier filter's cutoff, and all rows' r.

    There the filter takes out what the fit should judge, whatever the scale, so
    the loop can settle far from it. Only a window set by hand has such rows.
    Counted on the r grid, which can end before the window does. The filter
    includes a row exactly at the cutoff, but it does not count as below: in tests
    no scale that was far off was traced to that row itself. (A narrow window can
    be far off without a warning, there as elsewhere.)
    """
    lo, hi = result.provenance["r_fit_window"]
    rows = result.r[(result.r >= lo) & (result.r <= hi)]
    cutoff = result.provenance["config"]["r_cutoff"]
    return int(np.sum(rows < cutoff - 1e-9)), rows


def plain_fit_scale(
    q: np.ndarray,
    sq: np.ndarray,
    config: ScalingConfig,
    sigma: np.ndarray | None = None,
) -> float | None:
    """Scale of a second fit without the robust weights, for comparison only.

    With the Lorch window the low-r residuals can be a nearly constant offset.
    The Huber scale is their spread about the median, so it is then tiny, every
    low-r row counts as an outlier, and the high-Q rows alone pull ``a`` towards
    0. The plain fit has no such weights. None unless ``config`` has both
    ``lorch`` and ``robust`` and fits the density limit, or when the second fit
    is refused, does not converge or gives no positive scale.
    """
    if not (config.lorch and config.robust and config.amplitude_criterion == "density"):
        return None
    try:
        plain = autoscale(q, sq, replace(config, robust=False), sigma)
    except ValueError:
        return None
    return float(plain.a) if plain.converged and plain.a > 0 else None


def estimate_rho0(
    q: np.ndarray,
    sq: np.ndarray,
    config: ScalingConfig,
    sigma: np.ndarray | None = None,
    *,
    rtol: float = 1.0e-3,
    max_iter: int = 8,
    rho_min: float = RHO0_PHYSICAL_RANGE[0],
    rho_max: float = RHO0_PHYSICAL_RANGE[1],
) -> dict[str, Any]:
    """Self-consistent number density from amplitude-criteria concordance.

    The density-limit criterion determines the amplitude *given* rho0 (the C2
    rows scale with the density line ``-4 pi rho0 r``), so rho0 and ``a`` are
    degenerate from low-r alone. The Q->0 Faber-Ziman amplitude
    (:func:`amplitude_from_fz_limit`) is independent of rho0 — it needs only
    the composition (``b_sq_avg``) and the measured high-Q level. rho0 is
    therefore recoverable as the root of

        ``concordance(rho0) = a_fz / a_density(rho0) = 1``

    — the density at which the two independent criteria agree. Since
    ``a_density`` grows ~linearly with rho0, the fixed-point update
    ``rho_next = rho0 * concordance`` converges in a few :func:`autoscale`
    passes.

    A concordant density is accepted only when it is physical: the iterate is
    confined to ``[rho_min, rho_max]`` (default :data:`RHO0_PHYSICAL_RANGE`,
    0.005-0.25 A^-3 — from liquid Cs to beyond diamond; a step leaving it
    stops the iteration), and the density-limit criterion must hold at the
    root (``diagnostics_summary``'s ``density_limit_satisfied``). On
    missing-low-Q data ``a_density(rho0)`` can cross ``a_fz`` a second time
    at a density no solid has (0.388 A^-3 = 45.7 g/cm^3 for Mn3Sn at 300 K);
    that crossing is a spurious root, reported ``converged=False``.

    Caveats: requires ``config.b_sq_avg`` (without a composition the
    degeneracy is fundamental) and a statistically flat high-Q level; the
    returned ``extrapolated`` flag marks data whose first measured Q (``q_first``,
    after cropping — not ``config.qmin``, which may lie below NaN-padded rows)
    exceeds the FZ fit width :data:`FZ_FIT_WIDTH` — there the Q->0
    extrapolation owns the estimate, so treat it as a starting point, not a
    measurement. ``config.rho0`` seeds the iteration (clipped into the
    physical range).

    Returns a JSON-friendly dict: ``rho0``, ``converged``, ``iterations``,
    ``concordance``, ``a_density``, ``a_fz``, ``extrapolated``, ``q_first``, ``history``
    rows ``[rho0, a_density, a_fz, concordance]``, ``stopped`` — None, or
    why the iteration stopped early because :func:`autoscale` could not fit a
    trial density (the last usable iterate is reported, ``converged=False``)
    — and ``reason``: None when converged, else why not (``stopped``, a
    non-physical amplitude, a step out of the physical range, a spurious
    root, or no concordance within ``max_iter`` passes).
    """
    if not (0.0 < rho_min < rho_max):
        raise ValueError(f"need 0 < rho_min < rho_max, got [{rho_min}, {rho_max}]")
    if config.b_sq_avg is None:
        raise ValueError(
            "estimate_rho0 requires b_sq_avg (<b^2>): without a composition "
            "the density and the amplitude are degenerate"
        )
    # The FZ amplitude needs the measured level; the density-limit amplitude
    # is the quantity being matched.
    work = replace(config, amplitude_criterion="density", c1_mode="sweep")
    # Where the measured data actually start (NaN padding and a qmin below the
    # data are common): the Q->0 extrapolation spans [0, q_first].
    q_first = float(crop_sq(q, sq, work)[0][0])
    rho = float(np.clip(work.rho0, rho_min, rho_max))
    history: list[tuple[float, float, float, float]] = []
    converged = False
    stopped: str | None = None
    reason: str | None = None
    fz_fit: dict[str, Any] | None = None
    for _ in range(max_iter):
        work = replace(work, rho0=rho)
        try:
            result = autoscale(q, sq, work, sigma)
        except ValueError as exc:
            if not history:
                raise  # the seed density itself cannot be fitted
            # The fixed-point step left the physical range (the density limit
            # cannot even be placed below the first shell there): stop.
            stopped = f"autoscale failed at rho0 = {rho:.6g}: {exc}"
            reason = stopped
            break
        if result.a_fz is None or not np.isfinite(result.a_fz) or result.a_fz <= 0:
            raise ValueError(
                "estimate_rho0: no usable Faber-Ziman amplitude (no flat "
                "high-Q level, or a degenerate Q->0 extrapolation) — the "
                "density cannot be anchored on this data"
            )
        concordance = float(result.a_fz / result.a)
        fz_fit = result.provenance.get("fz_limit")
        history.append((rho, float(result.a), float(result.a_fz), concordance))
        if abs(concordance - 1.0) <= rtol:
            # The amplitudes agree; the root is the density only if the fit it
            # rests on satisfies the density limit there.
            summary = diagnostics_summary(result, work)
            if summary["density_limit_satisfied"]:
                converged = True
            else:
                lo, hi = summary["r_fit_window"]
                reason = (
                    f"the amplitudes agree at rho0 = {rho:.6g} A^-3, but the "
                    "density-limit criterion fails there (mean g on the low-r "
                    f"window [{lo:.3g}, {hi:.3g}] A = {summary['g_window_mean']:.3g}, "
                    "not ~0): a spurious root, not the sample density"
                )
            break
        if result.a <= 0 or concordance <= 0:
            # The density-limit fit produced a non-physical amplitude: the two
            # criteria are discordant on this data (typically missing low-Q
            # structure, cf. the Mn3Sn runs) and no density can reconcile
            # them. Stop instead of iterating garbage.
            reason = (
                f"the density-limit amplitude is non-physical at rho0 = {rho:.6g} "
                f"A^-3 (a = {result.a:.4g}, concordance {concordance:.4g}): the "
                "two amplitude criteria cannot be reconciled on these data"
            )
            break
        rho_next = float(np.clip(rho * concordance, rho_min, rho_max))
        if rho_next == rho:  # pinned at a bound: no progress possible
            reason = (
                f"the fixed-point step leaves the physical density range "
                f"[{rho_min:g}, {rho_max:g}] A^-3 (next rho0 = "
                f"{rho * concordance:.4g} A^-3)"
            )
            break
        rho = rho_next
    else:
        reason = (
            f"no concordant density within {max_iter} passes (last concordance "
            f"{history[-1][3]:.4g})"
        )
    return {
        "rho0": history[-1][0],
        "converged": converged,
        "iterations": len(history),
        "concordance": history[-1][3],
        "a_density": history[-1][1],
        "a_fz": history[-1][2],
        # The FZ head fit spans FZ_FIT_WIDTH (1 A^-1) from the first measured
        # Q; beyond that the Q->0 extrapolation is longer than the data it
        # rests on. Judged on the data, not on config.qmin.
        "extrapolated": bool(q_first > FZ_FIT_WIDTH),
        "q_first": q_first,
        # The density is anchored on a_fz: an ill-conditioned Q->0 limit
        # (fz_limit_fit) makes the estimate as uncertain as a_fz itself.
        "a_fz_rel_se": None if not fz_fit else fz_fit["a_fz_rel_se"],
        "a_fz_reliable": None if not fz_fit else fz_fit["reliable"],
        "history": [list(row) for row in history],
        "stopped": stopped,
        "reason": None if converged else reason,
    }


def _sweep_provenance(sweep: LevelSweepResult) -> dict[str, Any]:
    return {
        "level": sweep.level,
        "level_uncertainty": sweep.level_uncertainty,
        "q_window": [sweep.q_lo, sweep.q_hi],
        "asymptote_found": sweep.asymptote_found,
        "n_admissible": sweep.n_admissible,
    }


def diagnostics_summary(result: ScalingResult, config: ScalingConfig) -> dict[str, Any]:
    """Compact, human-readable fit-quality summary (JSON-friendly).

    Coefficients and the low-r window are read from the result's provenance
    when present, so a window-refined result (see :func:`autoscale`) reports
    against the window it was actually fitted with, not the caller's original
    config.
    """
    effective = result.provenance.get("config", {})
    b_avg_sq = float(effective.get("b_avg_sq", config.b_avg_sq))
    rho0 = float(effective.get("rho0", config.rho0))
    b_sq_avg = effective.get("b_sq_avg", config.b_sq_avg)
    amplitude_criterion = effective.get("amplitude_criterion", config.amplitude_criterion)
    lo, hi = result.provenance.get("r_fit_window", config.r_fit_window)
    window = (result.r >= lo) & (result.r <= hi)
    g_window_mean = float(result.g_filtered[window].mean())
    summary: dict[str, Any] = {
        "a": result.a,
        "b": result.b,
        "converged": result.converged,
        "iterations": result.iterations,
        "c1_tail_mean": result.c1_tail_mean,
        "low_r_rms_pre_enforcement": result.low_r_rms,
        "g_window_mean": g_window_mean,
        "r_fit_window": [float(lo), float(hi)],
        "gk_low_r_theory": -b_avg_sq,
        "d_r_low_r_slope_theory": -4.0 * np.pi * rho0 * b_avg_sq,
        # ONE-SIDED diagnostic. False proves the density limit could not be
        # satisfied by any (a, b) — the absolute scale is definitely not
        # recoverable from this data (e.g. severe missing-low-Q structure).
        # True only means the fit reached its C2 target; smooth low-Q
        # deficiencies are generically ABSORBED into a biased scale with all
        # residuals clean, so True does NOT certify the absolute scale —
        # validate externally (known composition/density, or fixed-a via
        # scale_pipeline) whenever Qmin is not small.
        "density_limit_satisfied": bool(abs(g_window_mean) < 0.1),
    }
    if result.provenance.get("fit_failure"):
        summary["fit_failure"] = result.provenance["fit_failure"]
    r_alias = result.provenance.get("r_alias_limit")
    if r_alias is not None:
        # G(r) beyond pi/max(dQ) is folded (a negated mirror image on a
        # uniform grid) or corrupted by coarse steps — not structure.
        summary["r_alias_limit"] = float(r_alias)
        summary["rmax_beyond_alias_limit"] = bool(
            float(effective.get("rmax", config.rmax)) > float(r_alias)
        )
    if result.sweep is not None:
        summary["level"] = result.sweep.level
        summary["level_uncertainty"] = result.sweep.level_uncertainty
        summary["level_window"] = [result.sweep.q_lo, result.sweep.q_hi]
        summary["asymptote_found"] = result.sweep.asymptote_found
    if "r0_detected" in result.provenance:
        summary["r0_detected"] = result.provenance["r0_detected"]
        summary["window_refined"] = bool(result.provenance.get("window_refined", False))
        r0_given = effective.get("r0", config.r0)
        if not summary["window_refined"] and r0_given is not None:
            # A given closest approach (user / header / stog.inp) is respected,
            # but a first shell detected clearly below it means the low-r
            # window [lo, r0 - 0.25] may cut into that shell: say so.
            summary["first_shell_below_r0"] = bool(
                float(result.provenance["r0_detected"]) < float(r0_given) - 0.1
            )
    if result.a_fz is not None:
        summary["a_fz"] = result.a_fz
        fz_fit = result.provenance.get("fz_limit")
        if fz_fit:
            # Conditioning of the Q->0 extrapolation: a_fz = (s0-1)/(S_meas(0)-L)
            # blows up when S_meas(0) ~ L within their errors.
            summary["a_fz_rel_se"] = fz_fit["a_fz_rel_se"]
            summary["a_fz_reliable"] = fz_fit["reliable"]
        if amplitude_criterion != "fz":
            # Concordance of the two independent amplitude criteria: the
            # density-limit amplitude (result.a) vs the Q->0 Faber-Ziman-limit
            # amplitude. Agreement is evidence the absolute scale is
            # trustworthy; disagreement quantifies how much the data cannot
            # decide it. (In fz mode a IS a_fz, so the independent check is
            # the density-limit residual reported above instead.)
            summary["amplitude_concordance"] = float(result.a_fz / result.a)
            summary["amplitudes_concordant"] = bool(
                abs(result.a_fz / result.a - 1.0) < 0.1
            )
    if b_sq_avg is not None:
        # Keen Eq. 14 diagnostic: FK(Q->0) -> -<b^2>. Report the lowest-Q value
        # actually measured for comparison (data rarely reach Q ~ 0).
        summary["fk_qmin"] = float(result.fk[0])
        summary["fk_q0_theory"] = -float(b_sq_avg)
    return summary
