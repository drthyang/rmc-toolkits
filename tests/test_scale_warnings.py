# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Tsung-Han Yang

"""rmc-autoscale says when its fitted scale is probably off (no fitted number changes).

Invented S(Q), nowhere negative, with a planted scale of 2.5. Shapes, densities
and noise seeds are fixed; every case sits well away from the limits.
"""

import contextlib
import io
import json
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

import numpy as np

from rmc_toolkits import scaling, scaling_cli
from rmc_toolkits.parsers import write_stog_xy

SCALE, OFFSET = 2.5, -1.45
R = np.arange(1, 20001) * 0.005
PULL = "noise or cut-off ripples probably pull this scale down by"
DISAGREE = "the robust and the plain fit disagree"


def _hard_spheres(q, packing, diameter):
    """Percus-Yevick S(Q) of hard spheres (Wertheim's solution)."""
    alpha = (1 + 2 * packing) ** 2 / (1 - packing) ** 4
    beta = -6 * packing * (1 + packing / 2) ** 2 / (1 - packing) ** 4
    gamma = packing * alpha / 2
    x = q * diameter
    s, c = np.sin(x), np.cos(x)
    bracket = (
        alpha * (s - x * c) / x**2
        + beta * (2 * x * s + (2 - x**2) * c - 2) / x**3
        + gamma * (-(x**4) * c + 4 * ((3 * x**2 - 6) * c + (x**3 - 6 * x) * s + 6)) / x**5
    )
    return 1 / (1 + 24 * packing * bracket / x), 6 * packing / (np.pi * diameter**3)


def _liquid(q):
    s, rho0 = _hard_spheres(q, 0.45, 2.8)
    return 1 + (s - 1) * np.exp(-0.5 * (0.08 * q) ** 2), rho0


def _molecules(q):
    """Freely turning tetrahedral molecules: a centre and four equal atoms at 2 A."""
    centres, density = _hard_spheres(q, 0.40, 6.2)
    corner = 2 * np.sqrt(8 / 3)

    def wave(distance):
        return np.sinc(q * distance / np.pi)

    motion = np.exp(-0.5 * (0.06 * q) ** 2)
    molecule = (1 + 4 * wave(2)) * np.sqrt(motion)
    inside = (8 * wave(2) + 12 * wave(corner)) / 5 * motion
    return 1 + inside + molecule**2 / 5 * (centres - 1), 5 * density


def _crystal(q, basis, amplitude, coherence, rho0=0.05):
    """Shells of a cubic crystal, damped so that S(Q) is smooth on the Q grid."""
    cell = (len(basis) / rho0) ** (1 / 3)
    n = np.arange(-int(98 / cell) - 1, int(98 / cell) + 2)
    cells = np.stack(np.meshgrid(n, n, n, indexing="ij"), -1).reshape(-1, 3)
    distance = np.concatenate([np.linalg.norm(cells + np.array(b), axis=1) for b in basis]) * cell
    distance = np.round(distance[(distance > 1e-6) & (distance < 97)], 5)
    shells, counts = np.unique(distance, return_counts=True)
    gpdf = -4 * np.pi * rho0 * R
    for position, count in zip(shells, counts):
        width = amplitude * np.sqrt(2 * (1 - 0.45 * np.exp(-(position - shells[0]) / 3)))
        near = slice(*np.searchsorted(R, (position - 8 * width, position + 8 * width)))
        x = R[near]
        gpdf[near] += count * np.exp(-0.5 * ((x - position) / width) ** 2) / (
            width * np.sqrt(2 * np.pi) * x
        )
    gpdf *= np.exp(-0.5 * (R / coherence) ** 2)
    with np.errstate(all="ignore"):  # spurious matmul flags of some BLAS builds
        waves = [np.sin(np.outer(part, R)) @ gpdf for part in np.array_split(q, 20)]
    return 1 + np.concatenate(waves) * 0.005 / q, rho0


BCC = [(0, 0, 0), (0.5, 0.5, 0.5)]
FCC = [(0, 0, 0), (0.5, 0.5, 0), (0.5, 0, 0.5), (0, 0.5, 0.5)]
DIAMOND = FCC + [(0.25, 0.25, 0.25), (0.75, 0.75, 0.25), (0.75, 0.25, 0.75), (0.25, 0.75, 0.75)]


class ScaleWarningTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.q = np.arange(25, 1751) * 0.02
        cls.liquid, cls.molecules = _liquid(cls.q), _molecules(cls.q)
        cls.crystal = _crystal(cls.q, BCC, 0.10, 16.0)
        cls.diamond = _crystal(cls.q, DIAMOND, 0.06, 20.0)
        for s, _ in (cls.liquid, cls.molecules, cls.crystal, cls.diamond):
            assert s.min() > 0

    def run_case(self, sample, qmin, qmax, *options, noise=0.0, seed=0, sigma=None,
                 spike=0.0, offset=OFFSET):
        s, rho0 = sample
        keep = (self.q > qmin - 1e-6) & (self.q < qmax + 1e-6)
        q, s = self.q[keep], s[keep].copy()
        s += noise * np.random.default_rng(seed).standard_normal(q.size)
        s[-20] += spike
        sq = (s - offset) / SCALE
        with tempfile.TemporaryDirectory() as tmp:
            data = Path(tmp) / "planted.dat"
            if sigma is None:
                write_stog_xy(data, q, sq, title="planted")
            else:
                np.savetxt(data, np.column_stack([q, sq, sigma(q)]))
            out, err = io.StringIO(), io.StringIO()
            with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
                code = scaling_cli.main([
                    "--data", str(data), "--qmin", str(qmin), "--qmax", str(qmax),
                    "--rho0", str(rho0), "--b-avg-sq", "1", "--rmax", "8", "--nr", "800",
                    *options,
                ])
            self.assertEqual(code, 0, err.getvalue())
            report = json.loads(next(Path(tmp).glob("autoscale/*_provenance.json")).read_text())
        for text in report["scale_warnings"]:
            self.assertIn(f"  WARNING   : {text}\n", out.getvalue())
        return report, report["diagnostics"]["a"] / SCALE

    def assert_pull(self, case, low, high):
        report, ratio = case
        self.assertTrue(report["diagnostics"]["converged"])
        self.assertTrue(low < 1 - ratio < high, ratio)
        pull = report["diagnostics"]["scale_pull_estimate"]
        self.assertTrue(low < pull < high, pull)
        self.assertEqual(len(report["scale_warnings"]), 1)
        self.assertIn(PULL, report["scale_warnings"][0])

    def assert_no_estimate(self, case):
        report, _ = case
        self.assertNotIn("scale_pull_estimate", report["diagnostics"])
        self.assertFalse(any(PULL in text for text in report["scale_warnings"]))

    # Planted scales, end to end

    def test_noise_pulls_the_scale_down(self):
        for name, noise, low, high in (
            ("liquid", 0.05, 0.05, 0.25), ("crystal", 0.05, 0.03, 0.20),
            ("molecules", 0.015, 0.10, 0.30),
        ):
            with self.subTest(name):
                case = self.run_case(getattr(self, name), 0.5, 35, noise=noise, seed=1)
                self.assert_pull(case, low, high)

    def test_joint_mode_with_a_fitted_offset(self):
        case = self.run_case(self.liquid, 0.5, 35, "--c1-mode", "joint", noise=0.05, seed=2)
        self.assertEqual(case[0]["diagnostics"]["c1_mode"], "joint")
        self.assert_pull(case, 0.05, 0.25)

    def test_clean_data_has_the_number_and_no_warning(self):
        for options in ((), ("--lorch",)):
            with self.subTest(options=options):
                report, ratio = self.run_case(self.crystal, 0.5, 35, *options)
                self.assertLess(abs(ratio - 1), 0.01)
                self.assertLess(report["diagnostics"]["scale_pull_estimate"], 0.005)
                self.assertEqual(report["scale_warnings"], [])

    def test_a_bad_point_the_robust_fit_sets_aside_gives_no_warning(self):
        for name in ("liquid", "crystal"):
            with self.subTest(name):
                report, ratio = self.run_case(getattr(self, name), 0.5, 35, "--lorch",
                                              spike=2.0)
                self.assertLess(abs(ratio - 1), 0.01)
                self.assertLess(report["diagnostics"]["scale_pull_estimate"], 0.01)
                self.assertEqual(report["scale_warnings"], [])

    def test_no_estimate_with_a_fixed_offset_in_joint_mode(self):
        case = self.run_case(self.liquid, 0.5, 35, "--c1-mode", "joint", "--no-fit-offset",
                             noise=0.05, seed=1, offset=0.0)
        self.assert_no_estimate(case)

    def test_no_estimate_where_it_does_not_hold(self):
        # A fixed or Faber-Ziman scale has no such pull; despiking and a density
        # estimated from the same data move the scale by themselves, either way.
        for options in (("--scale", "2.5", "--offset", "-1.45"),
                        ("--amplitude", "fz", "--b-sq-avg", "1.0", "--lorch"),
                        ("--despike",),
                        ("--estimate-rho0", "--b-sq-avg", "1.0")):
            with self.subTest(options=options):
                self.assert_no_estimate(
                    self.run_case(self.crystal, 0.5, 35, *options, noise=0.03, seed=2))

    def test_window_reaching_below_the_filter_cutoff(self):
        # The sentence names the rows that are fitted (0.01 A apart), not the window as typed.
        larger = " (this needs a larger --rmax)"
        for window, options, rows, end in (
            ((0.2, 0.4), (), "all of the low-r points in the fit (0.2 to 0.4 A)", ""),
            ((0.6, 1.6), (), "some of the low-r points in the fit (0.6 to 1.6 A)", ""),
            ((0.6, 1.6), ("--no-robust",),
             "some of the low-r points in the fit (0.6 to 1.6 A)", ""),
            # One row below the cutoff; one row not below it.
            ((0.985, 1.5), (), "some of the low-r points in the fit (0.99 to 1.5 A)", ""),
            ((0.6, 1.005), (), "some of the low-r points in the fit (0.6 to 1 A)", ""),
            # The r grid ends before the window does.
            ((0.6, 1.5), ("--rmax", "0.85", "--nr", "85"),
             "all of the low-r points in the fit (0.6 to 0.85 A)", larger),
            ((0.6, 1.5), ("--rmax", "1.0", "--nr", "100"),
             "some of the low-r points in the fit (0.6 to 1 A)", larger),
            ((0.6, 1.5), ("--rmax", "1.2", "--nr", "120"),
             "some of the low-r points in the fit (0.6 to 1.2 A)", ""),
        ):
            with self.subTest(window=window, options=options):
                report, _ = case = self.run_case(
                    self.liquid, 0.5, 30, "--lorch", "--r-fit-min", str(window[0]),
                    "--r-fit-max", str(window[1]), *options, noise=0.02, seed=1)
                self.assert_no_estimate(case)
                self.assertEqual(report["scale_warnings"], [
                    f"{rows} lie below r_cutoff = 1 A, where the Fourier filter hides the "
                    "misfit: the scale can be far off. Start the window above r_cutoff" + end
                ])

    def test_rounding_of_the_r_grid_puts_no_row_below_the_cutoff(self):
        result = self._result([0.1], [0.0, 0.0, 0.0])
        result.provenance["r_fit_window"] = [0.9, 3.0]
        for first, below in ((1.0 - 1e-12, 0), (1.0 - 1e-6, 1)):
            result.r = np.array([first, 1.5, 2.0])
            self.assertEqual(scaling.rows_below_filter_cutoff(result)[0], below)

    def test_no_window_warning_from_the_cutoff_up(self):
        # A row exactly at r_cutoff is not below it; the automatic window starts 0.2 A above.
        for options in (("--r-fit-min", "1.0", "--r-fit-max", "1.6"), ()):
            for cutoff in ("1.0", "0.7"):
                with self.subTest(options=options, cutoff=cutoff):
                    report, _ = self.run_case(self.liquid, 0.5, 30, "--r-cutoff", cutoff, *options,
                                              noise=0.02, seed=1)
                    self.assertIn("scale_pull_estimate", report["diagnostics"])
                    self.assertFalse(any("r_cutoff" in t for t in report["scale_warnings"]))

    def test_the_window_warning_stays_alone(self):
        with mock.patch.object(scaling_cli, "plain_fit_scale", return_value=1.0):
            report, _ = self.run_case(self.liquid, 0.5, 30, "--lorch", "--r-fit-min", "0.6",
                                      "--r-fit-max", "1.6")
        self.assertEqual(len(report["scale_warnings"]), 1)
        self.assertIn("some of the low-r points in the fit", report["scale_warnings"][0])

    def test_lorch_and_robust_collapse(self):
        report, ratio = self.run_case(self.diamond, 0.8, 20, "--lorch")
        self.assertLess(ratio, 0.6)
        self.assertEqual(len(report["scale_warnings"]), 1)
        self.assertIn(DISAGREE, report["scale_warnings"][0])
        plain, plain_ratio = self.run_case(self.diamond, 0.8, 20, "--lorch", "--no-robust")
        self.assertGreater(plain_ratio, 0.85)
        self.assertIn(f"{plain['diagnostics']['a']:.4g} (--no-robust)", report["scale_warnings"][0])
        self.assertFalse(any(DISAGREE in text for text in plain["scale_warnings"]))

    # The second fit

    def _second_fit(self, **behaviour):
        with mock.patch("rmc_toolkits.scaling.autoscale", **behaviour) as second:
            report, ratio = self.run_case(self.diamond, 0.8, 20, "--lorch")
        self.assertEqual([call.args[2].robust for call in second.call_args_list], [False])
        self.assertLess(ratio, 0.6)
        return report["scale_warnings"]

    def test_only_a_usable_second_fit_is_compared(self):
        usable = SimpleNamespace(a=2.0, converged=True)
        self.assertIn(DISAGREE, self._second_fit(return_value=usable)[0])
        for name, behaviour in (
            ("refused", {"side_effect": ValueError("refused")}),
            ("unconverged", {"return_value": SimpleNamespace(a=2.0, converged=False)}),
            ("negative", {"return_value": SimpleNamespace(a=-2.0, converged=True)}),
        ):
            with self.subTest(name):
                self.assertFalse(any(DISAGREE in t for t in self._second_fit(**behaviour)))

    def test_with_an_estimated_density_the_plain_fit_is_not_called_a_no_robust_run(self):
        with mock.patch.object(scaling_cli, "plain_fit_scale", return_value=2.0):
            report, _ = self.run_case(self.crystal, 0.5, 35, "--lorch",
                                      "--estimate-rho0", "--b-sq-avg", "1.0")
        self.assertIn("and 2 (plain fit at the same density).", report["scale_warnings"][0])

    def test_no_second_fit_without_lorch(self):
        with mock.patch("rmc_toolkits.scaling.autoscale", side_effect=AssertionError):
            self.run_case(self.crystal, 0.5, 25)

    # The number and the words, by hand

    def _result(self, high_q, low_r, **changes):
        """A fit whose rows outside the tail and the window must not count."""
        return SimpleNamespace(**{
            "q": np.arange(1.0, 3 + len(high_q)),
            "sq_filtered": np.concatenate([[9.0, 9.0], 1 + np.array(high_q)]),
            "r": np.arange(1.0, 3 + len(low_r)),
            "g_filtered": np.concatenate([[9.0], low_r, [9.0]]),
            "converged": True,
            "provenance": {
                "mode": "auto", "c1_mode_effective": "sweep", "config": {"r_cutoff": 1.0},
                "q_tail_window": [3.0, 99.0], "r_fit_window": [2.0, 1.0 + len(low_r)],
            },
            **changes,
        })

    def test_estimate_by_hand(self):
        config = scaling.ScalingConfig(qmin=1, qmax=9, rho0=0.05, b_avg_sq=1.0, robust=False)
        result = self._result([0.1, -0.2], [0.3, 0.1, -0.1, 0.2, 0.1])
        estimate = scaling.scale_pull_estimate
        # (0.01 + 0.04 + 0.16) / 5
        self.assertAlmostEqual(estimate(result, config), 0.042, places=12)
        # 1/sigma = 1, 1/3 -> weights 1.5, 0.5: (0.0225 + 0.01 + 0.16) / 5
        sigma = np.array([7.0, 7.0, 1.0, 3.0])
        self.assertAlmostEqual(estimate(result, config, sigma), 0.0385, places=12)
        # Robust: the residual 5 gets h = 1.345 s / 5 with s = 1.4826 * 0.1.
        robust = scaling.ScalingConfig(qmin=1, qmax=9, rho0=0.05, b_avg_sq=1.0)
        result = self._result([0.0, 0.0], [0.1, -0.1, 0.1, -0.1, 0.0, 0.0, 5.0])
        h = 1.345 * 0.14826 / 5
        self.assertAlmostEqual(estimate(result, robust), (0.04 + h * 25) / (6 + h), places=12)
        # Three low-r rows are too few for Huber weights, as in the fit; four are enough.
        result = self._result([0.0, 0.0], [0.1, -0.1, 5.0])
        self.assertAlmostEqual(estimate(result, robust), 25.02 / 3, places=12)
        result = self._result([0.0, 0.0], [0.1, -0.1, 0.1, 5.0])
        self.assertLess(estimate(result, robust), 1.0)
        self.assertIsNone(estimate(self._result([0.1], [0.3, 0.1], converged=False), config))

    def test_no_estimate_with_untested_fit_options(self):
        result = self._result([0.1, -0.2], [0.3, 0.1, -0.1, 0.2, 0.1])
        for option in ({"c2_weight": 2.0}, {"c2_bins": 4}, {"c1_slope_nuisance": True}):
            with self.subTest(option=option):
                config = scaling.ScalingConfig(qmin=1, qmax=9, rho0=0.05, b_avg_sq=1.0, **option)
                self.assertIsNone(scaling.scale_pull_estimate(result, config))

    def test_wording(self):
        words = scaling_cli._scale_warnings
        self.assertEqual(words(2.0, 0.0199, None, True), [])
        self.assertEqual(words(2.0, None, None, True), [])
        self.assertEqual(
            words(2.0, 0.0201, None, True),
            [f"{PULL} about 2% (a rough estimate; the scale is not corrected)"],
        )
        self.assertEqual(
            words(2.0, 0.061, None, False),
            [f"{PULL} about 6% (a rough estimate; the scale is not corrected). "
             "Compare with --lorch"],
        )
        self.assertIn(f"{PULL} about 19% (", words(2.0, 0.194, None, False)[0])
        self.assertIn(f"{PULL} 20% or more (", words(2.0, 0.201, None, False)[0])
        self.assertEqual(words(2.0 * 1.049, 0.01, 2.0, True), [])
        self.assertIn(DISAGREE, words(2.0 * 1.051, 0.01, 2.0, True)[0])
        self.assertEqual(
            words(1.898, 0.30, 2.0, True),
            [f"with --lorch {DISAGREE}: a = 1.898 (used) and 2 (--no-robust). At least one of "
             "them is off: check the scale another way before you use it"],
        )
        self.assertIn("and 2 (plain fit at the same density).",
                      words(1.0, None, 2.0, True, density_estimated=True)[0])


if __name__ == "__main__":
    unittest.main()
