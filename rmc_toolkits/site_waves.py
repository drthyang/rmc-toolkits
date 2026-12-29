# SPDX-License-Identifier: AGPL-3.0-or-later
"""Wave fits and residual permutations on one element's occupied cells."""
from dataclasses import dataclass
from functools import cache

import numpy as np
from scipy.special import gammaln

from .clusters import shuffle_permutation
from .pca_kde import ZERO_SPREAD_VARIANCE

TOL = 1e-9
MAX_SHARE = 1/8 + TOL
DISTINCT = 3
TAIL = .0013498980316301
TRIALS = 5000
MAX_COUNT = int(TRIALS * TAIL)
SHUFFLE_WORK_LIMIT = 30_000_000_000


@dataclass
class ShuffleBudget:
    """Shared by all element/site questions of one call."""
    remaining: int = SHUFFLE_WORK_LIMIT
    stopped: bool = False


def _arrangements(phase):
    """Log count of partitions, ignoring permutations of equally large groups."""
    n = phase.shape[1]
    rows, sizes = np.unique(np.round(phase % 1, 6) % 1 + np.arange(len(phase))[:, None], return_counts=True)
    groups = rows.astype(int)
    repeats = np.unique(groups * (n+1) + sizes, return_counts=True)
    return (gammaln(n+1) - np.bincount(groups, gammaln(sizes+1))
            - np.bincount(repeats[0] // (n+1), gammaln(repeats[1]+1)))


def _remove(values, fit):
    return values - (values @ fit.T) @ fit


def _columns(pairs, fit, direction=None):
    """Rotate each residual cosine/sine pair to its principal axes, then normalise."""
    left = _remove(pairs, fit)
    gram = left @ left.swapaxes(-1, -2)
    values, axes = np.linalg.eigh(gram)
    keep = values > 1e-6 * pairs.shape[-1]
    if direction is not None:
        direction[:] = axes[..., 1] * ~keep[..., :1]
    return (axes.swapaxes(-1, -2) @ left) * (keep / np.sqrt(np.maximum(values, 1e-30)))[..., None]


def _score(columns, motion, scatter):
    """Trace against atom-weighted scatter, on a common scale for one or two columns."""
    sine, cosine = columns.swapaxes(0, 1)
    first, second = motion @ cosine.T, motion @ sine.T
    cc, ss, cs = scatter @ (cosine**2).T, scatter @ (sine**2).T, scatter @ (cosine*sine).T
    return _statistic(first, second, cc, ss, cs, np.any(sine, axis=1))


def _statistic(first, second, cc, ss, cs, two):
    power = (first**2).sum(-2)
    ratio = power / np.maximum(cc, 1e-300)
    numerator = (second**2).sum(-2)*cc + power*ss - 2*(first*second).sum(-2)*cs
    ratio = np.where(two, np.maximum(numerator, 0) / np.maximum(cc*ss-cs**2, 1e-300), ratio)
    correction = 2 / (27 * (1 + two))
    return (np.cbrt(ratio / (1 + two)) - 1 + correction) / np.sqrt(correction)


def _passes(residual, orthogonal, trials, grid, cells, shape, budget, actual, fit, direction, projection):
    """Transform shuffled motion and the weighted fit on the occupied grid."""
    n, volume = len(cells), int(np.prod(shape))
    occupied = np.ravel_multi_index(cells.T, shape)
    repeated = np.unique(occupied).size != n
    # Fold q and 2q onto the stored half of the real transform.
    points = np.rint(np.stack((grid, 2*grid)) * shape).astype(int) % shape
    signs = np.where(points[..., 2] > shape[2]//2, 1, -1)
    at, twice = np.ravel_multi_index(np.moveaxis(-points * signs[..., None] % shape, -1, 0),
                                     (*shape[:2], shape[2]//2+1))
    a, b = projection.transpose(1, 2, 0)
    two = ~direction.any(1)
    c, s = direction[~two].T
    threshold = actual - TOL * abs(actual)
    cost = volume * int(sum(shape)) * ((4 + len(orthogonal)) // 2)
    allowed = min(trials-1, budget.remaining // cost)
    maxima = np.empty(allowed)
    needed = MAX_COUNT
    batch = min(256, max(1, 600000 // (volume * (3+len(fit)))))
    start = 0
    while start < allowed:
        end = min(start + (batch if start else min(32, batch)), allowed)
        order = shuffle_permutation(n, np.arange(start, end)[:, None], n, len(fit))
        shuffled = _remove(residual.T[order].swapaxes(1, 2), orthogonal)
        weights = (shuffled**2).sum(1)
        fields = np.zeros((end-start, 3+len(fit), volume))
        weighted_fit = weights[:, None] * fit
        if repeated:
            # Sum atom contributions, including their separate squared lengths.
            np.add.at(fields[:, :3], (..., occupied), shuffled)
            np.add.at(fields[:, 3:], (..., occupied), weighted_fit)
        else:
            fields[:, :3, occupied] = shuffled
            fields[:, 3:, occupied] = weighted_fit
        spectrum = np.fft.rfftn(fields.reshape(end-start, -1, *shape), axes=(2, 3, 4)).reshape(end-start, len(fit)+3, -1)
        motion = spectrum[:, :3, at]
        first, second = motion.real, motion.imag * signs[0]
        harmonic, total = spectrum[:, 3, twice], weights.sum(1)[:, None]
        # Subtract the fitted parts of both columns in the weighted Gram matrix.
        gram = weighted_fit @ fit.T
        weighted = spectrum[:, 3:, at]
        x, y = weighted.real - (gram @ a)/2, weighted.imag*signs[0] - (gram @ b)/2
        cc = (total+harmonic.real)/2 - 2*(a*x).sum(1)
        ss = (total-harmonic.real)/2 - 2*(b*y).sum(1)
        cs = harmonic.imag*signs[1]/2 - (a*y + b*x).sum(1)
        # Only rank one needs a rotation. The full trace is basis invariant.
        first[..., ~two] = first[..., ~two]*c + second[..., ~two]*s
        cc[:, ~two] = cc[:, ~two]*c*c + ss[:, ~two]*s*s + 2*cs[:, ~two]*c*s
        maxima[start:end] = _statistic(first, second, cc, ss, cs, two).max(1)
        hits = np.flatnonzero(maxima[start:end] >= threshold.max())
        if len(hits) >= needed:
            # Ignore speculative draws beyond the decisive one in this batch.
            budget.remaining -= cost * (start + int(hits[needed-1]) + 1)
            return None, []
        needed -= len(hits)
        start = end
    budget.remaining -= cost * allowed
    if allowed < trials-1:
        budget.stopped = True
        return None, []
    counts = 1 + len(maxima) - np.searchsorted(np.sort(maxima), threshold)
    return float(counts.min()/trials), counts <= MAX_COUNT


def _ranked(indices, values, *, weakest=False, preferred=None):
    """Order by value. Within a tie: the preferred point, then grid order."""
    order = sorted(indices, key=values.__getitem__, reverse=not weakest)
    start = 0
    while start < len(order):
        first = values[order[start]]
        end = start + 1
        while end < len(order):
            value = values[order[end]]
            if value != first and (not np.isfinite(first) or abs(value-first) > TOL*abs(first)):
                break
            end += 1
        order[start:end] = sorted(order[start:end], key=lambda i: (i != preferred, i))
        start = end
    return order


def _span(matrix):
    _, scale, rows = np.linalg.svd(matrix, full_matrices=False)
    return rows[scale > scale[0]*1e-6]


def _difference(motion, fit, pair, omit=True):
    """Evidence left after substitution, also without each high-leverage atom."""
    columns = _columns(pair, fit)
    if not columns.any():
        return -np.inf
    joint = np.vstack((fit, columns))
    errors = _remove(motion, joint) / np.maximum(1 - (joint**2).sum(0), TOL)
    scatter = (errors**2).sum(0)
    if (scatter * (columns**2)).sum() <= 1e-18 * (motion**2).sum():
        score = np.inf if ((motion @ columns.T)**2).sum() > 1e-12 * (motion**2).sum() else -np.inf
    else:
        score = _score(columns[None], motion, scatter)[0]
    if omit:
        for atom in np.flatnonzero((columns**2).sum(0) > MAX_SHARE):
            keep = np.arange(len(scatter)) != atom
            score = min(score, _difference(motion[:, keep], _span(fit[:, keep]), pair[:, keep], False))
    return score


def _amplitudes(waves, matrix, motion, widths):
    if len(_span(matrix)) != len(matrix):
        return
    inverse = np.linalg.pinv(matrix)
    coefficients = motion @ inverse
    residual = motion - coefficients @ matrix
    freedom = np.maximum(1 - (matrix * inverse.T).sum(0), TOL)
    start = 1
    for wave, width in zip(waves, widths):
        section = slice(start, start + width)
        vector = coefficients[:, section]
        size = np.linalg.norm(vector)
        influence = ((vector @ inverse[:, section].T) * residual).sum(0) / size
        wave["amplitudeA"] = dict({"vector": vector[:, 0].tolist()} if width == 1 else {"size": float(size)},
                                  error=float(np.sqrt((influence**2/freedom).sum())))
        start += width


# Small matrix products can raise spurious floating-point warnings with Accelerate.
@np.errstate(divide="ignore", over="ignore", invalid="ignore")
def occupied_waves(cells, offsets, grid, family, long_wave, budget=None):
    """Fit the mean and up to six waves, then separate the supported names."""
    n = len(cells)
    waves = []
    answer = dict(atoms=n, outcome="below_limit", waves=waves, pAnyWave=None, moreMayExist=False,
                  notJudged=0, untested=[], wavevectorNotTold=False, strongerNotJudged=None, total=len(grid))
    if budget is None:
        budget = ShuffleBudget()
    if budget.stopped:
        return dict(answer, outcome="too_long")
    if n == 1:
        return dict(answer, outcome="not_testable", notJudged=len(grid), untested=grid.tolist())
    # Stable sampling order under row permutations and translations of the cell origin.
    order = np.lexsort((*cells.T, *np.round(offsets.T, 9)))
    motion = (offsets[order] - offsets[order].mean(0)).T
    if (motion**2).sum() < n * ZERO_SPREAD_VARIANCE:
        return answer
    cells = cells[order]
    shape = np.rint(1 / np.min(np.where(grid > 0, grid, 1), axis=0, initial=1)).astype(int)
    doubled = np.all((grid == 0) | (grid == .5), axis=1)
    mean = np.ones((1, n))
    enough = np.empty_like(doubled)

    def pair(indices, count=False):
        phase = grid[indices] @ cells.T
        if count:
            enough[indices] = _arrangements(phase) >= np.log(family / TAIL) - TOL
        return np.stack((np.cos(2*np.pi*phase), np.where(doubled[indices, None], 0, np.sin(2*np.pi*phase))), axis=-2)

    def model(indices):
        return _span(np.vstack([mean, *map(pair, indices)]))

    @cache
    def compare(indices):
        fit = model(indices)
        # Put the constant first so its weighted transform also supplies |motion|².
        basis = np.vstack((mean, _span(_remove(fit, mean/np.sqrt(n))))) if indices else mean
        residual = _remove(motion, fit)
        leverage, power, actual = np.empty((3, len(grid)))
        direction = np.empty((len(grid), 2))
        projection = np.empty((*direction.shape, len(basis)))
        block = max(1, 256000 // n)
        for start in range(0, len(grid), block):
            rows = slice(start, start+block)
            pairs = pair(rows, not indices)
            columns = _columns(pairs, fit, direction[rows])
            leverage[rows] = (columns**2).sum(1).max(1)
            power[rows] = ((columns @ motion.T)**2).sum((1, 2))
            projection[rows] = pairs @ basis.T
            projection[rows, :, 0] /= n
            actual[rows] = _score(columns, residual, (residual**2).sum(0))
        judged = enough & (leverage > 0) & (leverage <= MAX_SHARE)
        return fit, leverage, judged, power, (residual, actual[judged], basis, direction[judged], projection[judged])

    selected = {}
    for step in range(6):
        fit, _, judged, power, (residual, *test) = compare(tuple(selected))
        if not step:
            answer.update(notJudged=int((~judged).sum()), untested=grid[~judged].tolist())
            if not judged.any():
                return dict(answer, outcome="not_testable")
        if not judged.any() or (residual**2).sum() < n * ZERO_SPREAD_VARIANCE:
            break
        probability, passed = _passes(residual, fit, TRIALS * family, grid[judged], cells, shape, budget, *test)
        if budget.stopped:
            return dict(answer, outcome="too_long", pAnyWave=None, notJudged=0, untested=[])
        if probability is None:
            break
        answer["pAnyWave"] = answer["pAnyWave"] or probability
        candidates = np.flatnonzero(judged)[passed]
        chosen = _ranked(candidates, power)[0]
        selected[chosen] = judged
        stronger = np.flatnonzero(~judged & (power > power[chosen]*(1+TOL)))
        for other in _ranked(stronger, power):
            if _difference(motion, model(selected), pair(other)) >= DISTINCT:
                del selected[chosen]
                selected[other] = None
                break
    answer["moreMayExist"] = len(selected) == 6
    while len(selected) > 1:
        strength = {k: _difference(motion, model([j for j in selected if j != k]), pair(k)) for k in selected}
        needless = _ranked((k for k in selected if strength[k] < DISTINCT), strength, weakest=True)
        if not needless:
            break
        del selected[needless[0]]
    # Each reported mode retains the eligibility mask from the round that selected it.
    reported = [k for k in selected if selected[k] is not None]
    listed, leaders = set(), []
    for k in reported:
        fit, leverage, _, power, _ = compare(tuple(j for j in selected if j != k))
        target = pair(k)
        names = [j for j in np.flatnonzero(leverage)
                 if j == k or _difference(motion, _span(np.vstack((fit, pair(j)))), target) < DISTINCT]
        names = _ranked(names, power, preferred=k)
        listed.update(names)
        leaders.append(names[0])
        waves.append(dict(wavevectors=grid[names].tolist(), firstJudged=bool(selected[k][names[0]]), amplitudeA=None))
    untold = bool(selected.keys() - listed)
    answer.update(wavevectorNotTold=untold, outcome="not_named" if untold else "not_found")
    if reported:
        answer["outcome"] = "long_wave" if all(long_wave(grid[j]) for j in listed) else "found"
        if len(set(leaders)) < len(leaders):
            leaders = reported
        bars = {k: compare(tuple(j for j in leaders if j != k))[3][k] for k in leaders}
        weakest = _ranked(leaders, bars, weakest=True)[0]
        _, _, judged, power, _ = compare(tuple(leaders))
        candidates = np.flatnonzero(~judged & (power > bars[weakest]*(1+TOL)))
        stronger = _ranked((j for j in candidates if j not in listed), power)
        if stronger:
            answer["strongerNotJudged"] = dict(names=grid[stronger].tolist(), than=grid[weakest].tolist())
        elif not untold and all(len(w["wavevectors"]) == 1 for w in waves):
            widths = [1 if doubled[k] else 2 for k in reported]
            _amplitudes(waves, np.vstack([mean, *(pair(k)[:m] for k, m in zip(reported, widths))]), motion, widths)
    return answer
