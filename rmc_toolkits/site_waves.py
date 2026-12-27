# SPDX-License-Identifier: AGPL-3.0-or-later
"""Wave fits and residual permutations on one element's occupied cells."""
import numpy as np
from scipy.special import gammaln

from .clusters import shuffle_permutation

TOL = 1e-9
MAX_SHARE = 1/8 + TOL
MIN_RMS = 1e-4
DISTINCT = 3
TAIL = .0013498980316301
TRIALS = 5000
MAX_COUNT = int(TRIALS * TAIL)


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


def _columns(pairs, fit):
    """Rotate each residual cosine/sine pair to its principal axes, then normalise."""
    left = _remove(pairs, fit)
    gram = left @ left.swapaxes(-1, -2)
    values, axes = np.linalg.eigh(gram)
    keep = values > 1e-6 * pairs.shape[-1]
    return (axes.swapaxes(-1, -2) @ left) * (keep / np.sqrt(np.maximum(values, 1e-30)))[..., None]


def _score(columns, motion, scatter):
    """Trace against atom-weighted scatter, on a common scale for one or two columns."""
    sine, cosine = columns.swapaxes(0, 1)
    first, second = motion @ cosine.T, motion @ sine.T
    cc, ss, cs = scatter @ (cosine**2).T, scatter @ (sine**2).T, scatter @ (cosine*sine).T
    two = np.any(sine, axis=1)
    power = (first**2).sum(-2)
    ratio = power / np.maximum(cc, 1e-300)
    numerator = (second**2).sum(-2)*cc + power*ss - 2*(first*second).sum(-2)*cs
    ratio = np.where(two, np.maximum(numerator, 0) / np.maximum(cc*ss-cs**2, 1e-300), ratio)
    correction = 2 / (27 * (1 + two))
    return (np.cbrt(ratio / (1 + two)) - 1 + correction) / np.sqrt(correction)


def _passes(columns, residual, fit, trials):
    """The sixth largest shuffled maximum is the last one that can defeat a wave."""
    actual = _score(columns, residual, (residual**2).sum(0))
    threshold = actual - TOL * abs(actual)
    maxima = []
    start = 0
    while start < trials-1:
        end = min(start + (32 if not start else 256), trials-1)
        n = residual.shape[1]
        order = shuffle_permutation(n, np.arange(start, end)[:, None], n, len(fit))
        shuffled = _remove(residual.T[order].swapaxes(1, 2), fit)
        maxima.extend(_score(columns, shuffled, (shuffled**2).sum(1)).max(1))
        if np.count_nonzero(maxima >= threshold.max()) >= MAX_COUNT:
            return None, []
        start = end
    counts = 1 + len(maxima) - np.searchsorted(np.sort(maxima), threshold)
    return float(counts.min()/trials), counts <= MAX_COUNT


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
def occupied_waves(cells, offsets, grid, family, long_wave):
    """Fit the mean and up to six waves, then separate the supported names."""
    n = len(cells)
    waves = []
    answer = dict(atoms=n, outcome="below_limit", waves=waves, pAnyWave=None, moreMayExist=False,
                  notJudged=0, untested=[], wavevectorNotTold=False, strongerNotJudged=None, total=len(grid))
    # Stable sampling order under row permutations and translations of the cell origin.
    order = np.lexsort((*cells.T, *np.round(offsets.T, 9)))
    motion = (offsets[order] - offsets[order].mean(0)).T
    if (motion**2).sum() < n * MIN_RMS**2:
        return answer
    phase = grid @ cells[order].T
    enough = _arrangements(phase) >= np.log(family / TAIL) - TOL
    pairs = np.stack((np.cos(2*np.pi*phase), np.sin(2*np.pi*phase)), axis=1)
    doubled = np.all((grid == 0) | (grid == .5), axis=1)
    pairs[doubled, 1] = 0
    mean = np.ones((1, n))

    def model(indices):
        return _span(np.vstack([mean, *pairs[list(indices)]]))

    def compare(indices):
        fit = model(indices)
        columns = _columns(pairs, fit)
        leverage = (columns**2).sum(1).max(1)
        judged = enough & (leverage > 0) & (leverage <= MAX_SHARE)
        power = ((columns @ motion.T)**2).sum((1, 2))
        return fit, columns, judged, power

    selected = {}
    for step in range(6):
        fit, columns, judged, power = compare(selected)
        if not step:
            answer.update(notJudged=int((~judged).sum()), untested=grid[~judged].tolist())
            if not judged.any():
                return dict(answer, outcome="not_testable")
        residual = _remove(motion, fit)
        if not judged.any() or (residual**2).sum() < n * MIN_RMS**2:
            break
        probability, passed = _passes(columns[judged], residual, fit, TRIALS * family)
        if probability is None:
            break
        answer["pAnyWave"] = answer["pAnyWave"] or probability
        candidates = np.flatnonzero(judged)[passed]
        chosen = candidates[np.flatnonzero(power[candidates] >= power[candidates].max()*(1-TOL))[0]]
        selected[chosen] = judged
        for other in np.argsort(-power, kind="stable"):
            if power[other] <= power[chosen]*(1+TOL):
                break
            if not judged[other] and _difference(motion, model(selected), pairs[other]) >= DISTINCT:
                del selected[chosen]
                selected[other] = None
                break
    answer["moreMayExist"] = len(selected) == 6
    while len(selected) > 1:
        strength = {k: _difference(motion, model([j for j in selected if j != k]), pairs[k]) for k in selected}
        weakest = min(strength, key=strength.get)
        if strength[weakest] >= DISTINCT:
            break
        del selected[weakest]
    # Each reported mode retains the eligibility mask from the round that selected it.
    reported = [k for k in selected if selected[k] is not None]
    listed, leaders = set(), []
    for k in reported:
        fit, columns, _, power = compare([j for j in selected if j != k])
        names = [j for j in np.flatnonzero(columns.any((1, 2)))
                 if j == k or _difference(motion, _span(np.vstack((fit, pairs[j]))), pairs[k]) < DISTINCT]
        names.sort(key=lambda j: (-round(power[j]/power[k], 9), j != k))
        listed.update(names)
        leaders.append(names[0])
        waves.append(dict(wavevectors=grid[names].tolist(), firstJudged=bool(selected[k][names[0]]), amplitudeA=None))
    untold = bool(selected.keys() - listed)
    answer.update(wavevectorNotTold=untold, outcome="not_named" if untold else "not_found")
    if reported:
        answer["outcome"] = "long_wave" if all(long_wave(grid[j]) for j in listed) else "found"
        if len(set(leaders)) < len(leaders):
            leaders = reported
        bars = {k: compare([j for j in leaders if j != k])[3][k] for k in leaders}
        weakest = min(bars, key=bars.get)
        _, _, judged, power = compare(leaders)
        stronger = [j for j in np.argsort(-power, kind="stable") if not judged[j] and j not in listed and power[j] > bars[weakest]*(1+TOL)]
        if stronger:
            answer["strongerNotJudged"] = dict(names=grid[stronger].tolist(), than=grid[weakest].tolist())
        elif not untold and all(len(w["wavevectors"]) == 1 for w in waves):
            widths = [1 if doubled[k] else 2 for k in reported]
            _amplitudes(waves, np.vstack([mean, *(pairs[k, :m] for k, m in zip(reported, widths))]), motion, widths)
    return answer
