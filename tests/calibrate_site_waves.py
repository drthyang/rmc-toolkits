# SPDX-License-Identifier: AGPL-3.0-or-later
"""Run with PYTHONPATH=. python tests/calibrate_site_waves.py [trials] [0|1].

The optional last argument splits the cases across two independent runs.
"""
import sys
import time
from functools import lru_cache

import numpy as np

try:
    import modulation_configs as configs
except ImportError:
    from tests import modulation_configs as configs
from rmc_toolkits.modulations import displacement_modulations, is_long_wave
from rmc_toolkits.site_waves import occupied_waves

CUBE = (6, 6, 6)
CASES = ("H:16:g:1", "H:16:t3:1", "H:16:exp:1", "H:8:g:4", "H:16:g:4", "H:30:g:4", "H:16:p80:4", "r30")


@lru_cache(None)
def grid(shape):
    cells = configs._cells(shape)
    partner = np.ravel_multi_index((-cells % shape).T, shape)
    indices = np.arange(len(cells))
    q = cells[(indices > 0) & (indices <= partner)] / shape
    return cells, np.where(q > .5, q-1, q)


def positions(rng, cells, *counts):
    groups = cells[:, 2] % 2 if len(counts) == 2 else cells[:, 0]
    return np.concatenate([rng.permutation(np.flatnonzero(groups == i))[:count] for i, count in enumerate(counts)])


def noise(rng, kind, count):
    if kind == "t3":
        return rng.standard_t(3, (count, 3)) / np.sqrt(3)
    if kind == "exp":
        return rng.exponential(size=(count, 3)) - 1
    if kind == "p80":
        jumps = ((rng.random(count) < .2) - .2) / .4
        return np.column_stack((jumps, .02*rng.normal(size=(count, 2))))
    return rng.normal(size=(count, 3))


def false_wave(case, seed):
    rng = np.random.default_rng([seed, sum((i+1)*ord(c) for i, c in enumerate(case))])
    cells, q = grid(CUBE)
    if case == "r30":
        indices = rng.permutation(len(cells))[:65]
        offsets = .05 * noise(rng, "g", 65)
    else:
        _, small, kind, scale = case.split(":")
        indices = positions(rng, cells, 98, int(small))
        offsets = np.vstack((.05*noise(rng, kind, 98), .05*int(scale)*noise(rng, kind, int(small))))
    return occupied_waves(cells[indices], offsets, q, 2, is_long_wave)["pAnyWave"] is not None


def missing(shape, counts, amplitude, seed):
    rng = np.random.default_rng([11, seed])
    cells, q = grid(shape)
    chosen = cells[positions(rng, cells, *counts)]
    offsets = .05 * rng.normal(size=chosen.shape)
    offsets[chosen[:, 0] == 0 if len(counts) == 3 else chosen[:, 2] % 2 == 1] *= 4
    offsets[:, 2] += amplitude * (-1)**chosen[:, 0]
    waves = occupied_waves(chosen, offsets, q, 2, is_long_wave)["waves"]
    return bool(waves) and not any([.5, 0, 0] in wave["wavevectors"] for wave in waves)


def size(amplitude, seed):
    rng = np.random.default_rng([41, seed])
    cells, q = grid(CUBE)
    chosen = cells[rng.permutation(len(cells))[:65]]
    offsets = .05 * rng.normal(size=chosen.shape)
    offsets[:, 2] += amplitude * (-1)**chosen[:, 2]
    waves = occupied_waves(chosen, offsets, q, 2, is_long_wave)["waves"]
    if len(waves) == 1 and waves[0]["wavevectors"] == [[0, 0, .5]] and waves[0]["amplitudeA"]:
        return np.linalg.norm(waves[0]["amplitudeA"]["vector"])


def timing_text(n, amplitude):
    shape = (10,)*3
    cells = configs._cells(shape)
    rng = np.random.default_rng(5)
    motion = .05 * rng.normal(size=(len(cells), n, 3))
    motion[:, :, 2] += amplitude * (-1)**cells[:, 2, None]
    config = configs.Configuration(["Ni"]*n, np.full((n, 3), .5), np.full(3, 4), shape, motion)
    lines = configs.rmc6f_text(config).splitlines()
    for i in np.flatnonzero(rng.random(len(lines)-8) < .3):
        lines[8+i] = lines[8+i].replace("Ni", "Cu")
    return "\n".join(lines)+"\n"


def timings():
    from test_site_waves import parse
    for n, amplitude in [(1, 0), (1, .15), (4, .15)]:
        data = parse(timing_text(n, amplitude))
        start = time.perf_counter()
        rows = displacement_modulations(data)["sharedSites"]
        print(n, amplitude, time.perf_counter()-start, [r["outcome"] for r in rows], flush=True)


if __name__ == "__main__":
    trials = int(sys.argv[1]) if len(sys.argv) > 1 else 10000
    part = int(sys.argv[2]) if len(sys.argv) > 2 else None
    for index, case in enumerate(CASES):
        if part is None or part == index % 2:
            start = time.perf_counter()
            print(case, sum(false_wave(case, i) for i in range(trials)), trials, time.perf_counter()-start, flush=True)
    if part != 0:
        for args in [((6,6,8), (133,10), .05), (CUBE, (98,16), .06), ((4,6,6), (8,36,36), .2)]:
            print(args, sum(missing(*args, i) for i in range(200)), "missing in 200", flush=True)
        for amplitude, count in [(.03, 1000), (.06, 200)]:
            sizes = list(filter(None, (size(amplitude, i) for i in range(count))))
            print(amplitude, len(sizes), count, np.mean(sizes), flush=True)
