# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Tsung-Han Yang

"""rmc-autoscale says when its fitted scale is probably off (no fitted number changes).

Invented S(Q) with a planted scale of 2.5. The number densities, shells and
noise seeds are fixed; every case sits well away from the 2 % and 5 % limits.
"""

import contextlib
import io
import json
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import numpy as np

from rmc_toolkits import scaling_cli
from rmc_toolkits.parsers import write_stog_xy

SCALE, OFFSET = 2.5, -1.45
R = np.arange(1, 20001) * 0.005
PULL = "noise or cut-off ripples probably pull this scale down by"
DISAGREE = "the robust and the plain fit disagree"


def _bond(position, width, neighbours):
    peak = np.exp(-0.5 * ((R - position) / width) ** 2) / (width * np.sqrt(2 * np.pi))
    return neighbours * peak / R


def _pair_function(rho0, onset, wave):
    """4 pi rho0 r (g - 1) of a disordered solid or liquid, with S(0) = 0.03."""
    start, width = onset
    height, centre, decay, period = wave
    g = 0.5 * (1 + np.tanh((R - start) / width)) * (
        1 + height * np.exp(-(R - centre) / decay) * np.cos(2 * np.pi * (R - centre) / period)
    )
    return 4 * np.pi * rho0 * R * (np.clip(g, 0, None) - 1)


def _with_s0(gpdf, rho0, s0=0.03):
    hump = 4 * np.pi * rho0 * R * np.exp(-0.5 * (R - 5.0) ** 2) * (1 + np.tanh((R - 3) / 0.2)) / 2
    missing = s0 - 1 - np.sum(gpdf * R) * 0.005
    return gpdf + hump * missing / (np.sum(hump * R) * 0.005)


def _glass():
    gpdf = _pair_function(0.066, (3.3, 0.22), (0.55, 3.7, 2.2, 2.6)) + _bond(1.9, 0.06, 4)
    return _with_s0(gpdf, 0.066), 0.066


def _liquid():
    return _with_s0(_pair_function(0.045, (2.75, 0.16), (1.7, 3.0, 1.25, 2.75)), 0.045), 0.045


def _crystal(basis, rho0, amplitude, coherence):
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
    return gpdf * np.exp(-0.5 * (R / coherence) ** 2), rho0


FCC = [(0, 0, 0), (0.5, 0.5, 0), (0.5, 0, 0.5), (0, 0.5, 0.5)]
TETRAHEDRAL = FCC + [(0.25, 0.25, 0.25), (0.75, 0.75, 0.25), (0.75, 0.25, 0.75), (0.25, 0.75, 0.75)]


def _measured(gpdf, qmin, qmax, noise=0.0, seed=0):
    q = np.arange(round(qmin / 0.02), round(qmax / 0.02) + 1) * 0.02
    with np.errstate(all="ignore"):  # spurious matmul flags of some BLAS builds
        sq = 1 + np.concatenate([np.sin(np.outer(x, R)) @ gpdf for x in np.array_split(q, 20)]) * 0.005 / q
    sq = sq + noise * np.random.default_rng(seed).standard_normal(q.size)
    return q, (sq - OFFSET) / SCALE


class ScaleWarningTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.glass, cls.liquid = _glass(), _liquid()
        cls.crystal = _crystal([(0, 0, 0), (0.5, 0.5, 0.5)], 0.05, 0.08, 22.0)
        cls.tetrahedral = _crystal(TETRAHEDRAL, 0.05, 0.06, 24.0)

    def run_case(self, sample, qmin, qmax, *options, noise=0.0, seed=0, sigma=None):
        gpdf, rho0 = sample
        q, sq = _measured(gpdf, qmin, qmax, noise, seed)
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
        return out.getvalue(), report, report["diagnostics"]["a"] / SCALE

    def assert_pull(self, case, low, high):
        out, report, ratio = case
        self.assertTrue(report["diagnostics"]["converged"])
        self.assertTrue(low < 1 - ratio < high, ratio)
        self.assertTrue(low < report["diagnostics"]["scale_pull_estimate"] < high,
                        report["diagnostics"]["scale_pull_estimate"])
        self.assertEqual(len(report["warnings"]), 1)
        self.assertIn(PULL, report["warnings"][0])
        self.assertIn("  WARNING   : " + report["warnings"][0], out)

    def test_noisy_glass(self):
        case = self.run_case(self.glass, 0.5, 35, noise=0.05, seed=1)
        self.assert_pull(case, 0.10, 0.30)

    def test_noisy_crystal(self):
        case = self.run_case(self.crystal, 0.5, 35, noise=0.05, seed=1)
        self.assert_pull(case, 0.05, 0.20)
        self.assertTrue(case[1]["warnings"][0].endswith("Compare with --lorch"))

    def test_noisy_liquid(self):
        self.assert_pull(self.run_case(self.liquid, 0.5, 35, noise=0.05, seed=1), 0.10, 0.25)

    def test_joint_mode(self):
        case = self.run_case(self.liquid, 0.5, 35, "--c1-mode", "joint", noise=0.05, seed=2)
        self.assertEqual(case[1]["diagnostics"]["c1_mode"], "joint")
        self.assert_pull(case, 0.05, 0.15)

    def test_sigma_column_weights_the_high_q_rows(self):
        plain = self.run_case(self.liquid, 0.5, 35, "--no-sigma", noise=0.05, seed=1,
                              sigma=lambda q: 0.01 + (q / 35) ** 8)
        weighted = self.run_case(self.liquid, 0.5, 35, noise=0.05, seed=1,
                                 sigma=lambda q: 0.01 + (q / 35) ** 8)
        for case in (plain, weighted):
            self.assert_pull(case, 0.05, 0.30)
        self.assertNotAlmostEqual(plain[1]["diagnostics"]["scale_pull_estimate"],
                                  weighted[1]["diagnostics"]["scale_pull_estimate"], places=4)

    def test_clean_data_has_the_number_and_no_warning(self):
        for options in ((), ("--lorch",)):
            with self.subTest(options=options):
                out, report, ratio = self.run_case(self.crystal, 0.5, 35, *options)
                self.assertLess(abs(ratio - 1), 0.01)
                self.assertLess(report["diagnostics"]["scale_pull_estimate"], 0.005)
                self.assertEqual(report["warnings"], [])
                self.assertNotIn(PULL, out)
                self.assertNotIn(DISAGREE, out)

    def test_lorch_and_robust_collapse(self):
        out, report, ratio = self.run_case(self.tetrahedral, 0.8, 20, "--lorch")
        self.assertLess(ratio, 0.6)
        self.assertEqual(len(report["warnings"]), 1)
        self.assertIn(DISAGREE, report["warnings"][0])
        self.assertIn("  WARNING   : " + report["warnings"][0], out)
        self.assertNotIn(PULL, out)
        _, plain, plain_ratio = self.run_case(self.tetrahedral, 0.8, 20, "--lorch", "--no-robust")
        self.assertGreater(plain_ratio, 0.85)
        self.assertIn(f"{plain['diagnostics']['a']:.4g} (--no-robust)", report["warnings"][0])
        self.assertFalse(any(DISAGREE in text for text in plain["warnings"]))

    def test_no_comparison_when_the_second_fit_is_refused(self):
        real = scaling_cli.autoscale
        calls = []

        def refuse_plain(q, sq, config, sigma=None):
            calls.append(config.robust)
            if not config.robust:
                raise ValueError("refused")
            return real(q, sq, config, sigma)

        with mock.patch("rmc_toolkits.scaling.autoscale", refuse_plain):
            _, report, ratio = self.run_case(self.tetrahedral, 0.8, 20, "--lorch")
        self.assertEqual(calls, [False])
        self.assertLess(ratio, 0.6)
        self.assertFalse(any(DISAGREE in text for text in report["warnings"]))

    def test_no_second_fit_without_lorch(self):
        with mock.patch("rmc_toolkits.scaling.autoscale", side_effect=AssertionError):
            self.run_case(self.crystal, 0.5, 25)

    def test_no_estimate_where_it_does_not_hold(self):
        # A fixed or Faber-Ziman scale has no such pull; despiking and a density
        # estimated from the same data move the scale by themselves, either way.
        for options in (("--scale", "2.5", "--offset", "-1.45"),
                        ("--amplitude", "fz", "--b-sq-avg", "1.0", "--lorch"),
                        ("--despike",),
                        ("--estimate-rho0", "--b-sq-avg", "1.0")):
            with self.subTest(options=options):
                out, report, _ = self.run_case(self.crystal, 0.5, 35, *options, noise=0.05, seed=2)
                self.assertNotIn("scale_pull_estimate", report["diagnostics"])
                self.assertEqual(report["warnings"], [])
                self.assertNotIn(PULL, out)

    def test_wording(self):
        words = scaling_cli._scale_warnings
        self.assertEqual(words(2.0, 0.019, 2.05, True), [])
        self.assertEqual(words(2.0, None, None, True), [])
        self.assertEqual(
            words(2.0, 0.061, None, True),
            [f"{PULL} about 6% (a rough estimate; the scale is not corrected)"],
        )
        self.assertIn(f"{PULL} 20% or more (", words(2.0, 0.35, None, False)[0])


if __name__ == "__main__":
    unittest.main()
