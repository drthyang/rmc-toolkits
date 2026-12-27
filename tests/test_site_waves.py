# SPDX-License-Identifier: AGPL-3.0-or-later
"""Displacement waves on occupied cells, including competing assignments."""
import json
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import numpy as np

try:
    import modulation_configs as configs
    from calibrate_site_waves import grid
except ImportError:
    from tests import modulation_configs as configs
    from tests.calibrate_site_waves import grid
from rmc_toolkits import site_waves as waves
from rmc_toolkits.modulations import displacement_modulations, is_long_wave
from rmc_toolkits.pca_kde import load_site_displacements

BOXES = json.loads(Path(__file__).with_name("fixtures").joinpath("site_waves.json").read_text())
A, B, C = (np.eye(3) / 2).tolist()


def wave_text(name, partner="Ni"):
    box = BOXES.get("parity_pair" if name == "untold" else name, {})
    shape = box.get("supercell", {"thin": (17, 3, 3), "crest": (8, 6, 6), "circle": (8, 6, 6),
                                  "ninth": (9, 6, 6)}.get(name, (6, 6, 6)))
    cells = configs._cells(shape)
    x, y, z = cells.T
    count = len(cells)
    n = 1 + int("other_cells" in box)
    displacement = np.zeros((count, n, 3))
    motion = displacement[:, 0]
    if box:
        selected = np.ravel_multi_index(np.array(box["cells"]).T, shape)
        motion[selected] = box["displacements_A"]
        if name == "untold":
            motion[selected, 0] += .1 * (-1)**x[selected]
        if n == 2:
            displacement[np.ravel_multi_index(np.array(box["other_cells"]).T, shape), 1] = box["other_displacements_A"]
    else:
        # A fixed, uneven occupation and background spread.
        if tuple(shape) == (6, 6, 6):
            selected = np.ravel_multi_index(np.array(BOXES["first_site"]["cells"]).T, shape)
        motion[:] = 0.04 * np.sin(np.arange(count)[:, None] ** 2 + np.array([2, 5, 9]))
        if name == "minority":
            motion[selected, 2] += .2 * (-1) ** z[selected]
        elif name == "opposite":
            motion[:, 2] += .1 * (-1) ** z
            motion[selected, 2] -= .2 * (-1) ** z[selected]
        elif name == "alternate":
            selected = np.flatnonzero(z % 2)
            motion[selected, 2] += .2
        elif name == "thin":
            selected = np.flatnonzero((y == 0) & (z == 0))
        elif name in ("long", "alias"):
            if name == "alias":
                selected = np.flatnonzero(x % 2 == 0)
            motion[selected, 2] += .1 * np.cos(np.pi * y[selected] / 3)
        else:
            selected = np.flatnonzero(y != 0)
            phase = x[selected] * np.pi * (4/9 if name == "ninth" else .5)
            motion[selected] = 0
            motion[selected, 2] = .1 * np.cos(phase + (np.pi/4 if name == "crest" else 0))
            if name == "circle":
                motion[selected, 0] = .1 * np.sin(phase)
    config = configs.Configuration([partner, "Cu"][:n], np.array([[0]*3, [.5]*3][:n]), np.full(3, 4), shape, displacement)
    lines = configs.rmc6f_text(config).splitlines()
    for idx in selected:
        lines[8 + n * idx] = lines[8 + n * idx].replace(partner, "Cu")
    return "\n".join(lines) + "\n"


def parse(text):
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "box.rmc6f"
        path.write_text(text)
        return load_site_displacements(path)


def result(name, **options):
    return displacement_modulations(parse(wave_text(name, **options)), "Cu")


def shared(name):
    return result(name)["sharedSites"][0]


class SiteWaves(unittest.TestCase):
    def test_repeated_cells(self):
        cells, points = grid((4,)*3)
        rows = np.arange(96)
        cells = cells[rows[rows % 7 != 0] % 64]
        motion = .04 * np.sin(np.arange(len(cells))[:, None]**2 + [2, 5, 9])
        motion[:, 2] += .13 * (-1)**cells[:, 2]
        passes, statistic = waves._passes, waves._statistic
        ranks = []

        def compare(residual, fit, trials, q, occupied, *args):
            # Check the first batch of every fit against explicit columns per atom.
            n, rank = len(occupied), len(fit)
            ranks.append(rank)
            order = waves.shuffle_permutation(n, np.arange(32)[:, None], n, rank)
            shuffled = waves._remove(residual.T[order].swapaxes(1, 2), fit)
            phase = 2*np.pi * (q @ occupied.T)
            pairs = np.stack([np.cos(phase), np.sin(phase)], axis=1)
            pairs[np.all((q == 0) | (q == .5), axis=1), 1] = 0
            direct = waves._score(waves._columns(pairs, fit), shuffled, (shuffled**2).sum(1))
            actual = []

            def record(*values):
                scores = statistic(*values)
                if not actual:
                    actual.append(scores)
                return scores

            with patch.object(waves, "_statistic", record):
                answer = passes(residual, fit, trials, q, occupied, *args)
            with self.subTest(rank=rank):
                np.testing.assert_allclose(actual[0], direct, atol=1e-11, rtol=1e-11)
            return answer

        budget = waves.ShuffleBudget()
        with patch.object(waves, "_passes", compare):
            row = waves.occupied_waves(cells, motion, points, 2, is_long_wave, budget)
        self.assertEqual(ranks, [1, 2])
        self.assertEqual(waves.SHUFFLE_WORK_LIMIT - budget.remaining, 64*12*(2*9999 + 3*10))
        self.assertEqual((row["pAnyWave"], row["waves"][0]["wavevectors"]), (.0001, [C]))

    def test_tie_groups(self):
        # Adjacent pairs are close, but the endpoints are not.
        power = [1 - 1.5e-9, 1 - .75e-9, 1]
        self.assertEqual(waves._ranked(range(3), power), [1, 2, 0])
        self.assertEqual(waves._ranked(range(3), power[::-1], weakest=True), [1, 2, 0])

    def test_corner(self):
        cells = grid((4,)*3)[0]
        motion = np.zeros((64, 3))
        motion[:, 2] = .08 * (-1)**cells[:, 2]
        row = waves.occupied_waves(np.vstack((cells, [7, 7, 7])), np.vstack((motion, [.8, 0, 0])),
                                   grid((8,)*3)[1], 2, is_long_wave)
        self.assertEqual((row["pAnyWave"], row["notJudged"]), (.0001, 3))
        self.assertEqual(row["waves"][0]["wavevectors"], [C, [0, 0, .375], [0, .125, .5], [.125, 0, .5]])
        # A stopped test keeps nothing of its unfinished round.
        row = waves.occupied_waves(np.vstack((cells, [7, 7, 7])), np.vstack((motion, [.8, 0, 0])),
                                   grid((8,)*3)[1], 2, is_long_wave, waves.ShuffleBudget(1))
        self.assertEqual((row["outcome"], row["notJudged"], row["untested"]), ("too_long", 0, []))

    def test_fitted_name_leads_a_tie(self):
        # Only the doubling can be tested. All four names give the same fit.
        cells = np.vstack((grid((4, 4, 2))[0], [7, 7, 7]))
        row = waves.occupied_waves(cells, [0, 0, .08] * (-1.)**cells, grid((8,)*3)[1], 2, is_long_wave)
        wave, = row["waves"]
        self.assertTrue(wave["firstJudged"])
        self.assertEqual(wave["wavevectors"], [[0, 0, k/8] for k in (4, 1, 2, 3)])

    def test_symmetric_waves(self):
        cells, points = grid((4,)*3)
        motion = [.08, 0, .08] * (-1.)**cells
        row = waves.occupied_waves(cells, motion, points, 2, is_long_wave)
        self.assertEqual([w["wavevectors"] for w in row["waves"]], [[C], [A]])

    def test_shared_vacancies(self):
        with self.assertRaisesRegex(ValueError, "^no site holds Va; elements: Cu$"):
            displacement_modulations(parse(wave_text("minority", "Va")), "Va")

    def test_work_limit(self):
        # Cu passes after 9999 draws. The sixth exceedances then come on
        # draw 23 with rank two (Cu), and draw 10 with rank one (Ni).
        data = parse(wave_text("minority"))
        expected = displacement_modulations(data)["sharedSites"]
        unit = 216 * 18
        cu = unit * (2 * 9999 + 3 * 23)
        for limit, finished in [(cu - 1, 0), (cu, 1), (cu + unit * 19, 1), (cu + unit * 20, 2)]:
            rows = displacement_modulations(data, work_limit=limit)["sharedSites"]
            self.assertEqual(rows[:finished], expected[:finished])
            for row in rows[finished:]:
                self.assertEqual((row["outcome"], row["pAnyWave"], row["waves"]), ("too_long", None, []))
        self.assertEqual(displacement_modulations(data, "Ni", work_limit=20 * unit)["sharedSites"], expected[1:])

    def test_fourier_survives_work_limit(self):
        data = parse(wave_text("second_site"))
        result = displacement_modulations(data, work_limit=1)
        self.assertEqual(result["elements"], displacement_modulations(data)["elements"])
        self.assertEqual(result["sharedSites"][0]["outcome"], "too_long")

    def test_one_atom(self):
        data = parse(wave_text("minority").replace("Cu", "Ni").replace(" Ni ", " Cu ", 1))
        row, = displacement_modulations(data, "Cu")["sharedSites"]
        self.assertEqual((row["atoms"], row["outcome"]), (1, "not_testable"))

    def test_skipped_site(self):
        data = parse(wave_text("second_site"))
        data.displacements[data.site_index == 1] = 0
        row, = displacement_modulations(data, "Cu")["elements"]
        self.assertEqual((row["sites"], row["siteRefs"]), (0, []))

    def test_minority(self):
        data = parse(wave_text("minority"))
        cu, ni = displacement_modulations(data)["sharedSites"]
        self.assertEqual(cu, displacement_modulations(data, "Cu")["sharedSites"][0])
        self.assertEqual((cu["outcome"], ni["outcome"]), ("found", "not_found"))
        wave, = cu["waves"]
        self.assertEqual(wave["wavevectors"], [C])
        self.assertAlmostEqual(wave["amplitudeA"]["vector"][2], .2, delta=.01)
        self.assertLess(wave["amplitudeA"]["error"], .01)

    def test_opposite(self):
        for row, sign in zip(displacement_modulations(parse(wave_text("opposite")))["sharedSites"], [-1, 1]):
            self.assertAlmostEqual(row["waves"][0]["amplitudeA"]["vector"][2], .1 * sign, delta=.01)

    def test_alternate(self):
        row = shared("alternate")
        self.assertEqual(row["outcome"], "not_found")
        self.assertIn(C, row["untested"])

    def test_parity_pair(self):
        row = shared("parity_pair")
        self.assertEqual(len(row["waves"]), 2)
        self.assertTrue(any(A in w["wavevectors"] and [.5,.5,0] in w["wavevectors"] for w in row["waves"]))
        self.assertFalse(row["strongerNotJudged"])
        self.assertTrue(all(w["firstJudged"] for w in row["waves"]))

    def test_parity_triple(self):
        row = shared("parity_triple")
        self.assertEqual([w["wavevectors"][0] for w in row["waves"]], [B,C])
        self.assertTrue(row["wavevectorNotTold"])
        self.assertEqual(row["strongerNotJudged"], {"names": [A], "than": C})
        self.assertFalse(any(w["amplitudeA"] for w in row["waves"]))

    def test_pattern_without_a_name(self):
        row = shared("untold")
        self.assertEqual(row["outcome"], "not_named")
        self.assertEqual(row["pAnyWave"], .0001)
        self.assertTrue(row["wavevectorNotTold"])
        self.assertEqual(row["waves"], [])

    def test_untold(self):
        for name in ("layers_one", "layers_two", "sparse_six"):
            with self.subTest(name=name):
                row = shared(name)
                self.assertTrue(row["wavevectorNotTold"])
                self.assertTrue(row["pAnyWave"])
                self.assertFalse(any(w["amplitudeA"] for w in row["waves"]))
                if name.startswith("layers"):
                    self.assertEqual(row["waves"][0]["wavevectors"][0], B)

    def test_stronger(self):
        for name, stronger in [("sparse_layers", [.2,.5,0]), ("sparse_seven", A)]:
            with self.subTest(name=name):
                row = shared(name)
                if name == "sparse_layers":
                    self.assertEqual(row["waves"][0]["wavevectors"][0], [.1,.5,.5])
                    self.assertNotIn([.3,0,0], row["strongerNotJudged"]["names"])
                self.assertIn(stronger, row["strongerNotJudged"]["names"])
                self.assertFalse(any(w["amplitudeA"] for w in row["waves"]))

    def test_separate(self):
        for name in ("first_site", "second_site", "both_sites"):
            with self.subTest(name=name):
                data = parse(wave_text(name))
                report = displacement_modulations(data, "Cu")
                entry, = report["elements"]
                self.assertEqual(entry["siteRefs"], [2])
                self.assertEqual(entry["verdict"]["cellDoubling"]["answer"], name != "first_site")
                self.assertEqual(report["sharedSites"][0]["outcome"], "found" if name == "first_site" else "not_found")
                for site, key in enumerate(("elements", "sharedSites")):
                    moved = data.displacements.copy()
                    moved[data.site_index == site] *= 2
                    self.assertEqual(displacement_modulations(replace(data, displacements=moved), "Cu")[key], report[key])

    def test_few_arrangements(self):
        self.assertEqual(shared("thin")["outcome"], "not_testable")

    def test_alias(self):
        names = shared("alias")["waves"][0]["wavevectors"]
        self.assertIn([0,1/6,0], names)
        self.assertIn([.5,1/6,0], names)

    def test_long(self):
        self.assertEqual(shared("long")["outcome"], "long_wave")

    def test_amplitude(self):
        for name, size in (("crest", .1), ("circle", np.sqrt(.02)), ("ninth", .1)):
            with self.subTest(name=name):
                wave, = shared(name)["waves"]
                self.assertAlmostEqual(wave["amplitudeA"]["size"], size, places=9)

    def test_shift_and_reorder(self):
        data = parse(wave_text("minority"))
        shifted = replace(data, reference_numbers=np.array([7]), atom_elements=data.atom_elements[::-1],
                          cell_indices=(data.cell_indices[::-1]+1) % 6, displacements=data.displacements[::-1])
        rows = [displacement_modulations(d, "Cu")["sharedSites"][0] for d in (data, shifted)]
        for key in ("outcome", "pAnyWave", "notJudged", "strongerNotJudged", "wavevectorNotTold"):
            self.assertEqual(rows[0][key], rows[1][key])
        np.testing.assert_allclose(*[np.abs(row["waves"][0]["amplitudeA"]["vector"]) for row in rows], atol=1e-10)

    def test_unshared(self):
        for symbol in ("Va", "Ni"):
            text = wave_text("minority").replace("Cu", symbol).replace("Ni", symbol)
            data = parse("\n".join(text.splitlines()[:-1]).replace("atoms: 216", "atoms: 215"))
            self.assertEqual(displacement_modulations(data), displacement_modulations(replace(data, element_counts=None)))
            self.assertNotIn("sharedSites", displacement_modulations(data))

    def test_calibration_sample(self):
        try:
            import calibrate_site_waves as calibration
        except ImportError:
            from tests import calibrate_site_waves as calibration
        self.assertFalse(any(calibration.false_wave(case, 0) for case in calibration.CASES))
        self.assertFalse(calibration.missing((6,6,8), (133,10), .05, 0))
        self.assertAlmostEqual(calibration.size(.06, 0), .06, delta=.02)

    def test_correction_uses_every_element_and_only_its_shared_sites(self):
        original = parse(wave_text("first_site"))
        other = original.site_index == 1
        elements = original.atom_elements.copy()
        elements[np.flatnonzero(other)[0]] = "O"
        changed = replace(original, atom_elements=elements, element_counts=(original.element_counts[0], {"O":1, "Cu":215}))
        report = displacement_modulations(changed, "cu")
        self.assertEqual(report["elements"], [])
        self.assertEqual([row["site"] for row in report["sharedSites"]], [1, 2])
        self.assertEqual(report["sharedSites"][0]["pAnyWave"], 1 / (5000 * 3 * 2))
        vacant = displacement_modulations(parse(wave_text("minority", "Va")))
        self.assertEqual([row["element"] for row in vacant["sharedSites"]], ["Cu"])
        self.assertEqual(vacant["sharedSites"][0]["pAnyWave"], 1 / 5000)

    def test_unchanged_demo(self):
        path = Path(__file__).resolve().parents[1] / 'web_app/frontend/public/demo/GTS_250K.rmc6f'
        data = load_site_displacements(path)
        self.assertEqual(displacement_modulations(data), displacement_modulations(replace(data, element_counts=None)))
