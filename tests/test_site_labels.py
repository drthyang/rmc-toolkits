# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Tsung-Han Yang

"""The check of the atom labels: what it finds, what it says, where the API says it."""

import json
import os
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
for folder in (ROOT, ROOT / "tests", ROOT / "web_app" / "backend"):
    if str(folder) not in sys.path:
        sys.path.insert(0, str(folder))
os.environ.setdefault("RMC_TOOLKITS_DATA_ROOT", str(ROOT))

import app as backend_app  # noqa: E402
from generate_site_labels_fixture import (  # noqa: E402
    OUT, THIN_ACUTE, THIN_OBTUSE, build_fixture, rmc6f_text, wrong_cell,
)
from golden_compare import assert_same  # noqa: E402
from rmc_toolkits.parsers import parse_rmc6f_atoms, read_cell_vectors  # noqa: E402
from rmc_toolkits.pca_kde import load_site_displacements  # noqa: E402
from rmc_toolkits.site_labels import label_report, label_warnings, report_sentences  # noqa: E402

RUN = "results/site_labels_api"
SAME = {"count": 1255, "site": 4, "cell": [0, 0, 0]}
FAR = {"count": 2, "element": "Ga", "site": 4, "distance": 10.6}


def said(same=None, far=None, limit=2.0):
    return report_sentences({"limit": limit, "same": same, "far": far})


class SentenceTests(unittest.TestCase):
    """The approved words, literally; siteLabels.js is held to them by the golden."""

    def test_the_two_sentences(self):
        self.assertEqual(said(SAME, FAR), [
            "1255 atoms have the same site number and cell as another atom (first: site 4, cell 0 0 0). "
            "Site averages, U and the space group may be wrong.",
            "2 atoms lie more than 2 Å from the average position of their site (farthest: Ga, site 4, 10.6 Å). "
            "Either these atoms moved away or their labels in the file are wrong. "
            "Site averages, U and the space group use these labels.",
        ])
        self.assertEqual(said(), [])

    def test_one_atom(self):
        self.assertEqual(said(far={**FAR, "count": 1}), [
            "1 atom lies more than 2 Å from the average position of its site (Ga, site 4, 10.6 Å). "
            "Either this atom moved away or its label in the file is wrong. "
            "Site averages, U and the space group use these labels."
        ])

    def test_another_limit(self):
        for count, start in (
            (2, "2 atoms lie more than 1.44 Å (half the shortest cell edge) from the average position of their site (f"),
            (1, "1 atom lies more than 1.44 Å (half the shortest cell edge) from the average position of its site (G"),
        ):
            self.assertTrue(said(far={**FAR, "count": count}, limit=1.435)[0].startswith(start))

    def test_digits(self):
        for distance, shown in ((2.004, "2.00 Å"), (9.994, "9.99 Å"), (9.996, "10.0 Å"), (10.64, "10.6 Å"), (2.125, "2.13 Å")):
            self.assertIn(f"site 4, {shown})", said(far={**FAR, "distance": distance})[0])


class LabelReportTests(unittest.TestCase):
    def setUp(self):
        self.folder = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.folder)

    def write(self, **arguments) -> Path:
        path = self.folder / "run.rmc6f"
        path.write_text(rmc6f_text(**arguments), encoding="utf-8")
        return path

    def test_the_golden_is_current(self):
        committed = json.loads(OUT.read_text(encoding="utf-8"))
        assert_same(self, build_fixture(committed["files"]), committed, "fixture",
                    message="run PYTHONPATH=. python tests/generate_site_labels_fixture.py")

    def test_the_distance_is_the_length_of_the_displacement_u_is_computed_from(self):
        oblique = ((2.6, 0.0, 0.0), (1.3, 2.3, 0.0), (0.0, 0.7, 4.8))  # a thin box, where the wrap is delicate
        for arguments in ({}, {"cell": oblique, "supercell": (1, 2, 5), "sd": 0.5}):
            with self.subTest(**arguments):
                path = self.write(change=wrong_cell(9, axis=2), **arguments)
                sites = load_site_displacements(path)
                atoms, _ = parse_rmc6f_atoms(path)
                lattice, supercell = read_cell_vectors(path)
                report = label_report(
                    *([atom[key] for atom in atoms] for key in ("reference_number", "cell_indices", "coords", "element")),
                    lattice, supercell,
                )
                lengths = np.linalg.norm(sites.displacements, axis=1)
                self.assertEqual(report["far"]["count"], int((lengths > report["limit"]).sum()))
                self.assertAlmostEqual(report["far"]["distance"], lengths.max(), places=12)
                self.assertEqual(report["far"]["site"], atoms[int(lengths.argmax())]["reference_number"])
                self.assertEqual(list(sites.label_warnings), label_warnings(atoms, lattice, supercell))
        for arguments in (THIN_OBTUSE, THIN_ACUTE):  # the golden's: the farthest atom has a nearer image
            sites = load_site_displacements(self.write(**arguments))
            farthest = max(sites.displacements, key=np.linalg.norm)
            images = farthest + (np.indices((3, 3, 3)).reshape(3, -1).T - 1) @ sites.lattice_vectors
            self.assertLess(np.linalg.norm(images, axis=1).min(), np.linalg.norm(farthest) - 0.3)
            self.assertEqual(len(sites.label_warnings), 1)

    def test_no_labels(self):
        atoms, _ = parse_rmc6f_atoms(self.write(labelled=lambda row: False), include_coords_only=True)
        self.assertEqual(len(atoms), 72)
        self.assertEqual(label_warnings(atoms, np.eye(3), (4, 3, 2)), [])


class ApiTests(unittest.TestCase):
    """The API adds the sentences beside parseWarning, and nothing else changes."""

    @classmethod
    def setUpClass(cls):
        backend_app.app.config.update(TESTING=True)
        cls.client = backend_app.app.test_client()

    def setUp(self):
        shutil.rmtree(ROOT / RUN, ignore_errors=True)
        self.addCleanup(shutil.rmtree, ROOT / RUN, True)

    def warnings(self, name, **arguments) -> list:
        folder = ROOT / RUN / name
        folder.mkdir(parents=True)
        (folder / "run.rmc6f").write_text(rmc6f_text(**arguments), encoding="utf-8")
        found = []
        for route, query in (
            ("structure", {}), ("pca/sites", {}), ("pca/orientation", {"referenceNumber": 1}), ("modulations", {}),
            ("pca/kde", {"referenceNumber": 1, "grid": 16}),
            ("clusters", {"element": "Se", "rMin": 3.5, "rMax": 5}),
            ("distortion", {"centre": "Se", "ligand": "Ga", "rMin": 3.5, "rMax": 5}),
        ):
            response = self.client.get(f"/api/{route}", query_string={"dir": f"{RUN}/{name}", **query})
            self.assertEqual(response.status_code, 200, response.get_data(as_text=True))
            found.append(response.get_json().get("labelWarnings"))
        return found

    def test_a_clean_file_has_none(self):
        self.assertEqual(self.warnings("clean"), [[]] * 7)

    def test_a_wrong_cell_is_named_by_every_payload(self):
        structure, *results = self.warnings("wrong", change=wrong_cell(30))
        self.assertEqual([text[:22] for text in structure], ["2 atoms have the same ", "1 atom lies more than "])
        self.assertEqual(results, [structure] * 6)

    def test_a_third_labelled(self):
        # The server's site averages use the labelled atoms, however few they are.
        structure, *results = self.warnings(
            "partial", change=wrong_cell(30), labelled=lambda row: row % 3 == 0)
        self.assertEqual(len(structure), 2)
        self.assertEqual(results, [structure] * 6)


if __name__ == "__main__":
    unittest.main()
