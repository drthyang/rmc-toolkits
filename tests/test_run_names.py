# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Tsung-Han Yang

from contextlib import redirect_stdout
from io import StringIO
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from rmc_toolkits.parsers import find_run_configuration, run_stem_from_output_name


ROOT = Path(__file__).resolve().parents[1]
TABLE = json.loads((ROOT / "web_app/frontend/src/__tests__/fixtures/run_names.json").read_text(encoding="utf-8"))


class RunNameTests(unittest.TestCase):
    def check_endings(self, runs, groups):
        for run in runs:
            for group, priority in groups.items():
                for ending in TABLE[group]:
                    name = run + ending
                    expected = None if priority is None else (priority, run)
                    self.assertEqual(run_stem_from_output_name(name), expected, name)
            self.assertEqual(run_stem_from_output_name(f"Frac_coord_{run}.txt"), (2, run))

    def test_ordinary(self):
        self.check_endings(TABLE["ordinary"], dict(logs=0, fits=1, ignored=None, figuresOnly=None))

    def test_embedded(self):
        self.check_endings(TABLE["embedded"], dict(logs=0, fits=1, ignored=None, figuresOnly=None))

    def test_xray(self):
        self.check_endings(TABLE["ordinary"] + TABLE["embedded"], dict(xray=3))

    def test_other_names(self):
        for name, run in TABLE["names"].items():
            with self.subTest(name=name):
                priority = 3 if name.endswith(tuple(TABLE["xray"])) else 1
                self.assertEqual(run_stem_from_output_name(name), (priority, run) if run else None)

    def test_folder_models(self):
        for files, model in TABLE["folders"]:
            with self.subTest(files=files), TemporaryDirectory() as tmp:
                for name in files:
                    (Path(tmp) / name).write_text("Atoms:\n")
                self.assertEqual(find_run_configuration(tmp).name, model)

    def test_matching_model(self):
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            for run in ("box", "box_bragg_b", "box_a", "box_a_Xray"):
                (folder / f"{run}.rmc6f").write_text("Atoms:\n")
            for name, run in (("box_bragg_b_PDF1.csv", "box_bragg_b"), ("box_a_Xray_PDF1.csv", "box_a")):
                output = folder / name
                output.touch()
                with self.subTest(name=name):
                    self.assertEqual(find_run_configuration(folder).stem, run)
                output.unlink()

    def test_script_plots_each_file_once(self):
        from matplotlib import rc_context

        with rc_context():
            from src import RMC_plot

        with (TemporaryDirectory() as tmp, patch("sys.argv", ["RMC_plot.py", "--dir", tmp, "--no-show"]),
              patch.object(RMC_plot.plt, "figure") as figure, redirect_stdout(StringIO()) as output):
            for name in ("box_PDF_FQ1", "box_PDF_bragg", "box_PDF1", "box_PDFpartials", "box_PDF_XFQ1"):
                (Path(tmp) / f"{name}.csv").write_text("Q,calc,expt\n1,2,3\n")
            RMC_plot.main()
            titles = [call.args[0] for call in figure.return_value.suptitle.call_args_list]
            self.assertCountEqual(titles, ["F(Q)", "BRAGG", "PDF1", "PDFpartials"])
            self.assertEqual(output.getvalue().count("G(r) (neutron)"), 1)

    def test_unplotted_endings_in_dashboard_guide(self):
        guide = (ROOT / "docs/algorithms/run-dashboard.md").read_text(encoding="utf-8")
        for ending in ("_XFQ1.csv", "_FQ1partials.csv"):
            with self.subTest(ending=ending):
                line = next(row for row in guide.splitlines() if row.startswith("* ") and ending in row)
                self.assertIn("unplotted", line)
