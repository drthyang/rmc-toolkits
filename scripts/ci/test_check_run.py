# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Tsung-Han Yang

"""CI's last job against made-up runs: one good run, then one thing wrong at a time."""

import contextlib
import copy
import io
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest
from unittest import mock

import check_run

VITEST = ["src/a.test.js", "src/b.test.jsx", "validation/c.test.js"]
PYTHON = ["test_a.py", "test_b.py"]
HIDDEN = "validation/holdout/hidden.test.js"
GOOD_JOBS = {job: {"result": "success", "outputs": {}} for job in ("python", "vitest", "frontend")}


def entry(file, **values):
    return {"file": file, "tests": 3, "skipped": 1, "failed": 0, "seconds": 1.5, **values}


def report(suite, machine, machines, files):
    return {"suite": suite, "machine": machine, "machines": machines, "files": [entry(file) for file in files]}


class CheckRun(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.root, self.folder = Path(scratch.name, "checkout"), Path(scratch.name, "reports")
        for file in [f"web_app/frontend/{f}" for f in VITEST] + [f"tests/{f}" for f in PYTHON]:
            self.add_file(file)
        self.add_file("web_app/frontend/node_modules/x/x.test.js")
        self.add_file("tests/golden_compare.py")
        self.jobs = copy.deepcopy(GOOD_JOBS)
        self.reports = {
            "vitest-1": report("vitest", 1, 2, VITEST[:1]),
            "vitest-2": report("vitest", 2, 2, VITEST[1:]),
            "python-1": report("python", 1, 2, PYTHON),
            "python-2": report("python", 2, 2, PYTHON),
        }

    def add_file(self, name):
        path = self.root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.touch()

    def write_reports(self, cut=None):
        shutil.rmtree(self.folder, ignore_errors=True)
        for name, data in self.reports.items():
            path = self.folder / f"test-report-{name}" / "report.json"
            path.parent.mkdir(parents=True, exist_ok=True)
            text = json.dumps(data)
            path.write_text(text[: len(text) // 2] if name == cut else text, encoding="utf-8")

    def run_check(self, cut=None):
        self.write_reports(cut)
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            good = check_run.check(self.folder, self.jobs, self.root)
        return good, output.getvalue()

    def run_main(self, *argv, needs=None):
        """The exit code of the command line, on the made-up checkout."""
        quiet = io.StringIO()
        with mock.patch.object(check_run, "ROOT", self.root), mock.patch.dict(os.environ, NEEDS=json.dumps(needs or {})), \
                contextlib.redirect_stdout(quiet), contextlib.redirect_stderr(quiet):
            return check_run.main([str(arg) for arg in argv])

    def assert_red(self, message, **options):
        good, output = self.run_check(**options)
        self.assertFalse(good, output)
        self.assertIn(message, output)
        return output

    def test_a_good_run_is_green(self):
        good, output = self.run_check()
        self.assertTrue(good, output)
        self.assertIn("every test file ran exactly once", output)

    def test_a_job_that_did_not_succeed(self):
        for result in ("failure", "cancelled", "skipped", "", None):
            with self.subTest(result=result):
                self.jobs["frontend"]["result"] = result
                self.assert_red(f"job frontend: {result}")

    def test_no_job_results(self):
        self.jobs = {}
        self.assert_red("no job results")

    def test_a_vitest_file_that_ran_nowhere(self):
        self.reports["vitest-2"]["files"].pop()
        self.assert_red("vitest: validation/c.test.js ran nowhere")

    def test_a_vitest_file_that_ran_on_two_machines(self):
        self.reports["vitest-1"]["files"].append(entry(VITEST[1]))
        self.assert_red("vitest: src/b.test.jsx ran 2 times")

    def test_a_python_file_missing_or_twice_in_one_environment(self):
        self.reports["python-2"]["files"][0] = entry(PYTHON[1])
        output = self.assert_red("python 2: test_a.py ran nowhere")
        self.assertIn("python 2: test_b.py ran 2 times", output)

    def test_a_new_file_that_no_machine_knew(self):
        for file, message in (("web_app/frontend/src/new.spec.ts", "vitest: src/new.spec.ts ran nowhere"),
                              ("tests/deeper/test_new.py", "python 1: deeper/test_new.py ran nowhere")):
            with self.subTest(file=file):
                self.add_file(file)
                self.assert_red(message)

    def test_a_file_that_is_not_on_the_disk(self):
        self.reports["vitest-1"]["files"].append(entry("src/gone.test.js"))
        self.assert_red("vitest: src/gone.test.js ran, but is not on the disk")

    def test_a_missing_report(self):
        for name, message in (("vitest-2", "vitest: 0 reports of machine 2"), ("python-1", "python: 0 reports of machine 1")):
            with self.subTest(name=name):
                kept = self.reports
                self.reports = {key: data for key, data in kept.items() if key != name}
                self.assert_red(message)
                self.reports = kept

    def test_no_report_of_a_suite_or_none_at_all(self):
        self.reports = {key: data for key, data in self.reports.items() if key.startswith("vitest")}
        self.assert_red("python: no report")
        self.reports = {}
        self.assert_red("vitest: no report")

    def test_a_report_that_is_cut_off(self):
        self.assert_red("test-report-vitest-1/report.json: cut off", cut="vitest-1")

    def test_a_report_without_its_fields(self):
        del self.reports["python-1"]["files"][0]["tests"]
        self.assert_red("test-report-python-1/report.json: cut off, or not a report")

    def test_two_reports_of_one_machine(self):
        self.reports["again"] = self.reports["python-1"]
        self.assert_red("python: 2 reports of machine 1")

    def test_machines_that_disagree(self):
        self.reports["vitest-2"]["machines"] = 3
        self.assert_red("vitest: the machines disagree")

    def test_a_file_that_failed_or_ran_no_test(self):
        self.reports["python-1"]["files"][0].update(failed=1)
        self.assert_red("python 1: 1 file(s) failed")
        self.reports["python-1"]["files"][0].update(failed=0, tests=0, skipped=0)
        self.assert_red("python 1: 1 file(s) ran no test")

    def test_a_python_file_that_skips_its_only_class(self):
        # SkipTest in setUpClass: unittest counts no test and one skip.
        self.reports["python-1"]["files"][0].update(tests=0, skipped=1)
        good, output = self.run_check()
        self.assertTrue(good, output)
        self.assertIn("python 1 of 2: 2 files, 3 tests, 2 skipped, 0 failed", output)

    def test_the_exit_code(self):
        self.write_reports()
        self.assertEqual(self.run_main("check", self.folder, needs=self.jobs), 0)
        self.assertEqual(self.run_main("check", self.folder), 1)
        self.jobs["python"]["result"] = "cancelled"
        self.assertEqual(self.run_main("check", self.folder, needs=self.jobs), 1)

    def test_a_disk_without_test_files(self):
        shutil.rmtree(self.root)
        for data in self.reports.values():
            data["files"] = []
        self.assert_red("python: no test file on the disk")
        self.assertEqual(self.run_main("check", self.folder, needs=self.jobs), 1)

    def test_a_file_of_the_sealed_folder_is_counted_and_never_named(self):
        self.add_file(f"web_app/frontend/{HIDDEN}")
        output = self.assert_red("vitest: 1 file(s) of the sealed folder ran nowhere")
        self.assertNotIn("hidden", output)
        self.reports["vitest-1"]["files"].append(entry(check_run.sealed_name(HIDDEN)))
        good, output = self.run_check()
        self.assertTrue(good, output)
        self.assertNotIn("hidden", output)

    def test_times_are_medians_without_the_sealed_folder(self):
        runs = [[{"suite": "vitest", "machine": 1, "machines": 1,
                  "files": [entry("src/a.test.js", seconds=s), entry(check_run.sealed_name(HIDDEN))]}] for s in (1, 9, 2)]
        self.assertEqual(check_run.median_times(runs), {"python": {}, "vitest": {"src/a.test.js": 2}})

    def test_times_are_written_only_from_whole_runs(self):
        self.write_reports()
        times = self.root / "times.json"
        python_only = self.root / "python-only"
        shutil.copytree(self.folder / "test-report-python-1", python_only)
        with mock.patch.object(check_run, "TIMES", times):
            for folders in (["missing"], [self.folder, "missing"], [python_only]):
                with self.subTest(folders=folders):
                    times.write_text("as before")
                    self.assertEqual(self.run_main("times", *folders), 1)
                    self.assertEqual(times.read_text(), "as before")
            self.assertEqual(self.run_main("times", self.folder), 0)
            self.assertEqual(set(json.loads(times.read_text())["vitest"]), set(VITEST))


class ShardConfig(unittest.TestCase):
    def test_an_app_configuration_that_is_not_a_plain_object_is_refused(self):
        with tempfile.TemporaryDirectory() as scratch:
            scripts, frontend = Path(scratch, "scripts", "ci"), Path(scratch, "web_app", "frontend")
            frontend.mkdir(parents=True)
            shutil.copytree(Path(check_run.__file__).parent, scripts)
            (frontend / "package.json").write_text('{"type": "module"}')
            for config, code in (("({ test: { setupFiles: ['./s.js'] } })", 0), ("() => ({})", 1), ("Promise.resolve({})", 1)):
                with self.subTest(config=config):
                    (frontend / "vite.config.js").write_text(f"export default {config}")
                    run = subprocess.run(["node", str(scripts / "vitest.shard.config.mjs")], cwd=frontend, capture_output=True, text=True)
                    self.assertEqual(run.returncode, code, run.stderr)
                    if code:
                        self.assertIn("no longer exports a plain object", run.stderr)


if __name__ == "__main__":
    unittest.main()
