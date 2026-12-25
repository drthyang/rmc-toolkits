# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Tsung-Han Yang

"""CI's last job: is the whole run good, and did every test file run?

    NEEDS='<toJSON(needs)>' python3 scripts/ci/check_run.py check REPORTS

fails unless every other job ended in success, every machine left a whole report,
and the reports show that each test file on this checkout's disk ran exactly once:
on one of the Vitest machines, and in each Python environment.

    gh run download RUN --pattern 'test-report-*' --dir FOLDER     (one folder per run)
    python3 scripts/ci/check_run.py times FOLDER [FOLDER ...]

rewrites test-times.json with each file's median time in those runs. Old times
make CI slower, never incomplete.

Everything printed or written here is public: file names, counts and times. The
files of the sealed folder appear as a count only. Standard library only.
"""

from collections import Counter
import hashlib
import json
import os
from pathlib import Path
import re
from statistics import median
import sys

ROOT = Path(__file__).resolve().parents[2]
TIMES = Path(__file__).with_name("test-times.json")
SEALED = "validation/holdout/"


def sealed_name(file):
    """A file's name in a report: one of the sealed folder is a hash (publicName in vitest.shard.config.mjs)."""
    if file.startswith(SEALED):
        return "sealed:" + hashlib.sha256(file.encode()).hexdigest()[:16]
    return file


def files_on_disk(root):
    """The test files of each suite, looked up on the disk: a wider net than the test runners' own."""
    frontend = root / "web_app" / "frontend"
    vitest = []
    for folder, folders, names in os.walk(frontend):
        folders[:] = [name for name in folders if name != "node_modules"]
        for name in names:
            if re.search(r"\.(test|spec)\.[cm]?[jt]sx?$", name):
                vitest.append(sealed_name((Path(folder) / name).relative_to(frontend).as_posix()))
    tests = root / "tests"
    return {"vitest": vitest, "python": [path.relative_to(tests).as_posix() for path in tests.rglob("test*.py")]}


def job_problems(needs):
    """Every other job must say "success": failed, cancelled, skipped and unknown are all refused."""
    if not needs:
        return ["no job results to read"]
    return [f"job {job}: {data.get('result')}" for job, data in needs.items() if data.get("result") != "success"]


def read_reports(folder):
    """The reports below a folder, and what is wrong with those that cannot be read."""
    reports, problems = [], []
    for path in sorted(folder.rglob("*.json")):
        try:
            report = json.loads(path.read_text(encoding="utf-8"))
            for entry in report["files"]:
                entry["file"], entry["tests"], entry["skipped"], entry["failed"], entry["seconds"]
            report["suite"], report["machine"], report["machines"]
        except (ValueError, KeyError, TypeError):
            problems.append(f"{path.relative_to(folder)}: cut off, or not a report")
        else:
            reports.append(report)
    return reports, problems


def file_problems(where, ran, expected):
    """Compare the names that ran with the names on the disk."""
    counts, problems, sealed = Counter(ran), [], Counter()
    for file in sorted({*counts, *expected}):
        if counts[file] == 1 and file in expected:
            continue
        what = "ran, but is not on the disk" if file not in expected else (
            f"ran {counts[file]} times" if counts[file] else "ran nowhere")
        if file.startswith("sealed:"):
            sealed[what] += 1
        else:
            problems.append(f"{where}: {file} {what}")
    return problems + [f"{where}: {n} file(s) of the sealed folder {what}" for what, n in sealed.items()]


def report_problems(reports, disk):
    problems = []
    for suite, expected in disk.items():
        mine = [report for report in reports if report["suite"] == suite]
        machines = {report["machines"] for report in mine}
        if len(machines) != 1:
            problems.append(f"{suite}: no report" if not mine else f"{suite}: the machines disagree on their number")
            continue
        for machine in range(1, machines.pop() + 1):
            n = sum(report["machine"] == machine for report in mine)
            if n != 1:
                problems.append(f"{suite}: {n} reports of machine {machine}")
        if not expected:
            problems.append(f"{suite}: no test file on the disk")
        # The Vitest machines share the files; each Python environment runs them all.
        groups = [("vitest", mine)] if suite == "vitest" else [(f"python {r['machine']}", [r]) for r in mine]
        for where, group in groups:
            entries = [entry for report in group for entry in report["files"]]
            problems += file_problems(where, [entry["file"] for entry in entries], set(expected))
            for what, n in (("failed", sum(e["failed"] > 0 for e in entries)), ("ran no test", sum(not e["tests"] and not e["skipped"] for e in entries))):
                if n:
                    problems.append(f"{where}: {n} file(s) {what}")
    return problems


def check(folder, needs, root):
    disk = files_on_disk(root)
    reports, problems = read_reports(folder)
    for report in sorted(reports, key=lambda r: (r["suite"], r["machine"])):
        tests, skipped, failed, seconds = (sum(e[key] for e in report["files"]) for key in ("tests", "skipped", "failed", "seconds"))
        print(f"{report['suite']} {report['machine']} of {report['machines']}: {len(report['files'])} files, "
              f"{tests} tests, {skipped} skipped, {failed} failed, {seconds:.0f} s of work")
    print("on the disk: " + ", ".join(f"{len(files)} {suite} files" for suite, files in disk.items()))
    problems = job_problems(needs) + problems + report_problems(reports, disk)
    for problem in problems:
        print(f"::error::{problem}")
    if not problems:
        print("Every job succeeded, and every test file ran exactly once.")
    return not problems


def median_times(runs):
    seen = {"python": {}, "vitest": {}}
    for report in (report for reports in runs for report in reports):
        for entry in report["files"]:
            if not entry["file"].startswith("sealed:"):
                seen[report["suite"]].setdefault(entry["file"], []).append(entry["seconds"])
    return {suite: {file: round(median(t), 1) for file, t in sorted(files.items())} for suite, files in seen.items()}


def main(argv):
    if len(argv) == 2 and argv[0] == "check":
        return 0 if check(Path(argv[1]), json.loads(os.environ.get("NEEDS") or "{}"), ROOT) else 1
    if len(argv) >= 2 and argv[0] == "times":
        runs = [read_reports(Path(folder))[0] for folder in argv[1:]]
        times = median_times(runs)
        if not all(runs) or not all(times.values()):
            print("No report in one of the folders, or none of one suite: the times stay as they are.", file=sys.stderr)
            return 1
        TIMES.write_text(json.dumps(times, indent=1) + "\n", encoding="utf-8")
        return 0
    print(__doc__, file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
