# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Tsung-Han Yang

"""The Python suite on all processors of a CI machine.

    python scripts/ci/python_tests.py [--processes N] [--report FILE --machine I --machines N]

Each test file is collected by unittest's own discovery, as ``python -m unittest
discover -s tests -v`` collects them all, and runs whole in one of N processes.
A process takes the next file when it is free, the longest files first
(test-times.json; a file without a time still runs). The files may run side by
side because each one writes only to temporary folders or to a folder of its own
name under ``results/``; keep it so in a new test file.

The report says what ran, for check_run.py: file names, counts and times.
"""

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import io
import json
import multiprocessing
import os
from pathlib import Path
import sys
import time
import unittest

ROOT = Path(__file__).resolve().parents[2]
TESTS = ROOT / "tests"
TIMES = Path(__file__).with_name("test-times.json")


def longest_first(names, times):
    typical = sum(times.values()) / len(times) if times else 0.0
    return sorted(names, key=lambda name: (-times.get(name, typical), name))


def start_process():
    """As ``python -m unittest`` starts: the checkout first on the path."""
    os.chdir(ROOT)
    sys.path.insert(0, str(ROOT))


def run_file(name):
    began = time.perf_counter()
    output = io.StringIO()
    suite = unittest.TestLoader().discover(str(TESTS), pattern=name)
    warnings = None if sys.warnoptions else "default"  # the rule of unittest's own command line
    result = unittest.TextTestRunner(output, verbosity=2, warnings=warnings).run(suite)
    failed = len(result.failures) + len(result.errors) + len(result.unexpectedSuccesses)
    entry = {
        "file": name,
        "tests": result.testsRun,
        "skipped": len(result.skipped),
        "failed": failed,
        "seconds": round(time.perf_counter() - began, 2),
    }
    return entry, output.getvalue()


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--processes", type=int, default=os.cpu_count())
    parser.add_argument("--report", type=Path)
    parser.add_argument("--machine", type=int, default=1)
    parser.add_argument("--machines", type=int, default=1)
    args = parser.parse_args()

    times = json.loads(TIMES.read_text(encoding="utf-8"))["python"]
    names = longest_first([path.name for path in TESTS.glob("test*.py")], times)
    began = time.perf_counter()
    files = []
    # A process that dies raises here (BrokenProcessPool): no report, and the job fails.
    with ProcessPoolExecutor(args.processes, multiprocessing.get_context("spawn"), start_process) as pool:
        for done in as_completed([pool.submit(run_file, name) for name in names]):
            entry, output = done.result()
            files.append(entry)
            print(f"=== {entry['file']}\n{output}", flush=True)

    total = {key: sum(entry[key] for entry in files) for key in ("tests", "skipped", "failed")}
    print(f"{len(files)} files in {time.perf_counter() - began:.0f} s on {args.processes} processes")
    print(f"Ran {total['tests']} tests, skipped={total['skipped']}, failed={total['failed']}")
    for entry in files:
        if entry["failed"]:
            print(f"FAILED: {entry['file']} ({entry['failed']})")
    if args.report:
        report = {"suite": "python", "machine": args.machine, "machines": args.machines, "files": files}
        args.report.write_text(json.dumps(report), encoding="utf-8")
    return 1 if total["failed"] or not files else 0


if __name__ == "__main__":
    sys.exit(main())
