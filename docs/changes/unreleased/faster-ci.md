### CI: the same tests in less time

- The frontend tests run on three machines, beside lint and build, and each Python environment runs
  its test files on all processors of its machine. Files are placed by measured time
  (`scripts/ci/test-times.json`).
- A last job is green only when every other job succeeded and the machines' reports show that every
  test file on the disk ran exactly once, on one frontend machine and in each Python environment
  (`scripts/ci/check_run.py`). The reports hold file names, counts and times only.
- A newer push to a pull request cancels its older run. Runs on `main` are never cancelled.
