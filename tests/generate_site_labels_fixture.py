# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Tsung-Han Yang

"""Regenerate the JS parity golden for the check of the atom labels.

Writes ``web_app/frontend/src/__tests__/fixtures/site_labels_fixture.json``:
small invented ``.rmc6f`` files (and the name of the demo run's) with the report
and the sentences ``rmc_toolkits.site_labels`` makes of them.
``src/__tests__/siteLabels.test.js`` holds ``siteLabels.js`` to it, and
``tests/test_site_labels.py`` fails when the committed file is stale. The files'
text is committed, so NumPy's random stream does not matter. Regenerate with

    PYTHONPATH=. python tests/generate_site_labels_fixture.py
"""

from __future__ import annotations

import json
import tempfile
from pathlib import Path

import numpy as np

from rmc_toolkits.parsers import parse_rmc6f_atoms, read_cell_vectors
from rmc_toolkits.site_labels import label_report, report_sentences

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "web_app" / "frontend" / "src" / "__tests__" / "fixtures" / "site_labels_fixture.json"
DEMO = ROOT / "web_app" / "frontend" / "public" / "demo" / "GTS_250K.rmc6f"

SITES = (("Ga", (0.0, 0.0, 0.0)), ("Ga", (0.5, 0.5, 0.0)), ("Se", (0.5, 0.0, 0.5)))
CUBIC = ((6.0, 0.0, 0.0), (0.0, 6.0, 0.0), (0.0, 0.0, 6.0))
OBLIQUE = ((3.1, 0.0, 0.0), (-1.55, 2.68, 0.0), (0.4, 0.6, 5.2))
# One cell thick, these boxes hold a farthest atom that has a nearer periodic image: the
# distance is the length of the displacement U is computed from (each axis within half a
# box of the site's circular mean), not the shortest one.
THIN = {"supercell": (1, 1, 12), "sites": (("Ga", (0.0, 0.0, 0.0)),)}
THIN_OBTUSE = {**THIN, "cell": ((2.4, 0.0, 0.0), (-1.9, 1.6, 0.0), (0.4, 0.6, 5.2)), "sd": 0.3, "seed": 1}
THIN_ACUTE = {**THIN, "cell": ((2.6, 0.0, 0.0), (1.7, 2.0, 0.0), (0.3, 0.5, 5.0)), "sd": 0.35, "seed": 2}


def rmc6f_text(
    change=None, cell=CUBIC, supercell=(4, 3, 2), sites=SITES, labelled=lambda row: True, sd=0.08, seed=1,
    moves=None,
) -> str:
    """An ``.rmc6f`` with atoms near their sites. ``change(sites, cells)`` edits the
    label columns (site numbers from 1, atoms site by site, the last cell index
    fastest); a row where ``labelled`` is false is written without labels. ``moves``
    (A, one row per atom) replaces the random shifts."""
    rng = np.random.default_rng(seed)
    tiling = np.asarray(supercell)
    rows = np.asarray(cell) * tiling[:, None]
    grid = np.array(list(np.ndindex(*supercell)))
    numbers = np.repeat(np.arange(1, len(sites) + 1), len(grid))
    cells = np.tile(grid, (len(sites), 1))
    fractions = np.repeat([fraction for _, fraction in sites], len(grid), axis=0)
    shifts = np.linalg.solve(rows.T, (rng.normal(0.0, sd, (len(cells), 3)) if moves is None else np.array(moves)).T).T
    coords = np.mod((cells + fractions) / tiling + shifts, 1.0)
    elements = [sites[number - 1][0] for number in numbers]
    if change:
        change(numbers, cells)
    lines = [
        "(Version 6f format configuration file)",
        f"Number of atoms: {len(cells)}",
        "Supercell dimensions: " + " ".join(str(value) for value in supercell),
        "Lattice vectors (Ang):",
        *(" ".join(f"{value:.6f}" for value in row) for row in rows),
        "Atoms:",
    ]
    for row, element in enumerate(elements):
        line = f"{row + 1} {element} [1] " + " ".join(f"{value:.9f}" for value in coords[row])
        if labelled(row):
            line += f" {numbers[row]} " + " ".join(str(index) for index in cells[row])
        lines.append(line)
    return "\n".join(lines) + "\n"


def wrong_cell(row, axis=0, supercell=(4, 3, 2)):
    def change(numbers, cells):
        cells[row, axis] = (cells[row, axis] + 1) % supercell[axis]
    return change


def swap(first, second, column):
    """Exchange two atoms' site numbers (``"site"``) or cells (``"cell"``)."""
    def change(numbers, cells):
        labels = numbers if column == "site" else cells
        labels[[first, second]] = labels[[second, first]]
    return change


def no_cells(numbers, cells):
    cells[:] = 0


ONE_SITE = (("Ga", (0.0, 0.0, 0.0)),)
LARGE = tuple(tuple(1.75 * value for value in row) for row in CUBIC)
SMALL = tuple(tuple(0.375 * value for value in row) for row in CUBIC)  # 2.25 A: the limit is 1.125 A

# Two atoms of one site, 2 A (the limit) to either side of it: not reported at the limit
# itself, whose coordinates are exact in binary, and reported 0.08 % above it.
AT_LIMIT = {"sites": ONE_SITE, "supercell": (2, 1, 1), "cell": tuple(tuple(8.0 * (i == j) for j in range(3)) for i in range(3))}

# name -> rmc6f_text's arguments. 24 atoms a site: rows 0-23 are site 1, 24-47 site 2, 48-71 site 3.
FILES = {
    "honest": {},
    "honest oblique": {"cell": OBLIQUE},
    "one copy of each site": {"supercell": (1, 1, 1)},
    "wrong cell on one atom": {"change": wrong_cell(30)},
    "wrong cell on one atom, 10.5 A cell": {"change": wrong_cell(30), "cell": LARGE},
    "wrong cell on one atom, 2.25 A cell": {"change": wrong_cell(5), "cell": SMALL, "sites": ONE_SITE},
    "two sites swapped in one cell": {"change": swap(4, 28, "site")},
    "two cells swapped, oblique": {"change": swap(50, 57, "cell"), "cell": OBLIQUE},
    "exactly at the limit": {**AT_LIMIT, "moves": ((2.0, 0.0, 0.0), (-2.0, 0.0, 0.0))},
    "just above the limit": {**AT_LIMIT, "moves": ((2.0016, 0.0, 0.0), (-2.0016, 0.0, 0.0))},
    "one cell thick, obtuse": THIN_OBTUSE,
    "one cell thick, acute": THIN_ACUTE,
    "every cell 0 0 0": {"change": no_cells},
    "a third labelled": {"change": wrong_cell(30), "labelled": lambda row: row % 3 == 0},
    "no labels": {"labelled": lambda row: False},
}


def case(name: str, path: Path) -> dict:
    lattice, supercell = read_cell_vectors(path)
    atoms, _ = parse_rmc6f_atoms(path, include_coords_only=True)
    atoms = [atom for atom in atoms if atom["reference_number"] is not None]
    report = label_report(
        *([atom[key] for atom in atoms] for key in ("reference_number", "cell_indices", "coords", "element")),
        lattice, supercell,
    ) if atoms else None
    return {"name": name, "report": report, "sentences": report_sentences(report) if report else []}


def build_fixture(files: dict[str, str]) -> dict:
    """The fixture for these files' text (``{name: text}``), plus the demo run."""
    cases = [case("demo", DEMO)]
    with tempfile.TemporaryDirectory() as folder:
        for index, (name, text) in enumerate(files.items()):
            path = Path(folder) / f"{index}.rmc6f"
            path.write_text(text, encoding="utf-8")
            cases.append(case(name, path))
    return {"files": files, "cases": cases}


if __name__ == "__main__":
    fixture = build_fixture({name: rmc6f_text(**arguments) for name, arguments in FILES.items()})
    OUT.write_text(json.dumps(fixture, indent=1, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")
    print(f"wrote {OUT} ({OUT.stat().st_size} bytes)")
