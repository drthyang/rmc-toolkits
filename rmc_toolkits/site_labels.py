# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Tsung-Han Yang

"""Do the site and cell labels of an ``.rmc6f`` fit the atoms' positions?

Every full atom line names the site of the unit cell its atom is a copy of and
the cell the copy sits in. The site averages, U and the space group believe
those labels. This check changes no number; it finds

* atoms that share their site number and cell with another atom, and
* atoms farther from the average position of their site than the limit: 2 A, or
  half the shortest unit-cell edge where that is smaller.

The average and the distance are those U is computed from
(:func:`rmc_toolkits.pca_kde.load_site_displacements`): the offset
``x - cell / N`` in box fractions, each axis moved by whole boxes to within half
a box of the site's circular mean, minus the plain mean of all the site's copies
(wrongly labelled ones included), through the full lattice. A site with one
atom has distance 0.

``siteLabels.js`` is the browser's copy, step for step and word for word:
``tests/generate_site_labels_fixture.py`` writes the golden that holds the two.
"""

from __future__ import annotations

import math
from decimal import ROUND_HALF_UP, Decimal
from typing import Iterable

import numpy as np

from .parsers import Rmc6fAtom

#: The largest distance (Angstrom) from the site's average that is not reported.
MAX_SITE_DISTANCE = 2.0

SAME_LABEL = (
    "{count} atoms have the same site number and cell as another atom (first: site {site}, cell {cell}). "
    "Site averages, U and the space group may be wrong."
)
FAR_ATOMS = (
    "{count} atoms lie more than {limit} from the average position of their site "
    "(farthest: {element}, site {site}, {distance}). "
    "Either these atoms moved away or their labels in the file are wrong. "
    "Site averages, U and the space group use these labels."
)
FAR_ATOM = (
    "1 atom lies more than {limit} from the average position of its site ({element}, site {site}, {distance}). "
    "Either this atom moved away or its label in the file is wrong. "
    "Site averages, U and the space group use these labels."
)
HALF_EDGE = "{limit} (half the shortest cell edge)"


def _angstrom(value: float) -> str:
    """Two decimals below 10 A, one from 10 A up; a tie rounds up, as JavaScript's toFixed."""
    exact = Decimal(value)
    text = exact.quantize(Decimal("0.01"), ROUND_HALF_UP)
    if text >= 10:
        text = exact.quantize(Decimal("0.1"), ROUND_HALF_UP)
    return f"{text} Å"


def label_report(references, cells, coords, elements, lattice_vectors, supercell) -> dict:
    """The check on parallel per-atom arrays, in file order (at least one atom).

    Returns ``{"limit", "same": {"count", "site", "cell"} | None, "far":
    {"count", "element", "site", "distance"} | None}``: ``same`` names the first
    such atom of the file, ``far`` the farthest one (the first of equals).
    """
    cells = np.asarray(cells, dtype=np.int64).reshape(-1, 3)
    lattice = np.asarray(lattice_vectors, dtype=float).reshape(3, 3)
    tiling = np.asarray(supercell, dtype=float).reshape(3)
    sites, site = np.unique(np.asarray(references), return_inverse=True)
    site = site.reshape(-1)
    count = len(sites)

    # One number per (site, cell): the parser admits only cells inside the box.
    label = ((site * tiling[0] + cells[:, 0]) * tiling[1] + cells[:, 1]) * tiling[2] + cells[:, 2]
    _, group, copies = np.unique(label, return_inverse=True, return_counts=True)
    shared = copies[group.reshape(-1)] > 1

    def per_site(weights: np.ndarray) -> np.ndarray:
        return np.bincount(site, weights=weights, minlength=count)

    offset = np.asarray(coords, dtype=float).reshape(-1, 3) - cells / tiling
    copies_per_site = np.bincount(site, minlength=count)
    vector = np.zeros_like(offset)
    for axis in range(3):
        angle = 2.0 * math.pi * offset[:, axis]
        centre = np.arctan2(per_site(np.sin(angle)), per_site(np.cos(angle))) / (2.0 * math.pi)
        values = offset[:, axis] - np.round(offset[:, axis] - centre[site])
        values = values - (per_site(values) / copies_per_site)[site]
        vector += values[:, None] * lattice[axis]
    distance = np.sqrt(vector[:, 0] ** 2 + vector[:, 1] ** 2 + vector[:, 2] ** 2)
    edges = np.sqrt(((lattice / tiling[:, None]) ** 2).sum(axis=1))
    limit = min(MAX_SITE_DISTANCE, float(edges.min()) / 2.0)
    far = distance > limit

    report: dict = {"limit": limit, "same": None, "far": None}
    if shared.any():
        first = int(np.argmax(shared))
        report["same"] = {
            "count": int(shared.sum()), "site": int(references[first]), "cell": cells[first].tolist(),
        }
    if far.any():
        farthest = int(np.argmax(np.where(far, distance, 0.0)))
        report["far"] = {
            "count": int(far.sum()), "element": str(elements[farthest]),
            "site": int(references[farthest]), "distance": float(distance[farthest]),
        }
    return report


def report_sentences(report: dict) -> list[str]:
    """What the page and the Copilot say about a report: no, one or two sentences."""
    sentences = []
    same, far = report["same"], report["far"]
    if same:
        sentences.append(SAME_LABEL.format(
            count=same["count"], site=same["site"], cell=" ".join(str(index) for index in same["cell"])
        ))
    if far:
        limit = report["limit"]
        text = "2 Å" if limit == MAX_SITE_DISTANCE else HALF_EDGE.format(limit=_angstrom(limit))
        sentences.append((FAR_ATOM if far["count"] == 1 else FAR_ATOMS).format(
            count=far["count"], limit=text, element=far["element"], site=far["site"],
            distance=_angstrom(far["distance"]),
        ))
    return sentences


def label_warnings(atoms: Iterable[Rmc6fAtom], lattice_vectors, supercell) -> list[str]:
    """The sentences for parsed atoms; atoms without labels are left out ([] when none has any)."""
    labelled = [atom for atom in atoms if atom["reference_number"] is not None]
    if not labelled:
        return []
    return report_sentences(label_report(
        [atom["reference_number"] for atom in labelled],
        [atom["cell_indices"] for atom in labelled],
        [atom["coords"] for atom in labelled],
        [atom["element"] for atom in labelled],
        lattice_vectors, supercell,
    ))
