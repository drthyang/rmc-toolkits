# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Tsung-Han Yang

"""Synthetic ``.rmc6f`` configurations with known cluster distortions.

Shared by ``tests/test_clusters.py`` and ``tests/generate_clusters_fixture.py``
(the JS parity golden). One cubic 8 A cell holds an Nb4 tetrahedron (edge
3.0 A) centred at (1/2, 1/2, 1/2), a Ga2 dimer (bond 2.5 A along x) and a
lone Se, repeated over the supercell. Every atom gets independent Gaussian
noise; ``mode`` plants a distortion on the tetrahedra:

* ``independent`` -- nothing more: the shuffle null's own picture;
* ``trigonal`` -- in every cluster one vertex, picked at random, moves out
  along its own 3-fold axis by ``delta``: a strong local distortion whose
  average over the supercell keeps the average tetrahedron regular;
* ``static`` -- the same vertex (0) moves out in every cluster: the average
  tetrahedron is distorted and the clusters are not, beyond it;
* ``doubled`` -- every Nb moves by +delta/3 along z in even-z cells and by
  -delta/3 in odd ones: order with wavevector (0, 0, 1/2) that doubles the
  cell along c and averages away in the folded structure;
* ``breathing`` -- every tetrahedron is scaled about its centre by 1 + eps,
  eps ~ N(0, ``breathe``) per cluster: its size fluctuates collectively while
  its shape stays regular (the 2026-10-14 review's L2);
* ``pinched`` -- in every tetrahedron vertices 0 and 1 move along their common
  edge by +t and -t, t ~ N(0, ``pinch``) per cluster: each site's cloud stays
  Gaussian, but the edge 0-1 varies twice as much as when the two moves come
  from different clusters -- a shape distortion the data put in;
* ``rigid`` -- every tetrahedron moves as one body: a common N(0, ``sigma``)
  shift per cluster plus a fifth of each atom's own noise -- its shape more
  regular than independent atoms make it.
"""

from __future__ import annotations

import numpy as np

CELL_A = 8.0
TETRA_EDGE_A = 3.0
DIMER_BOND_A = 2.5
_VERTICES = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], dtype=float)


def cluster_sites() -> list[tuple[str, np.ndarray]]:
    """(element, unit-cell fraction) of every reference site, in reference order."""
    half = TETRA_EDGE_A / (2.0 * np.sqrt(2.0)) / CELL_A
    sites = [("Nb", np.array([0.5, 0.5, 0.5]) + half * v) for v in _VERTICES]
    sites += [
        ("Ga", np.array([0.25 - DIMER_BOND_A / 2 / CELL_A, 0.75, 0.25])),
        ("Ga", np.array([0.25 + DIMER_BOND_A / 2 / CELL_A, 0.75, 0.25])),
        ("Se", np.array([0.0, 0.0, 0.0])),
    ]
    return sites


def cluster_config_text(
    mode: str = "independent", *, supercell=(4, 4, 4), sigma=0.06, delta=0.3, breathe=0.04, pinch=0.15, seed=7
) -> str:
    """The ``.rmc6f`` text of one synthetic configuration (see the module doc)."""
    rng = np.random.default_rng(seed)
    supercell = np.asarray(supercell, dtype=int)
    lattice = np.diag(CELL_A * supercell.astype(float))
    sites = cluster_sites()
    # Vertex 0 to vertex 1 of the tetrahedron, as a unit vector (the pinched edge).
    edge01 = (_VERTICES[1] - _VERTICES[0]) / np.linalg.norm(_VERTICES[1] - _VERTICES[0])
    lines = []
    atom = 0
    for ix in range(supercell[0]):
        for iy in range(supercell[1]):
            for iz in range(supercell[2]):
                cell = np.array([ix, iy, iz])
                if mode == "trigonal":
                    pushed = int(rng.integers(4))
                elif mode == "static":
                    pushed = 0
                else:
                    pushed = None
                scale = rng.normal(0.0, breathe) if mode == "breathing" else 0.0
                # The other modes draw nothing extra, so their streams are unchanged.
                pinched = rng.normal(0.0, pinch) if mode == "pinched" else 0.0
                common = rng.normal(0.0, sigma, size=3) if mode == "rigid" else None
                for ref, (element, frac) in enumerate(sites, start=1):
                    shift = rng.normal(0.0, sigma, size=3)
                    if element == "Nb" and pushed is not None and ref - 1 == pushed:
                        shift = shift + delta * _VERTICES[pushed] / np.sqrt(3.0)
                    if element == "Nb" and mode == "breathing":
                        # Centre to vertex: TETRA_EDGE_A / (2 sqrt 2) along each axis.
                        shift = shift + scale * TETRA_EDGE_A / (2.0 * np.sqrt(2.0)) * _VERTICES[ref - 1]
                    if element == "Nb" and mode == "doubled":
                        shift = shift + np.array([0.0, 0.0, delta / 3.0 * (1 if iz % 2 == 0 else -1)])
                    if element == "Nb" and mode == "pinched" and ref in (1, 2):
                        shift = shift + (pinched if ref == 1 else -pinched) * edge01
                    if element == "Nb" and mode == "rigid":
                        shift = common + 0.2 * shift
                    coord = (frac + cell + shift / CELL_A) / supercell
                    atom += 1
                    lines.append(
                        f"{atom:6d} {element:>2} [1] {coord[0]:.12f} {coord[1]:.12f} {coord[2]:.12f}"
                        f" {ref:4d} {ix} {iy} {iz}"
                    )
    header = [
        "(Version 6f format configuration file)",
        f"Number of atoms: {atom}",
        f"Supercell dimensions: {supercell[0]} {supercell[1]} {supercell[2]}",
        "Lattice vectors (Ang):",
        *(" ".join(f"{value:.6f}" for value in row) for row in lattice),
        "Atoms:",
    ]
    return "\n".join(header + lines) + "\n"


ORIGIN_CELL_A = 5.0
ORIGIN_SITES = [("V", np.array([0.0, 0.5, 0.5])), ("V", np.array([0.45, 0.5, 0.5]))]


def origin_dimer_config_text(bias: float, *, supercell=(4, 4, 4), sigma=0.08, seed=1) -> str:
    """A rigid V2 dimer whose first site sits at x = 0: both atoms of a dimer
    share one random shift (sd ``sigma``) plus 0.01 A of their own, and the
    first site's mean is set to ``bias`` A along x, so a negative bias puts it
    a hair below the cell edge. Coordinates are wrapped into [0, 1)."""
    rng = np.random.default_rng(seed)
    supercell = np.asarray(supercell, dtype=int)
    cells = [(ix, iy, iz) for ix in range(supercell[0]) for iy in range(supercell[1]) for iz in range(supercell[2])]
    shifts = {}
    for cell in cells:
        common = rng.normal(0.0, sigma, 3)
        for ref in (1, 2):
            shifts[(cell, ref)] = common + rng.normal(0.0, 0.01, 3)
    first = np.array([shifts[(cell, 1)] for cell in cells]).mean(axis=0)
    for cell in cells:
        shifts[(cell, 1)] = shifts[(cell, 1)] - first + np.array([bias, 0.0, 0.0])
    lines = []
    atom = 0
    for cell in cells:
        for ref, (element, frac) in enumerate(ORIGIN_SITES, start=1):
            coord = np.mod((frac + np.array(cell) + shifts[(cell, ref)] / ORIGIN_CELL_A) / supercell, 1.0)
            atom += 1
            lines.append(
                f"{atom:6d} {element:>2} [1] {coord[0]:.12f} {coord[1]:.12f} {coord[2]:.12f}"
                f" {ref:4d} {cell[0]} {cell[1]} {cell[2]}"
            )
    header = [
        "(Version 6f format configuration file)",
        f"Number of atoms: {atom}",
        f"Supercell dimensions: {supercell[0]} {supercell[1]} {supercell[2]}",
        "Lattice vectors (Ang):",
        *(" ".join(f"{value:.6f}" for value in row) for row in np.diag(ORIGIN_CELL_A * supercell.astype(float))),
        "Atoms:",
    ]
    return "\n".join(header + lines) + "\n"


CHAINS_CELL_A = 10.0
# Chain A's middle atom is its second site, chain B's its first: sorted by
# site, chain A is bonded 0-1, 1-2 and chain B 0-1, 0-2.
CHAINS_SITES = [
    ("Mo", [0.1, 0.2, 0.2]), ("Mo", [0.3, 0.2, 0.2]), ("Mo", [0.5, 0.2, 0.2]),
    ("Mo", [0.6, 0.7, 0.7]), ("Mo", [0.4, 0.7, 0.7]), ("Mo", [0.8, 0.7, 0.7]),
]


def chains_config_text(*, supercell=(4, 4, 4), sigma=0.03, seed=3) -> str:
    """Two linear Mo3 chains per cell (bonds 2.0 A along x), independent
    Gaussian noise of ``sigma`` A on every atom (the 2026-10-12 review's repro)."""
    rng = np.random.default_rng(seed)
    supercell = np.asarray(supercell, dtype=int)
    lines = []
    atom = 0
    for ix in range(supercell[0]):
        for iy in range(supercell[1]):
            for iz in range(supercell[2]):
                for ref, (element, frac) in enumerate(CHAINS_SITES, start=1):
                    shift = rng.normal(0.0, sigma, 3) / CHAINS_CELL_A
                    coord = np.mod((np.array(frac) + [ix, iy, iz] + shift) / supercell, 1.0)
                    atom += 1
                    lines.append(
                        f"{atom:6d} {element:>2} [1] {coord[0]:.12f} {coord[1]:.12f} {coord[2]:.12f}"
                        f" {ref:4d} {ix} {iy} {iz}"
                    )
    header = [
        "(Version 6f format configuration file)",
        f"Number of atoms: {atom}",
        f"Supercell dimensions: {supercell[0]} {supercell[1]} {supercell[2]}",
        "Lattice vectors (Ang):",
        *(" ".join(f"{value:.6f}" for value in row) for row in np.diag(CHAINS_CELL_A * supercell.astype(float))),
        "Atoms:",
    ]
    return "\n".join(header + lines) + "\n"


LONG_WAVE_CELL_A = 5.0
LONG_WAVE_SITES = [("Ti", [0.5, 0.5, 0.5]), ("O", [0.0, 0.5, 0.5])]


def long_wave_config_text(*, supercell=(6, 6, 6), zone_amp=0.06, long_amp=0.15, sigma=0.08, seed=5) -> str:
    """Ti displaced by +-``zone_amp`` A along z in alternate c layers (order at
    q = (0, 0, 1/2)) and by ``long_amp`` cos(2 pi x / N1) along y (a long wave
    at q = (1/N1, 0, 0), stronger), with independent noise of ``sigma`` on
    every atom (the 2026-10-12 review's repro)."""
    rng = np.random.default_rng(seed)
    supercell = np.asarray(supercell, dtype=int)
    lines = []
    atom = 0
    for ix in range(supercell[0]):
        for iy in range(supercell[1]):
            for iz in range(supercell[2]):
                for ref, (element, frac) in enumerate(LONG_WAVE_SITES, start=1):
                    shift = rng.normal(0.0, sigma, 3)
                    if element == "Ti":
                        shift[2] += zone_amp * (1 if iz % 2 == 0 else -1)
                        shift[1] += long_amp * np.cos(2 * np.pi * ix / supercell[0])
                    coord = np.mod((np.array(frac) + [ix, iy, iz] + shift / LONG_WAVE_CELL_A) / supercell, 1.0)
                    atom += 1
                    lines.append(
                        f"{atom:6d} {element:>2} [1] {coord[0]:.12f} {coord[1]:.12f} {coord[2]:.12f}"
                        f" {ref:4d} {ix} {iy} {iz}"
                    )
    header = [
        "(Version 6f format configuration file)",
        f"Number of atoms: {atom}",
        f"Supercell dimensions: {supercell[0]} {supercell[1]} {supercell[2]}",
        "Lattice vectors (Ang):",
        *(" ".join(f"{value:.6f}" for value in row) for row in np.diag(LONG_WAVE_CELL_A * supercell.astype(float))),
        "Atoms:",
    ]
    return "\n".join(header + lines) + "\n"


def with_vacancies(text: str, element: str, fraction: float, *, seed: int = 0) -> str:
    """The configuration with about ``fraction`` of ``element``'s atom lines
    dropped at random (the 2026-10-12 review's repro of missing atoms)."""
    rng = np.random.default_rng(seed)
    kept = []
    for line in text.splitlines():
        parts = line.split()
        if len(parts) == 10 and parts[1] == element and rng.random() < fraction:
            continue
        kept.append(line)
    return "\n".join(kept) + "\n"


TIE_SITES = [
    ("Mo", [0.1, 0.2, 0.2]), ("Mo", [0.3, 0.2, 0.2]), ("Mo", [0.2, 0.37, 0.2]),  # a triangle
    ("Mo", [0.4, 0.7, 0.7]), ("Mo", [0.6, 0.7, 0.7]),  # a dimer
]


def tie_config_text(*, supercell=(4, 4, 4), sigma=0.03, seed=3) -> str:
    """One Mo3 triangle and one Mo2 dimer per 10 A cell (bonds ~2.0 A), so
    the two kinds hold as many clusters (the 2026-10-12 review's repro)."""
    rng = np.random.default_rng(seed)
    supercell = np.asarray(supercell, dtype=int)
    lines = []
    atom = 0
    for ix in range(supercell[0]):
        for iy in range(supercell[1]):
            for iz in range(supercell[2]):
                for ref, (element, frac) in enumerate(TIE_SITES, start=1):
                    shift = rng.normal(0.0, sigma, 3) / CHAINS_CELL_A
                    coord = np.mod((np.array(frac) + [ix, iy, iz] + shift) / supercell, 1.0)
                    atom += 1
                    lines.append(
                        f"{atom:6d} {element:>2} [1] {coord[0]:.12f} {coord[1]:.12f} {coord[2]:.12f}"
                        f" {ref:4d} {ix} {iy} {iz}"
                    )
    header = [
        "(Version 6f format configuration file)",
        f"Number of atoms: {atom}",
        f"Supercell dimensions: {supercell[0]} {supercell[1]} {supercell[2]}",
        "Lattice vectors (Ang):",
        *(" ".join(f"{value:.6f}" for value in row) for row in np.diag(CHAINS_CELL_A * supercell.astype(float))),
        "Atoms:",
    ]
    return "\n".join(header + lines) + "\n"


def _rmc6f(lines: list[str], supercell, cell_a: float) -> str:
    """An ``.rmc6f`` text: the header for a cubic ``cell_a`` cell, then the atom lines."""
    supercell = np.asarray(supercell, dtype=int)
    header = [
        "(Version 6f format configuration file)",
        f"Number of atoms: {len(lines)}",
        f"Supercell dimensions: {supercell[0]} {supercell[1]} {supercell[2]}",
        "Lattice vectors (Ang):",
        *(" ".join(f"{value:.6f}" for value in row) for row in np.diag(cell_a * supercell.astype(float))),
        "Atoms:",
    ]
    return "\n".join(header + lines) + "\n"


def _atom_line(atom: int, element: str, coord, ref: int, cell) -> str:
    return (f"{atom:6d} {element:>2} [1] {coord[0]:.12f} {coord[1]:.12f} {coord[2]:.12f}"
            f" {ref:4d} {cell[0]} {cell[1]} {cell[2]}")


OCTAHEDRON_CELL_A = 8.0
OCTAHEDRON_SHORT_A = 1.93
OCTAHEDRON_LONG_A = 2.29
# The F6 octahedron around a Cu at the cell centre, F along +x, -x, +y, -y, +z, -z.
_OCTAHEDRON_AXES = [(0, 1.0), (0, -1.0), (1, 1.0), (1, -1.0), (2, 1.0), (2, -1.0)]


def octahedra_config_text(*, supercell=(6, 6, 6), sigma=0.05, seed=17) -> str:
    """Isolated CuF6 octahedra, each elongated (Jahn-Teller) along an axis
    picked at random per octahedron: its two F on that axis at
    ``OCTAHEDRON_LONG_A``, the four others at ``OCTAHEDRON_SHORT_A`` from the
    Cu, plus independent Gaussian noise of ``sigma`` on every atom. Each F
    site's cloud is split along its bond (+2/3 or -1/3 of the difference, a
    third of the copies out): PC1 excess kurtosis near -1.3, so every F site is
    split; the average octahedron is regular (F at the mean distance)."""
    rng = np.random.default_rng(seed)
    supercell = np.asarray(supercell, dtype=int)
    mean = (4 * OCTAHEDRON_SHORT_A + 2 * OCTAHEDRON_LONG_A) / 6.0
    lines = []
    for ix in range(supercell[0]):
        for iy in range(supercell[1]):
            for iz in range(supercell[2]):
                cell = np.array([ix, iy, iz])
                long_axis = int(rng.integers(3))
                atoms = [("Cu", np.zeros(3), 1)]
                for ref, (axis, sign) in enumerate(_OCTAHEDRON_AXES, start=2):
                    distance = OCTAHEDRON_LONG_A if axis == long_axis else OCTAHEDRON_SHORT_A
                    position = np.zeros(3)
                    position[axis] = sign * distance
                    atoms.append(("F", position, ref))
                for element, position, ref in atoms:
                    shift = rng.normal(0.0, sigma, size=3)
                    frac = 0.5 + (position + shift) / OCTAHEDRON_CELL_A
                    coord = np.mod((frac + cell) / supercell, 1.0)
                    lines.append(_atom_line(len(lines) + 1, element, coord, ref, cell))
    assert abs(mean - 2.05) < 0.01  # the average F distance the window is set around
    return _rmc6f(lines, supercell, OCTAHEDRON_CELL_A)


DIMER_CELL_A = 6.0
DIMER_SITES = [("V", np.array([0.3, 0.5, 0.5])), ("V", np.array([0.3 + 2.25 / 6.0, 0.5, 0.5])), ("O", np.array([0.8, 0.0, 0.0]))]


def rigid_dimer_config_text(*, supercell=(4, 4, 4), sigma=0.08, own=0.01, seed=23) -> str:
    """V2 dimers (bond 2.25 A along x, away from the cell edge) that move as
    one body: both atoms share a random shift (sd ``sigma``) plus ``own`` A of
    their own; an O with independent noise. The dimers' size fluctuates far
    less than independent atoms make it."""
    rng = np.random.default_rng(seed)
    supercell = np.asarray(supercell, dtype=int)
    lines = []
    for ix in range(supercell[0]):
        for iy in range(supercell[1]):
            for iz in range(supercell[2]):
                cell = np.array([ix, iy, iz])
                common = rng.normal(0.0, sigma, size=3)
                for ref, (element, frac) in enumerate(DIMER_SITES, start=1):
                    shift = common + rng.normal(0.0, own, size=3) if element == "V" else rng.normal(0.0, sigma, size=3)
                    coord = np.mod((frac + cell + shift / DIMER_CELL_A) / supercell, 1.0)
                    lines.append(_atom_line(len(lines) + 1, element, coord, ref, cell))
    return _rmc6f(lines, supercell, DIMER_CELL_A)


def crossed_pairs_config_text() -> str:
    """V2 pairs along x, y and [2 1 0] with little noise: each shuffle finds the
    same 2/3 of them along <100>, a share whose mean does not round to itself."""
    rng = np.random.default_rng(31)
    bonds = [(0.2, 0.0, 0.0), (0.0, 0.2, 0.0), (0.18, 0.09, 0.0)]
    sites = [np.array([0.2, 0.2, 0.15 + 0.35 * k]) + end for k, bond in enumerate(bonds) for end in (np.zeros(3), bond)]
    lines = []
    for cell in np.ndindex(3, 3, 3):
        for ref, frac in enumerate(sites, start=1):
            lines.append(_atom_line(len(lines) + 1, "V", (frac + cell + rng.normal(0.0, 0.002, 3)) / 3, ref, cell))
    return _rmc6f(lines, (3, 3, 3), 10.0)


#: A monoclinic cell (beta = 105 degrees between a and c, Angstrom rows a, b, c):
#: a direct-lattice direction [u v w] here is not the Cartesian vector with
#: those components ([1 0 1] is 14 degrees from (1, 0, 1)), so a polarisation's
#: [u v w] is tested as a crystal direction.
POLARISED_CELL = np.array([
    [4.0, 0.0, 0.0],
    [0.0, 4.4, 0.0],
    [4.8 * np.cos(np.radians(105.0)), 0.0, 4.8 * np.sin(np.radians(105.0))],
])
POLARISED_SITES = [("Zr", np.array([0.25, 0.5, 0.5])), ("Zr", np.array([0.75, 0.5, 0.5])), ("S", np.array([0.0, 0.0, 0.0]))]


def polarised_direction(uvw) -> np.ndarray:
    """The Cartesian unit vector of the direct-lattice direction ``uvw`` in POLARISED_CELL."""
    vector = POLARISED_CELL.T @ np.asarray(uvw, dtype=float)
    return vector / np.linalg.norm(vector)


def polarised_config_text(*, supercell=(8, 4, 4), uvw=(1, 0, 1), flags=(1, 0, 0), amp=0.1, sigma=0.06, seed=29) -> str:
    """Both Zr sites displaced by ``amp`` A along the direct-lattice direction
    ``uvw`` (the Cartesian u a + v b + w c, normalised), with the sign
    alternating along every axis ``flags`` marks -- order at q = flags / 2 --
    and the second site in antiphase with the first; independent Gaussian
    noise of ``sigma`` A on every atom, in the monoclinic POLARISED_CELL. The
    mode's polarisation is ``uvw`` (plan item 4.3's known answer)."""
    rng = np.random.default_rng(seed)
    supercell = np.asarray(supercell, dtype=int)
    planted = amp * polarised_direction(uvw)
    lines = []
    for ix in range(supercell[0]):
        for iy in range(supercell[1]):
            for iz in range(supercell[2]):
                cell = np.array([ix, iy, iz])
                sign = (-1) ** int(sum(int(flag) * int(index) for flag, index in zip(flags, cell)))
                for ref, (element, frac) in enumerate(POLARISED_SITES, start=1):
                    shift = rng.normal(0.0, sigma, size=3)
                    if element == "Zr":
                        shift = shift + (sign if ref == 1 else -sign) * planted
                    # Cartesian r = M^T f: the fractional shift solves M^T f = shift.
                    coord = np.mod((frac + cell + np.linalg.solve(POLARISED_CELL.T, shift)) / supercell, 1.0)
                    lines.append(_atom_line(len(lines) + 1, element, coord, ref, cell))
    header = [
        "(Version 6f format configuration file)",
        f"Number of atoms: {len(lines)}",
        f"Supercell dimensions: {supercell[0]} {supercell[1]} {supercell[2]}",
        "Lattice vectors (Ang):",
        *(" ".join(f"{value:.6f}" for value in row) for row in POLARISED_CELL * supercell[:, None]),
        "Atoms:",
    ]
    return "\n".join(header + lines) + "\n"


WAVE_CELL_A = 4.0
WAVE_SITES = [("Ti", np.array([0.5, 0.5, 0.5])), ("O", np.array([0.5, 0.5, 0.0]))]


def wave_config_text(*, supercell=(8, 4, 4), order_amp=0.1, order_q=0.375, long_amp=0.0, long_q=0.125,
                     sigma=0.06, seed=11) -> str:
    """Ti displaced along z by ``order_amp`` cos(2 pi ``order_q`` n_a) -- order at
    a general wavevector (``order_q``, 0, 0), neither a zone-boundary point nor a
    long wave -- and, with ``long_amp``, along y by a long wave at
    (``long_q``, 0, 0); independent noise of ``sigma`` on every atom."""
    rng = np.random.default_rng(seed)
    supercell = np.asarray(supercell, dtype=int)
    lines = []
    for ix in range(supercell[0]):
        for iy in range(supercell[1]):
            for iz in range(supercell[2]):
                cell = np.array([ix, iy, iz])
                for ref, (element, frac) in enumerate(WAVE_SITES, start=1):
                    shift = rng.normal(0.0, sigma, size=3)
                    if element == "Ti":
                        shift[2] += order_amp * np.cos(2 * np.pi * order_q * ix)
                        shift[1] += long_amp * np.cos(2 * np.pi * long_q * ix)
                    coord = np.mod((frac + cell + shift / WAVE_CELL_A) / supercell, 1.0)
                    lines.append(_atom_line(len(lines) + 1, element, coord, ref, cell))
    return _rmc6f(lines, supercell, WAVE_CELL_A)


def shared_config_text(case, *, seed=5, joint=100, bridge="Zr", shifted=False, groups=()):
    """Noisy Mo boxes. The independent axes of each cell are in Angstroms."""
    rng = np.random.default_rng(seed)
    shape, unit = (5, 5, 5), [10., 10., 10.]
    points = [[3., 5., 5.], [5.4, 5., 5.]]
    if case == "pushed":
        shape, joint = (5, 5, 10), 125
    elif case == "separate":
        shape, unit[1] = (3, 3, 3), 12.
        points = [[x, y, 5.] for y in (2., 6., 10.) for x in (3., 5.4)]
    elif case in ("chain", "short", "network", "partial", "missing"):
        shape = (2 if case == "short" else 10, 5, 5)
        unit[0] = 7.2
        points = [[1., 5., 5.], [3.4, 5., 5.], [5.8, 5., 5.], [3., 1., 1.]]
    elif case in ("third", "noisy", "noisy-pairs"):
        shape = {"third": (6, 6, 6), "noisy": (4, 5, 8), "noisy-pairs": (3, 6, 9)}[case]
        points.append([7.8, 5., 5.])
    elif case in ("tetrahedron", "fixed"):
        points = 5 + _VERTICES * 2.4 / np.sqrt(8)
    elif case == "ends":
        shape, unit[0] = (4, 5, 8), 12.
        points += [[.6, 5., 5.], [7.8, 5., 5.]]
    elif case == "unique":
        shape = (3, 3, 4)
        points += [[.6, 5., 5.], [3., 2.6, 5.], [3., 7.4, 5.], [3., 5., 2.6], [3., 5., 7.4]]
    names = np.full((np.prod(shape), len(points)), "Mo", dtype=object)
    positions = points + rng.normal(0, .03, (*names.shape, 3))
    order = rng.permutation(len(names))
    if case == "separate":
        names[order[joint:], 1::2] = "Zr"
    elif case in ("pairs", "pushed"):
        names[order[joint:], 1] = "Zr"
        if case == "pushed":
            positions[order[joint:], 0, 0] -= .3
    elif case in ("chain", "short", "network", "partial", "missing"):
        names[:, 3] = "Ni"
        if bridge != "Mo":
            names[0, 3] = "Mo" if case == "missing" else "Zr"
        for start in range(25, len(names), 50):
            names[start:start + 25, 2] = bridge
        if case == "partial":
            names[:, 2] = "Zr"
            names[:, 2].reshape(10, 25)[:, :9] = "Mo"
        if case == "network":
            names[:, 2] = "Mo"
            names[:joint, 2] = "Zr"
    elif case == "third":
        names[order[26:], 2] = "Zr"
    elif case == "tetrahedron":
        names[order[1:], np.arange(124) % 4] = "Zr"
    elif case == "fixed":
        names[:, 3] = bridge
    elif case in ("noisy", "noisy-pairs"):
        # Two third-site Mo establish the bond. All other cells contain dimers.
        names[order[2:], 2] = ""
        noisy = order[2:18]
        names[noisy, 2] = "Zr"
        positions[noisy, :2] += 7 * (positions[noisy, :2] - points[:2])
    elif case == "ends":
        names[order[:75], 2:] = ["Ni", "Zr"]
        names[order[75:150], 2:] = ["Zr", "Ni"]
        positions[order[75:150], :2, 0] += [-.05, .05]
    elif case == "unique":
        from itertools import permutations
        names[:28, 2:] = sorted(set(permutations(["Ni", "Ni", "Zr", "Zr", "Va"])))[:28]
        start = 0
        for count in groups:
            names[start:start + count, 2:] = names[start, 2:]
            start += count
        if groups:
            positions[start:28, 1, 0] += .3  # lengthen only the unexchangeable pairs
    lines = []
    for cell, occupants, xyz in zip(np.ndindex(shape), names, positions):
        index = (np.array(cell) + int(shifted)) % shape
        for ref, (name, pos) in enumerate(zip(occupants, xyz), 1):
            if name:
                coords = ((pos / unit + index) / shape) % 1
                site = 100 - ref if shifted else ref
                lines.append(f"{name} [1] " + " ".join(f"{x:.12f}" for x in coords)
                             + f" {site} " + " ".join(map(str, index)))
    if shifted:
        rng.shuffle(lines)
    return "\n".join([
        "(Version 6f format configuration file)", f"Number of atoms: {len(lines)}",
        "Supercell dimensions: " + " ".join(map(str, shape)), "Lattice vectors (Ang):",
        *(" ".join(map(str, row)) for row in np.diag(np.multiply(shape, unit))), "Atoms:",
        *(f"{i} {line}" for i, line in enumerate(lines, 1)), "",
    ])


def alloy_config_text(size, fraction, strays=(), seed=42):
    """A random fcc box. Move selected Cu atoms while retaining their original cell labels."""
    rng = np.random.default_rng(seed)
    basis = np.array([[0, 0, 0], [0, 1, 1], [1, 0, 1], [1, 1, 0]]) / 2
    cells = np.repeat(list(np.ndindex((size,) * 3)), 4, axis=0)
    copper = rng.random(len(cells)) < fraction
    xyz = cells + np.tile(basis, (size**3, 1)) + rng.normal(0, .05, cells.shape) / 3.6
    if len(strays):
        xyz[np.flatnonzero(copper)[:len(strays)]] += np.asarray(strays) / 3.6
    lines = [_atom_line(i + 1, "Cu" if copper[i] else "Ni", pos, 1 + i % 4, cells[i])
             for i, pos in enumerate((xyz / size) % 1)]
    return _rmc6f(lines, np.full(3, size), 3.6)


def triangle_config_text(places, *, seed=0, breathing=0., longer=0., filling="foreign", shape=(6, 6, 6)):
    """Mo triangle with extra places 2.4 Å above and below its vertices."""
    rng = np.random.default_rng(seed)
    half = (2.4 + longer) / 2
    triangle = np.array([[-half, 0., 0.], [half, 0., 0.], [0., np.sqrt(2.4**2 - half**2), 0.]])
    triangle -= triangle.mean(axis=0)
    extra = np.vstack([triangle + [0, 0, z] for z in (2.4, -2.4)])[:places]
    points = 7 + np.vstack([triangle, extra])
    names = np.full((np.prod(shape), len(points)), "Mo", dtype=object)
    others = ["Ni", "Ti", "Zr"]
    names[:, 3:] = rng.choice(others + (["Mo"] if filling == "mixed" else []), size=names[:, 3:].shape)
    if filling == "foreign":
        names[:8, 3:] = "Mo"  # establish the bonds in separate cells
    if filling == "one-group":
        names[:, 3:] = "Zr"
        names[:8, 3:] = "Mo"
    xyz = points + rng.normal(0, .05, (*names.shape, 3))
    xyz[:, :3] += rng.normal(size=(len(names), 1, 1)) * breathing * triangle
    lines = []
    for cell, occupants, positions in zip(np.ndindex(shape), names, xyz):
        for ref, (name, position) in enumerate(zip(occupants, positions), 1):
            lines.append(_atom_line(len(lines) + 1, name, (position / 14 + cell) / shape, ref, cell))
    return _rmc6f(lines, shape, 14.)
