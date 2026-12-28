// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// How many neighbouring cells a distance search between the average
// structure's sites has to look through. One cell either way holds every short
// distance only while the cell is not too oblique: in a strongly sheared cell
// (a = 2.5, c = 10 Å, β = 155°) the nearest partner can lie two cells away.

// A cell so thin that more would be needed holds no real structure; the limit
// keeps a faulty file from stopping the page.
const MAX_SPAN = 20;

const cross = (u, v) => [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];

/**
 * The perpendicular width (Å) of the cell (rows, Å) along each of its axes:
 * volume over the area of the face the other two span. Null for a flat cell.
 */
const cellWidths = (cell) => {
    const [a, b, c] = cell;
    const faces = [cross(b, c), cross(c, a), cross(a, b)];
    const volume = Math.abs(a[0] * faces[0][0] + a[1] * faces[0][1] + a[2] * faces[0][2]);
    const widths = faces.map((face) => volume / Math.hypot(...face));
    return widths.every((width) => width > 0 && Number.isFinite(width)) ? widths : null;
};

/**
 * The cells to search along each axis, [n_a, n_b, n_c] (images -n…n, at least
 * one), so that no pair of sites closer than `reachA` is missed. `offset` is
 * the largest |fractional difference| of the pairs along each axis: a site n
 * cells and `offset` away is at least (n - offset) widths off.
 */
export const imageSpan = (cell, reachA, offset = [1, 1, 1]) => {
    const widths = cellWidths(cell);
    if (!widths || !Number.isFinite(reachA)) return [1, 1, 1];
    return widths.map((width, axis) => Math.min(Math.max(1, Math.floor(reachA / width + offset[axis] + 1e-9)), MAX_SPAN));
};

/** Whether a span asks for more than the one cell either way. */
export const isWide = (span) => span.some((n) => n > 1);
