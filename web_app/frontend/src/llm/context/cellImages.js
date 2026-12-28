// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// Distances between two sites of the average structure over the periodic
// images. One cell either way holds the shortest only while the cell is not
// too oblique: in a strongly sheared cell (a = 2.5, c = 10 Å, β = 155°) the
// nearest partner can lie two cells away, in a more sheared one further. So
// the lattice is first given its short edges, which change none of its images,
// and then searched as far as a distance asks for.

// Coincident sites (a duplicated basis entry) and a site itself are no pair (Å).
const COINCIDENT_A = 1e-3;
// A cell with less volume per site (Å³) is no structure but a faulty file, and
// would hold images without end: only the 27 images about a site are searched.
const MIN_VOLUME_PER_SITE_A3 = 1;
// Slack of an image range (cells) against rounding at its ends.
const RANGE_SLACK = 1e-9;

const dot = (u, v) => u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
const minus = (u, v, factor) => u.map((value, x) => value - factor * v[x]);

// The short edges of the lattice of `cell`: whole multiples of a shorter edge
// are taken off a longer one while that shortens it. `place` writes a
// fractional position in them; a cell that has short edges is left as it is.
const shortEdges = (cell) => {
    const edges = cell.map((edge) => [...edge]);
    const steps = [];
    // A few rounds do; the limit is for edges beyond a number's precision.
    for (let changed = true, round = 0; changed && round < 100; round += 1) {
        changed = false;
        for (const [i, j] of [[0, 1], [0, 2], [1, 2]]) {
            const [long, short] = dot(edges[i], edges[i]) > dot(edges[j], edges[j]) ? [i, j] : [j, i];
            const ratio = dot(edges[long], edges[short]) / dot(edges[short], edges[short]);
            // Exactly half (a hexagonal cell) shortens nothing.
            if (Math.abs(ratio) > 0.5 + 1e-6) {
                const factor = Math.round(ratio);
                edges[long] = minus(edges[long], edges[short], factor);
                steps.push([long, short, factor]);
                changed = true;
            }
        }
    }
    const place = (frac) => {
        if (!steps.length) return frac;
        const f = [...frac];
        steps.forEach(([long, short, factor]) => { f[short] += factor * f[long]; });
        return f;
    };
    return { edges, place };
};

/**
 * The image distances in `cell` (rows a, b, c in Å) with `siteCount` sites:
 *   near(s, t, visit)           27 images of t about s, a first bound for the
 *                               shortest distance
 *   within(s, t, reachA, visit) every image of t up to reachA from s; an image
 *                               just beyond may be visited too
 * s and t are fractional positions; visit(r) gets each distance in Å.
 */
export const imageDistances = (cell, siteCount) => {
    const [u, v, w] = cell;
    const volume = Math.abs(u[0] * (v[1] * w[2] - v[2] * w[1]) + u[1] * (v[2] * w[0] - v[0] * w[2]) + u[2] * (v[0] * w[1] - v[1] * w[0]));
    const sound = volume >= MIN_VOLUME_PER_SITE_A3 * siteCount && Number.isFinite(volume);
    const { edges: [a, b, c], place } = sound ? shortEdges(cell) : { edges: cell, place: (frac) => frac };
    const distanceTo = (s, t, visit) => (i, j, k) => {
        const f0 = t[0] + i - s[0];
        const f1 = t[1] + j - s[1];
        const f2 = t[2] + k - s[2];
        const x = f0 * a[0] + f1 * b[0] + f2 * c[0];
        const y = f0 * a[1] + f1 * b[1] + f2 * c[1];
        const z = f0 * a[2] + f1 * b[2] + f2 * c[2];
        const r = Math.sqrt(x * x + y * y + z * z);
        if (r > COINCIDENT_A) visit(r);
    };
    const near = (from, to, visit) => {
        const [s, t] = [place(from), place(to)];
        const at = distanceTo(s, t, visit);
        const [i, j, k] = [0, 1, 2].map((x) => Math.round(s[x] - t[x]));
        for (let di = -1; di <= 1; di += 1) for (let dj = -1; dj <= 1; dj += 1) for (let dk = -1; dk <= 1; dk += 1) at(i + di, j + dj, k + dk);
    };
    if (!sound) return { near, within: (s, t, reachA, visit) => near(s, t, visit) };

    // The part of b across a, and of c across both: their lengths are the
    // spacings of the rows and of the layers of the lattice.
    const row = Math.sqrt(dot(a, a));
    const ba = dot(b, a) / dot(a, a);
    const across = minus(b, a, ba);
    const rows = Math.sqrt(dot(across, across));
    const cb = dot(c, across) / dot(across, across);
    const ca = dot(c, a) / dot(a, a);
    const above = minus(minus(c, a, ca), across, cb);
    const layers = Math.sqrt(dot(above, above));
    const range = (centre, spacing, reach) => [
        Math.ceil(-centre - reach / spacing - RANGE_SLACK), Math.floor(-centre + reach / spacing + RANGE_SLACK)
    ];
    // Layer by layer and row by row, only as far as each can come within reach.
    const within = (from, to, reachA, visit) => {
        const [s, t] = [place(from), place(to)];
        const at = distanceTo(s, t, visit);
        const [d0, d1, d2] = [t[0] - s[0], t[1] - s[1], t[2] - s[2]];
        // The slack also on the reach: an image right at it lies in a row it just touches.
        const reach = reachA + 1e-6;
        const [k0, k1] = range(d2, layers, reach);
        for (let k = k0; k <= k1; k += 1) {
            const f2 = d2 + k;
            const inLayer = Math.sqrt(Math.max(0, reach * reach - (f2 * layers) ** 2));
            const [j0, j1] = range(d1 + f2 * cb, rows, inLayer);
            for (let j = j0; j <= j1; j += 1) {
                const f1 = d1 + j;
                const inRow = Math.sqrt(Math.max(0, inLayer * inLayer - ((f1 + f2 * cb) * rows) ** 2));
                const [i0, i1] = range(d0 + f1 * ba + f2 * ca, row, inRow);
                for (let i = i0; i <= i1; i += 1) at(i, j, k);
            }
        }
    };
    return { near, within };
};
