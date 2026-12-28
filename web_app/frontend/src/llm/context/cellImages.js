// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// Distances between two sites of the average structure over the periodic
// images. One cell either way holds the shortest only while the cell is not
// too oblique: in a strongly sheared cell (a = 2.5, c = 10 Å, β = 155°) the
// nearest partner can lie two cells away, in a more sheared one further. So
// the images one cell either way come first, and then those they leave out:
// the lattice is given its short edges, which change none of its images, and
// is searched as far as a distance asks for.

// Coincident sites (a duplicated basis entry) and a site itself are no pair:
// up to 0.001 Å, with a hair for rounding.
const COINCIDENT_A = 1e-3 + 1e-9;
// No crystal's lattice has a shorter edge (Å). A cell that has one, as every
// flat cell does once its edges are short, is a fault of the file: only the
// images one cell either way are taken.
const SHORTEST_EDGE_A = 1;
// Rows and images a search visits freely, and how many beyond that all the
// searches of one structure may visit together. A crystal asks for a few to
// some hundred a search; a cell thousands of times longer than wide would ask
// for them without end. Past the allowance the farther images are left out.
const FREE_STEPS = 20;
const FURTHER_STEPS = 1e7;
// A position farther out than this (cells) is no place in the cell.
const MAX_POSITION = 1e9;
// Slack of an image range (cells) against rounding at its ends.
const RANGE_SLACK = 1e-9;
/** Two sums over one distance differ by less than this (Å). */
export const SAME_DISTANCE_A = 1e-10;

const dot = (u, v) => u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
const minus = (u, v, factor) => u.map((value, x) => value - factor * v[x]);

// The short edges of the lattice of `cell`, shortest first: whole multiples of
// a shorter edge are taken off a longer one while that shortens it, then the
// two shorter ones together off the longest. `place` writes a fractional
// position in them. Both keep the order of a, b, c; `order` lists the edges by
// length.
const shortEdges = (cell) => {
    const edges = cell.map((edge) => [...edge]);
    const steps = [];
    const take = (long, short, factor) => {
        edges[long] = minus(edges[long], edges[short], factor);
        steps.push([long, short, factor]);
    };
    const byLength = () => [0, 1, 2].sort((i, j) => dot(edges[i], edges[i]) - dot(edges[j], edges[j]));
    // One pass over the edges; true when it shortened one.
    const shorten = () => {
        const [i, j, k] = byLength();
        for (const [long, short] of [[j, i], [k, i], [k, j]]) {
            const ratio = dot(edges[long], edges[short]) / dot(edges[short], edges[short]);
            // Exactly half (a hexagonal cell) shortens nothing.
            if (Math.abs(ratio) > 0.5 + 1e-6) {
                take(long, short, Math.round(ratio));
                return true;
            }
        }
        for (const [m, n] of [[1, 1], [1, -1], [-1, 1], [-1, -1]]) {
            const shorter = minus(minus(edges[k], edges[i], m), edges[j], n);
            if (dot(shorter, shorter) < dot(edges[k], edges[k]) * (1 - 1e-6)) {
                take(k, i, m);
                take(k, j, n);
                return true;
            }
        }
        return false;
    };
    // Some ten passes do; the limit is for edges beyond a number's precision.
    for (let pass = 0; pass < 200 && shorten();) pass += 1;
    const place = (frac) => {
        if (!steps.length) return frac;
        const f = [...frac];
        steps.forEach(([long, short, factor]) => { f[short] += factor * f[long]; });
        return f;
    };
    return { edges, place, order: byLength() };
};

// visit(i, j, k) of the distance (Å) from s to t's image i, j, k cells away.
const distanceTo = ([a, b, c], s, t, visit) => (i, j, k) => {
    const f0 = t[0] + i - s[0];
    const f1 = t[1] + j - s[1];
    const f2 = t[2] + k - s[2];
    const x = f0 * a[0] + f1 * b[0] + f2 * c[0];
    const y = f0 * a[1] + f1 * b[1] + f2 * c[1];
    const z = f0 * a[2] + f1 * b[2] + f2 * c[2];
    const r = Math.sqrt(x * x + y * y + z * z);
    if (r > COINCIDENT_A) visit(r);
};

/**
 * The searches over the periodic images of the lattice with the rows `cell`
 * (Å); s and t are fractional positions, distances are in Å.
 *   near(s, t, visit)           the 27 images one cell either way
 *   shorter(s, t, limit)        the shortest distance of all images where it is
 *                               below `limit`, otherwise `limit`
 *   within(s, t, reach, visit)  every image up to `reach`, those of `near`
 *                               among them, one just beyond perhaps too
 * `shorter` and `within` add nothing for a cell no crystal has.
 */
export const imageDistances = (cell) => {
    const near = (s, t, visit) => {
        const at = distanceTo(cell, s, t, visit);
        for (let i = -1; i <= 1; i += 1) for (let j = -1; j <= 1; j += 1) for (let k = -1; k <= 1; k += 1) at(i, j, k);
    };
    const { edges, place, order } = shortEdges(cell);
    const [short, middle, long] = order;
    const [a, b, c] = order.map((x) => edges[x]);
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
    if (!(row >= SHORTEST_EDGE_A)) return { near, shorter: (s, t, limit) => limit, within: () => {} };

    // The images along the short edges, their distances without the trace that a
    // sum over a sheared cell leaves and that would tip a later rounding.
    const along = (s, t, visit) => distanceTo([a, b, c], s, t, (r) => visit(Math.round(r * 1e11) / 1e11));
    const placed = (frac) => {
        const f = place(frac);
        return [f[short], f[middle], f[long]];
    };
    const range = (centre, spacing, reach) => [
        Math.ceil(-centre - reach / spacing - RANGE_SLACK), Math.floor(-centre + reach / spacing + RANGE_SLACK)
    ];
    // About how many images a search of this reach visits.
    const visits = (reach) => (2 * reach / row + 1) * (2 * reach / rows + 1) * (2 * reach / layers + 1);
    let further = FURTHER_STEPS;
    // Layer by layer and row by row, only as far as each can come within reach.
    const search = (s, t, reachA, visit) => {
        const at = along(s, t, visit);
        const [d0, d1, d2] = [0, 1, 2].map((x) => t[x] - s[x]);
        if (!(Math.max(Math.abs(d0), Math.abs(d1), Math.abs(d2)) < MAX_POSITION)) return;
        // The slack also on the reach: an image right at it lies in a row it just touches.
        const reach = reachA + 1e-6;
        let steps = 0;
        // Counts a step; true when it is one too many.
        const spent = () => {
            steps += 1;
            if (steps <= FREE_STEPS) return false;
            further -= 1;
            return further < 0;
        };
        const [k0, k1] = range(d2, layers, reach);
        for (let k = k0; k <= k1; k += 1) {
            if (spent()) return;
            const f2 = d2 + k;
            const inLayer = Math.sqrt(Math.max(0, reach * reach - (f2 * layers) ** 2));
            const [j0, j1] = range(d1 + f2 * cb, rows, inLayer);
            for (let j = j0; j <= j1; j += 1) {
                if (spent()) return;
                const f1 = d1 + j;
                const inRow = Math.sqrt(Math.max(0, inLayer * inLayer - ((f1 + f2 * cb) * rows) ** 2));
                const [i0, i1] = range(d0 + f1 * ba + f2 * ca, row, inRow);
                for (let i = i0; i <= i1; i += 1) {
                    if (spent()) return;
                    at(i, j, k);
                }
            }
        }
    };
    const within = (s, t, reach, visit) => search(placed(s), placed(t), reach, visit);
    const shorter = (from, to, limit) => {
        const [s, t] = [placed(from), placed(to)];
        let shortest = limit;
        const measure = (r) => { if (r < shortest - SAME_DISTANCE_A) shortest = r; };
        // In a sheared cell, or for a position cells away, the images `near`
        // visits can all be far: where a search that far would visit more than
        // the 27 images around t's nearest, those come first and bring it down.
        if (visits(limit) > 27) {
            const [i, j, k] = [0, 1, 2].map((x) => Math.round(s[x] - t[x]));
            const at = along(s, t, measure);
            for (let di = -1; di <= 1; di += 1) for (let dj = -1; dj <= 1; dj += 1) for (let dk = -1; dk <= 1; dk += 1) at(i + di, j + dj, k + dk);
        }
        search(s, t, shortest, measure);
        return shortest;
    };
    return { near, shorter, within };
};
