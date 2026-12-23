// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// Invented boxes with a known number of Ne around each Kr, for the Bond
// Geometry page's window warning. Every atom has a random (seeded) Gaussian
// displacement, and the partial g(r) is the box's own, counted here by brute
// force over the minimum images, never by the app's engine.

import { bondAngleSummary } from '../../workers/triplets';

/** Kr at the centre of an octahedron of 6 Ne, 2.00 Å away (cubic, 4 Å). */
export const OCTAHEDRA = { cell: [4, 4, 4], kr: [[0.5, 0.5, 0.5]], ne: [[0.5, 0.5, 0], [0.5, 0, 0.5], [0, 0.5, 0.5]] };
/** The same, drawn out along c: 4 Ne at 1.95 Å and 2 at 2.35 Å, an empty gap between them. */
export const LONG_OCTAHEDRA = { ...OCTAHEDRA, cell: [3.9, 3.9, 4.7] };
const about = ([x, y, z], arms) => arms.map(([dx, dy, dz]) => [x + dx / 8, y + dy / 8, z + dz / 8]);
const SIX = [[2, 0, 0], [-2, 0, 0], [0, 2, 0], [0, -2, 0], [0, 0, 2], [0, 0, -2]];
/** Two kinds of Kr, half each: one with 6 Ne and one with 3, all at 2.00 Å (cubic, 8 Å). */
export const TWO_KINDS = {
    cell: [8, 8, 8],
    kr: [[0.25, 0.25, 0.25], [0.75, 0.75, 0.75]],
    ne: [...about([0.25, 0.25, 0.25], SIX), ...about([0.75, 0.75, 0.75], SIX.filter((_, i) => i % 2 === 0))]
};

const AXES = [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]];
/** Kr 10 Å apart, one per list of `lengths` (Å, up to 6), each with a Ne at every length along its axes. */
export const centres = (...lists) => {
    const cell = [10 * lists.length, 10, 10];
    const kr = lists.map((_, k) => [(k + 0.5) / lists.length, 0.5, 0.5]);
    return {
        cell,
        kr,
        ne: lists.flatMap((lengths, k) => lengths.map((r, i) => AXES[i].map((step, axis) => kr[k][axis] + (step * r) / cell[axis])))
    };
};

const randomNormal = (seed) => {
    let state = seed;
    const next = () => {
        state = (state * 1664525 + 1013904223) >>> 0;
        return (state + 0.5) / 4294967296;
    };
    return () => Math.sqrt(-2 * Math.log(next())) * Math.cos(2 * Math.PI * next());
};

/**
 * A box of `n`³ cells: `structure` (what the page reads of the model),
 * `partials` (parsed PDFpartials data), `sites` (the element list),
 * `neighbours(lo, hi)` (Ne per Kr by brute force) and `triplets(params)` (the
 * engine's answer to a page request).
 */
export const cutShellBox = ({ cell, kr, ne }, { n = 4, sigma = 0.06, seed = 7 } = {}) => {
    const normal = randomNormal(seed);
    const size = cell.map((a) => a * n);
    const elements = [];
    const fractional = [];
    for (let i = 0; i < n ** 3; i += 1) {
        const at = [Math.floor(i / (n * n)), Math.floor(i / n) % n, i % n];
        [...kr.map((p) => ['Kr', p]), ...ne.map((p) => ['Ne', p])].forEach(([element, p]) => {
            elements.push(element);
            fractional.push(p.map((x, axis) => (at[axis] + x + (sigma * normal()) / cell[axis]) / n));
        });
    }
    const rows = (element) => fractional.filter((_, i) => elements[i] === element);
    const [krRows, neRows] = [rows('Kr'), rows('Ne')];
    const distances = krRows.flatMap((p) => neRows.map((q) => Math.hypot(...q.map((x, axis) => {
        const d = x - p[axis];
        return (d - Math.round(d)) * size[axis];
    }))));
    const step = 0.02;
    const counts = new Array(Math.floor(Math.min(...size) / 2 / step)).fill(0);
    distances.forEach((r) => { if (r < counts.length * step) counts[Math.floor(r / step)] += 1; });
    const x = counts.map((_, i) => (i + 0.5) * step);
    const density = neRows.length / (size[0] * size[1] * size[2]);
    const latticeVectors = size.map((a, axis) => [0, 1, 2].map((k) => (k === axis ? a : 0)));
    return {
        structure: { latticeVectors, elementCounts: { Kr: krRows.length, Ne: neRows.length }, supercell: [n, n, n] },
        partials: {
            series: [{ label: 'Kr-Ne', x, y: counts.map((count, i) => count / krRows.length / (4 * Math.PI * x[i] ** 2 * step * density)) }]
        },
        sites: {
            elements: ['Kr', 'Ne'],
            supercell: [n, n, n],
            sites: [
                { referenceNumber: 1, element: 'Kr', count: krRows.length, copiesPerCell: kr.length },
                { referenceNumber: 2, element: 'Ne', count: neRows.length, copiesPerCell: ne.length }
            ]
        },
        perCentre: krRows.map((_, i) => distances.slice(i * neRows.length, (i + 1) * neRows.length)),
        neighbours: (lo, hi) => distances.filter((r) => r >= lo && r <= hi).length / krRows.length,
        triplets: ({ end1, apex, end2, r12Min, r12Max, r23Min = r12Min, r23Max = r12Max, binWidth = 1 }) => bondAngleSummary(
            fractional, elements, latticeVectors,
            { triplet: [end1, apex, end2], bond12: [r12Min, r12Max], bond23: [r23Min, r23Max], binWidth }
        )
    };
};
