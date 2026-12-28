// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { describe, expect, it } from 'vitest';
import { imageSpan } from '../context/cellImages';
import { nearestNeighborDistances, pairCorrelationsContext } from '../context/pairCorrelations';
import { AVERAGE_SHELL_REACH_A, averageStructureBonds } from '../context/shells';

// Cell rows (Å) from a, b, c and the angles (degrees), a along x and b in xy.
const cellOf = (a, b, c, alpha, beta, gamma) => {
    const [ca, cb, cg] = [alpha, beta, gamma].map((angle) => Math.cos((angle * Math.PI) / 180));
    const sg = Math.sqrt(1 - cg * cg);
    const cy = (ca - cb * cg) / sg;
    return [[a, 0, 0], [b * cg, b * sg, 0], [c * cb, c * cy, c * Math.sqrt(1 - cb * cb - cy * cy)]];
};

const structureOf = (cell, basis, supercell = [1, 1, 1]) => ({
    latticeVectors: cell.map((row, i) => row.map((value) => value * supercell[i])), supercell, basis
});

// Every distance of a pair up to `reach` cells either way, by plain search.
const everyDistance = ({ latticeVectors, supercell, basis }, a, b, reach) => {
    const cell = latticeVectors.map((row, i) => row.map((value) => value / supercell[i]));
    const found = [];
    for (const s of basis.filter(({ el }) => el === a)) for (const t of basis.filter(({ el }) => el === b)) {
        for (let i = -reach; i <= reach; i += 1) for (let j = -reach; j <= reach; j += 1) for (let k = -reach; k <= reach; k += 1) {
            const f = [t.frac[0] - s.frac[0] + i, t.frac[1] - s.frac[1] + j, t.frac[2] - s.frac[2] + k];
            const r = Math.hypot(...[0, 1, 2].map((x) => f[0] * cell[0][x] + f[1] * cell[1][x] + f[2] * cell[2][x]));
            if (r > 1e-3) found.push(r);
        }
    }
    return found.sort((x, y) => x - y);
};

describe('bonds of the average structure in an oblique cell', () => {
    // The nearest O lies two cells along a from the Ti.
    const oblique = structureOf(cellOf(2.5, 3, 10, 90, 155, 90), [{ el: 'Ti', frac: [0, 0, 0] }, { el: 'O', frac: [0.25, 0.5, 0.5] }], [6, 5, 2]);
    const [shortest] = everyDistance(oblique, 'Ti', 'O', 6);

    it('finds a bond two cells away, for the cross-check and for the context', () => {
        expect(shortest).toBeLessThan(everyDistance(oblique, 'Ti', 'O', 1)[0] - 0.1);
        expect(averageStructureBonds(oblique, 'Ti', 'O')[0]).toBeCloseTo(shortest, 4);
        expect(averageStructureBonds(oblique, 'O', 'Ti')).toEqual(averageStructureBonds(oblique, 'Ti', 'O'));
        expect(nearestNeighborDistances(oblique).get('O-Ti')).toBeCloseTo(shortest, 10);
    });

    it('gives the Copilot that bond', () => {
        const x = Array.from({ length: 300 }, (_, i) => i * 0.02);
        const y = x.map((r) => 6 * Math.exp(-((r - shortest) ** 2) / 0.02));
        const [pair] = pairCorrelationsContext(oblique, [{ plotKind: 'pdf_partials', plotData: { series: [{ label: 'Ti-O', x, y }] } }]);
        expect(pair.avg_structure_d_A).toBe(Number(shortest.toPrecision(3)));
    });

    it('agrees with a plain search over many cells in random cells, sheared ones too', () => {
        // A fixed random sequence (mulberry32).
        let state = 20261228;
        const random = () => {
            state = (state + 0x6D2B79F5) | 0;
            let t = Math.imul(state ^ (state >>> 15), 1 | state);
            t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
            return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
        };
        let wider = 0;
        for (let round = 0; round < 60; round += 1) {
            const [a, b, c] = [0, 1, 2].map(() => 3 + 5 * random());
            // A compact cell, then the same lattice with c sheared by whole cells.
            const cell = cellOf(a, b, c, 80 + 20 * random(), 80 + 20 * random(), 80 + 20 * random());
            const [m, n] = [0, 1].map(() => Math.round(4 * random() - 2));
            const sheared = [cell[0], cell[1], cell[2].map((value, x) => value + m * cell[0][x] + n * cell[1][x])];
            const basis = ['Ti', 'O', 'O'].map((el) => ({ el, frac: [random(), random(), random()] }));
            const structure = structureOf(sheared, basis);
            for (const [from, to] of [['Ti', 'O'], ['O', 'O'], ['Ti', 'Ti']]) {
                const all = everyDistance(structure, from, to, 6);
                const shell = [...new Set(all.filter((r) => r <= all[0] + AVERAGE_SHELL_REACH_A + 1e-9).map((r) => Math.round(r * 1e4) / 1e4))];
                expect(averageStructureBonds(structure, from, to)).toEqual(shell);
                expect(nearestNeighborDistances(structure).get([from, to].sort().join('-'))).toBeCloseTo(all[0], 10);
                if (everyDistance(structure, from, to, 1)[0] > all[0] + 1e-6) wider += 1;
            }
        }
        expect(wider).toBeGreaterThan(5);
    });
});

describe('imageSpan', () => {
    it('stays at one cell either way in a compact cell and goes further in a thin one', () => {
        expect(imageSpan([[10, 0, 0], [0, 10, 0], [0, 0, 10]], 3, [0.5, 0.5, 0.5])).toEqual([1, 1, 1]);
        expect(imageSpan([[10, 0, 0], [0, 2, 0], [0, 0, 10]], 3, [0, 0.5, 0])).toEqual([1, 2, 1]);
    });

    it('stays at one cell for a flat cell, and is limited for a nearly flat one', () => {
        expect(imageSpan([[1, 0, 0], [2, 0, 0], [0, 0, 1]], 3)).toEqual([1, 1, 1]);
        expect(imageSpan([[1, 0, 0], [1, 1e-9, 0], [0, 0, 5]], 3)).toEqual([20, 20, 1]);
        expect(imageSpan([[10, 0, 0], [0, 10, 0], [0, 0, 10]], Infinity)).toEqual([1, 1, 1]);
    });
});
