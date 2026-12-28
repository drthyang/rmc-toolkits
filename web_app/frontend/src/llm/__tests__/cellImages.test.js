// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { describe, expect, it } from 'vitest';
import { imageDistances } from '../context/cellImages';
import { nearestNeighborDistances, pairCorrelationsContext } from '../context/pairCorrelations';
import { AVERAGE_SHELL_REACH_A, averageStructureBonds } from '../context/shells';
import { buildRunTools } from '../copilot/runTools';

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

    // An orthorhombic lattice, its c axis chosen `m` cells of a further along.
    const shearedBy = (m) => {
        const place = (x, z) => [((x - m * 4 * (z / 6)) / 4) % 1, 0, z / 6];
        return structureOf([[4, 0, 0], [0, 5, 0], [4 * m, 0, 6]], [
            { el: 'Ti', frac: [0, 0, 0] }, { el: 'O', frac: place(0, 2) }, { el: 'O', frac: place(0, 4) }
        ]);
    };

    it('gives the same bonds however far the same lattice is sheared', () => {
        for (const m of [0, 1, 6, 45, 300]) {
            expect(averageStructureBonds(shearedBy(m), 'Ti', 'O')).toEqual([2]);
            expect(nearestNeighborDistances(shearedBy(m)).get('O-Ti')).toBeCloseTo(2, 8);
        }
    });

    it('raises no false disagreement in find_gr_peaks', async () => {
        const x = Array.from({ length: 800 }, (_, i) => i * 0.005);
        const density = 2 / 120;
        const y = x.map((r) => (r > 0
            ? (2 * Math.exp(-((r - 2) ** 2) / (2 * 0.05 ** 2))) / (0.05 * Math.sqrt(2 * Math.PI) * 4 * Math.PI * density * r * r) : 0));
        const structure = { ...shearedBy(6), elementCounts: { Ti: 1, O: 2 } };
        const run = { structure, plotFiles: [{ plotKind: 'pdf_partials', plotData: { series: [{ label: 'Ti-O', x, y }] } }] };
        const { data, checks } = await buildRunTools(run).find(({ name }) => name === 'find_gr_peaks').run({ pair: 'Ti-O' });
        expect(data.first_shell.average_structure_d_A).toEqual([2, 2]);
        expect(checks.filter(({ text }) => /average structure/.test(text))).toEqual([]);
    });

    it('leaves out a site without a position, and keeps the others', () => {
        const structure = shearedBy(6);
        structure.basis.unshift({ el: 'O', frac: [NaN, 0, 0] });
        expect(averageStructureBonds(structure, 'Ti', 'O')).toEqual([2]);
        expect(nearestNeighborDistances(structure).get('O-Ti')).toBeCloseTo(2, 8);
    });
});

describe('imageDistances', () => {
    const count = (cell, sites, reachA) => {
        let visited = 0;
        imageDistances(cell, sites).within([0, 0, 0], [0.5, 0.5, 0.5], reachA, () => { visited += 1; });
        return visited;
    };

    it('visits only the images near the reach', () => {
        // About 4/3 π r³ / V of them: 4 for r = 1 cell, 34 for 2.
        expect(count([[5, 0, 0], [0, 5, 0], [0, 0, 5]], 2, 5)).toBe(8);
        expect(count([[5, 0, 0], [0, 5, 0], [500, 0, 5]], 2, 5)).toBe(8);
    });

    it('stays quick with many sites, however the edges are chosen', () => {
        // Every edge sheared far along the others, 200 sites: a search from the
        // file's own edges would visit thousands of millions of images.
        const [a, b, c] = [[10, 0, 0], [0, 11, 0], [0, 0, 12]];
        const add = (p, q, n) => p.map((value, x) => value + n * q[x]);
        const b2 = add(b, a, 90);
        const c2 = add(c, b2, 70);
        const cell = [add(a, c2, 50), b2, c2];
        let visited = 0;
        const images = imageDistances(cell, 200);
        for (let n = 0; n < 200; n += 1) {
            let shortest = Infinity;
            const measure = (r) => { visited += 1; if (r < shortest) shortest = r; };
            const site = [(n * 0.618) % 1, (n * 0.414) % 1, (n * 0.732) % 1];
            images.near([0, 0, 0], site, measure);
            images.within([0, 0, 0], site, shortest, measure);
            expect(shortest).toBeLessThan(10 + 1e-6);
        }
        expect(visited).toBeLessThan(200 * 60);
    });

    it('searches a flat or nearly flat cell over the images nearby only', () => {
        for (const cell of [0, 1e-9, 1e-3].map((height) => [[10, 0, 0], [0, 10, 0], [10, 10, height]]).concat([[[0, 0, 0], [0, 10, 0], [0, 0, 10]]])) {
            const visited = count(cell, 200, 7);
            expect(visited).toBeGreaterThan(0);
            expect(visited).toBeLessThanOrEqual(27);
        }
    });
});
