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
        expect(nearestNeighborDistances(oblique).get('O-Ti')).toBeCloseTo(shortest, 8);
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
                expect(nearestNeighborDistances(structure).get([from, to].sort().join('-'))).toBeCloseTo(all[0], 8);
                if (everyDistance(structure, from, to, 1)[0] > all[0] + 1e-6) wider += 1;
            }
        }
        expect(wider).toBeGreaterThan(5);
    });

    it('finds every bond of the shell in a tilted cell with two short edges, left-handed too', () => {
        for (const [alpha, beta, gamma] of [[70, 110, 75], [100, 65, 105], [80, 80, 65], [110, 95, 115]]) {
            for (const [y, z] of [[0.05, 0.3], [0.3, 0.4], [0.55, 0.45], [0.8, 0.5]]) for (const hand of [1, -1]) {
                const cell = cellOf(2.2, 2.4, 40, alpha, beta, gamma).map((edge) => [edge[0], edge[1], hand * edge[2]]);
                const structure = structureOf(cell, [{ el: 'Ti', frac: [0, 0, 0] }, { el: 'O', frac: [0.9, y, z] }]);
                const all = everyDistance(structure, 'Ti', 'O', 16);
                const shell = [...new Set(all.filter((r) => r <= all[0] + AVERAGE_SHELL_REACH_A + 1e-9).map((r) => Math.round(r * 1e4) / 1e4))];
                expect(averageStructureBonds(structure, 'Ti', 'O')).toEqual(shell);
            }
        }
    });

    it('rounds a length halfway between two the same way, however the lattice is written', () => {
        for (const [m, at] of [[0, 1.15], [1, 0.9], [7, -0.6]]) {
            // The O lies (1.875, 1, 0) Å from the Ti: 2.125 Å, to three digits 2.13.
            const half = structureOf([[7.5, 0, 0], [7.5 * m, 4, 0], [0, 0, 6]], [{ el: 'Ti', frac: [0.9, 0, 0] }, { el: 'O', frac: [at, 0.25, 0] }]);
            expect(Number(nearestNeighborDistances(half).get('O-Ti').toPrecision(3))).toBe(2.13);
            // Two equal bonds of 2.12495 Å are one.
            const pair = structureOf([[6.79984, 0, 0], [6.79984 * m, 5.09988, 0], [0, 0, 6]], [{ el: 'Ti', frac: [0.6, 0, 0] },
                ...[0.25, 0.75].map((y) => ({ el: 'O', frac: [0.6 + 0.25 - m * y, y, 0] }))]);
            expect(averageStructureBonds(pair, 'Ti', 'O')).toHaveLength(1);
        }
    });

    it('keeps a bond right at the reach', () => {
        expect(averageStructureBonds(structureOf([[2, 0, 0], [0, 2.5, 0], [0, 0, 4]], [{ el: 'Ti', frac: [0, 0, 0] }]), 'Ti', 'Ti')).toEqual([2, 2.5]);
    });

    it('lists the whole shell of a cell far longer than any crystal\'s', () => {
        const long = structureOf(cellOf(2.5, 2.5, 1500, 90, 90, 120), [{ el: 'Ti', frac: [0, 0, 0] }, { el: 'O', frac: [0.3, 0, 0.45] }]);
        const all = everyDistance(long, 'Ti', 'O', 16);
        const shell = [...new Set(all.filter((r) => r <= all[0] + AVERAGE_SHELL_REACH_A + 1e-9).map((r) => Math.round(r * 1e4) / 1e4))];
        expect(averageStructureBonds(long, 'Ti', 'O')).toEqual(shell);
    });

    it('still gives a flat cell the bonds nearby', () => {
        const flat = structureOf([[10, 0, 0], [0, 10, 0], [10, 10, 0]], [{ el: 'Ti', frac: [0, 0, 0] }, { el: 'O', frac: [0.5, 0, 0] }]);
        expect(averageStructureBonds(flat, 'Ti', 'O')).toEqual([5]);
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

    it('leaves out a site whose position is no number, and keeps the others', () => {
        for (const lost of [NaN, Infinity]) {
            const structure = shearedBy(6);
            structure.basis.unshift({ el: 'O', frac: [lost, 0, 0] });
            expect(averageStructureBonds(structure, 'Ti', 'O')).toEqual([2]);
            expect(nearestNeighborDistances(structure).get('O-Ti')).toBeCloseTo(2, 8);
        }
    });
});

describe('imageDistances', () => {
    // The shortest distance between two places, and how many images were visited for it.
    const search = (cell, s, t) => {
        const images = imageDistances(cell);
        let shortest = Infinity;
        let visited = 0;
        const measure = (r) => { visited += 1; if (r < shortest) shortest = r; };
        images.near(s, t, measure);
        images.within(s, t, shortest, measure);
        return { shortest, visited };
    };
    const add = (p, q, n) => p.map((value, x) => value + n * q[x]);

    it('visits few images, however the edges are chosen', () => {
        // Every edge sheared far along the others; a left-handed cell; long edges that nearly cancel.
        const [a, b, c] = [[10, 0, 0], [0, 11, 0], [0, 0, 12]];
        const b2 = add(b, a, 90);
        const c2 = add(c, b2, 70);
        const cancelling = [add(b, a, 5), add(add(c, a, -3), b, -7), null];
        cancelling[2] = a.map((value, x) => value - cancelling[0][x] - cancelling[1][x]);
        for (const cell of [[a, b, c], [add(a, c2, 50), b2, c2], [b, a, c], cancelling]) {
            for (let n = 0; n < 50; n += 1) {
                const { shortest, visited } = search(cell, [0, 0, 0], [(n * 0.618) % 1, (n * 0.414) % 1, (n * 0.732) % 1]);
                expect(shortest).toBeLessThan(10 + 1e-6);
                expect(visited).toBeLessThan(80);
            }
        }
    });

    it('looks along the short edges of a long, thin cell, whichever edge is the long one', () => {
        for (const [x, y, z] of [[0, 1, 2], [1, 2, 0], [2, 0, 1]]) {
            const cell = [0, 0, 0].map(() => [0, 0, 0]);
            cell[x][x] = 200;
            cell[y][y] = 2;
            cell[z][z] = 2;
            const site = [0, 0, 0];
            site[x] = 0.3;
            const { shortest, visited } = search(cell, [0, 0, 0], site);
            expect(shortest).toBeCloseTo(60, 10);
            expect(visited).toBeLessThan(80);
        }
    });

    it('ends for a flat cell, all its searches within one allowance', () => {
        const flat = [0, 1e-9, 1e-3].map((height) => [[10, 0, 0], [0, 10, 0], [10, 10, height]]);
        for (const cell of [...flat, [[0, 0, 0], [0, 10, 0], [0, 0, 10]], [[500, 0, 0], [0, 0.001, 0], [0, 0, 0.001]], [0, 1, 2].map(() => [NaN, NaN, NaN])]) {
            const images = imageDistances(cell);
            let visited = 0;
            for (let n = 0; n < 1000; n += 1) images.within([0, 0, 0], [0.5, n / 1000, 0.5], 250, () => { visited += 1; });
            expect(visited).toBeLessThan(1e7 + 1000 * 150);
        }
    });

    it('ends for a position that is no place in the cell', () => {
        const cube = [[5, 0, 0], [0, 5, 0], [0, 0, 5]];
        for (const place of [Infinity, -Infinity, 2 ** 60, NaN]) {
            for (const site of [[place, 0, 0], [0, place, 0], [0, 0, place]]) {
                expect(search(cube, [0, 0, 0], site).visited).toBeLessThan(80);
            }
        }
    });

    it('counts no distance of a site to itself or to a copy of it', () => {
        const cube = [[5, 0, 0], [0, 5, 0], [0, 0, 5]];
        expect(search(cube, [0.2, 0, 0], [0.2, 0, 0]).shortest).toBeCloseTo(5, 10);
        expect(search(cube, [0.2, 0, 0], [0.2001, 0, 0]).shortest).toBeCloseTo(4.9995, 10);
        expect(search(cube, [0.2, 0, 0], [0.20024, 0, 0]).shortest).toBeCloseTo(0.0012, 10);
        // Exactly 0.001 Å, over a sheared cell whose rounding adds a trace.
        for (const m of [0, 3, 17, 91]) {
            expect(search([[4, 0, 0], [4 * m, 4, 0], [0, 0, 4]], [0, 1, 0], [0.00025, 1, 0]).shortest).toBeCloseTo(3.999, 10);
        }
    });
});
