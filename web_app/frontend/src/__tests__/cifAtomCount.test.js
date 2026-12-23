// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// The atoms a brick's CIF holds against the atoms the box holds. A file that loses or gains
// atoms, or whose operations are not a group, must not be written (averageStructure.js).
// Every written file is read back here by its own small CIF expander (text in, atoms out),
// so nothing is compared with the export's own bookkeeping. Equal counts do not prove a
// structure right; these tests are about the counts and the closure only.

import { describe, expect, it } from 'vitest';

import { structureFromRmc6f } from '../browserData.js';
import { exactGroup } from '../averageStructure.js';
import { brickCif } from '../symmetryCif.js';
import { toleranceLadder } from '../symmetryModel.js';
import { demoStructure } from './fixtures/symmetryStructures.js';

const near = (u, v, eps) => u.every((c, i) => Math.abs(c - v[i] - Math.round(c - v[i])) < eps);

// 'x+1/2, -y, z' → [{ row: [1, 0, 0], t: 0.5 }, …]
const readTriplet = (text) => text.split(',').map((part) => {
    const out = { row: [0, 0, 0], t: 0 };
    for (const [term] of part.replace(/\s/g, '').matchAll(/[+-]?[^+-]+/g)) {
        const [, sign, p, q, axis] = term.match(/^([+-]?)([\d.]*)(?:\/(\d+))?([xyz]?)$/);
        const value = (sign === '-' ? -1 : 1) * (p === '' ? 1 : Number(p)) / Number(q ?? 1);
        if (axis) out.row['xyz'.indexOf(axis)] += value; else out.t += value;
    }
    return out;
});
const apply = (op, x) => op.map(({ row, t }) => row[0] * x[0] + row[1] * x[1] + row[2] * x[2] + t);

/** Atoms per cell by element, cell volume and closure of the operations, from CIF text alone. */
function readBack(text) {
    const ops = [...text.matchAll(/^\s*\d+\s+'([^']+)'$/gm)].map((m) => readTriplet(m[1]));
    const lines = text.split('\n');
    const atoms = {};
    for (let i = lines.indexOf('_atom_site_adp_type') + 1; lines[i]?.trim(); i++) {
        const f = lines[i].trim().split(/\s+/);
        const images = [];
        for (const op of ops) {
            const y = apply(op, f.slice(4, 7).map(Number));
            if (!images.some((q) => near(q, y, 1e-5))) images.push(y);
        }
        atoms[f[1]] = (atoms[f[1]] || 0) + images.length * Number(f[7]);
    }
    // A generic point's images are carried onto each other by a group, and only by a group.
    const generic = ops.map((op) => apply(op, [0.1234567, 0.3141592, 0.7182818]));
    const closed = ops.every((op) => generic.every((y) => generic.some((q) => near(q, apply(op, y), 1e-4))));
    return { atoms, volume: Number(text.match(/^_cell_volume\s+(\S+)/m)[1]), closed };
}

/** Atoms per cell of the box, by element, in a cell `ratio` times its unit cell. */
const boxAtoms = (structure, ratio) => {
    const cells = structure.supercell.reduce((p, n) => p * n, 1);
    const out = {};
    for (const site of structure.basis) {
        for (const [el, n] of Object.entries(site.elementCounts)) out[el] = (out[el] || 0) + (n * ratio) / cells;
    }
    return out;
};

const exportAt = (structure, tol) => {
    const brick = toleranceLadder(structure).find((b) => tol >= b.from && tol < b.to);
    return { group: brick.spaceGroup, write: () => brickCif(structure, brick, { date: null }).text };
};

function expectSameAtoms(structure, text) {
    const file = readBack(text);
    const L = structure.latticeVectors;
    const cells = structure.supercell.reduce((p, n) => p * n, 1);
    const volume = Math.abs(L[0][0] * (L[1][1] * L[2][2] - L[1][2] * L[2][1]) - L[0][1] * (L[1][0] * L[2][2] - L[1][2] * L[2][0])
        + L[0][2] * (L[1][0] * L[2][1] - L[1][1] * L[2][0])) / cells;
    // The volume moves a little when the metric is averaged; the cell ratio is a simple number.
    const box = boxAtoms(structure, Math.round((12 * file.volume) / volume) / 12);
    expect(file.closed).toBe(true);
    expect(Object.keys(file.atoms).sort()).toEqual(Object.keys(box).sort());
    for (const el of Object.keys(box)) expect(file.atoms[el], el).toBeCloseTo(box[el], 2);
}

const CELL = [3.9, 3.9, 4.15];

/**
 * A tetragonal PbTiO3-like box (4x4x4) as .rmc6f text, its Pb split `d` Å apart along a: in
 * alternate cells (half-filled), or in every cell (`full`). `oneReference` gives both
 * positions one reference number; `noise` is the Gaussian displacement in Å.
 */
function splitPb({ d = 0.3, full = false, oneReference = false, noise = 0, seed = 1 } = {}) {
    let s = (seed * 7919 + 13) >>> 0;
    const uniform = () => { s = (Math.imul(s, 1664525) + 1013904223) >>> 0; return (s + 0.5) / 4294967296; };
    const gauss = () => Math.sqrt(-2 * Math.log(uniform())) * Math.cos(2 * Math.PI * uniform());
    const sites = [
        ['Pb', [d / 2 / CELL[0], 0, 0], 1, 0], ['Pb', [-d / 2 / CELL[0], 0, 0], oneReference ? 1 : 2, 1],
        ['Ti', [0.5, 0.5, 0.54], 3], ['O', [0.5, 0.5, -0.03], 4], ['O', [0.5, 0, 0.48], 5], ['O', [0, 0.5, 0.48], 6],
    ];
    const N = 4;
    const rows = [];
    for (let i = 0; i < N; i++) for (let j = 0; j < N; j++) for (let k = 0; k < N; k++) {
        for (const [el, f, reference, parity] of sites) {
            if (!full && parity !== undefined && parity !== (i + j + k) % 2) continue;
            const x = [i, j, k].map((c, q) => (((c + f[q] + (noise * gauss()) / CELL[q]) / N) % 1 + 1) % 1);
            rows.push(` ${rows.length + 1} ${el} [1] ${x.map((v) => v.toFixed(12)).join(' ')} ${reference} ${i} ${j} ${k}`);
        }
    }
    const text = [`Number of atoms: ${rows.length}`, `Supercell dimensions: ${N} ${N} ${N}`, 'Lattice vectors (Ang):',
        ...CELL.map((c, q) => [0, 1, 2].map((r) => (q === r ? c * N : 0)).join(' ')), 'Atoms:', ...rows, ''].join('\n');
    return structureFromRmc6f({ path: 'split.rmc6f', text });
}

/** A box of 2x2x2 orthogonal cells from average sites [element, fraction, copies]. */
function boxOf(cell, sites) {
    return {
        source: 'box.rmc6f',
        latticeVectors: cell.map((c, i) => [0, 1, 2].map((j) => (i === j ? 2 * c : 0))),
        supercell: [2, 2, 2],
        totalAtoms: sites.reduce((n, [, , copies]) => n + copies, 0),
        basis: sites.map(([el, frac, copies], i) => ({ el, frac, referenceNumber: i + 1, count: copies, elementCounts: { [el]: copies } })),
    };
}

describe('atoms per cell in the CIF', () => {
    it('refuses to halve a half-filled split site at the default tolerance', () => {
        const { group, write } = exportAt(splitPb(), 0.2);
        expect(group).toBe('P4mm');
        expect(write).toThrow(/P4mm was not written.*Pb 0\.5 instead of 1\b/);
    });

    it('refuses to halve a fully occupied pair', () => {
        const { write } = exportAt(splitPb({ full: true }), 0.2);
        expect(write).toThrow(/Pb 1 instead of 2\b/);
    });

    it('never writes a noisy split site with the wrong number of atoms, lost or gained', () => {
        const outcomes = { written: 0, lost: 0, gained: 0 };
        for (let seed = 1; seed <= 40; seed++) {
            const structure = splitPb({ d: 0.26, noise: 0.06, seed });
            const { write } = exportAt(structure, 0.2);
            let text = null;
            let message = '';
            try { text = write(); } catch (err) { message = err.message; }
            if (text) { expectSameAtoms(structure, text); outcomes.written += 1; }
            else if (/Pb 0\.5 instead of 1\b/.test(message)) outcomes.lost += 1;
            else if (/Pb 2 instead of 1\b/.test(message)) outcomes.gained += 1;
            else throw new Error(`seed ${seed}: ${message}`);
        }
        expect(outcomes).toEqual({ written: 1, lost: 33, gained: 6 });
    });

    it('refuses atoms gained by a closed group at a loose tolerance', () => {
        const structure = boxOf([4.76, 4.7, 5.44], [['Na', [0, 0.5, 0.581], 8], ['O', [0.5675, 0.9155, 0.25], 8], ['O', [0.5675, 0.0845, 0.25], 8]]);
        const { group, write } = exportAt(structure, 0.8);
        expect(group).toBe('P4mm');
        expect(write).toThrow(/O 4 instead of 2\b/);
    });

    it('compares each element: Na gained and O lost leave the total right', () => {
        // One Na (two half-filled sites) and two O per cell; P4mm would write two Na and one O.
        const structure = boxOf([5.1, 5.5, 5.6], [['Na', [0.927, 0.416, 0], 4], ['Na', [0.927, 0.584, 0], 4],
            ['O', [0, 0.532, 0.725], 8], ['O', [0, 0.468, 0.725], 8]]);
        const { group, write } = exportAt(structure, 0.8);
        expect(group).toBe('P4mm');
        expect(write).toThrow(/Na 2 instead of 1, O 1 instead of 2\b/);
    });

    it('compares each site: O gained on one and lost on another leave the element right', () => {
        // Three O per cell in the box and in the file, but not on the right sites.
        const structure = boxOf([5.1, 5.5, 9], [['O', [0.927, 0.416, 0], 4], ['O', [0.927, 0.584, 0], 4],
            ['O', [0, 0.532, 0.35], 8], ['O', [0, 0.468, 0.35], 8], ['Ti', [0.96, 0.5, 0.6], 8]]);
        const { group, write } = exportAt(structure, 0.8);
        expect(group).toBe('P4mm');
        expect(write).toThrow(/O 2 instead of 1, O 1 instead of 2\b/);
    });

    it('refuses a box with atoms that belong to no site', () => {
        const structure = splitPb({ oneReference: true });
        const { write } = exportAt({ ...structure, totalAtoms: structure.totalAtoms + 3 }, 0.2);
        expect(write).toThrow(/atoms without a reference number: 3\b/);
    });

    it('still writes the split at the tolerance that keeps it, a split under one number, and the demo', () => {
        for (const structure of [splitPb(), splitPb({ full: true })]) {
            const { group, write } = exportAt(structure, 0.1);
            expect(group).toBe('Pmm2');
            expectSameAtoms(structure, write());
        }
        for (const structure of [splitPb({ oneReference: true }), demoStructure()]) {
            const ladder = toleranceLadder(structure);
            expect(ladder.length).toBeGreaterThan(0);
            for (const brick of ladder) expectSameAtoms(structure, brickCif(structure, brick, { date: null }).text);
        }
    });
});

describe('operations that are not a group', () => {
    it('refuses them even when the atoms per cell are right', () => {
        // Two Na and two O per cell, exact atoms. From 0.70 Å the ladder's set is not closed.
        const structure = boxOf([5.17, 6.59, 6.38], [['Na', [0.5, 0.391, 0.5], 8], ['Na', [0.5, 0.609, 0.5], 8],
            ['O', [0.5, 0.603, 0.5], 8], ['O', [0.5, 0.397, 0.5], 8]]);
        expectSameAtoms(structure, exportAt(structure, 0.3).write());
        expect(exportAt(structure, 0.8).write).toThrow(/do not form a closed group/);
    });

    it('exactGroup refuses a set whose products fall on one operation', () => {
        // {I | 0} and {I | 0.1 a}: 0.2 a is matched to 0.1 a, and both end up as the identity.
        const I = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
        const A = [[5, 0, 0], [0, 5, 0], [0, 0, 5]];
        expect(exactGroup([{ R: I, t: [0, 0, 0] }, { R: I, t: [0.1, 0, 0] }], A)).toBeNull();
        expect(exactGroup([{ R: I, t: [0, 0, 0] }, { R: I, t: [0.49, 0, 0] }], A)?.ops[1].t[0]).toBeCloseTo(0.5, 12);
    });
});
