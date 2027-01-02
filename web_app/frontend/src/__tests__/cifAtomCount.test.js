// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// The atoms a brick's CIF holds against the atoms the box holds. A file that loses or gains
// atoms, or whose operations are not a group, must not be written (averageStructure.js).
// Every written file is read back here by its own small CIF expander (text in, atoms out),
// so nothing is compared with the export's own bookkeeping. Equal counts do not prove a
// structure right; these tests are about the counts and the closure only.

import { describe, expect, it } from 'vitest';

import { structureFromRmc6f } from '../browserData.js';
import { copilotRun } from '../copilotRun.js';
import { buildRunContext } from '../llm/context/runContext.js';
import { contextAuditFacts } from '../llm/copilot/verification/facts.js';
import { buildClarifier } from '../llm/copilot/clarify.js';
import { brickCif } from '../symmetryCif.js';
import { describeSymmetry, orbitLabel, toleranceLadder } from '../symmetryModel.js';
import { exactGroup } from '../symmetry.js';
import { itaOperations } from '../itaOperations.js';
import { demoStructure, hexagonalCell, redescribe, STRUCTURES, withNoise } from './fixtures/symmetryStructures.js';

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
    const basis = [];
    for (let i = lines.indexOf('_atom_site_adp_type') + 1; lines[i]?.trim(); i++) {
        const f = lines[i].trim().split(/\s+/);
        const images = [];
        for (const op of ops) {
            const y = apply(op, f.slice(4, 7).map(Number));
            if (!images.some((q) => near(q, y, 1e-5))) images.push(y);
        }
        for (const frac of images) basis.push({ el: f[1], frac });
        atoms[f[1]] = (atoms[f[1]] || 0) + images.length * Number(f[7]);
    }
    // A generic point's images are carried onto each other by a group, and only by a group.
    const generic = ops.map((op) => apply(op, [0.1234567, 0.3141592, 0.7182818]));
    const closed = ops.every((op) => generic.every((y) => generic.some((q) => near(q, apply(op, y), 1e-4))));
    return { atoms, basis, volume: Number(text.match(/^_cell_volume\s+(\S+)/m)[1]), closed };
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
    return { group: brick.spaceGroup, write: () => brickCif(structure, brick, { tol, date: null }).text };
};

function expectSameAtoms(structure, text) {
    const file = readBack(text);
    const L = structure.latticeVectors;
    const cells = structure.supercell.reduce((p, n) => p * n, 1);
    const volume = Math.abs(L[0][0] * (L[1][1] * L[2][2] - L[1][2] * L[2][1]) - L[0][1] * (L[1][0] * L[2][2] - L[1][2] * L[2][0])
        + L[0][2] * (L[1][0] * L[2][1] - L[1][1] * L[2][0])) / cells;
    // The volume moves a little when the metric is averaged; the cell ratio is a simple number.
    const box = boxAtoms(structure, Math.round((24 * file.volume) / volume) / 24);
    expect(file.closed).toBe(true);
    expect(Object.keys(file.atoms).sort()).toEqual(Object.keys(box).sort());
    for (const el of Object.keys(box)) expect(file.atoms[el], el).toBeCloseTo(box[el], 2);
}

const CELL = [3.9, 3.9, 4.15];

/**
 * A 4x4x4 box as .rmc6f text: a tetragonal cell (3.90, 3.90, 4.15 Å) with Pb near the corner, Ti
 * near the centre and O near the three face centres. The Pb is split `d` Å apart along a: in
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

/**
 * A box of n x n x n cells (three edges of an orthogonal cell, or three lattice rows) from
 * average sites [element, fraction, copies]; `copies` is a number, or the atoms of each
 * element on a mixed site.
 */
function boxOf(cell, sites, n = 2) {
    const basis = sites.map(([el, frac, copies], i) => {
        const elementCounts = typeof copies === 'number' ? { [el]: copies } : copies;
        return { el, frac, referenceNumber: i + 1, count: Object.values(elementCounts).reduce((p, c) => p + c, 0), elementCounts };
    });
    return {
        source: 'box.rmc6f',
        latticeVectors: cell.map((c, i) => (c.length ? c.map((v) => n * v) : [0, 1, 2].map((j) => (i === j ? n * c : 0)))),
        supercell: [n, n, n],
        totalAtoms: basis.reduce((sum, site) => sum + site.count, 0),
        basis,
    };
}

const message = (write) => { try { write(); } catch (err) { return err.message; } return ''; };

describe('translation thresholds on the original sites', () => {
    it.each([
        [[1, 1, 2], [123, 221], [0, 0.1]],
        // Pooling y first would admit x at 0.10, but the diagonal misses by 0.14 Å.
        [[2, 2, 1], [59, 51, 221], [0, 0.04, 0.14]],
    ])('agrees at and beside each step for repeats %j, including the CIF read back', (dims, groups, edges) => {
        const sites = [];
        for (let i = 0; i < 2; i++) for (let j = 0; j < dims[1]; j++) {
            const dz = (i ? 0.05 : -0.05) + (dims[1] === 1 ? 0 : j ? 0.02 : -0.02);
            const part = dims[2] === 2 ? [0, 0, i] : [i, j, 0];
            for (const [el, x, y, z] of [['Sr', 0, 0, 0], ['Ti', 0.5, 0.5, 0.5 + dz / 4],
                ['O', 0, 0.5, 0.5], ['O', 0.5, 0, 0.5], ['O', 0.5, 0.5, 0]]) {
                sites.push([el, [x, y, z].map((v, k) => (v + part[k]) / dims[k]), 8]);
            }
        }
        const structure = boxOf(dims.map(n => 4 * n), sites);
        const ladder = toleranceLadder(structure);
        expect(ladder.map(b => b.spaceGroupNumber)).toEqual(groups);
        for (const [i, brick] of ladder.entries()) {
            expect(brick.from).toBeCloseTo(edges[i], 9);
            for (const tol of [brick.from, brick.from + 1e-7, brick.to - 1e-7]) {
                expect(describeSymmetry(structure, tol).spaceGroup).toBe(brick.spaceGroup);
            }
            const { text } = brickCif(structure, brick);
            expect(Number(text.match(/^_space_group_IT_number\s+(\d+)/m)[1])).toBe(groups[i]);
            const lengths = [...text.matchAll(/^_cell_length_\w\s+(\S+)/gm)].map(m => Number(m[1]));
            const expanded = readBack(text).basis.map(({ el, frac }) => [el, frac, 8]);
            expect(describeSymmetry(boxOf(lengths, expanded), brick.from + 1e-6).spaceGroup).toBe(brick.spaceGroup);
        }
    });
});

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
        for (let seed = 1; seed <= 6; seed++) {
            const structure = splitPb({ d: 0.26, noise: 0.06, seed });
            const { write } = exportAt(structure, 0.2);
            const refusal = message(write);
            if (!refusal) { expectSameAtoms(structure, write()); outcomes.written += 1; }
            else if (/Pb 0\.5 instead of 1\b/.test(refusal)) outcomes.lost += 1;
            else if (/Pb 2 instead of 1\b/.test(refusal)) outcomes.gained += 1;
            else throw new Error(`seed ${seed}: ${refusal}`);
        }
        expect(outcomes).toEqual({ written: 1, lost: 2, gained: 3 });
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

    const iron = [[0, 0, 0], [0.53, 0.53, 0.26], [0.97, 0.98, 0.49], [0.52, 0.51, 0.75]];
    const noisy = ({ A, basis }) => boxOf(A, basis.map(s => [s.el, s.frac, 27]), 3);
    it.each([
        ['half-filled split', splitPb(), 0.1, 'Pmm2'],
        ['full split', splitPb({ full: true }), 0.1, 'Pmm2'],
        ['doubled iron', boxOf([3, 3, 6], iron.map(x => ['Fe', x, 64]), 4), 0.2, 'Pn-3m', 'Im-3m (No. 229)'],
        ['single perovskite', noisy(withNoise(STRUCTURES.perovskite(), 0.05, 6)), 0.2, 'P432', 'Pm-3m (No. 221)'],
        ['near a special position', noisy(withNoise(STRUCTURES.bccIron(), 0.02, 2)), 0.0001, 'P-1'],
        ['unequal mixtures', boxOf([4, 4, 4], [
            ['Fe', [0, 0, 0], { Fe: 800, Ni: 200 }], ['Fe', [0.5, 0.5, 0.5], { Fe: 600, Ni: 400 }],
        ], 10), 0.2, 'Pm-3m'],
        ['simple cubic', boxOf([4, 4, 4], [['Fe', [0, 0, 0], 8]]), 0.2, 'Pm-3m'],
        ['demo', demoStructure(), 0.2, 'F-43m'],
    ])('%s keeps the chosen group and reports any higher symmetry of the atoms', (_, structure, tol, chosen, higher) => {
        const { group, write } = exportAt(structure, tol);
        expect(group).toBe(chosen);
        const text = write();
        expectSameAtoms(structure, text);
        expect(text).toContain(`# Space group: ${chosen} `);
        expect(text.match(/^# The averaged atoms.*$/gm) ?? []).toEqual(
            higher ? [`# The averaged atoms also have the higher symmetry ${higher}.`] : []);
    });

    it('writes every rung for a split under one number and the demo', () => {
        for (const structure of [splitPb({ oneReference: true }), demoStructure()]) {
            const ladder = toleranceLadder(structure);
            expect(ladder.length).toBeGreaterThan(0);
            for (const brick of ladder) expectSameAtoms(structure, brickCif(structure, brick, { date: null }).text);
        }
    });
});

describe('an error of a fifth', () => {
    it('is refused: one of four equivalent sites split over two half-filled positions', () => {
        // Four O per cell about the 4-fold axis; five reference numbers on four positions.
        // In four cells, half-filled and full differ by no more than chance (p = 0.14; in eight, 0.0024).
        const structure = boxOf([5, 5, 12], [['O', [0.3, 0.02, 0], 2], ['O', [0.3, 0.98, 0], 2], ['O', [0.7, 0, 0], 4],
            ['O', [0, 0.3, 0], 4], ['O', [0, 0.7, 0], 4], ['Ti', [0, 0, 0.15], 4]]);
        structure.supercell = [2, 2, 1];
        structure.latticeVectors[2][2] = 12;
        const { group, write } = exportAt(structure, 0.4);
        expect(group).toBe('P4mm');
        expect(write).toThrow(/O 3\.2 instead of 4\b/);
    });
});

describe('an error of one part in 193', () => {
    it.each([
        // 27 atoms of each element per site in 1331 cells: 0.0203 printed.
        [11, { Na: 27, K: 27, Rb: 27 }, '3.895 instead of 3.915'],
        // 216 in 12,167: 0.0178 printed, rounded up so far that half a unit covers the lost position.
        [23, { Na: 216, K: 216 }, '3.409 instead of 3.426'],
    ])('is refused in a %i^3 box with %o on each site', (n, shares, difference) => {
        // A 192-fold position of a 20 Å cubic cell, one of its sites under two reference numbers.
        const sites = (point) => itaOperations(225).map(({ R, t }) => R.map((row, i) => {
            const v = row[0] * point[0] + row[1] * point[1] + row[2] * point[2] + t[i];
            return v - Math.floor(v);
        }));
        const orbit = sites([0.07, 0.16, 0.27]);
        const box = (positions) => boxOf([20, 20, 20], [...positions.map((x) => ['Na', x, shares]),
            ...[[0, 0, 0], [0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]].map((x) => ['Cl', x, n ** 3])], n);
        const structure = box([...orbit, orbit[0]]);
        const refusal = message(exportAt(structure, 0.2).write);
        for (const el of Object.keys(shares)) expect(refusal).toContain(`${el} ${difference}`);
        expect(message(exportAt(box(orbit), 0.2).write)).toBe('');
    });
});

describe('occupancies as the file prints them', () => {
    // A cubic cell, Na at the corner and Cl at the centre, `k` of the Na replaced by K.
    const mixed = (n, k) => boxOf([4.1, 4.1, 4.1], [['Na', [0, 0, 0], { Na: n ** 3 - k, K: k }], ['Cl', [0.5, 0.5, 0.5], n ** 3]], n);
    const printed = (text, el) => text.split('\n').find((l) => new RegExp(`^${el}1\\s`).test(l)).trim().split(/\s+/)[7];

    const decimals = (text) => text.split('.')[1].length;
    // The printed occupancies of one site added digit by digit (no floating point): '1', '0.9000125', …
    const siteTotal = (text, elements) => {
        const parts = elements.map((el) => printed(text, el));
        const places = Math.max(...parts.map(decimals));
        const sum = parts.reduce((n, p) => n + BigInt(p.replace('.', '').padEnd(p.length - 1 + places - decimals(p), '0')), 0n);
        return `${sum / 10n ** BigInt(places)}.${String(sum % 10n ** BigInt(places)).padStart(places, '0')}`.replace(/\.?0+$/, '');
    };
    // The same cubic cell with any atoms on its corner site.
    const corner = (n, atoms) => boxOf([4.1, 4.1, 4.1], [[Object.keys(atoms)[0], [0, 0, 0], atoms], ['Cl', [0.5, 0.5, 0.5], n ** 3]], n);
    const formulaCounts = (text) => Object.fromEntries(text.match(/_formula_sum\s+'([^']*)'/)[1].split(' ')
        .map((part) => part.match(/^([A-Z][a-z]?)(.*)$/)).map(([, el, n]) => [el, Number(n || 1)]));

    it.each([
        [28, { Na: 14633, K: 7317, Rb: 1, Cs: 1 }, '1'],
        // The shares round up to 1 and one or two units; the most abundant gives them back.
        [16, { Na: 2770, Rb: 1303, K: 23 }, '1'],
        [20, { Na: 4823, Rb: 3043, Cs: 117, K: 17 }, '1'],
        // A vacancy stays: 799 of the 8000 places are empty.
        [20, { Na: 7200, K: 1 }, '0.900125'],
        // Seven places in 21,952 are empty: the total is not raised to 1.
        [28, { Na: 21944, K: 1 }, '0.9996812'],
        // 201 more atoms than places: a true total above 1 is printed as it is.
        [20, { Na: 8200, K: 1 }, '1.025125'],
    ])('a %i^3 box with %o on one site prints a total of %s', (n, atoms, total) => {
        const structure = corner(n, atoms);
        const text = exportAt(structure, 0.2).write();
        const elements = Object.keys(atoms);
        expect(new Set(elements.map((el) => decimals(printed(text, el)))).size).toBe(1);
        expect(siteTotal(text, elements)).toBe(total);
        const formula = formulaCounts(text);
        for (const el of elements) {
            expect(Math.abs((Number(printed(text, el)) * n ** 3) / atoms[el] - 1), el).toBeLessThanOrEqual(0.005 + 1e-9);
            expect(Math.abs(formula[el] - Number(printed(text, el))), el).toBeLessThanOrEqual(1e-3);
        }
        expect(printed(text, 'Cl')).toBe('1.0000');
    });

    it('leaves a site without a rare element as it was: four decimals, not adjusted', () => {
        const text = exportAt(corner(12, { Na: 1152, K: 288, Rb: 288 }), 0.2).write();
        expect(['Na', 'K', 'Rb'].map((el) => printed(text, el))).toEqual(['0.6667', '0.1667', '0.1667']);
    });

    it.each([[28, 1, '0.0000456'], [20, 1, '0.000125'], [10, 9, '0.00900'], [10, 10, '0.0100'], [10, 123, '0.1230']])(
        'a %i^3 box with %i K prints its occupancy as %s', (n, k, occupancy) => {
            const text = exportAt(mixed(n, k), 0.2).write();
            expect(printed(text, 'K')).toBe(occupancy);
            // Read back from the text, the file holds the box's K to three significant digits.
            expect(Math.abs((readBack(text).atoms.K * n ** 3) / k - 1)).toBeLessThanOrEqual(0.005 + 1e-9);
            expect(decimals(printed(text, 'Na'))).toBe(decimals(occupancy));
            expect(siteTotal(text, ['Na', 'K'])).toBe('1');
            expect(text).toMatch(/^_chemical_formula_sum .*\bK0\.\d*[1-9]/m);
        });

    it('names two different numbers in a refusal, however small they are', () => {
        // Half-filled halves 0.3 Å apart, with one Ba among them in a 20^3 box.
        const half = 4000;
        const structure = boxOf(CELL, [['Pb', [0.0385, 0, 0], { Pb: half - 1, Ba: 1 }], ['Pb', [0.9615, 0, 0], half],
            ['Ti', [0.5, 0.5, 0.54], 2 * half], ['O', [0.5, 0.5, 0.97], 2 * half], ['O', [0.5, 0, 0.48], 2 * half], ['O', [0, 0.5, 0.48], 2 * half]], 20);
        const pairs = [...message(exportAt(structure, 0.2).write).matchAll(/([A-Z][a-z]?) (\S+) instead of ([^\s,)]+)/g)];
        expect(pairs.map((m) => m[1])).toEqual(['Pb', 'Ba']);
        for (const [, el, file, box] of pairs) expect(Number(file) / Number(box), el).toBeCloseTo(0.5, 2);
    });
});

describe('the advice in a refusal', () => {
    it('is a tighter tolerance only where one can be written', () => {
        const structure = splitPb();
        expect(message(exportAt(structure, 0.2).write)).toMatch(/Pick a tighter tolerance\.$/);
        expect(() => exportAt(structure, 0.1).write()).not.toThrow();
    });

    it('is not a tighter tolerance when the tightest group is refused too', () => {
        // Two half-filled reference numbers at exactly one position.
        const structure = splitPb({ d: 0 });
        const ladder = toleranceLadder(structure);
        expect(ladder[0].from).toBeLessThan(1e-6);
        for (const brick of ladder) {
            const text = message(() => brickCif(structure, brick, { date: null }));
            expect(text).toMatch(/Pb 0\.5 instead of 1\b/);
            expect(text).not.toMatch(/Pick a tighter/);
            expect(text).toMatch(brick === ladder[0] ? /already the tightest group/ : /tightest group .* cannot be written either/);
        }
    });
});

describe('closed groups across the tolerance ladder', () => {
    // P1 holds across a change of cell at 0.105 Å.
    const mixedCell = [[12, 12, 6], [
        ['Ti', [0.997807, 0.9996665, 0.9948158], 64], ['O', [0.0730158, 0.1788084, 0.2406205], 64],
        ['Ba', [0.3725483, 0.2157695, 0.3714201], 64], ['Ti', [0.0016391, 0.5017015, 0.9934532], 64],
        ['O', [0.0715629, 0.6794063, 0.24639], 64], ['Ba', [0.3745578, 0.7119503, 0.3683679], 64],
        ['Ti', [0.5040099, 0.9993187, 0.0067838], 64], ['O', [0.5723947, 0.1790065, 0.2451765], 64],
        ['Ba', [0.8728934, 0.2130755, 0.3657036], 64], ['Ti', [0.4970532, 0.49644, 0.9978036], 64],
        ['O', [0.5711525, 0.6756033, 0.2436244], 64], ['Ba', [0.875747, 0.718383, 0.3705133], 64],
    ]];
    it('offers P1 once and keeps its two counts out of subgroup indices', () => {
        const structure = boxOf(...mixedCell, 4);
        const [brick] = toleranceLadder(structure);
        expect(brick).toMatchObject({ spaceGroup: 'P1', from: 0, nSpace: 1, primitive: true });
        expect(brick.to).toBeCloseTo(0.487476, 5);
        for (const [toleranceA, nSpace, pooled, range] of [[0.1, 2, false, '0.000 to 0.105'], [0.2, 1, true, '0.105 to 0.487']]) {
            const { props } = copilotRun({ structure, files: [] }, { toleranceA });
            expect(props.symmetry).toMatchObject({ spaceGroup: 'P1', nSpace });
            expect(!!props.symmetry.primitive).toBe(pooled);
            const options = buildClarifier(props).beforeTurn('What is the space group?').request.options;
            expect(options.filter(o => o.label === 'P1')).toHaveLength(1);
            const { groups } = contextAuditFacts(buildRunContext(props));
            expect(groups.filter(g => g.symbol === 'P1').map(g => g.n_ops)).toEqual([undefined, undefined]);
            const cif = exportAt(structure, toleranceA).write();
            expect(cif).toContain(`holds from ${range}`);
            expect(cif.includes('Primitive cell after')).toBe(pooled);
            expectSameAtoms(structure, cif);
        }
    });

    it('keeps two halves of a split site apart at exactly their distance', () => {
        const structure = boxOf([4.5, 4.5, 4], [['Pb', [0.5, 0.5, 0.475], 4], ['Pb', [0.5, 0.5, 0.525], 4], ['Ti', [0, 0, 0], 8]], 2);
        const { spaceGroup, orbits } = describeSymmetry(structure, 0.2);
        expect(spaceGroup).toBe('P4/mmm');
        expect(orbits.filter(o => o.element === 'Pb').map(o => [orbitLabel(o), o.site])).toEqual([['2h', '4mm']]);
    });

    it('exports the complete P4/nmm cell when it follows a pooled P4/nmm step', () => {
        const doubled = redescribe(STRUCTURES.rocksalt(), [[1, 0, 0], [0, 1, 0], [0, 0, 2]]);
        const { A, basis } = withNoise(doubled, 0.04, 93);
        const structure = boxOf(A, basis.map(s => [s.el, s.frac, 1]), 1);
        const brick = toleranceLadder(structure).find(b => b.spaceGroup === 'P4/nmm');
        expect(brick).toMatchObject({ primitive: true, nSpace: 64 });
        expect(brick.from).toBeCloseTo(0.168869, 5);
        expect(readBack(exportAt(structure, 0.18).write()).volume).toBeCloseTo(179.406, 3);
        expect(readBack(exportAt(structure, 0.2).write()).volume).toBeCloseTo(89.703, 3);
    }, 60000);

    // [cell, average sites, limit, groups, last group's start, cells per edge, optional headline]
    const C = (...fracs) => fracs.map((frac) => ['C', frac, 8]);
    const perovskite = (srX, oxygenX, oxygenZ) => [0, 0.5].flatMap(z => [
        ['Sr', [srX, 0, z], 8], ['Ti', [(srX + 0.5) % 1, 0.5, z + 0.25], 8],
        ['O', [0, 0.5, z + oxygenZ], 8], ['O', [oxygenX, 0, z + 0.25], 8], ['O', [0.5, 0.5, z], 8],
    ]);
    it.each([
        // The operation joining the oxygen pair just reaches the selected tolerance or the ladder limit.
        [[4, 4, 8], perovskite(0.99375, 0.575, 0.25), 1, ['Pmm2', 'P-4m2', 'Pm-3m'], 0.5, 2,
            [0.2, 'P-4m2', 115, 8, ['1b', '2g']]],
        [[4, 4, 8], perovskite(0, 0.5, 0.26875), 0.09, ['Pmm2', 'P-4m2'], 0.09, 2,
            [0.09, 'P-4m2', 115, 8, ['1b', '2g']]],
        // Noisy average sites from doubled cells, including a bound or a complete group after a primitive step.
        [[5, 5, 10], [
            ['Na', [0.9957833, 0.9979083, 0.0000339], 64], ['Na', [0.0032781, 0.4928087, 0.2489561], 64],
            ['Na', [0.5043962, 0.000899, 0.2461319], 64], ['Na', [0.5022279, 0.4960072, 0.999379], 64],
            ['Cl', [0.501451, 0.5053909, 0.2478806], 64], ['Cl', [0.5076935, 0.0057742, 0.998615], 64],
            ['Cl', [0.0029216, 0.5005033, 0.9977275], 64], ['Cl', [0.9936725, 0.9931287, 0.248551], 64],
            ['Na', [0.994077, 0.0033159, 0.5006631], 64], ['Na', [0.998069, 0.4962072, 0.7520072], 64],
            ['Na', [0.5068912, 0.9948364, 0.7486732], 64], ['Na', [0.5077319, 0.4982174, 0.5003844], 64],
            ['Cl', [0.499458, 0.5079094, 0.7530004], 64], ['Cl', [0.5033825, 0.0073237, 0.5037999], 64],
            ['Cl', [0.9944793, 0.4979564, 0.5014893], 64], ['Cl', [0.9946167, 0.9998752, 0.7473912], 64],
        ], 1, ['P1', 'Cmm2', 'P4_2nm', '≥ P-1', 'P4_2/mnm', 'Cmcm', 'Fm-3m'], 0.115, 4, [0.071, '≥ P-1', null, 4]],
        [[5, 5, 10], [
            ['Zn', [0.9915666, 0.9958167, 0.0000679], 64], ['Zn', [0.0065563, 0.4856174, 0.2479123], 64],
            ['Zn', [0.5087924, 0.001798, 0.2422639], 64], ['Zn', [0.5044559, 0.4920144, 0.998758], 64],
            ['S', [0.2529021, 0.2607819, 0.1207612], 64], ['S', [0.2653871, 0.7615484, 0.37223], 64],
            ['S', [0.7558433, 0.2510067, 0.3704551], 64], ['S', [0.7373451, 0.7362574, 0.1221021], 64],
            ['Zn', [0.9881541, 0.0066319, 0.5013262], 64], ['Zn', [0.996138, 0.4924143, 0.7540145], 64],
            ['Zn', [0.5137824, 0.9896728, 0.7473464], 64], ['Zn', [0.5154637, 0.4964347, 0.5007688], 64],
            ['S', [0.2489159, 0.2658189, 0.6310008], 64], ['S', [0.2567651, 0.7646474, 0.8825999], 64],
            ['S', [0.7389586, 0.2459128, 0.8779786], 64], ['S', [0.7392334, 0.7497504, 0.6197823], 64],
        ], 1, ['P1', 'Cm', 'R3m', 'Pmn2_1', '≥ C222_1', 'F-43m'], 0.222, 4, [0.2, '≥ C222_1', null, 16]],
        [[4, 4, 8], [
            ['Cu', [0.9875, 0.9775, 0.995], 64], ['Cu', [0.02, 0.51, 0.2525], 64],
            ['Cu', [0.5125, 0.02, 0.25125], 64], ['Cu', [0.48, 0.4975, 0.99375], 64],
            ['Cu', [0.9975, 0, 0.5075], 64], ['Cu', [0.9875, 0.52, 0.74875], 64],
            ['Cu', [0.5125, 0.01, 0.74], 64], ['Cu', [0.48, 0.5125, 0.5075], 64],
        ], 1, ['P1', 'P-1', 'P4_2/mnm', 'P2_1/m', 'Pmmn', 'Fm-3m'], 0.251, 4, [0.2, 'Pmmn', 59, 32]],
        [...mixedCell, 1, ['P1', 'Cm'], 0.487, 4],
        // Two Na and two O per cell. From 0.70 Å the set was "not a group".
        [[5.17, 6.59, 6.38], [['Na', [0.5, 0.391, 0.5], 8], ['Na', [0.5, 0.609, 0.5], 8], ['O', [0.5, 0.603, 0.5], 8],
            ['O', [0.5, 0.397, 0.5], 8]], 1, ['Pmmm'], 0],
        // P4_322 was named from 0.810 Å.
        [[4, 4, 4], C([0, 0, 0], [0.02, 0.29, 0.75], [0.77, 0.16, 0.30]), 1.25, ['P1', 'P2'], 0.408],
        // C222 was named from 0.758 Å and P-4m2 from 0.765 Å.
        [[5, 5, 5], C([0, 0, 0], [0.89, 0.53, 0.92], [0.73, 0.37, 0.44]), 0.8, ['P1', 'C2'], 0.282],
        // P-6m2 was named from 1.077 Å and P6/mmm from 1.452 Å.
        [hexagonalCell(3.5, 5.25), C([0, 0, 0], [0.44, 0.77, 0.48], [0.24, 0.27, 0.36]), 1.5, ['P1', 'Cm', 'Amm2'], 0.979],
        // Kept: from 0.704 Å the positions close only roughly, but the Pmm2 that the fillings leave of them is exact.
        [[3.67, 4.87, 4.82], [['C', [0, 0, 0], { C: 20, N: 7 }], ['N', [0.5, 0.94, 0.07], { C: 7, N: 20 }],
            ['N', [0.64, 0.11, 0.51], { C: 13, N: 14 }]], 1, ['P1', 'Pm', 'Pmm2'], 0.704, 3],
        // More operations than the estimate the page goes by (384): 576 from 0.724 Å, "not a group".
        [[9, 9, 9], C(...[[0, 0, 0], [0.72, 0.95, 0.15]].flatMap((p) => [0, 1, 2, 3, 4, 5, 6, 7]
            .map((c) => p.map((v, q) => (v + ((c >> q) & 1)) / 2)))), 1, ['P-1', 'P2/m', 'Cmmm'], 0.471],
    ])('a rung is a group whose CIF closes: %#', (cell, sites, tolMax, groups, lastFrom, n = 2, headline) => {
        const structure = boxOf(cell, sites, n);
        if (headline) {
            const [tol, spaceGroup, spaceGroupNumber, nSpace, oxygen] = headline;
            const card = describeSymmetry(structure, tol, tolMax);
            expect(card).toMatchObject({ spaceGroup, spaceGroupNumber, nSpace });
            if (oxygen) expect.soft(card.orbits.filter(o => o.element === 'O').map(orbitLabel).sort()).toEqual(oxygen);
        }
        const ladder = toleranceLadder(structure, tolMax);
        expect(ladder.map((brick) => brick.spaceGroup)).toEqual(groups);
        expect(ladder.at(-1).from).toBeCloseTo(lastFrom, 3);
        expect(ladder.at(-1).to).toBe(tolMax);
        for (const brick of ladder) {
            // The headline in the middle of the brick is the brick's group, and its file is written.
            expect(describeSymmetry(structure, (brick.from + brick.to) / 2, tolMax).spaceGroup).toBe(brick.spaceGroup);
            expectSameAtoms(structure, brickCif(structure, brick, { tolMax, date: null }).text);
        }
    }, 60000);

    it('does not say that positions fit a set that is not a group', () => {
        // From 0.72 Å the positions closed roughly as "Amm2"; the fillings leave C2 of them.
        const structure = boxOf(hexagonalCell(3.5, 4.23), [['N', [0, 0, 0], { C: 13, N: 14 }], ['N', [0.07, 0.3, 0.77], 27],
            ['C', [0.78, 0.03, 0.91], { C: 20, N: 7 }], ['N', [0.04, 0.89, 0.58], { C: 13, N: 14 }]], 3);
        const found = describeSymmetry(structure, 0.9);
        expect(found.spaceGroup).toBe('C2');
        expect(found.positionOnlyGroup).toBeUndefined();
    });

    it('exactGroup refuses a set whose products fall on one operation', () => {
        // {I | 0} and {I | 0.1 a}: 0.2 a is matched to 0.1 a, and both end up as the identity.
        const I = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
        const A = [[5, 0, 0], [0, 5, 0], [0, 0, 5]];
        expect(exactGroup([{ R: I, t: [0, 0, 0] }, { R: I, t: [0.1, 0, 0] }], A)).toBeNull();
        expect(exactGroup([{ R: I, t: [0, 0, 0] }, { R: I, t: [0.49, 0, 0] }], A)?.ops[1].t[0]).toBeCloseTo(0.5, 12);
    });
});
