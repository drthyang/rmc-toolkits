// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang
/* @vitest-environment jsdom */

// The Detected SG card's cell repeats (cellFold.js): a box set up with a supercell as its
// "unit cell" is folded on into the true cell, atom by atom. The known answer is the same box
// written with the true cell as its unit cell: the same atoms, so the same average sites.

import { describe, expect, it, onTestFinished, vi } from 'vitest';
import { act, useState } from 'react';
import { createRoot } from 'react-dom/client';
import axios from 'axios';
import App from '../App';
import * as llm from '../llm';
import { structureFromRmc6f } from '../browserData';
import { foldStructure, NO_FOLD, onlyKind } from '../cellFold';
import Dashboard from '../components/Dashboard';
import ModelSummary from '../components/ModelSummary';
import { summarizeSymmetry } from '../copilotTools';
import { symmetryShifts } from '../symmetryShift';
import { copilotRun } from '../copilotRun';
import { buildClarifier } from '../llm/copilot/clarify';
import { contextAuditFacts } from '../llm/copilot/verification/facts';
import { buildRunContext } from '../llm/context/runContext';
import { SymTolContext } from '../symTolContext';
import { IssueScope, IssueStoreProvider } from '../ui';
import { handleStructureMessage } from '../workers/localStructureWorker';
import { brickCif } from '../symmetryCif';
import { describeSymmetry, toleranceLadder } from '../symmetryModel';
import * as symbols from '../spaceGroupSymbol';

vi.mock('../components/PcaKdePage', () => ({ default: () => null }));

globalThis.IS_REACT_ACT_ENVIRONMENT = true;

const cubic = (a) => [[a, 0, 0], [0, a, 0], [0, 0, a]];
const F = [[0, 0, 0], [0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]];
const SALT = [...F.map((x) => ['Na', x]), ...F.map(([x, y, z]) => ['Cl', [x + 0.5, y, z]])];
const PEROVSKITE = [['Sr', [0, 0, 0]], ['Ti', [0.5, 0.5, 0.5]], ['O', [0, 0.5, 0.5]], ['O', [0.5, 0, 0.5]], ['O', [0.5, 0.5, 0]]];

/**
 * One invented box written twice, with every atom read. `motif` fills the true cell (rows
 * `cell`, Å), which repeats `n` times along a, b, c in the cell the run was set up with, and
 * that `M` times in the box; every atom is moved by `sd` Å (rms, each axis). For motif entry m
 * in part `part` of the set-up cell: `element(el, m, part, random)` names the atom or leaves
 * it out, `shift(m, part, name)` moves it (Å along a, b, c), `site(m, part, name, random)` gives the
 * part whose site number the file writes for it.
 * @returns {{ file: object, answer: object, text: string }} the box as set up (a site number for each
 *   part), the same atoms with the true cell and the motif's own site numbers, and the first one's .rmc6f
 */
function boxes(motif, cell, n, { M = 3, sd = 0.08, element = (el) => el, shift = () => [0, 0, 0], site = (m, part) => part } = {}) {
    let seed = 5;
    const random = () => (seed = (seed * 1103515245 + 12345) % 2147483648) / 2147483648;
    const normal = () => Math.sqrt(-2 * Math.log(random() + 1e-12)) * Math.cos(2 * Math.PI * random());
    const repeats = n.map((v) => v * M);
    const rows = { file: [], answer: [] };
    const each = (counts, visit) => {
        for (let x = 0; x < counts[0]; x++) for (let y = 0; y < counts[1]; y++) for (let z = 0; z < counts[2]; z++) visit([x, y, z]);
    };
    each([M, M, M], (box) => {
        let part = 0;
        each(n, (sub) => {
            motif.forEach(([el, x], m) => {
                const noise = x.map(() => sd * normal());
                const name = element(el, m, part, random);
                if (!name) return;
                const moved = shift(m, part, name);
                const at = x.map((v, i) => ((v + sub[i] + n[i] * box[i] + (noise[i] + moved[i]) / Math.hypot(...cell[i])) / repeats[i] + 1) % 1);
                const line = `${name} [1] ${at.map((v) => v.toFixed(6)).join(' ')}`;
                rows.file.push(`${line} ${site(m, part, name, random) * motif.length + m + 1} ${box.join(' ')}`);
                rows.answer.push(`${line} ${m + 1} ${box.map((v, i) => v * n[i] + sub[i]).join(' ')}`);
            });
            part += 1;
        });
    });
    const text = (lines, supercell) => ['(Version 6f format configuration file)', `Number of atoms: ${lines.length}`,
        `Supercell dimensions: ${supercell.join(' ')}`, 'Lattice vectors (Ang):',
        ...cell.map((row, i) => row.map((v) => v * repeats[i]).join(' ')), 'Atoms:',
        ...lines.map((line, i) => `${i + 1} ${line}`)].join('\n');
    const read = (lines, supercell) => structureFromRmc6f({ path: 'box.rmc6f', text: text(lines, supercell) }, Infinity);
    return { file: read(rows.file, [M, M, M]), answer: read(rows.answer, repeats), text: text(rows.file, [M, M, M]) };
}

const hexagonal = [[4.2, 0, 0], [-2.1, 2.1 * Math.sqrt(3), 0], [0, 0, 5.3]];
const hexSites = [['Fe', [0, 0, 0]], ['Fe', [0, 0, 0.5]], ['Y', [1 / 3, 2 / 3, 0.25]], ['Y', [2 / 3, 1 / 3, 0.75]],
    ['Mn', [1 / 3, 2 / 3, 0.75]], ['Mn', [2 / 3, 1 / 3, 0.25]]];

const cyclic = (x) => x - Math.round(x);
const DATE = { date: '2026-01-01' };
const cifOf = (structure) => brickCif(structure, toleranceLadder(structure).findLast((brick) => brick.from <= 0.2), DATE).text;

// The folded sites are the known answer's: every field a basis row carries.
function expectKnownAnswer(folded, answer) {
    expect(folded.supercell).toEqual(answer.supercell);
    expect(folded.basis).toHaveLength(answer.basis.length);
    for (const known of answer.basis) {
        const site = folded.basis.find((row) => row.mean.every((v, i) => Math.abs(cyclic(v - known.mean[i])) < 1e-9));
        expect(site, `a site at ${known.mean}`).toBeDefined();
        expect([site.el, site.count, site.elementCounts]).toEqual([known.el, known.count, known.elementCounts]);
        expect(site.dispA).toBeCloseTo(known.dispA, 9);
        site.covFrac.flat().forEach((v, k) => expect(v).toBeCloseTo(known.covFrac.flat()[k], 12));
        // The file's `frac` is a circular mean; the fold's is the mean of the pass before.
        site.frac.forEach((v, i) => expect(Math.abs(cyclic(v - known.frac[i]))).toBeLessThan(1e-4));
    }
    const groups = (structure) => toleranceLadder(structure).map((brick) => brick.spaceGroup);
    expect(groups(folded)).toEqual(groups(answer));
    // The CIF is the answer's, but for the line that names the division and, in the last digit, the
    // origin's shift in the header (the finder places the operations by `frac`).
    const lines = cifOf(folded).split('\n');
    const [written, known] = [lines.filter((line) => !/divided by/.test(line)), cifOf(answer).split('\n')];
    expect(lines).toHaveLength(known.length + 1);
    const origin = (line) => (/^# Origin/.test(line) ? line.match(/-?\d\.\d{5}/g).map(Number) : null);
    written.forEach((line, k) => {
        if (!origin(line)) expect(line).toBe(known[k]);
        else origin(line).forEach((v, i) => expect(Math.abs(v - origin(known[k])[i])).toBeLessThan(2e-5));
    });
}

describe('the crystal cell of a lower bound', () => {
    it('searches a half translation once and keeps the first cubic edge for the CIF and tolerance question', () => {
        const { file } = boxes(PEROVSKITE, cubic(4), [1, 1, 2], { M: 2, sd: 0,
            shift: (m, part) => [0, 0, m === 1 ? (part ? 0.15 : 0.05) : 0] });
        const primitive = vi.spyOn(symbols, 'primitiveBasis');
        const ladder = toleranceLadder(file);
        expect.soft(primitive).toHaveBeenCalledTimes(1);
        primitive.mockRestore();
        expect.soft(ladder.filter(b => b.spaceGroup === 'Pm-3m')).toHaveLength(1);
        expect.soft(ladder.at(-1).from).toBeCloseTo(0.16, 6);
        expect.soft(brickCif(file, ladder.at(-1), DATE).text).toContain('holds from 0.160 to 1.000');
        const { props } = copilotRun({ structure: file, files: [] });
        const ask = buildClarifier(props).beforeTurn('What is the space group?');
        expect(ask.request.options.filter(o => o.label === 'Pm-3m')).toHaveLength(1);
    });

    it('asks about file sites and uses their sampling noise even on a pooled step', () => {
        const { file } = boxes(PEROVSKITE, [[4, 0, 0], [0, 4, 0], [0, 0, 6]], [2, 1, 1], { M: 4, sd: 0 });
        for (const site of file.basis) {
            site.dispA = 0.1;
            site.covFrac[0][0] = (0.1 / 8) ** 2;
        }
        const { props } = copilotRun({ structure: file, files: [] });
        const ask = buildClarifier(props).beforeTurn;
        expect.soft(ask('Displacement directions of O atoms?')?.request.options.at(-1).label).toBe('All 6 O sites pooled');
        expect.soft(ask('Displacement directions of Ti atoms?')?.request.options.at(-1).label).toBe('All 2 Ti sites pooled');
        expect(buildRunContext(props).symmetry.noise_floor_A).toBe(0.053);
    });

    it('explains operation counts on a later pooled step and measures alternating shifts before pooling', () => {
        const { file } = boxes(PEROVSKITE, cubic(4), [1, 1, 2], { M: 2, sd: 0,
            shift: (m, part) => [0, 0, m === 1 ? (part ? -0.05 : 0.05) : 0] });
        const { props } = copilotRun({ structure: file, files: [] }, { toleranceA: 0.04 });
        const context = buildRunContext(props).symmetry;
        expect(context.primitive_basis_columns).toBeUndefined();
        expect.soft(context.note).toMatch(/standard cell/);
        const result = symmetryShifts(file);
        expect.soft(result.parent?.spaceGroup).toBe('≥ P4/mmm');
        expect(result.sites?.filter(s => s.element === 'Ti').map(s => Number(s.shift[2].toFixed(5)))).toEqual([0.05, -0.05]);
    });

    it.each([
        ['P', PEROVSKITE, cubic(4), 221, 48],
        ['I', [['Fe', [0, 0, 0]], ['Fe', [0.5, 0.5, 0.5]]], cubic(4), 229, 96],
        ['F', SALT, cubic(5.6), 225, 192],
        ['hexagonal', hexSites, hexagonal, 194, 24],
        ['tetragonal', PEROVSKITE, [[4, 0, 0], [0, 4, 0], [0, 0, 6]], 123, 16],
    ])('%s matches the independently numbered file in the usual cell', (name, motif, cell, number, count) => {
        const isCubic = name.length === 1;
        const { file, answer } = boxes(motif, cell, isCubic ? [1, 1, 2] : [2, 1, 1], { M: 2, sd: 0 });
        const expected = { spaceGroup: describeSymmetry(answer).spaceGroup, spaceGroupNumber: number, nSpace: count };
        expect(describeSymmetry(answer)).toMatchObject(expected);
        const data = model => cifOf(model).split('\n').filter(line => line && !line.startsWith('#')).sort();
        const reference = data(answer);
        const check = model => {
            expect(describeSymmetry(model)).toMatchObject(expected);
            expect(toleranceLadder(model).at(-1)).toMatchObject(expected);
            expect(data(model)).toEqual(reference);
        };
        check(file);
        if (isCubic) {
            // (a+b, b, a+2c), same sites in the oblique axes.
            const [a, b, c] = file.latticeVectors;
            check({ ...file, latticeVectors: [a.map((v, i) => v + b[i]), b, c.map((v, i) => v + a[i])],
                basis: file.basis.map(site => {
                    const [x, y, z] = site.frac;
                    const frac = [x - z, y - x + z, z].map(v => v - Math.floor(v));
                    return { ...site, frac, mean: frac };
                }) });
        }
    });

    it('weights the pooled mean and displacement by the copies actually present', () => {
        let seen = 0;
        const { file } = boxes(PEROVSKITE, cubic(4), [1, 1, 2], { M: 2, sd: 0,
            element: (el, m, part) => m === 1 && part && seen++ === 0 ? null : el,
            shift: (m, part) => [0, 0, m === 1 ? (part ? -0.05 : 0.05) : 0] });
        const group = describeSymmetry(file);
        expect(group.spaceGroupNumber).toBe(221);
        const row = group.pooled.find(site => site.el === 'Ti');
        expect(row.elementCounts).toEqual({ Ti: 15 });
        expect(row.dispA).toBeCloseTo(0.05 * Math.sqrt(1 - 1 / 225), 9);
        expect(Math.max(...row.frac.map(x => Math.abs(x - 0.5)))).toBeCloseTo(0.05 / (15 * 4), 9);
    });

    it('keeps different atoms and unequal amounts on alternating layers', () => {
        for (const share of [0, 400]) {
            const seen = [0, 0];
            const { file } = boxes(PEROVSKITE, cubic(4), [1, 1, 2], { M: 10, sd: 0,
                element: (el, m, part) => m === 1 && seen[part]++ < (part ? share : 1000 - share) ? 'Zr' : el });
            expect(describeSymmetry(file)).toMatchObject({ spaceGroupNumber: 123, nSpace: 16 });
        }
    });
});

describe('a set-up cell folded into the true cell gives the sites of the same box written with the true cell', () => {
    it('rock salt, 2 × 2 × 2: today not analysed, folded Fm-3m', () => {
        const { file, answer } = boxes(SALT, cubic(5.6), [2, 2, 2]);
        expect(describeSymmetry(file).spaceGroup).toBe('not analysed');
        const folded = foldStructure(file, [2, 2, 2]);
        expectKnownAnswer(folded, answer);
        expect(describeSymmetry(folded).spaceGroup).toBe('Fm-3m');
        expect(folded.fold).toEqual({ cells: [2, 2, 2], farShare: 0, joinedA: 0 });
    }, 60000); // 3 to 5 s on CI's machines

    it('a swapped element gives a mixed site, a missing atom a partly empty one', () => {
        const { file, answer } = boxes(SALT, cubic(5.6), [2, 2, 2], {
            element: (el, m, part) => (m === 0 && part === 0 ? 'K' : m === 5 && part === 3 ? null : el)
        });
        const folded = foldStructure(file, [2, 2, 2]);
        expectKnownAnswer(folded, answer);
        // The mixed place is Na's: its number is that of a Na site (part 1's), not of the K site (number 1).
        expect(folded.basis.find((site) => site.elementCounts.K)).toMatchObject({ el: 'Na', elementCounts: { K: 27, Na: 189 }, referenceNumber: 9 });
        expect(folded.basis.filter((site) => site.count === 189)).toHaveLength(1);
    });

    it('an oblique cell, 2 × 1 × 3', () => {
        const cell = [[4.1, 0, 0], [-1.9, 4.4, 0], [0.8, -1.1, 5.2]];
        const motif = [['Sr', [0.02, 0.97, 0.99]], ['Ti', [0.47, 0.52, 0.55]], ['O', [0.98, 0.49, 0.03]]];
        const { file, answer } = boxes(motif, cell, [2, 1, 3]);
        expectKnownAnswer(foldStructure(file, [2, 1, 3]), answer);
    });

    it('an atom far from its place goes to the place that is nearest over every image of a hexagonal cell, and is spread from there', () => {
        // O at the origin and at (½ ½ ½) of a = 3.6, c = 4.8 Å; one atom of the first lies at (0.49 0.51 0): 1.80 Å from the
        // origin and 2.40 Å from the other place, but 3.06 Å from the image of the origin that is nearest along each axis.
        const cell = [[3.6, 0, 0], [-1.8, 1.8 * Math.sqrt(3), 0], [0, 0, 4.8]];
        const { file } = boxes([['O', [0, 0, 0]], ['O', [0.5, 0.5, 0.5]]], cell, [2, 1, 1], { sd: 0 });
        const moved = { ...file, points: file.points.map((point, k) => (k ? point : { ...point, boxX: 0.49 / 6, boxY: 0.51 / 3 })) };
        const folded = foldStructure(moved, [2, 1, 1]);
        expect(folded.basis.map((site) => site.count)).toEqual([54, 54]);
        expect(folded.fold.farShare).toBeCloseTo(1 / 108, 12);
        expect(folded.basis[0].dispA).toBeCloseTo(3.6 * Math.sqrt(0.2503 * 53) / 54, 6);
        // Two sites of one part, 0.88 Å apart in a cell of a = 2 Å: along each axis the nearest image is another one
        // (1.50 Å), which would make them images of one another in different parts, and so one place.
        const narrow = [[2, 0, 0], [-1, Math.sqrt(3), 0], [0, 0, 5]];
        const close = boxes([['H', [0.1, 0.1, 0.2]], ['H', [0.61, 0.36, 0.2]]], narrow, [2, 1, 1], { sd: 0, element: (el, m, part) => (part ? null : el) });
        expect(foldStructure(close.file, [2, 1, 1]).basis.map((site) => site.count)).toEqual([27, 27]);
    });

    // A hexagonal cell set up as 2 × 2 × 1; 45 % of two of its sites are vacancies, written with the site
    // number of the same site in the next part along a (all of them, or 3 in 10).
    it.each([1, 0.3])('vacancies with the site number of another part (share %s): the atoms decide', (wrong) => {
        const { file, answer } = boxes(hexSites, hexagonal, [2, 2, 1], {
            M: 4,
            sd: 0.05,
            element: (el, m, part, random) => (el === 'Mn' && random() < 0.45 ? 'Va' : el),
            site: (m, part, name, random) => (name === 'Va' && random() < wrong ? part ^ 2 : part)
        });
        const folded = foldStructure(file, [2, 2, 1]);
        expectKnownAnswer(folded, answer);
        // The display numbers are allowed to coincide. Neither the fold's places nor their atoms change.
        const mixed = folded.basis.filter(site => site.elementCounts.Va);
        mixed[1].referenceNumber = mixed[0].referenceNumber;
        for (const kind of ['Mn', 'Va']) {
            const known = onlyKind(answer, kind);
            const selected = onlyKind(folded, kind);
            for (const site of mixed) {
                const row = selected.basis[folded.basis.indexOf(site)];
                const match = known.basis.find(s => s.mean.every((v, i) => Math.abs(cyclic(v - row.mean[i])) < 1e-9));
                expect(row.count).toBe(site.elementCounts[kind]);
                expect(match?.count).toBe(row.count);
            }
        }
    });
});

describe('which atoms are laid together (perovskite or rock salt, 2 × 2 × 2, 27 set-up cells)', () => {
    const fold = (motif, a, options) => foldStructure(boxes(motif, cubic(a), [2, 2, 2], options).file, [2, 2, 2]);
    // Each place as its atoms per small cell, by element (sorted, as text).
    const places = (folded) => folded.basis.map((site) => Object.entries(site.elementCounts)
        .map(([el, count]) => `${el} ${count / (folded.totalAtoms > 3000 ? 512 : 216)}`).sort().join(' + '));
    // The Na at (¼ ¼ ¼) of rock salt, 2.4 Å from the nearest Na.
    const between = [...SALT, ['Na', [0.25, 0.25, 0.25]]];

    it.each([0.9, 1.5])('a Ti site %s Å off along a in one part is that Ti place, with more motion; O stays pure', (off) => {
        const folded = fold(PEROVSKITE, 3.9, { shift: (m, part) => (m === 1 && part === 3 ? [off, 0, 0] : [0, 0, 0]) });
        expect(places(folded).sort()).toEqual(['O 1', 'O 1', 'O 1', 'Sr 1', 'Ti 1']);
        // 0.08 Å each way, and one part in eight off by `off`.
        const titanium = folded.basis.find((site) => site.el === 'Ti');
        expect(titanium.dispA).toBeCloseTo(Math.hypot(0.08 * Math.sqrt(3), off * Math.sqrt(7 / 64)), 1);
        // Laid together from beyond 1 Å, the fold gives the distance; within it, 0.
        expect(folded.fold.joinedA).toBeCloseTo(off > 1 ? off : 0, 1);
    });

    it('a Ti site 2 Å off along the axis that does not repeat (2 × 1 × 3) is laid on the Ti place through the cell\'s face, and the fold says how far', () => {
        const folded = foldStructure(boxes(PEROVSKITE, cubic(3.9), [2, 1, 3], { shift: (m, part) => (m === 1 && part === 0 ? [0, 2, 0] : [0, 0, 0]) }).file, [2, 1, 3]);
        expect(folded.basis.filter((site) => site.el === 'Ti').map((site) => site.count / 162)).toEqual([1]);
        expect(folded.fold.joinedA).toBeCloseTo(1.9, 1);
    });

    it('a Ti site 2 Å off, more than half the 3.9 Å cell, lies nearer the Ti place of the next cell, which its own part fills: it stays a place', () => {
        const folded = fold(PEROVSKITE, 3.9, { shift: (m, part) => (m === 1 && part === 3 ? [2, 0, 0] : [0, 0, 0]) });
        expect(places(folded).sort()).toEqual(['O 1', 'O 1', 'O 1', 'Sr 1', 'Ti 0.125', 'Ti 0.875']);
    });

    // A place that only some parts have, `only` of them: [motif entries, their places].
    const pair = (one, other, only) => [[...SALT, one, other], (el, m, part) => (m >= 8 && !only(part) ? null : el)];
    const lithium = [['Li', [0.25, 0.25, 0.25]], ['Li', [0.75, 0.75, 0.75]]];
    const hydroxyl = [['O', [0.25, 0.25, 0.25]], ['H', [0.25 + 0.96 / 5.6, 0.25, 0.25]]];
    const hydrogens = [['H', [0.25, 0.25, 0.25]], ['H', [0.25 + 0.76 / 5.6, 0.25, 0.25]]];
    // The K place of the last row: full but for part 0, where K sits on the first Na site instead.
    const potassium = [...SALT, ['K', [0.25, 0.25, 0.25]]];
    it.each([
        ['a site missing in 1 of 8 parts stays, partly empty', SALT, (el, m, part) => (m === 0 && part === 0 ? null : el), 3, ['Na 0.875']],
        ['a site missing in 5 of 8 parts stays', SALT, (el, m, part) => (m === 0 && part < 5 ? null : el), 3, ['Na 0.375']],
        ['an atom between the places, in 1 of 8 parts, keeps its own place', between, (el, m, part) => (m === 8 && part !== 3 ? null : el), 4, ['Na 0.125']],
        ['two Na places, each in 4 of 8 parts and 2.4 Å apart, stay two half-full places', between,
            (el, m, part) => ((m === 0 && part < 4) || (m === 8 && part >= 4) ? null : el), 3, ['Na 0.5', 'Na 0.5']],
        ['a Li atom 0.5 Å from a full Na place, in 1 of 8 parts, keeps its own place', [...SALT, ['Li', [0.09, 0, 0]]],
            (el, m, part) => (m === 8 && part !== 3 ? null : el), 4, ['Li 0.125']],
        ['K on a Na site in 1 of 8 parts is a mixed place', SALT, (el, m, part) => (m === 0 && part === 0 ? 'K' : el), 3, ['K 0.125 + Na 0.875']],
        ['K on a Na site in 4 of 8 parts is a mixed place', SALT, (el, m, part) => (m === 0 && part < 4 ? 'K' : el), 3, ['K 0.5 + Na 0.5']],
        // Two places are joined far away only when one of them has at least half its sites.
        ['K on two Na sites, one part each, is two mixed places', SALT, (el, m, part) => (m < 2 && part === m ? 'K' : el), 2,
            ['K 0.125 + Na 0.875', 'K 0.125 + Na 0.875']],
        ['Li at two places 4.8 Å apart, both in the same part only, stays two places', ...pair(...lithium, (part) => part === 3), 4, ['Li 0.125', 'Li 0.125']],
        // Within 1 Å only images of one another in different parts are one place.
        ['O and H 0.96 Å apart in the same part only stay two places', ...pair(...hydroxyl, (part) => part === 3), 4, ['H 0.125', 'O 0.125']],
        ['O and H 0.96 Å apart in the same 4 parts stay two places', ...pair(...hydroxyl, (part) => part < 4), 4, ['H 0.5', 'O 0.5']],
        ['two H sites 0.76 Å apart in the same part only stay two places', ...pair(...hydrogens, (part) => part === 3), 4, ['H 0.125', 'H 0.125']],
        // However far, too, only images in different parts are joined: two places that the same part has stay two.
        ['Li at two places 4.8 Å apart, in parts 0 to 2 and 0 to 4, stays two places', [...SALT, ...lithium],
            (el, m, part) => ((m === 8 && part > 2) || (m === 9 && part > 4) ? null : el), 4, ['Li 0.375', 'Li 0.625']],
        ['Li at two places half a cell apart (a tie between the images), in part 0 and in parts 0 to 3, stays two places', [...SALT, ...lithium],
            (el, m, part) => ((m === 8 && part > 0) || (m === 9 && part > 3) ? null : el), 4, ['Li 0.125', 'Li 0.5']],
        ['two H sites 0.76 Å apart, in part 0 and in parts 0 to 4, stay two places', [...SALT, ...hydrogens],
            (el, m, part) => ((m === 8 && part > 0) || (m === 9 && part > 4) ? null : el), 4, ['H 0.125', 'H 0.625']],
        // The far rule comes last: a swapped K meets its own Na place before the K place 2.4 Å away that has room for it.
        ['K on a Na site in the one part where the K place is empty is a mixed place', potassium,
            (el, m, part) => (part === 0 && m === 8 ? null : part === 0 && m === 0 ? 'K' : el), 3, ['K 0.125 + Na 0.875', 'K 0.875']]
    ])('%s', (name, motif, element, full, special) => {
        const others = [...Array(4).fill('Cl 1'), ...Array(full).fill('Na 1')];
        expect(places(fold(motif, 5.6, { element })).sort()).toEqual([...others, ...special].sort());
    });

    it('partly filled or close sites that every part has stay as they are', () => {
        // Li on two places 4.8 Å apart, 4 in 10 of each present in every part; two full H sites 0.76 Å apart.
        const lithium = fold([...SALT, ['Li', [0.25, 0.25, 0.25]], ['Li', [0.75, 0.75, 0.75]]], 5.6, { element: (el, m, part, random) => (el === 'Li' && random() > 0.4 ? null : el) });
        const shares = lithium.basis.filter((site) => site.el === 'Li').map((site) => site.count / 216);
        expect(shares).toHaveLength(2);
        for (const share of shares) expect(Math.abs(share - 0.4)).toBeLessThan(0.1);
        const hydrogen = fold([...SALT, ['H', [0.25, 0.25, 0.25]], ['H', [0.25 + 0.76 / 5.6, 0.25, 0.25]]], 5.6, { sd: 0.03 });
        expect(places(hydrogen).filter((place) => place === 'H 1')).toHaveLength(2);
    });

    it('a site number for each atom: Li on two places 1.7 Å apart, half of the cells each, stays two places at 0.2 Å motion', () => {
        const motif = [['Li', [0.2, 0.3, 0.4]], ['Li', [0.2 + 1.7 / 8, 0.3, 0.4]]];
        const { file } = boxes(motif, cubic(8), [8, 4, 4], { M: 1, sd: 0.2, element: (el, m, part) => ((part * 7 + (part >> 3)) % 2 === m ? el : null) });
        expect(foldStructure(file, [8, 4, 4]).basis.map((site) => site.count)).toEqual([64, 64]);
    });

    it('very broad motion (0.5 Å each way): places take a little of each other, and the fold says how much', () => {
        const folded = fold(PEROVSKITE, 3.9, { M: 4, sd: 0.5 });
        expect(folded.basis).toHaveLength(5);
        for (const site of folded.basis) expect(Math.abs(site.count / 512 - 1)).toBeLessThan(0.02);
        expect(folded.fold.farShare).toBeGreaterThan(0.02);
        expect(folded.fold.farShare).toBeLessThan(0.04);
    });
});

it('1 × 1 × 1 is the model itself; what cannot be folded says why, or is left to the finder\'s own limit', () => {
    const { file } = boxes(SALT, cubic(5.6), [2, 2, 2], { M: 1 });
    expect(foldStructure(file, [1, 1, 1])).toBe(file);
    expect(foldStructure(null, [2, 2, 2])).toBeNull();
    // A sample of the atoms: no group of the file's cell, and the reason.
    const kept = foldStructure({ ...file, points: file.points.slice(0, 10) }, [2, 2, 2]);
    expect(kept).toEqual({ fold: { cells: [2, 2, 2], refused: 'only 10 of its 64 atoms are read' } });
    expect(describeSymmetry(kept)).toMatchObject({ spaceGroup: 'not analysed', pointGroup: 'cell not divided', reason: 'The cell is not divided: only 10 of its 64 atoms are read.' });
    expect(toleranceLadder(kept)).toEqual([]);
    // More sites than the finder reads (or none sent): not folded, and the finder's own sentence stands.
    const many = { ...file, basis: Array.from({ length: 2001 }, (_, k) => ({ ...file.basis[0], referenceNumber: k + 1 })) };
    for (const model of [many, { ...file, basis: null, basisOmitted: { sites: 5000, cap: 2000 } }]) {
        expect(foldStructure(model, [2, 2, 2])).toBe(model);
        expect(describeSymmetry(model).pointGroup).toMatch(/sites > 2000 limit/);
    }
    const noSites = { ...file, basis: [] };
    expect(foldStructure(noSites, [2, 2, 2])).toBe(noSites);
});

describe('the card and the Copilot read the folded cell; everything else keeps the file\'s', () => {
    const { file } = boxes(SALT, cubic(5.6), [2, 2, 2]);
    const perovskite = boxes(PEROVSKITE, cubic(3.9), [2, 2, 2]).file;
    const loaded = { name: 'box', files: [], structure: perovskite, structurePath: null, settings: null, engine: null };
    // The shared state as App holds it, around a page; `stray` is a member more than App gives it.
    const Shared = ({ stray, children, pick = 0.2 }) => {
        const [tolerance, limit, cells] = [useState(pick), useState(1), useState(NO_FOLD)];
        return (
            <IssueStoreProvider>
                <IssueScope page="page">
                    <SymTolContext.Provider value={[...tolerance, ...limit, ...cells, stray]}>{children}</SymTolContext.Provider>
                </IssueScope>
            </IssueStoreProvider>
        );
    };
    const Card = ({ structure, stray, pick }) => <Shared stray={stray} pick={pick}><ModelSummary structure={structure} /></Shared>;
    const mount = async (node) => {
        const host = document.createElement('div');
        const root = createRoot(host);
        await act(async () => root.render(node));
        return { host, root };
    };
    const set = async (input, value) => {
        await act(async () => {
            Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set.call(input, value);
            input.dispatchEvent(new Event('input', { bubbles: true }));
        });
        await act(async () => input.dispatchEvent(new KeyboardEvent('keydown', { key: 'Enter', bubbles: true })));
    };
    const fieldsOf = (host) => ['a', 'b', 'c'].map((axis) => host.querySelector(`[aria-label="Cell repeats along ${axis}"]`));
    const cardOf = (host) => host.querySelector('[data-copilot-card="detected-sg"]');

    const toggle = host => act(async () => cardOf(host).querySelector('.sym-toggle').click());
    const shown = host => [cardOf(host).querySelector('dd').textContent, cardOf(host).querySelector('.sym-ladder-cell .ui-card__note')?.textContent];
    const comparisons = host => [...host.querySelectorAll('.sym-options .ui-stat__sub')].map(line => line.textContent);

    it.each([
        ['Only Fe', 0.2],
        ['All together', 0.1]
    ])('%s starts at the exact tolerance edge of %s Å', async (label, pick) => {
        let centre = 0;
        const { file } = boxes([['O', [0, 0, 0]], ['Fe', [0.5, 0.5, 0.5]]], cubic(5), NO_FOLD, {
            M: 2, sd: 0,
            element: el => el === 'Fe' && centre++ % 2 ? 'Mn' : el,
            shift: (m, part, name) => [name === 'Fe' ? 0.2 : 0, 0, 0]
        });
        const { host, root } = await mount(<Card structure={file} pick={pick} />);
        await toggle(host);
        expect(comparisons(host)).toContain(`${label} · Pm-3m · from ${pick.toFixed(2)} Å`);
        expect(host.querySelector('.sym-brick.is-active').textContent).toBe('Pm-3m');
        await act(async () => root.unmount());
    });

    it.each([
        ['shifted Fe', [0.55, 0.55], 0.08, 0.2],
        ['shifted Fe at a tighter tolerance', [0.55, 0.55], 0.08, 0.09],
        ['unequal fillings', [0.7, 0.4], 0, 0.09]
    ])('shared sites in P6_3/mmc with %s', async (_, shares, shift, pick) => {
        const { file } = boxes(hexSites, hexagonal, [1, 1, 1], {
            M: 8,
            element: (el, m, part, random) => m < 4 ? (el === 'Fe' ? 'Mn' : el) : random() < shares[m - 4] ? 'Fe' : 'Va',
            shift: (m, part, name) => [0, 0, name === 'Fe' ? shift : 0]
        });
        const { host, root } = await mount(<Card structure={file} pick={pick} />);
        const notes = () => [...cardOf(host).querySelectorAll('.sym-ladder-cell .ui-card__note')].map(note => note.textContent);
        const before = notes();
        expect(before.join(' ')).toContain('Mixed or partly empty sites');
        expect(cardOf(host).textContent).not.toContain('All together');
        await toggle(host);
        expect(host.querySelector('.sym-options .sym-ladder-cell dt').textContent).toBe('Shared sites, one kind at a time');
        const lines = comparisons(host);
        if (shift) {
            expect(lines).toEqual([
                'All together · P6_3/mmc · from 0.06 Å',
                pick === 0.09 ? 'Only Fe · P6_3mc · from 0.01 Å' : 'Only Fe · P6_3/mmc · from 0.11 Å',
                'Only vacancies · P6_3/mmc · from 0.02 Å'
            ]);
            expect(host.querySelector('.sym-cif-label').textContent).toBe('CIF · P6_3/mmc');
        } else {
            expect(lines).toEqual(['All together', 'Only Fe', 'Only vacancies'].map((label, i) =>
                `${label} · P-6m2 · from ${i ? '0.02' : '0.01'} Å · Positions alone fit P6_3/mmc.`));
            expect(before.join(' ')).toContain('Positions alone fit P6_3/mmc.');
        }
        await toggle(host);
        expect(notes()).toEqual(before);
        await act(async () => root.unmount());
    });

    it('uses the remaining half translation for each kind and the Copilot after Cell repeats', async () => {
        let copies = 0;
        const { file: model } = boxes(PEROVSKITE, cubic(4), [2, 1, 2], { M: 2, sd: 0,
            element: el => el === 'Ti' && Math.floor(copies++ / 4) % 2 ? 'Zr' : el,
            shift: (m, part) => [0, 0, m === 1 ? (part % 2 ? -0.05 : 0.05) : 0] });
        const { host, root } = await mount(<Card structure={model} />);
        await toggle(host);
        await set(fieldsOf(host)[0], '2');
        expect(comparisons(host)).toEqual(['All together', 'Only Ti', 'Only Zr'].map(label => `${label} · Pm-3m · from 0.10 Å`));
        const run = copilotRun({ ...loaded, structure: model, foldCells: [2, 1, 1] });
        const context = buildRunContext(run.props).symmetry;
        expect(context.space_group).toBe('Pm-3m (No. 221)');
        expect(context.primitive_basis_columns).toHaveLength(3);
        const groups = contextAuditFacts({ symmetry: context }).groups.filter(g => g.symbol === 'Pm-3m');
        expect(groups).toHaveLength(2);
        expect(groups.every(g => g.parent && g.n_ops === undefined)).toBe(true);
        const ask = buildClarifier(run.props).beforeTurn('Displacement directions of O atoms?');
        const ref = Number(ask.choices[0].apply().match(/site_ref (\d+) /)[1]);
        expect(model.basis.find(s => s.referenceNumber === ref).el).toBe('O');
        expect(context.sites.find(site => site.element === 'Ti').mean_disp_A).toBeCloseTo(0.05, 5);
        const folded = foldStructure(model, [2, 1, 1]);
        const result = summarizeSymmetry(describeSymmetry(folded), 0.2, folded);
        expect(result.checks.map(row => row.text)).toContain('Pm-3m (No. 221) holds at 0.2 Å.');
        expect(symmetryShifts(folded).sites).toHaveLength(folded.basis.length);
        await act(async () => root.unmount());
    });

    it('the card: three whole numbers from 1 to 8, taken on Enter', async () => {
        const { host, root } = await mount(<Card structure={file} />);
        expect(fieldsOf(host)).toEqual([null, null, null]);
        await toggle(host);
        const fields = fieldsOf(host);
        const repeats = () => fields[0].closest('dd').textContent;
        expect(fields.map((input) => input.value)).toEqual(['1', '1', '1']);
        expect([cardOf(host).textContent.includes('not analysed'), repeats()]).toEqual([true, 'abc']);
        for (const input of fields) await set(input, '2');
        expect(host.querySelector('.sym-cif-label').textContent).toBe('CIF · Fm-3m');
        expect(repeats()).toBe('abc');
        for (const refused of ['0', '9', '1.5', '']) {
            await set(fields[0], refused);
            expect(fields[0].value).toBe('2');
        }
        expect(cardOf(host).textContent).not.toContain('All together');
        await toggle(host);
        expect(host.querySelector('.sym-toggle').textContent).toBe('Options · cell 2 × 2 × 2 ▾');
        expect(shown(host)[1]).toBe('cell 5.6 × 5.6 × 5.6 Å');
        // A card outside App has no fold, and no repeats to set.
        const alone = await mount(<ModelSummary structure={file} />);
        await toggle(alone.host);
        expect(fieldsOf(alone.host)).toEqual([null, null, null]);
        for (const mounted of [alone.root, root]) await act(async () => mounted.unmount());
    }, 60000);

    it('the card folds the structure it shows: never another file\'s group, and none while it holds a sample of the atoms', async () => {
        const sample = { ...perovskite, points: perovskite.points.slice(0, 100) };
        const { host, root } = await mount(<Card structure={file} stray={foldStructure(file, [2, 2, 2])} />);
        await toggle(host);
        for (const input of fieldsOf(host)) await set(input, '2');
        await toggle(host);
        expect(shown(host)).toEqual(['Fm-3mNo. 225 · m-3m', 'cell 5.6 × 5.6 × 5.6 Å']);
        // Another file opens with the repeats still set: first a sample of its atoms, then all of them.
        await act(async () => root.render(<Card structure={sample} stray={foldStructure(file, [2, 2, 2])} />));
        expect(shown(host)).toEqual(['not analysedcell not divided', 'only 100 of its 1080 atoms are read']);
        expect(host.querySelector('.sym-brick, .sym-cif-label')).toBeNull();
        await act(async () => root.render(<Card structure={perovskite} stray={foldStructure(file, [2, 2, 2])} />));
        expect(shown(host)).toEqual(['Pm-3mNo. 221 · m-3m', 'cell 3.9 × 3.9 × 3.9 Å']);
        await act(async () => root.unmount());
    }, 60000);

    const FOLDED = "Folding averages the repeated cells together, so the symmetry can read higher than in the file's cell.";
    const HALFWAY = /[23]\.\d % of the atoms lie more than halfway to the next place of their element and may be counted there: places, counts and U are less certain\./;
    const JOINED = /Average positions up to 1\.5 Å apart were laid together as one place\./;
    it.each([
        ['very broad motion', { M: 4, sd: 0.5 }, [true, false]],
        ['a site laid on its place from 1.5 Å away', { shift: (m, part) => (m === 1 && part === 3 ? [1.5, 0, 0] : [0, 0, 0]) }, [false, true]],
        ['ordinary motion and nothing laid together from afar', {}, [false, false]]
    ])('the card with %s gets its sentence and not the other, and every fold says what folding does', async (name, options, shown) => {
        const { host, root } = await mount(<Card structure={boxes(PEROVSKITE, cubic(3.9), [2, 2, 2], options).file} />);
        expect(cardOf(host).textContent).not.toContain(FOLDED);
        await toggle(host);
        for (const input of fieldsOf(host)) await set(input, '2');
        await toggle(host);
        expect([HALFWAY, /halfway/, JOINED, /laid together/].map((sentence) => sentence.test(cardOf(host).textContent))).toEqual([shown[0], shown[0], shown[1], shown[1]]);
        expect(cardOf(host).textContent).toContain(FOLDED);
        await act(async () => root.unmount());
    });

    it('the Copilot: the symmetry block names the division, and its sites are the folded ones', () => {
        const folded = foldStructure(perovskite, [2, 2, 2]);
        const run = copilotRun({ ...loaded, foldCells: [2, 2, 2] });
        expect(run.props.structure).toBe(perovskite);
        expect(run.props.symmetry).toMatchObject({ spaceGroup: 'Pm-3m', fold: { ...folded.fold, basis: folded.basis } });
        const context = buildRunContext(run.props);
        expect(context.structure.supercell).toEqual([3, 3, 3]);
        expect(context.symmetry.folded_cell).toEqual({
            file_cell_divided_by: [2, 2, 2],
            atoms_past_halfway_share: 0,
            sites_joined_up_to_A: 0,
            note: expect.stringMatching(/sites_joined_up_to_A.*detect_symmetry.*use the file's cell/)
        });
        // Each orbit's displacement is its folded sites', not that of the file's sites with the same index.
        const disp = (orbit) => orbit.members.reduce((sum, k) => sum + folded.basis[k].dispA, 0) / orbit.members.length;
        expect(context.symmetry.sites.map((site) => site.mean_disp_A).sort())
            .toEqual(run.props.symmetry.orbits.map((orbit) => Number(disp(orbit).toPrecision(2))).sort());
        expect(context.symmetry.noise_floor_A).toBeLessThan(buildRunContext(copilotRun(loaded).props).symmetry.noise_floor_A);
        // The sites question offers a site of the file that lies on the folded place.
        const ask = buildClarifier(run.props).beforeTurn('Displacement directions of O atoms?');
        expect(ask.request.options.at(-1).label).toBe('All 3 O sites pooled');
        const first = run.props.symmetry.orbits.find((orbit) => orbit.element === 'O').members[0];
        expect(ask.choices[0].apply()).toContain(`site_ref ${folded.basis[first].referenceNumber} `);
        // An O place whose every site of the file holds mostly another element (Cl in part 0, F and Br in the others):
        // the question names the site that gives the place most of its O, never one that holds none.
        const mixed = boxes([['O', [0.2, 0.2, 0.2]], ['O', [0.47, 0.51, 0.72]], ['Ti', [0, 0, 0]]], [[5, 0, 0], [0, 6, 0], [0, 0, 7]], [3, 1, 1], {
            M: 4,
            element: (el, m, part, random) => (m ? el : part === 0 ? (random() < 0.4 ? 'Cl' : null) : random() < 0.52 ? ['F', 'Br'][part - 1] : 'O')
        }).file;
        const asked = buildClarifier(copilotRun({ ...loaded, structure: mixed, foldCells: [3, 1, 1] }).props).beforeTurn('Displacement directions of O atoms?');
        const offered = asked.choices.slice(0, -1).map((option) => Number(option.apply().match(/site_ref (\d+) /)[1]));
        expect(offered).toHaveLength(2);
        for (const number of offered) expect(mixed.basis.find((site) => site.referenceNumber === number).elementCounts.O).toBeGreaterThan(20);
        // With a sample of the atoms the block says why there is no group; without a fold it is what it was.
        const sample = { ...perovskite, points: perovskite.points.slice(0, 100) };
        expect(buildRunContext(copilotRun({ ...loaded, structure: sample, foldCells: [2, 2, 2] }).props).symmetry)
            .toMatchObject({ space_group: 'not analysed', note: 'The cell is not divided: only 100 of its 1080 atoms are read.' });
        const plain = copilotRun(loaded);
        expect(copilotRun({ ...loaded, foldCells: [1, 1, 1] }).props.symmetry).toEqual(plain.props.symmetry);
        expect(plain.props.symmetry).not.toHaveProperty('fold');
        expect(buildRunContext(plain.props).symmetry).not.toHaveProperty('folded_cell');
    }, 60000);

    const sharedBox = boxes(hexSites, hexagonal, NO_FOLD, {
        element: (el, m, part, random) => el === 'Mn' && random() < 0.4 ? 'Va' : el
    });

    it('withholds comparisons if the reader capped the box', async () => {
        const { host, root } = await mount(<Card structure={structureFromRmc6f(sharedBox)} />);
        await toggle(host);
        expect(cardOf(host).textContent).toContain('Only 81 of 162 were read.');
        expect(comparisons(host)).toEqual([]);
        await act(async () => root.unmount());
    });

    const smallBox = boxes([['Fe', [0, 0, 0]], ['Mn', [0.5, 0.5, 0.5]]], cubic(5), NO_FOLD, {
        M: 4, sd: 0, element: (el, m, part, random) => m && random() < 0.4 ? 'Va' : el
    });

    it.each([
        ['a.rmc6f', 'same name', {}],
        ['b.rmc6f', 'new name, page switch and repeats', { switchPage: true }],
        ['b.rmc6f', 'already listed', { listed: true }],
        ['b.rmc6f', 'already listed, incomplete a', { listed: true, incomplete: true }],
        ['b.rmc6f', 'deleted a, failed read', { listed: true, incomplete: true, fail: true }],
        ['b.rmc6f', 'Load in flight', { pending: true }],
        ['a.rmc6f', 'incomplete a, repeated failures', { incomplete: true, fail: true }]
    ])('opening Options after a.rmc6f is replaced by %s (%s)', async (name, _, { listed, incomplete, fail, pending, switchPage }) => {
        vi.stubEnv('VITE_STATIC_MODE', 'false');
        onTestFinished(() => { vi.unstubAllEnvs(); vi.restoreAllMocks(); });
        let chat;
        vi.spyOn(llm, 'CopilotChat').mockImplementation(props => { chat = props; return null; });
        const { text } = fail ? smallBox : sharedBox;
        const contents = incomplete ? text.slice(0, text.lastIndexOf('\n')) : text;
        const first = { ...structureFromRmc6f({ path: 'a.rmc6f', text: contents }, Infinity), modelSave: 'first' };
        const next = { ...perovskite, source: name, modelSave: 'second' };
        const held = Promise.withResolvers();
        const reads = [];
        let model = first;
        let failing = false;
        vi.spyOn(axios, 'get').mockImplementation(async (url, { params }) => {
            if (url.endsWith('/structure')) {
                reads.push(params.maxPoints);
                // Bound a runaway retry on a broken build.
                if (reads.length > 6) return new Promise(() => {});
                if (failing && !params.maxPoints) throw new Error('Network Error');
                if (pending && model === next) await held.promise;
                return { data: model };
            }
            const models = listed && model === first ? [first, next] : [model];
            const files = models.map(({ source, modelSave }) => ({ type: 'file', name: source, path: source, modelSave, size: text.length }));
            return { data: { files } };
        });
        const { host, root } = await mount(<App />);
        onTestFinished(() => act(async () => root.unmount()));
        const load = () => act(async () => {
            host.querySelector('form.path-bar').dispatchEvent(new Event('submit', { bubbles: true, cancelable: true }));
        });
        await act(async () => chat.onOpenChange(true));
        const cif = () => host.querySelector('.sym-cif-label').textContent;
        const original = fail ? 'CIF · Pm-3m' : 'CIF · P6_3/mmc';
        expect(cif()).toBe(original);
        if (fail) expect(first.totalAtoms).toBe(127);
        // The repeated-failure case keeps the same incomplete file until Load.
        if (!fail || name !== first.source) model = next;
        failing = fail;
        if (pending) {
            await load();
            expect(reads.length).toBeGreaterThan(1);
        }
        const before = reads.length;
        await toggle(host);
        if (pending) {
            await act(async () => held.resolve());
            expect(chat.structure?.source).toBe('b.rmc6f');
        } else {
            expect(chat.structure?.source).toBe('a.rmc6f');
            expect(reads).toHaveLength(before);
            expect(chat.structure).toBe(first);
            expect(cif()).toBe(original);
            expect(cardOf(host).textContent).toContain('Only vacancies');
            expect(host.textContent).not.toContain('RMCProfile saved a new model.');
            if (switchPage) {
                for (const page of ['PCA Ellipsoid', 'Dashboard']) {
                    const tab = [...host.querySelectorAll('.page-tabs button')].find(button => button.textContent === page);
                    await act(async () => tab.click());
                }
                expect(cardOf(host).textContent).toContain('Only vacancies');
                const axis = fieldsOf(host)[0];
                await set(axis, '2');
                await set(axis, '1');
                expect(cif()).toBe(original);
            }
            await toggle(host);
            expect(reads).toEqual([undefined]);
            failing = false;
            model = next;
            await load();
        }
        expect(chat.structure).toBe(next);
        expect(reads).toHaveLength(pending ? before : 2);
        expect(cif()).toBe('CIF · Pm-3m');
        expect(host.textContent).not.toContain('RMCProfile saved a new model.');
    }, 60000);

    it.each([false, true])('one picked-folder read supplies repeats and shared-site comparisons (shared %s)', async (shared) => {
        const { text } = shared ? sharedBox : boxes(SALT, cubic(5.6), [2, 2, 2]);
        const sourceFile = { text: vi.fn(async () => text) };
        const structureFile = { name: 'box.rmc6f', path: 'run/box.rmc6f', modified: 1, size: text.length, sourceFile };
        vi.stubGlobal('Worker', class {
            async postMessage(message) {
                const result = await handleStructureMessage(message);
                this.onmessage({ data: { result } });
            }

            terminate() {}
        });
        onTestFinished(() => vi.unstubAllGlobals());
        const localRun = { name: 'run', runId: 1, files: [], structureFile };
        const { host, root } = await mount(<Shared><Dashboard localRun={localRun} /></Shared>);
        await toggle(host);
        if (shared) {
            expect(cardOf(host).textContent).toContain('Only vacancies');
        } else {
            const original = ['not analysed≥ 9 translations per cell', undefined];
            expect(shown(host)).toEqual(original);
            for (const input of fieldsOf(host)) await set(input, '2');
            expect(shown(host)).toEqual(['Fm-3mNo. 225 · m-3m', 'cell 5.6 × 5.6 × 5.6 Å']);
            for (const input of fieldsOf(host)) await set(input, '1');
            expect(shown(host)).toEqual(original);
        }
        await toggle(host);
        expect(sourceFile.text).toHaveBeenCalledTimes(1);
        await act(async () => root.unmount());
    }, 60000);
});
