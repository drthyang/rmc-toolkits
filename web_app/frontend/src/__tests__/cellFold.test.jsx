// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang
/* @vitest-environment jsdom */

// The Detected SG card's cell repeats (cellFold.js): a box set up with a supercell as its
// "unit cell" is folded on into the true cell, atom by atom. The known answer is the same box
// written with the true cell as its unit cell: the same atoms, so the same average sites.

import { describe, expect, it, vi } from 'vitest';
import { act, useState } from 'react';
import { createRoot } from 'react-dom/client';
import axios from 'axios';
import { structureFromRmc6f } from '../browserData';
import { foldStructure, isFolded, NO_FOLD, READING } from '../cellFold';
import ModelSummary from '../components/ModelSummary';
import { copilotRun } from '../copilotRun';
import { buildClarifier } from '../llm/copilot/clarify';
import { buildRunContext } from '../llm/context/runContext';
import { SymTolContext, useEveryAtom } from '../symTolContext';
import { IssueScope, IssueStoreProvider, PageIssues } from '../ui';
import { handleStructureMessage } from '../workers/localStructureWorker';
import { brickCif } from '../symmetryCif';
import { describeSymmetry, toleranceLadder } from '../symmetryModel';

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
 * it out, `shift(m, part)` moves it (Å along a, b, c), `site(m, part, name, random)` gives the
 * part whose site number the file writes for it.
 * @returns {{ file: object, answer: object }} the box as set up (a site number for each part)
 *   and the same atoms with the true cell and the motif's own site numbers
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
                const moved = shift(m, part);
                const at = x.map((v, i) => ((v + sub[i] + n[i] * box[i] + (sd * normal() + moved[i]) / Math.hypot(...cell[i])) / repeats[i] + 1) % 1);
                const name = element(el, m, part, random);
                if (!name) return;
                const line = `${name} [1] ${at.map((v) => v.toFixed(6)).join(' ')}`;
                rows.file.push(`${line} ${site(m, part, name, random) * motif.length + m + 1} ${box.join(' ')}`);
                rows.answer.push(`${line} ${m + 1} ${box.map((v, i) => v * n[i] + sub[i]).join(' ')}`);
            });
            part += 1;
        });
    });
    const read = (lines, supercell) => structureFromRmc6f({
        path: 'box.rmc6f',
        text: ['(Version 6f format configuration file)', `Number of atoms: ${lines.length}`,
            `Supercell dimensions: ${supercell.join(' ')}`, 'Lattice vectors (Ang):',
            ...cell.map((row, i) => row.map((v) => v * repeats[i]).join(' ')), 'Atoms:',
            ...lines.map((line, i) => `${i + 1} ${line}`)].join('\n')
    }, Infinity);
    return { file: read(rows.file, [M, M, M]), answer: read(rows.answer, repeats) };
}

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

describe('a set-up cell folded into the true cell gives the sites of the same box written with the true cell', () => {
    it('rock salt, 2 × 2 × 2: today not analysed, folded Fm-3m', () => {
        const { file, answer } = boxes(SALT, cubic(5.6), [2, 2, 2]);
        expect(describeSymmetry(file).spaceGroup).toBe('not analysed');
        const folded = foldStructure(file, [2, 2, 2]);
        expectKnownAnswer(folded, answer);
        expect(describeSymmetry(folded).spaceGroup).toBe('Fm-3m');
        expect(folded.fold).toEqual({ cells: [2, 2, 2], farShare: 0 });
        // A model is folded once for each division: the card and the Copilot share it.
        expect(foldStructure(file, [2, 2, 2])).toBe(folded);
        expect(foldStructure(file, [2, 2, 1])).not.toBe(folded);
    });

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
    });

    // A hexagonal cell set up as 2 × 2 × 1; 45 % of two of its sites are vacancies, written with the site
    // number of the same site in the next part along a (all of them, or 3 in 10).
    it.each([1, 0.3])('vacancies with the site number of another part (share %s): the atoms decide', (wrong) => {
        const cell = [[4.2, 0, 0], [-2.1, 2.1 * Math.sqrt(3), 0], [0, 0, 5.3]];
        const motif = [['Fe', [0, 0, 0]], ['Fe', [0, 0, 0.5]], ['Y', [1 / 3, 2 / 3, 0.25]], ['Y', [2 / 3, 1 / 3, 0.75]],
            ['Mn', [1 / 3, 2 / 3, 0.75]], ['Mn', [2 / 3, 1 / 3, 0.25]]];
        const { file, answer } = boxes(motif, cell, [2, 2, 1], {
            M: 4,
            sd: 0.05,
            element: (el, m, part, random) => (el === 'Mn' && random() < 0.45 ? 'Va' : el),
            site: (m, part, name, random) => (name === 'Va' && random() < wrong ? part ^ 2 : part)
        });
        expectKnownAnswer(foldStructure(file, [2, 2, 1]), answer);
    });
});

describe('which atoms are laid together (perovskite or rock salt, 2 × 2 × 2, 27 set-up cells)', () => {
    const fold = (motif, a, options) => foldStructure(boxes(motif, cubic(a), [2, 2, 2], options).file, [2, 2, 2]);
    // Each place as its atoms per small cell, by element (sorted, as text).
    const places = (folded) => folded.basis.map((site) => Object.entries(site.elementCounts)
        .map(([el, count]) => `${el} ${count / (folded.totalAtoms > 3000 ? 512 : 216)}`).sort().join(' + '));
    // The Na at (¼ ¼ ¼) of rock salt, 2.4 Å from the nearest Na.
    const between = [...SALT, ['Na', [0.25, 0.25, 0.25]]];

    it.each([0.9, 1.5, 2])('a Ti site %s Å off along a in one part is that Ti place, with more motion; O stays pure', (off) => {
        const folded = fold(PEROVSKITE, 3.9, { shift: (m, part) => (m === 1 && part === 3 ? [off, 0, 0] : [0, 0, 0]) });
        expect(places(folded).sort()).toEqual(['O 1', 'O 1', 'O 1', 'Sr 1', 'Ti 1']);
        // 0.08 Å each way, and one part in eight off by `off`.
        const titanium = folded.basis.find((site) => site.el === 'Ti');
        expect(titanium.dispA).toBeCloseTo(Math.hypot(0.08 * Math.sqrt(3), off * Math.sqrt(7 / 64)), 1);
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
    // No model yet, a failed read, a sample of the atoms: no group of the file's cell, and the reason.
    const sampled = { ...file, points: file.points.slice(0, 10) };
    for (const [model, words] of [[null, READING], [{ failed: 'every atom could not be read (gone)' }, 'every atom could not be read (gone)'], [sampled, 'only 10 of its 64 atoms were read']]) {
        const kept = foldStructure(model, [2, 2, 2]);
        expect(kept).toEqual({ fold: { cells: [2, 2, 2], refused: words } });
        expect(describeSymmetry(kept)).toMatchObject({ spaceGroup: 'not analysed', pointGroup: 'cell not divided', reason: `The cell is not divided: ${words}.` });
        expect(toleranceLadder(kept)).toEqual([]);
    }
    // More sites than the finder reads (or none sent): not folded, and the finder's own sentence stands.
    const many = { ...file, basis: Array.from({ length: 2001 }, (_, k) => ({ ...file.basis[0], referenceNumber: k + 1 })) };
    for (const model of [many, { ...file, basis: null, basisOmitted: { sites: 5000, cap: 2000 } }]) {
        expect(foldStructure(model, [2, 2, 2])).toBe(model);
        expect(describeSymmetry(model).pointGroup).toMatch(/sites > 2000 limit/);
    }
    // Too much to measure in a few seconds (2,000 sites that do not repeat in a 60 Å cell, the atoms anywhere): declined, with the reason.
    let seed = 3;
    const anywhere = () => [0, 1, 2].map(() => (seed = (seed * 16807) % 2147483647) / 2147483647);
    const points = Array.from({ length: 20000 }, () => anywhere()).map(([boxX, boxY, boxZ], k) => ({ element: 'Na', referenceNumber: (k % 2000) + 1, boxX, boxY, boxZ }));
    const scattered = { ...file, latticeVectors: cubic(60), totalAtoms: 20000, points, basis: Array.from({ length: 2000 }, (_, k) => ({ ...file.basis[0], referenceNumber: k + 1, frac: anywhere() })) };
    expect(foldStructure(scattered, [2, 2, 2]).fold.refused).toBe('too many of its atoms lie far from the places of that cell to lay them all in a few seconds');
    const noSites = { ...file, basis: [] };
    expect(foldStructure(noSites, [2, 2, 2])).toBe(noSites);
});

describe('the card and the Copilot read the folded cell; everything else keeps the file\'s', () => {
    const { file } = boxes(SALT, cubic(5.6), [2, 2, 2]);
    const perovskite = boxes(PEROVSKITE, cubic(3.9), [2, 2, 2]).file;
    const loaded = { name: 'box', files: [], structure: perovskite, structurePath: null, settings: null, engine: null };
    // The card as App holds it: the shared state, and the fold of `model` (the every-atom read) made once.
    const Card = ({ structure, model = structure }) => {
        const [tolerance, limit, cells] = [useState(0.2), useState(1), useState(NO_FOLD)];
        const folded = isFolded(cells[0]) ? foldStructure(model, cells[0]) : null;
        return (
            <IssueStoreProvider>
                <IssueScope page="page">
                    <PageIssues />
                    <SymTolContext.Provider value={[...tolerance, ...limit, ...cells, folded]}><ModelSummary structure={structure} /></SymTolContext.Provider>
                </IssueScope>
            </IssueStoreProvider>
        );
    };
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

    it('the card: three whole numbers from 1 to 8, taken on Enter', async () => {
        const { host, root } = await mount(<Card structure={file} />);
        const fields = fieldsOf(host);
        const repeats = () => fields[0].closest('dd').textContent;
        expect(fields.map((input) => input.value)).toEqual(['1', '1', '1']);
        expect([cardOf(host).textContent.includes('not analysed'), repeats()]).toEqual([true, 'abc']);
        for (const input of fields) await set(input, '2');
        expect(host.querySelector('.sym-cif-label').textContent).toBe('CIF · Fm-3m');
        expect(repeats()).toBe('abccell 5.6 × 5.6 × 5.6 Å');
        for (const refused of ['0', '9', '1.5', '']) {
            await set(fields[0], refused);
            expect(fields[0].value).toBe('2');
        }
        // A card outside App has no fold, and no repeats to set.
        const alone = await mount(<ModelSummary structure={file} />);
        expect(fieldsOf(alone.host)).toEqual([null, null, null]);
        for (const mounted of [alone.root, root]) await act(async () => mounted.unmount());
    });

    it.each([
        ['while the atoms are read', null, /^abcreading every atom…$/, false],
        ['when the read failed', { failed: 'every atom could not be read (gone)' }, /^abcevery atom could not be read \(gone\)$/, true],
        ['with only a sample of the atoms', { ...perovskite, points: perovskite.points.slice(0, 100) }, /^abconly 100 of its 1080 atoms were read$/, true]
    ])('the card %s says so, with no group of the file\'s cell', async (name, model, words, problem) => {
        const { host, root } = await mount(<Card structure={perovskite} model={model} />);
        expect(cardOf(host).textContent).toContain('Pm-3m');
        await set(fieldsOf(host)[0], '2');
        expect(cardOf(host).querySelector('dd').textContent).toBe('not analysedcell not divided');
        expect(fieldsOf(host)[0].closest('dd').textContent).toMatch(words);
        expect(host.querySelector('.sym-brick, .sym-cif-label')).toBeNull();
        // Reading is no fault; every other reason is listed among the page's problems.
        expect(/The cell is not divided/.test(host.querySelector('.ui-issues')?.textContent ?? '')).toBe(problem);
        await act(async () => root.unmount());
    });

    it('the card with very broad motion gets its sentence', async () => {
        const { host, root } = await mount(<Card structure={boxes(PEROVSKITE, cubic(3.9), [2, 2, 2], { M: 4, sd: 0.5 }).file} />);
        for (const input of fieldsOf(host)) await set(input, '2');
        expect(cardOf(host).textContent).toMatch(/[23]\.\d % of the atoms lie more than halfway to the next place of their element/);
        await act(async () => root.unmount());
    });

    it('the Copilot: the symmetry block names the division, and its sites are the folded ones', () => {
        const folded = foldStructure(perovskite, [2, 2, 2]);
        const run = copilotRun({ ...loaded, folded });
        expect(run.props.structure).toBe(perovskite);
        expect(run.props.symmetry).toMatchObject({ spaceGroup: 'Pm-3m', fold: { ...folded.fold, basis: folded.basis } });
        const context = buildRunContext(run.props);
        expect(context.structure.supercell).toEqual([3, 3, 3]);
        expect(context.symmetry.folded_cell).toEqual({
            file_cell_divided_by: [2, 2, 2],
            atoms_past_halfway_share: 0,
            note: expect.stringMatching(/detect_symmetry.*use the file's cell/)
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
        // While the atoms are read the block says why there is no group; without a fold it is what it was.
        expect(buildRunContext(copilotRun({ ...loaded, folded: foldStructure(null, [2, 2, 2]) }).props).symmetry)
            .toMatchObject({ space_group: 'not analysed', note: `The cell is not divided: ${READING}.` });
        const plain = copilotRun(loaded);
        expect(copilotRun({ ...loaded, folded: null }).props.symmetry).toEqual(plain.props.symmetry);
        expect(plain.props.symmetry).not.toHaveProperty('fold');
        expect(buildRunContext(plain.props).symmetry).not.toHaveProperty('folded_cell');
    });

    it('every atom is read only while a repeat is set, for the model it was asked for: by the worker, or from the server', async () => {
        const seen = [];
        const Probe = (props) => {
            seen.push(useEveryAtom(props));
            return null;
        };
        const text = ['Number of atoms: 2', 'Supercell dimensions: 1 1 1', 'Lattice vectors (Ang):', '4 0 0', '0 4 0', '0 0 4', 'Atoms:',
            '1 Na [1] 0 0 0 1 0 0 0', '2 Cl [1] 0.5 0.5 0.5 2 0 0 0'].join('\n');
        const localRun = { structureFile: { path: 'run/two.rmc6f', sourceFile: { text: async () => text } } };
        // The structure worker, in this thread; it is asked for every point (no maxPoints).
        const asked = [];
        vi.stubGlobal('Worker', class {
            postMessage(message) {
                asked.push(message);
                handleStructureMessage(message).then((result) => this.onmessage({ data: { result } }), (error) => this.onmessage({ data: { error: error.message } }));
            }

            terminate() {}
        });
        const server = { source: 'run/two.rmc6f', points: 'the server\'s' };
        const get = vi.spyOn(axios, 'get').mockResolvedValue({ data: server });
        const { root } = await mount(<Probe localRun={localRun} modelKey={1} wanted={false} />);
        expect([seen.at(-1), asked]).toEqual([null, []]);
        await act(async () => root.render(<Probe localRun={localRun} modelKey={1} wanted />));
        expect(seen.at(-1)).toMatchObject({ source: 'run/two.rmc6f', sampledAtoms: 2 });
        expect([asked, get.mock.calls]).toEqual([[{ id: 1, file: localRun.structureFile }], []]);
        // Another configuration: the earlier read is not its own, so there is none until the new one has come.
        const reads = seen.length;
        await act(async () => root.render(<Probe localRun={localRun} modelKey={2} wanted />));
        expect([seen[reads], asked.length]).toEqual([null, 2]);
        expect(seen.at(-1)).toMatchObject({ sampledAtoms: 2 });
        // A server folder; a save caught half written and a failed request say so.
        await act(async () => root.render(<Probe directory="run" modelKey={3} wanted />));
        expect(get).toHaveBeenCalledWith(expect.stringMatching(/\/api\/structure$/), { params: { dir: 'run' } });
        expect(seen.at(-1)).toBe(server);
        get.mockResolvedValue({ data: { ...server, parseReport: { declaredAtoms: 9, parsedAtoms: 2 } } });
        await act(async () => root.render(<Probe directory="run" modelKey={4} wanted />));
        expect(seen.at(-1)).toEqual({ failed: 'every atom could not be read (the file is not complete)' });
        get.mockRejectedValue({ response: { data: { error: 'No .rmc6f file' } } });
        await act(async () => root.render(<Probe directory="run" modelKey={5} wanted />));
        expect(seen.at(-1)).toEqual({ failed: 'every atom could not be read (No .rmc6f file)' });
        await act(async () => root.unmount());
        get.mockRestore();
        vi.unstubAllGlobals();
    });
});
