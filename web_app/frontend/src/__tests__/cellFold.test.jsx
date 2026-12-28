// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang
/* @vitest-environment jsdom */

// The Detected SG card's cell repeats (cellFold.js): a box set up with a supercell as its
// "unit cell" is folded on into the true cell. The known answer is the same box written with
// the true cell as its unit cell: the same atoms, so the same average sites.

import { describe, expect, it } from 'vitest';
import { act } from 'react';
import { createRoot } from 'react-dom/client';
import { structureFromRmc6f } from '../browserData';
import { foldStructure } from '../cellFold';
import ModelSummary from '../components/ModelSummary';
import { copilotRun } from '../copilotRun';
import { buildClarifier } from '../llm/copilot/clarify';
import { buildRunContext } from '../llm/context/runContext';
import { brickCif } from '../symmetryCif';
import { describeSymmetry, toleranceLadder } from '../symmetryModel';

globalThis.IS_REACT_ACT_ENVIRONMENT = true;

const cubic = (a) => [[a, 0, 0], [0, a, 0], [0, 0, a]];
const F = [[0, 0, 0], [0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]];
const PEROVSKITE = [['Sr', [0, 0, 0]], ['Ti', [0.5, 0.5, 0.5]], ['O', [0, 0.5, 0.5]], ['O', [0.5, 0, 0.5]], ['O', [0.5, 0.5, 0]]];
const SALT = [...F.map((x) => ['Na', x]), ...F.map(([x, y, z]) => ['Cl', [x + 0.5, y, z]])];

/**
 * One invented box written twice. `motif` fills the true cell (rows `cell`, Å), which repeats
 * `n` times along a, b, c in the cell the run was set up with, and that `M` times in the box;
 * every atom is moved by `sd` Å (rms, each axis). `element(el, m, part)` names the atom of
 * motif entry m in part `part` of the set-up cell, or leaves it out.
 * @returns {{ file: object, answer: object }} the box with the set-up cell (its site numbers
 *   run over the parts) and with the true cell (the motif's site numbers)
 */
function boxes(motif, cell, n, { M = 3, sd = 0.08, element = (el) => el } = {}) {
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
                const name = element(el, m, part);
                const at = x.map((v, i) => ((v + sub[i] + n[i] * box[i] + sd * normal() / Math.hypot(...cell[i])) / repeats[i] + 1) % 1);
                if (!name) return;
                const line = `${name} [1] ${at.map((v) => v.toFixed(6)).join(' ')}`;
                rows.file.push(`${line} ${part * motif.length + m + 1} ${box.join(' ')}`);
                rows.answer.push(`${line} ${m + 1} ${box.map((v, i) => v * n[i] + sub[i]).join(' ')}`);
            });
            part += 1;
        });
    });
    const text = (lines, supercell) => ['(Version 6f format configuration file)', `Number of atoms: ${lines.length}`,
        `Supercell dimensions: ${supercell.join(' ')}`, 'Lattice vectors (Ang):',
        ...cell.map((row, i) => row.map((v) => v * repeats[i]).join(' ')), 'Atoms:',
        ...lines.map((line, i) => `${i + 1} ${line}`)].join('\n');
    return {
        file: structureFromRmc6f({ path: 'box.rmc6f', text: text(rows.file, [M, M, M]) }),
        answer: structureFromRmc6f({ path: 'box.rmc6f', text: text(rows.answer, repeats) })
    };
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
        // The file's `frac` is a circular mean, which the pooled moments do not give: the mean stands in.
        site.frac.forEach((v, i) => expect(Math.abs(cyclic(v - known.frac[i]))).toBeLessThan(1e-4));
    }
    const groups = (structure) => toleranceLadder(structure).map((brick) => brick.spaceGroup);
    expect(groups(folded)).toEqual(groups(answer));
    expect(describeSymmetry(folded)).toMatchObject({ spaceGroup: describeSymmetry(answer).spaceGroup });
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
        expect(folded.fold.cells).toEqual([2, 2, 2]);
        // Each site's mean is that of 27 atoms moved by 0.08 Å along each axis.
        expect(folded.fold.maxDistanceA).toBeGreaterThan(0.005);
        expect(folded.fold.maxDistanceA).toBeLessThan(0.08);
    });

    it('a swapped element gives a mixed site, a missing atom a partly empty one', () => {
        const { file, answer } = boxes(SALT, cubic(5.6), [2, 2, 2], {
            element: (el, m, part) => (m === 0 && part === 0 ? 'K' : m === 5 && part === 3 ? null : el)
        });
        const folded = foldStructure(file, [2, 2, 2]);
        expectKnownAnswer(folded, answer);
        expect(folded.basis.map((site) => site.elementCounts)).toContainEqual({ Na: 189, K: 27 });
        expect(folded.basis.filter((site) => site.count === 189)).toHaveLength(1);
    });

    it('an oblique cell, 2 × 1 × 3', () => {
        const cell = [[4.1, 0, 0], [-1.9, 4.4, 0], [0.8, -1.1, 5.2]];
        const motif = [['Sr', [0.02, 0.97, 0.99]], ['Ti', [0.47, 0.52, 0.55]], ['O', [0.98, 0.49, 0.03]]];
        const { file, answer } = boxes(motif, cell, [2, 1, 3]);
        expectKnownAnswer(foldStructure(file, [2, 1, 3]), answer);
    });
});

describe('which sites are laid together', () => {
    // Sites of a 2 × 1 × 1 cell, 8 × 4 × 4 Å, 10 atoms each.
    const sites = (rows) => ({
        source: 'rows.rmc6f', totalAtoms: 10 * rows.length, supercell: [10, 1, 1], latticeVectors: [[80, 0, 0], [0, 4, 0], [0, 0, 4]],
        basis: rows.map(([el, x, y = 0], i) => ({ el, referenceNumber: i + 1, frac: [x, y, 0], mean: [x, y, 0], covFrac: [[0, 0, 0], [0, 0, 0], [0, 0, 0]], dispA: 0, count: 10, elementCounts: { [el]: 10 } }))
    });
    const places = (rows) => foldStructure(sites(rows), [2, 1, 1]).basis
        .map((site) => [site.elementCounts, Number(site.mean[0].toFixed(4)), site.referenceNumber]);

    it('a site just across a part\'s border belongs to the place it lies at', () => {
        expect(places([['Na', 0.999], ['Na', 0.499]])).toEqual([[{ Na: 20 }, 0.998, 1]]);
        expect(places([['Na', 0.001], ['Na', 0.499]])).toEqual([[{ Na: 20 }, 0, 1]]);
    });

    it('a place takes one site from each part: the nearer one, and the other stays its own partly filled site', () => {
        // Sites 1 and 2 lie in the same part; site 3 is site 1's place in the other part.
        expect(places([['Na', 0.1], ['Na', 0.13], ['Na', 0.6]])).toEqual([[{ Na: 20 }, 0.2, 1], [{ Na: 10 }, 0.26, 2]]);
        expect(places([['Na', 0.13], ['Na', 0.1], ['Na', 0.6]])).toEqual([[{ Na: 10 }, 0.26, 1], [{ Na: 20 }, 0.2, 2]]);
    });

    it('however far: a site with no place of its own goes to the nearest one that lacks its part', () => {
        const folded = foldStructure(sites([['Na', 0.1], ['Na', 0.8]]), [2, 1, 1]);
        expect(folded.basis).toHaveLength(1);
        expect(folded.fold.maxDistanceA).toBeCloseTo(0.8, 9);   // 0.2 and 0.6 of 4 Å, each 0.8 Å from their mean
    });

    it('at one distance the same element is preferred, whatever the order of the sites', () => {
        // Na and K lie on one another in both parts.
        const rows = [['Na', 0.1], ['K', 0.1], ['K', 0.6], ['Na', 0.6]];
        const pure = [{ K: 20 }, { Na: 20 }];
        for (const order of [[0, 1, 2, 3], [3, 2, 1, 0], [1, 3, 0, 2]]) {
            const counts = places(order.map((k) => rows[k])).map(([elementCounts]) => elementCounts);
            expect(counts.sort((a, b) => (a.K ? -1 : 1) - (b.K ? -1 : 1))).toEqual(pure);
        }
    });
});

it('1 × 1 × 1 is the structure itself, and a cell without its sites is not folded', () => {
    const { file } = boxes(SALT, cubic(5.6), [2, 2, 2], { M: 1 });
    expect(foldStructure(file, [1, 1, 1])).toBe(file);
    for (const basis of [null, []]) {
        const omitted = { ...file, basis, basisOmitted: { sites: 5000, cap: 2000 } };
        const kept = foldStructure(omitted, [2, 2, 2]);
        expect(kept).toMatchObject({ ...omitted, fold: { cells: [2, 2, 2], refused: expect.stringMatching(/not divided/) } });
        expect(describeSymmetry(kept)).toEqual(describeSymmetry(omitted));
    }
});

describe('the card and the Copilot read the folded cell; everything else keeps the file\'s', () => {
    const { file } = boxes(SALT, cubic(5.6), [2, 2, 2]);
    const perovskite = boxes(PEROVSKITE, cubic(3.9), [2, 2, 2]).file;
    const loaded = { name: 'box', files: [], structure: perovskite, structurePath: null, settings: null, engine: null };

    it('the card: three whole numbers from 1 to 8, taken on Enter', async () => {
        const host = document.createElement('div');
        const root = createRoot(host);
        await act(async () => root.render(<ModelSummary structure={file} />));
        const fields = ['a', 'b', 'c'].map((axis) => host.querySelector(`[aria-label="Cell repeats along ${axis}"]`));
        const set = async (input, value) => {
            await act(async () => {
                Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set.call(input, value);
                input.dispatchEvent(new Event('input', { bubbles: true }));
            });
            await act(async () => input.dispatchEvent(new KeyboardEvent('keydown', { key: 'Enter', bubbles: true })));
        };
        const card = () => host.querySelector('[data-copilot-card="detected-sg"]').textContent;
        const repeats = () => fields[0].closest('dd').textContent;
        expect(fields.map((input) => input.value)).toEqual(['1', '1', '1']);
        expect(card()).toContain('not analysed');
        expect(repeats()).toBe('abc');
        for (const input of fields) await set(input, '2');
        expect(card()).toContain('Fm-3m');
        expect(repeats()).toMatch(/^abccell 5\.6 × 5\.6 × 5\.6 Å · sites laid together from up to 0\.0\d+ Å$/);
        expect(host.querySelector('.sym-cif-label').textContent).toBe('CIF · Fm-3m');
        for (const refused of ['0', '9', '1.5', '']) {
            await set(fields[0], refused);
            expect(fields[0].value).toBe('2');
        }
        await act(async () => root.unmount());
    });

    it('the Copilot: the symmetry block names the division, and its sites are the folded ones', () => {
        const run = copilotRun(loaded, { foldCells: [2, 2, 2] });
        const folded = foldStructure(perovskite, [2, 2, 2]);
        expect(run.view.foldCells).toEqual([2, 2, 2]);
        expect(run.props.structure).toBe(perovskite);
        expect(run.props.symmetry).toMatchObject({ spaceGroup: 'Pm-3m', fold: { ...folded.fold, basis: folded.basis } });
        const context = buildRunContext(run.props);
        expect(context.structure.supercell).toEqual([3, 3, 3]);
        expect(context.symmetry.folded_cell).toEqual({
            file_cell_divided_by: [2, 2, 2],
            largest_distance_laid_together_A: Number(folded.fold.maxDistanceA.toPrecision(2)),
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
    });

    it('1 × 1 × 1: the view, the symmetry and the context are what they were', () => {
        const plain = copilotRun(loaded);
        const named = copilotRun(loaded, { foldCells: [1, 1, 1] });
        expect(named.view).toEqual(plain.view);
        expect(plain.view).not.toHaveProperty('foldCells');
        expect(named.props.symmetry).toEqual(plain.props.symmetry);
        expect(plain.props.symmetry).not.toHaveProperty('fold');
        expect(buildRunContext(plain.props).symmetry).not.toHaveProperty('folded_cell');
        for (const foldCells of [[2, 2], [0, 1, 1], [9, 1, 1], [1.5, 1, 1]]) expect(() => copilotRun(loaded, { foldCells })).toThrow(RangeError);
    });
});
