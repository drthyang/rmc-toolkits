// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang
/* @vitest-environment jsdom */

import { expect, it, onTestFinished, vi } from 'vitest';
import { act, createElement } from 'react';
import { createRoot } from 'react-dom/client';
import ModelSummary from '../components/ModelSummary';
import * as finder from '../symmetry';
import { STRUCTURES, redescribe, tetragonalCell, withNoise } from './fixtures/symmetryStructures';
import { describeSymmetry, toleranceLadder } from '../symmetryModel';
import { brickCif, brickTolerance } from '../symmetryCif';
import { shiftAnalysis, symmetryShifts } from '../symmetryShift';
import { foldStructure } from '../cellFold';
import { copilotRun } from '../copilotRun';
import { buildClarifier } from '../llm/copilot/clarify';
import { buildRunContext } from '../llm/context/runContext';
import { buildCopilotTools, summarizeSymmetry } from '../copilotTools';

globalThis.IS_REACT_ACT_ENVIRONMENT = true;

function doubled(seed, sigma = 0.03) {
    const A = tetragonalCell(4, 8);
    const basis = [0, 1].flatMap(half => STRUCTURES.perovskite().basis.map(({ el, frac: [x, y, z] }, i) => ({
        el, frac: [x, y, (z + half) / 2], referenceNumber: half * 5 + i + 1, count: 1, elementCounts: { [el]: 1 }
    })));
    return {
        latticeVectors: A, supercell: [1, 1, 1], elementCounts: { Sr: 2, Ti: 2, O: 6 },
        basis: seed ? withNoise({ A, basis }, sigma, seed).basis : basis
    };
}

const signature = g => [g.spaceGroup, !!g.primitive, g.nSpace];
const evidence = g => [...signature(g), g.pooledFit];

it.each([2, 20])('keeps distinct, contiguous steps through primitive retries (seed %i)', seed => {
    const model = doubled(seed);
    const ladder = toleranceLadder(model);
    expect(ladder[0].from).toBe(0);
    expect(ladder.at(-1)).toMatchObject({ to: 1, spaceGroup: 'Pm-3m', primitive: true, nSpace: 48 });
    for (const [i, b] of ladder.entries()) {
        if (i) {
            expect(b.from).toBe(ladder[i - 1].to);
            expect(evidence(b)).not.toEqual(evidence(ladder[i - 1]));
        }
        const cif = brickCif(model, b).text;
        expect(cif).toContain('Space group: ' + b.spaceGroup.replace('≥', '>=') + (b.spaceGroupNumber ? ' (No. ' + b.spaceGroupNumber + ')' : ';'));
        expect(cif).toContain('#   ' + b.nSpace + ' operation');
        for (const t of [b.from, brickTolerance(b), (b.from + b.to) / 2]) {
            expect(evidence(describeSymmetry(model, t))).toEqual(evidence(b));
        }
    }
});

it.each([0.03, 3e-7, 6e-9])('splits an unchanged input bound where the separate pooled fit changes (noise %s Å)', async sigma => {
    const structure = doubled(20, sigma);
    const ladder = toleranceLadder(structure);
    const bounds = ladder.filter(b => b.spaceGroup === '≥ Pmm2');
    expect(bounds.map(evidence)).toEqual([['≥ Pmm2', false, 8, 'R3'], ['≥ Pmm2', false, 8, 'R3m']]);
    const [first, second] = bounds;
    expect(first.to).toBe(second.from);
    if (sigma === 0.03) expect(second.from).toBeCloseTo(0.0856909706, 9);
    else expect(second.to - first.from).toBeLessThan(1e-6);
    const toleranceA = second.from - 2e-9;
    const before = describeSymmetry(structure, toleranceA);
    expect(before.pooledFit).toBe('R3');
    expect(describeSymmetry(structure, second.from).pooledFit).toBe('R3m');
    expect(() => brickCif(structure, { ...second, pooledFit: first.pooledFit })).toThrow(/selected step/);

    const run = { structure, symmetry: { ...before, toleranceA, ladder } };
    const context = buildRunContext(run).symmetry;
    const ask = buildClarifier(run).beforeTurn('What is the space group?');
    const card = document.createElement('div');
    const root = createRoot(card);
    onTestFinished(async () => { await act(async () => root.unmount()); });
    await act(async () => root.render(createElement(ModelSummary, { structure })));
    expect(context.tolerance_A).toBeLessThan(context.ladder[ladder.indexOf(second)].holds_A[0]);
    for (const b of bounds) {
        expect(brickTolerance(b) + 1e-9).toBeLessThan(b.to);
        expect(evidence(describeSymmetry(structure, b.from))).toEqual(evidence(b));
        const text = brickCif(structure, b).text;
        expect(text).toContain(`pooled sites fit ${b.pooledFit}.`);
        expect(text).toContain(`holds from ${b.from.toFixed(10)} to ${b.to.toFixed(10)} A`);
        const [from, to] = context.ladder[ladder.indexOf(b)].holds_A;
        expect(from).toBeLessThan(to);
        expect(context.note).toContain(`≥ Pmm2 from ${from} to ${to} Å with ${b.pooledFit} on pooled sites`);
        const label = `≥ Pmm2 (separate pooled fit ${b.pooledFit})`;
        const index = ask.request.options.findIndex(o => o.label === label);
        expect(index).toBeGreaterThanOrEqual(0);
        expect(ask.choices[index].apply()).toContain(`${label}, which holds from ${from} to ${to} Å`);
        const button = card.querySelectorAll('.sym-brick')[ladder.indexOf(b)];
        expect(button.title).toContain(`separate pooled fit ${b.pooledFit} `);
        await act(async () => button.click());
        expect(button.getAttribute('aria-pressed')).toBe('true');
        expect(card.textContent).toContain(`pooled sites fit ${b.pooledFit}.`);
    }
});

it.each([
    [0.5, [[0.5, 1e7]]],
    [1, [[1, Infinity]]],
    [1.1, [[1, Infinity], [1.1, 1e7]]]
])('estimates each required pass only once at a limit of %s Å', (limit, passes) => {
    const estimate = vi.spyOn(finder, 'operationEstimate');
    try {
        toleranceLadder({ latticeVectors: tetragonalCell(4, 5), supercell: [1, 1, 1],
            basis: [{ el: 'O', frac: [0, 0, 0] }] }, limit);
        expect(estimate.mock.calls.map(args => [args[2], args[5] ?? Infinity])).toEqual(passes);
    } finally {
        estimate.mockRestore();
    }
});

it('counts to the operation cap before judging work when selecting a rule', () => {
    const { A, basis } = STRUCTURES.rocksalt();
    const budget = finder.operationEstimate(A, basis, 0.2, 48, null, 1, { countFirst: true });
    expect(budget).toMatchObject({ operations: 96, exceeds: true });
});

it('still refuses a sub-1 Å search over the work limit even when its operation count fits', () => {
    const structure = { latticeVectors: tetragonalCell(4, 4), supercell: [1, 1, 1],
        basis: Array.from({ length: 65 }, (_, i) => ({ el: 'O', frac: [i * 0.0001, 0, 0] })) };
    expect(describeSymmetry(structure, 0.2, 0.5).reason).toContain('possible partners');
    expect(toleranceLadder(structure, 0.5)).toEqual([]);
});

it('retains a count change under the same name in the same cell', () => {
    // A second copy displaced by 0.024 Å on Ti. The orthorhombic axes
    // already test every rotation of the smaller lattice.
    const model = {
        latticeVectors: [[4, 0, 0], [0, 5, 0], [0, 0, 12]], supercell: [1, 1, 1],
        basis: [0, 1].flatMap(h => [
            { el: 'Sr', frac: [0.01, 0.01, 0.02 + h * 0.5] },
            { el: 'Ti', frac: [0.27, 0.18, 0.12 + h * 0.502] },
            { el: 'O', frac: [0.45, 0.41, 0.23 + h * 0.5] }
        ])
    };
    const steps = toleranceLadder(model, 0.1);
    expect(steps.map(signature)).toEqual([['P1', false, 1], ['P1', false, 2]]);
    for (const b of steps) expect(signature(describeSymmetry(model, b.from, 0.1))).toEqual(signature(b));
});

it('keeps the verified threefold when the input cell also finds a mirror', () => {
    const model = doubled(20);
    expect(describeSymmetry(model, 0.060).pointGroup).toBe('3');
    const next = describeSymmetry(model, 0.069);
    // No verified common group. The input mirror is a lower bound, while
    // the threefold remains independently verified on the pooled positions.
    expect(next).toMatchObject({ spaceGroup: '≥ Pm', spaceGroupNumber: null, pooledFit: 'R3' });
    const ladder = toleranceLadder(model);
    const step = ladder.findLast(b => b.from <= 0.069);
    const symmetry = { ...describeSymmetry(model), ladder };
    expect(buildRunContext({ structure: model, symmetry }).symmetry.note).toContain('R3 on pooled sites');
    expect(step).toMatchObject({ spaceGroup: next.spaceGroup, pooledFit: 'R3' });
    expect(brickCif(model, step).text).toContain('pooled sites fit R3');
    expect(buildRunContext({ structure: model, symmetry: next }).symmetry.note).toContain('pooled sites fit R3');
    expect(summarizeSymmetry(next, 0.069).checks.some(c => c.text.includes('pooled sites fit R3'))).toBe(true);
});

it('keeps a narrow input-cell CIF within its brick', () => {
    const model = doubled(2, 3e-7);
    const b = toleranceLadder(model).at(-2);
    expect(b.to - b.from).toBeLessThan(1e-6);
    expect(brickTolerance(b)).toBeLessThan(b.to);
    expect(brickCif(model, b).text).toContain('Space group: P-4m2 (No. 115)');
});

it('offers one real reference or all six oxygen file sites', () => {
    const structure = doubled();
    const ask = buildClarifier({ structure, symmetry: describeSymmetry(structure) }).beforeTurn('Displacement directions of O atoms?');
    expect(ask.request.options.at(-1).label).toBe('All 6 O sites pooled');
    expect(ask.request.options[0].description).toMatch(/file site .*pooled/);
    const ref = Number(ask.choices[0].apply().match(/site_ref (\d+) /)[1]);
    expect(structure.basis.find(site => site.referenceNumber === ref).el).toBe('O');
    expect(ask.choices[0].apply()).not.toContain('equivalent by symmetry');
});

it('measures both groups on the ten input sites', async () => {
    const structure = doubled();
    const shifts = symmetryShifts(structure);
    expect(shifts.parent?.spaceGroup).toBe('≥ P4/mmm');
    expect(shifts.sites.map(s => s.referenceNumber).sort((a, b) => a - b)).toEqual(structure.basis.map(s => s.referenceNumber));
    expect(shifts.sites.every(s => s.length < 1e-10)).toBe(true);
    const tool = buildCopilotTools({ structure }).find(t => t.name === 'measure_symmetry_lowering');
    const { data, checks, facts } = await tool.run({});
    expect(facts.lowering).toMatchObject({ parent: '≥ P4/mmm', lower: '≥ P4/mmm' });
    expect(checks.some(c => c.text.includes('input cell gives ≥ P4/mmm'))).toBe(true);
    expect(data.sites).toHaveLength(10);
    expect(data.parent.space_group).toBe('≥ P4/mmm');
    expect(data.lower.space_group).toBe(data.parent.space_group);
    expect(data.note).toMatch(/input cell/i);
});

// A single copy of each site, so the file coordinates are its site means.
function withPoints(model) {
    const points = model.basis.map(({ el, referenceNumber, frac: [boxX, boxY, boxZ] }) =>
        ({ element: el, referenceNumber, boxX, boxY, boxZ }));
    return { ...model, points, totalAtoms: points.length };
}

it('declines both shift searches on a manual fold that still allows a primitive retry', async () => {
    const model = doubled(20);
    const { A, basis } = redescribe({ A: model.latticeVectors, basis: model.basis }, [[2, 0, 0], [0, 1, 0], [0, 0, 1]]);
    const file = withPoints({ latticeVectors: A, supercell: [1, 1, 1],
        basis: basis.map((s, i) => ({ ...s, referenceNumber: i + 1, count: 1, elementCounts: { [s.el]: 1 } })) });
    const folded = foldStructure(file, [2, 1, 1]);
    expect(folded.basis).toHaveLength(10);
    expect(describeSymmetry(folded, 0.069)).toMatchObject({ spaceGroup: '≥ Pm', pooledFit: 'R3' });
    expect(describeSymmetry(folded, 0.060).primitive).toBeTruthy();
    for (const tol of [0.069, 0.060]) {
        const result = shiftAnalysis(folded, tol);
        expect(result.skipped).toBe(true);
        expect(result.reason).toMatch(/folded.*individual shifts/i);
        expect(result.sg).toBeUndefined();
        expect(symmetryShifts(folded, tol)).toEqual(result);
    }
    const tool = buildCopilotTools({ structure: folded }).find(t => t.name === 'measure_symmetry_lowering');
    const result = await tool.run({ parent_tolerance_A: 0.069, tolerance_A: 0.060 });
    expect(result.data).toEqual({});
    expect(result.checks).toEqual([{ level: 'warn', text: expect.stringMatching(/folded.*individual shifts/i) }]);
    expect(result.facts).toBeUndefined();
});

it('uses the ten original sites for both shift searches when the card folds them into five', async () => {
    const structure = withPoints(doubled(20));
    const run = copilotRun({ structure, foldCells: [1, 1, 2] });
    expect(run.props.symmetry.fold.basis).toHaveLength(5);
    const parent = shiftAnalysis(structure, 0.069);
    const lower = shiftAnalysis(structure, 0.060);
    expect(parent.sg).toMatchObject({ spaceGroup: '≥ Pm', nSpace: 4 });
    expect(lower.sg).toMatchObject({ spaceGroup: '≥ P1', nSpace: 2 });
    for (const analysis of [parent, lower]) {
        expect(analysis.sg.primitive).toBeUndefined();
        expect(analysis.basis.map(s => s.referenceNumber)).toEqual(structure.basis.map(s => s.referenceNumber));
    }
    const tool = run.tools.find(t => t.name === 'measure_symmetry_lowering');
    const result = await tool.run({ parent_tolerance_A: 0.069, tolerance_A: 0.060 });
    expect(result.facts.lowering).toMatchObject({ parent: parent.sg.spaceGroup, lower: lower.sg.spaceGroup });
    expect(result.data.sites.map(s => s.ref).sort((a, b) => a - b)).toEqual(structure.basis.map(s => s.referenceNumber));
    expect(result.data.note).toMatch(/input cell/i);
});

it('keeps opposite Ti shifts at the translation threshold, including at the pass limit', async () => {
    const model = doubled();
    model.basis[1].frac[2] += 0.05 / 8;
    model.basis[6].frac[2] -= 0.05 / 8;
    for (const shifts of [symmetryShifts(model), symmetryShifts(model, 0.1)]) {
        expect(shifts.parent.basis).toBe('input');
        const ti = shifts.sites.filter(s => s.element === 'Ti').sort((a, b) => a.referenceNumber - b.referenceNumber);
        expect(ti[0].shift[2]).toBeCloseTo(0.05, 10);
        expect(ti[1].shift[2]).toBeCloseTo(-0.05, 10);
        expect(ti[0].orbit).toBe(ti[1].orbit);
    }
    const run = copilotRun({ structure: withPoints(model), foldCells: [1, 1, 2] });
    const tool = run.tools.find(t => t.name === 'measure_symmetry_lowering');
    const { data } = await tool.run({ parent_tolerance_A: 0.1, tolerance_A: 0.06 });
    expect(data.parent.space_group).toBe('≥ P4/mmm');
    expect(data.sites.find(s => s.ref === 2)).toMatchObject({ shift_A: 0.05, direction_uvw: [0, 0, 1] });
    expect(data.sites.find(s => s.ref === 7)).toMatchObject({ shift_A: 0.05, direction_uvw: [0, 0, -1] });
    for (const limit of [1, 0.1]) {
        const last = toleranceLadder(model, limit).at(-1);
        expect(last.from).toBeCloseTo(0.1, 10);
        expect(signature(last)).toEqual(['Pm-3m', true, 48]);
        expect(signature(describeSymmetry(model, 0.1, limit))).toEqual(signature(last));
        expect(brickCif(model, last, { tolMax: limit }).text).toContain('Pm-3m (No. 221)');
    }
});

it('averages both members of a translation-only orbit at its exact threshold', async () => {
    // The Ti in the second half is displaced by (0.06, 0, 0.08) Å.
    // P1 leaves the midpoint free. No other operation can force it.
    const structure = {
        latticeVectors: [[4, 0, 0], [0, 5, 0], [0, 0, 12]], supercell: [1, 1, 1],
        basis: [0, 1].flatMap(h => [
            { el: 'Sr', frac: [0.01, 0.01, 0.02 + h / 2] },
            { el: 'Ti', frac: [0.27 + h * 0.06 / 4, 0.18, 0.12 + h / 2 + h * 0.08 / 12] },
            { el: 'O', frac: [0.45, 0.41, 0.23 + h / 2] }
        ]).map((site, i) => ({ ...site, referenceNumber: i + 1 }))
    };
    const below = symmetryShifts(structure, 0.1 - 2e-9);
    expect(below.sites.every(s => s.length < 1e-10)).toBe(true);
    const at = symmetryShifts(structure, 0.1);
    expect(at.parent).toMatchObject({ basis: 'input', spaceGroup: 'P1' });
    expect(at.sites).toEqual(symmetryShifts(structure, 0.1 + 2e-9).sites);
    for (const [ref, sign] of [[2, -1], [5, 1]]) {
        const site = at.sites.find(s => s.referenceNumber === ref);
        expect(site.shift[0]).toBeCloseTo(sign * 0.03, 10);
        expect(site.shift[1]).toBeCloseTo(0, 10);
        expect(site.shift[2]).toBeCloseTo(sign * 0.04, 10);
    }
    const tool = buildCopilotTools({ structure }).find(t => t.name === 'measure_symmetry_lowering');
    const { data } = await tool.run({ parent_tolerance_A: 0.1, tolerance_A: 0.06 });
    expect(data.sites.find(s => s.ref === 2)).toMatchObject({ shift_A: 0.05, direction_uvw: [-1, 0, -0.44] });
    expect(data.sites.find(s => s.ref === 5)).toMatchObject({ shift_A: 0.05, direction_uvw: [1, 0, 0.44] });
});

it('counts minority atoms and skips references that do not contain the requested element', () => {
    const structure = doubled();
    const symmetry = describeSymmetry(structure);
    structure.basis[0].elementCounts.O = 1;
    structure.basis[0].count++;
    structure.elementCounts.O++;
    const oxygen = symmetry.orbits.find(o => o.element === 'O');
    symmetry.pooled[oxygen.members[0]].referenceNumber = 2; // Ti only
    const ask = buildClarifier({ structure, symmetry }).beforeTurn('Displacement directions of O atoms?');
    expect(ask.request.options.at(-1).label).toBe('All 7 O sites pooled');
    expect(ask.choices[0].apply()).not.toContain('site_ref 2 ');
});
