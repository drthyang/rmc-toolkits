// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// The Bond Geometry page's window warning (bondWindowCheck.js) against known
// neighbour counts: invented boxes counted by brute force, and the Demo.

import { beforeAll, describe, expect, it } from 'vitest';
import { bondsAtEdge, windowWarning } from '../bondWindowCheck';
import { inProcessEngine } from '../workers/pcaKdeWorker';
import { cutShellBox, LONG_OCTAHEDRA, OCTAHEDRA, TWO_KINDS } from './fixtures/cutShellBox';
import { loadDemoAssistantRun } from './modelVisible/helpers';

const request = ([r12Min, r12Max], rest = {}) => ({ end1: 'Ne', apex: 'Kr', end2: 'Ne', r12Min, r12Max, ...rest });
const warn = (box, window, { partials = true, ...rest } = {}) => windowWarning(
    box.triplets(request(window, rest)), { partials: partials ? box.partials : null, structure: box.structure }
);
const heldAndWhole = (text) => text.match(/holds (\d+\.\d+) .* holds (\d+\.\d+)/).slice(1).map(Number);

describe('a window that cuts a shell of an invented box', () => {
    // Kr–Ne 2.00 and 1.9525 Å: the page's default 2–3 Å window holds about 3
    // and 1.7 of the 6 neighbours.
    it.each([[4, 2.5, 3.5], [3.905, 1.4, 2.1]])('cubic, %s Å cell: about half or a third of 6 neighbours', (a, low, high) => {
        const box = cutShellBox({ ...OCTAHEDRA, cell: [a, a, a] });
        const held = box.neighbours(2, 3);
        expect(held).toBeGreaterThan(low);
        expect(held).toBeLessThan(high);
        expect(box.neighbours(1.5, 2.6)).toBe(6);
        const { line, details } = warn(box, [2, 3]);
        expect(line).toBe('Only part of the Ne shell is counted');
        const [inWindow, whole] = heldAndWhole(details[1]);
        expect(Math.abs(inWindow - held)).toBeLessThan(0.05);
        expect(Math.abs(whole - 6)).toBeLessThan(0.05);
        expect(warn(box, [2, 3], { partials: false }).line).toBe('The window may miss part of the Ne shell');
        // Cut from above, the shell is cut as well; whole, it is not.
        expect(warn(box, [1.5, 2])).not.toBeNull();
        expect(warn(box, [1.5, 2.6])).toBeNull();
        expect(warn(box, [1.5, 2.6], { partials: false })).toBeNull();
    });

    it('names the window that cuts when B–C has its own', () => {
        const box = cutShellBox(OCTAHEDRA);
        const { line, details } = warn(box, [1.6, 2.6], { r23Min: 2, r23Max: 2.6 });
        expect(line).toBe('Only part of the Ne shell is counted');
        expect(details).toHaveLength(2);
        expect(details[1]).toContain('B–C 2.00–2.60 Å holds');
        const both = warn(box, [1.6, 2], { r23Min: 2, r23Max: 2.6 });
        expect(both.line).toBe(line);
        expect(both.details[1]).toContain('A–B 1.60–2.00 Å holds');
        expect(both.details[2]).toContain('B–C 2.00–2.60 Å holds');
    });
});

describe('a window that ends in an empty gap', () => {
    it('two kinds of Kr, 6 and 3 neighbours: uneven counts alone are no cut', () => {
        const box = cutShellBox(TWO_KINDS, { n: 3 });
        const result = box.triplets(request([1.6, 2.6]));
        expect(result.coordinationSummary).toMatchObject({ mean: 4.5, modalShare: 0.5 });
        expect(warn(box, [1.6, 2.6], { partials: false })).toBeNull();
        expect(warn(box, [1.6, 2.6])).toBeNull();
        expect(warn(box, [2, 2.6], { partials: false })).not.toBeNull();
    });

    it('4 short and 2 long bonds: silent in the gap between them, not inside either peak', () => {
        const box = cutShellBox(LONG_OCTAHEDRA, { sigma: 0.03 });
        expect(box.neighbours(1.6, 2.15)).toBe(4);
        expect(warn(box, [1.6, 2.15])).toBeNull();
        expect(warn(box, [1.6, 2.35])).not.toBeNull();
        expect(warn(box, [1.95, 2.6])).not.toBeNull();
    });

    it('no bond in the window, or no result: nothing to warn about', () => {
        const box = cutShellBox(OCTAHEDRA);
        expect(warn(box, [2.4, 2.8])).toBeNull();
        expect(windowWarning(null)).toBeNull();
    });
});

describe('bondsAtEdge', () => {
    const lengths = (counts) => ({ counts, count: counts.reduce((sum, count) => sum + count, 0) });
    const bins = (at) => Array.from({ length: 40 }, (_, i) => at[i] ?? 0);
    it('needs 1 % of the bonds within 0.05 Å of an end', () => {
        // 1 Å in 40 bins: the strip is two bins.
        expect(bondsAtEdge(lengths(bins({ 1: 1, 20: 99 })), [2, 3])).toBe(true);
        expect(bondsAtEdge(lengths(bins({ 1: 1, 20: 100 })), [2, 3])).toBe(false);
        expect(bondsAtEdge(lengths(bins({ 2: 50, 20: 50 })), [2, 3])).toBe(false);
        expect(bondsAtEdge(lengths(bins({ 38: 1, 20: 99 })), [2, 3])).toBe(true);
        expect(bondsAtEdge(lengths(bins({})), [2, 3])).toBe(false);
    });
});

describe('the Demo', () => {
    let run;
    let engine;
    beforeAll(async () => {
        const demo = await loadDemoAssistantRun();
        run = { partials: demo.run.plotFiles.find((file) => file.plotKind === 'pdf_partials').plotData, structure: demo.run.structure };
        engine = inProcessEngine(demo.rmc6fText);
    });
    const demoWarn = async (apex, end, r12Min, r12Max, sources = run) => windowWarning(
        await engine('triplets', { end1: end, apex, end2: end, r12Min, r12Max, binWidth: 1 }), sources
    );

    // The page's default 2–3 Å window. Half of the Se have no Ga at all, which
    // the counts alone read as a cut.
    it.each([['Ta', 'Se'], ['Ga', 'Se'], ['Se', 'Ta'], ['Se', 'Ga']])('%s–%s in the default window: silent, with partials or without', async (apex, end) => {
        expect(await demoWarn(apex, end, 2, 3)).toBeNull();
        expect(await demoWarn(apex, end, 2, 3, {})).toBeNull();
    });

    it('Ga–Se in 2.4–3.0 Å: 2.56 of 4 neighbours', async () => {
        const { line, details } = await demoWarn('Ga', 'Se', 2.4, 3);
        expect(line).toBe('Only part of the Se shell is counted');
        const [held, whole] = heldAndWhole(details[1]);
        expect(held).toBeCloseTo(2.56, 1);
        expect(Math.abs(whole - 4)).toBeLessThan(0.05);
        expect((await demoWarn('Ga', 'Se', 2.4, 3, {})).line).toBe('The window may miss part of the Se shell');
    });
});
