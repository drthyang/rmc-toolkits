// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// The Bond Geometry page's window warning (bondWindowCheck.js) against known
// neighbour counts: invented boxes counted by brute force, and the Demo.

import { beforeAll, describe, expect, it } from 'vitest';
import { windowWarning } from '../bondWindowCheck';
import { inProcessEngine } from '../workers/pcaKdeWorker';
import { centres, cutShellBox, LONG_OCTAHEDRA, OCTAHEDRA, TWO_KINDS } from './fixtures/cutShellBox';
import { loadDemoAssistantRun } from './modelVisible/helpers';

const request = ([r12Min, r12Max], rest = {}) => ({ end1: 'Ne', apex: 'Kr', end2: 'Ne', r12Min, r12Max, ...rest });
const warn = (box, window, { partials = true, ...rest } = {}) => windowWarning(
    box.triplets(request(window, rest)), { partials: partials ? box.partials : null, structure: box.structure }
);
const heldAndWhole = (text) => text.match(/holds? (\d+\.\d+) .* holds (\d+\.\d+)/).slice(1).map(Number);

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

    it('does not depend on the other end of the window', () => {
        // Four bonds at 2.04 Å and two at 1.95: each window counts the four.
        const box = cutShellBox(centres([2.04, 2.04, 2.04, 2.04, 1.95, 1.95]), { n: 2, sigma: 0 });
        [3, 3.4, 4].forEach((top) => {
            expect(box.neighbours(2, top)).toBe(4);
            const { line, details } = warn(box, [2, top]);
            expect(line).toBe('Only part of the Ne shell is counted');
            expect(heldAndWhole(details[1])[0]).toBe(4);
        });
    });

    it('gives the count the page shows, not the smoothed one of g(r)', () => {
        // Two bonds each at 1.9, 2.0 and 2.1 Å: the end at 2.0 Å halves its peak in g(r).
        const box = cutShellBox(centres([1.9, 1.9, 2, 2, 2.1, 2.1]), { n: 2, sigma: 0 });
        const mean = box.triplets(request([2, 3])).coordinationSummary.mean;
        expect(mean).toBe(4);
        expect(warn(box, [2, 3]).details[1]).toContain('2.00–3.00 Å holds 4.00 Ne per Kr');
        // All six on the end: counted, though g(r) puts half of them outside.
        const onEnd = cutShellBox(centres([2, 2, 2, 2, 2, 2]), { n: 2, sigma: 0 });
        expect(onEnd.triplets(request([2, 3])).coordinationSummary.mean).toBe(6);
        expect(warn(onEnd, [2, 3])).toBeNull();
        // Half a neighbour of six is lost; g(r) alone would say more than three.
        const half = cutShellBox(centres([1.95, 2, 2, 2, 2, 2], [2, 2, 2, 2, 2, 2]), { n: 2, sigma: 0 });
        expect(half.triplets(request([2, 3])).coordinationSummary.mean).toBe(5.5);
        expect(warn(half, [2, 3])).toBeNull();
    });

    it('never warns where the shared cut rule does not', () => {
        // One of six lies 0.005 Å outside; g(r) puts a part of it inside, short of the rule's 15 %.
        const near = cutShellBox(centres([1.995, 2.1, 2.1, 2.1, 2.1, 2.1]), { n: 2, sigma: 0 });
        expect(near.neighbours(2, 3)).toBe(5);
        expect(warn(near, [2, 3])).toBeNull();
        // Without g(r): bonds at the end, but most Kr still have the same number.
        const box = cutShellBox(OCTAHEDRA);
        expect(box.triplets(request([1.6, 2.15])).coordinationSummary.modalShare).toBeGreaterThan(0.6);
        expect(warn(box, [1.6, 2.15], { partials: false })).toBeNull();
    });
});

describe('two windows', () => {
    const box = cutShellBox(OCTAHEDRA);

    it('when only B–C cuts, the coordination, which is A–B\'s, is not called partial', () => {
        const { line, details } = warn(box, [1.6, 2.6], { r23Min: 2, r23Max: 2.6 });
        expect(line).toBe('The B–C window holds only part of the Ne shell');
        expect(details).toHaveLength(2);
        expect(details[0]).toBe('Some Ne neighbours of Kr lie just outside the B–C window, so part of the shell is missing from the angle count and the mean angle.');
        expect(Math.abs(heldAndWhole(details[1])[0] - box.neighbours(2, 2.6))).toBeLessThan(0.01);
    });

    it('when only A–B cuts, the coordination is partial too', () => {
        const { line, details } = warn(box, [2, 2.6], { r23Min: 1.6, r23Max: 2.6 });
        expect(line).toBe('The A–B window holds only part of the Ne shell');
        expect(details[0]).toContain('missing from the coordination, the angle count and the mean angle');
    });

    it('neighbouring windows that hold the shell together: silent, with partials or without', () => {
        [[[1.6, 2], [2, 2.6]], [[1.6, 2.05], [1.95, 2.6]], [[2, 2.6], [1.6, 2]]].forEach(([ab, [r23Min, r23Max]]) => {
            expect(warn(box, ab, { r23Min, r23Max })).toBeNull();
            expect(warn(box, ab, { r23Min, r23Max, partials: false })).toBeNull();
        });
    });

    it('two windows that together miss a part say how much they hold together', () => {
        const { line, details } = warn(box, [1.6, 1.9], { r23Min: 1.9, r23Max: 2 });
        expect(line).toBe('The two windows hold only part of the Ne shell');
        expect(details[0]).toContain('lie just outside both windows');
        const count = (lo, hi) => box.neighbours(lo, hi).toFixed(2);
        expect(details[1]).toContain(`A–B 1.60–1.90 Å holds ${count(1.6, 1.9)} and B–C 1.90–2.00 Å ${count(1.9, 2)} Ne per Kr; the whole shell`);
        // What lies between two windows is lost as well; what both hold is not counted twice.
        expect(warn(box, [1.6, 1.95], { r23Min: 2.05, r23Max: 2.6 })).not.toBeNull();
        expect(warn(box, [1.6, 2], { r23Min: 1.7, r23Max: 2 })).not.toBeNull();
        expect(warn(box, [1.6, 1.95], { r23Min: 1.8, r23Max: 1.95 }).details[1]).toContain(`B–C 1.80–1.95 Å ${count(1.8, 1.95)} Ne`);
    });
});

describe('two windows that overlap in part', () => {
    const sixBonds = cutShellBox(centres([2.02, 2.04, 2.06, 2.08, 2.1, 2.12]), { n: 2, sigma: 0 });
    it.each([[1.8, 2.05, 1.9, 2.1], [1.9, 2.1, 1.8, 2.05], [2.03, 2.07, 2.05, 2.2]])(
        'A–B %s–%s and B–C %s–%s hold five of six: the bonds in both count once', (lo, hi, r23Min, r23Max) => {
            const { line, details } = warn(sixBonds, [lo, hi], { r23Min, r23Max });
            expect(line).toBe('The two windows hold only part of the Ne shell');
            const count = (from, to) => sixBonds.neighbours(from, to).toFixed(2);
            expect(details[1]).toContain(`holds ${count(lo, hi)} and B–C ${r23Min.toFixed(2)}–${r23Max.toFixed(2)} Å ${count(r23Min, r23Max)} Ne per Kr`);
        }
    );
    it('silent when they miss half a neighbour of six, whichever comes first', () => {
        const half = cutShellBox(centres([1.92, 1.98, 2.04, 2.06, 2.08, 2.1], [1.98, 1.98, 2.04, 2.06, 2.08, 2.1]), { n: 2, sigma: 0 });
        expect(half.neighbours(1.95, 2.2)).toBe(5.5);
        expect(warn(half, [1.95, 2.05], { r23Min: 2.03, r23Max: 2.2 })).toBeNull();
        expect(warn(half, [2.03, 2.2], { r23Min: 1.95, r23Max: 2.05 })).toBeNull();
    });

    it('silent when they hold the six, or make up for a lost one from the next shell', () => {
        expect(warn(sixBonds, [1.8, 2.09], { r23Min: 2.05, r23Max: 2.2 })).toBeNull();
        // Four near 2 Å, a gap, two at 2.5: each window is short of the four, together they hold five.
        const box = cutShellBox(centres([1.95, 1.95, 2.05, 2.05, 2.6, 2.6]), { n: 2, sigma: 0 });
        const shell = warn(box, [2, 2.3]);
        expect(heldAndWhole(shell.details[1])).toEqual([2, 4]);
        expect(warn(cutShellBox(centres([1.9, 1.95, 2.05, 2.05, 2.6, 2.6]), { n: 2, sigma: 0 }), [1.93, 2], { r23Min: 2.03, r23Max: 2.7 })).toBeNull();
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

    it('bonds exactly on an end are in the window, though g(r) puts half of them just outside', () => {
        const box = cutShellBox(centres([1.95, 1.95, 1.95, 1.95, 2.35, 2.35]), { n: 2, sigma: 0 });
        expect(box.triplets(request([1.6, 1.95])).coordinationSummary.mean).toBe(4);
        expect(warn(box, [1.6, 1.95])).toBeNull();
        // Two windows on the four short bonds end in the same gap.
        expect(warn(box, [1.6, 2.05], { r23Min: 1.9, r23Max: 2.15 })).toBeNull();
        expect(warn(box, [1.6, 1.95], { r23Min: 1.9, r23Max: 1.95 })).toBeNull();
    });

    it('what lies just outside: 2 % of the shell is enough, a third of a percent is not', () => {
        // 50 Kr with 4 Ne at 1.95 Å and 2 at 2.35, some of the 100 long bonds at 2.2 Å.
        const few = (some) => cutShellBox(centres(...Array.from({ length: 50 }, (_, k) => [1.95, 1.95, 1.95, 1.95, 2.35, k < some ? 2.2 : 2.35])), { n: 1, sigma: 0 });
        expect(warn(few(1), [1.6, 2.15])).toBeNull();
        expect(warn(few(6), [1.6, 2.15]).line).toBe('Only part of the Ne shell is counted');
    });

    it('the next shell just outside is no part of the one cut', () => {
        const box = cutShellBox(LONG_OCTAHEDRA, { sigma: 0.03 });
        expect(box.neighbours(4.2, 4.3)).toBeGreaterThan(0.1);
        expect(warn(box, [2.15, 4.2])).toBeNull();
    });

    it('no bond in the window, or no result: nothing to warn about', () => {
        const box = cutShellBox(OCTAHEDRA);
        expect(warn(box, [2.4, 2.8])).toBeNull();
        expect(windowWarning(null)).toBeNull();
    });
});

describe('without a shell in g(r) to compare with', () => {
    it('is silent where the length histogram is too coarse to see the window\'s ends', () => {
        // Kr with 6 and with 3 Ne, all near 2 Å; 1.8–15 Å ends in the crowd far out.
        const box = cutShellBox(TWO_KINDS, { n: 3 });
        [2.6, 3, 5, 15].forEach((top) => expect(warn(box, [1.6, top], { partials: false })).toBeNull());
    });

    it('sees bonds within 0.05 Å of either end, no further', () => {
        const box = cutShellBox(centres([2, 2, 2, 2, 2, 2], [2, 2, 2]), { n: 2, sigma: 0 });
        [[1.6, 2.04], [1.96, 2.4]].forEach((window) => expect(warn(box, window, { partials: false })).not.toBeNull());
        [[1.6, 2.06], [1.94, 2.4]].forEach((window) => expect(warn(box, window, { partials: false })).toBeNull());
    });

    it('counts the bin that ends exactly 0.05 Å inside, though the division rounds below it', () => {
        // Four of six bonds just inside the end, the others just outside; half the Kr have two in all.
        const at = (inside, outside) => cutShellBox(centres([inside, inside, inside, inside, outside, outside], [inside, inside]), { n: 2, sigma: 0 });
        const noGr = { partials: false };
        // 40 bins over 0.5 Å: the fourth is 1.7375–1.75 Å, or 2.15–2.1625 Å from above.
        expect((0.05 * 40) / (2.2 - 1.7)).toBeLessThan(4);
        expect(warn(at(1.74, 1.69), [1.7, 2.2], noGr)?.line).toBe('The window may miss part of the Ne shell');
        expect(warn(at(2.16, 2.21), [1.7, 2.2], noGr)?.line).toBe('The window may miss part of the Ne shell');
        // 4.88 bins fit in the strip: the fifth reaches out of it and is left out.
        expect(warn(at(1.7505, 1.69), [1.7, 2.11], noGr)).toBeNull();
    });

    it('says how the counts differ, or how many atoms have none', () => {
        const box = cutShellBox(TWO_KINDS, { n: 3 });
        const spread = warn(box, [2, 2.6], { partials: false });
        const { modal, modalShare } = box.triplets(request([2, 2.6])).coordinationSummary;
        expect(spread.line).toBe('The window may miss part of the Ne shell');
        expect(spread.details[0]).toBe('Bonds reach up to an end of the window, so more Ne neighbours of Kr may lie just outside it, missing from the coordination, the angle count and the mean angle.');
        expect(spread.details[1]).toContain(`the most common number, ${modal}, holds for ${Math.round(100 * modalShare)} %.`);
        expect(spread.details[1]).not.toContain('have no Ne neighbour');
        const few = warn(box, [2.1, 2.6], { partials: false });
        const { unbondedShare } = box.triplets(request([2.1, 2.6])).coordinationSummary;
        expect(unbondedShare).toBeGreaterThan(0.5);
        expect(few.details[1]).toContain(`${Math.round(100 * unbondedShare)} % of the Kr atoms have no Ne neighbour in 2.10–2.60 Å.`);
        expect(few.details[1]).not.toContain('most common number');
    });

    it('says why there is nothing to compare: no g(r) of the pair, a shell that never closes, or one elsewhere', () => {
        const box = cutShellBox(OCTAHEDRA);
        const result = box.triplets(request([2, 3]));
        const [{ x, y }] = box.partials.series;
        const read = (series) => windowWarning(result, { partials: { series }, structure: box.structure });
        expect(windowWarning(result).details[1]).toContain('There is no partial g(r) of this pair');
        expect(read([{ label: 'Kr-Kr', x, y }]).details[1]).toContain('There is no partial g(r) of this pair');
        // A g(r) that rises and stays up: a first peak, no minimum after it.
        const open = read([{ label: 'Ne-Kr', x, y: x.map((r) => (r < 1.7 ? 0 : 1 + r)) }]);
        const other = read([{ label: 'Kr-Ne', x, y: x.map((r) => (r < 1.7 ? 0 : 1 + r)) }]);
        [open, other].forEach(({ details }) => {
            expect(details[1]).toContain('The partial g(r) of this pair shows no first shell that closes');
            expect(details[1]).not.toContain('There is no partial g(r)');
        });
    });
});

describe('a window apart from the first shell', () => {
    // Kr with 6 Ne at 2 Å and, further out, 3 or none at 3.0 Å.
    const box = cutShellBox({
        cell: [20, 10, 10],
        kr: [[0.25, 0.5, 0.5], [0.75, 0.5, 0.5]],
        ne: [
            ...centres([2, 2, 2, 2, 2, 2], [2, 2, 2, 2, 2, 2]).ne,
            ...[[1, 1, 0], [-1, 1, 0], [0, -1, 1]].map((v) => v.map((x, axis) => [0.25, 0.5, 0.5][axis] + (x * 3) / Math.SQRT2 / [20, 10, 10][axis]))
        ]
    }, { n: 3, sigma: 0.04 });

    it('warns when it cuts bonds further out, and is silent when it ends in a gap or B–C goes on', () => {
        const { line, details } = warn(box, [2.6, 3]);
        expect(line).toBe('The window may miss part of the Ne shell');
        expect(details[0]).toContain('More Ne neighbours of Kr lie just outside the window, missing from');
        expect(details[1]).toMatch(/The first Ne shell in the partial g\(r\), 1\.\d+–2\.\d+ Å, lies outside it\./);
        // Half the Kr have none, but nothing goes on past the ends.
        expect(box.triplets(request([2.6, 3.4])).coordinationSummary.modalShare).toBe(0.5);
        expect(warn(box, [2.6, 3.4])).toBeNull();
        expect(warn(box, [2.6, 3], { r23Min: 3, r23Max: 3.4 })).toBeNull();
    });

    it('is silent when B–C holds the bond that g(r) spreads into it', () => {
        // Half the Kr have two Ne at 3.10 Å and one at 2.97, just below A–B, inside B–C.
        const spread = cutShellBox(centres([2, 2, 2, 2.97, 3.1, 3.1], [2, 2, 2]), { n: 2, sigma: 0 });
        expect(warn(spread, [2.975, 3.4])).not.toBeNull();
        expect(warn(spread, [2.975, 3.4], { r23Min: 2.5, r23Max: 2.98 })).toBeNull();
    });

    it('is named beside the B–C window, and after a B–C that cuts', () => {
        const alone = warn(box, [2.6, 3], { r23Min: 1.6, r23Max: 2.4 });
        expect(alone.line).toBe('The A–B window may miss part of the Ne shell');
        expect(alone.details[0]).toContain('just outside the A–B window');
        expect(alone.details[1]).toContain('A–B 2.60–3.00 Å');
        const { line, details } = warn(box, [2.6, 3], { r23Min: 2, r23Max: 2.4 });
        expect(line).toBe('The B–C window holds only part of the Ne shell');
        expect(details).toHaveLength(4);
    });

    it('does not hide a cut by the other window', () => {
        expect(warn(box, [2, 2.4], { r23Min: 2.6, r23Max: 3.4 }).line).toBe('The A–B window holds only part of the Ne shell');
    });
});

describe('what the words name', () => {
    const box = cutShellBox(OCTAHEDRA);
    const text = (change, sources = {}) => windowWarning({ ...box.triplets(request([2, 3])), ...change }, sources).details;
    it('no mean angle where there is no angle, no "100 %" where some are left', () => {
        expect(text({ angleCount: 0 })[0]).toMatch(/missing from the coordination and the angle count\.$/);
        const counts = (unbondedShare) => ({ coordinationSummary: { mean: 0, modal: 0, modalShare: unbondedShare, unbondedShare } });
        expect(text(counts(0.997))[1]).toMatch(/^Over 99 % of the Kr atoms/);
        expect(text(counts(0.98))[1]).toMatch(/^98 % of the Kr atoms/);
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

    it('known misses of the shared cut rule: the next shell fills the count, and a shell of few neighbours', async () => {
        const mean = async (apex, end, lo, hi) => (await engine('triplets', { end1: end, apex, end2: end, r12Min: lo, r12Max: hi, binWidth: 1 })).coordinationSummary.mean;
        expect(await mean('Ga', 'Se', 2, 2.4)).toBeCloseTo(1.44, 1);
        expect(await demoWarn('Ga', 'Se', 2.4, 4.2)).toBeNull();
        expect(await mean('Se', 'Ga', 2, 2.4)).toBeCloseTo(0.18, 1);
        expect(await demoWarn('Se', 'Ga', 2.4, 3)).toBeNull();
    });

    it('two windows: Se–Ga–Se with a narrower B–C, and Se–Ta–Se with the shell shared between them', async () => {
        const narrower = await engine('triplets', { end1: 'Se', apex: 'Ga', end2: 'Se', r12Min: 2, r12Max: 3, r23Min: 2.4, r23Max: 3, binWidth: 1 });
        expect(narrower.coordinationSummary.mean).toBeCloseTo(4, 2);
        const { line, details } = windowWarning(narrower, run);
        expect(line).toBe('The B–C window holds only part of the Se shell');
        expect(details.join(' ')).not.toContain('coordination');
        const shared = await engine('triplets', { end1: 'Se', apex: 'Ta', end2: 'Se', r12Min: 2.2, r12Max: 2.6, r23Min: 2.6, r23Max: 3.2, binWidth: 1 });
        expect(windowWarning(shared, run)).toBeNull();
        expect(windowWarning(shared)).toBeNull();
    });

    it('two windows on one pair that overlap in part: 2.56 of 3.99 together', async () => {
        const result = await engine('triplets', { end1: 'Se', apex: 'Ga', end2: 'Se', r12Min: 2.4, r12Max: 2.7, r23Min: 2.45, r23Max: 3, binWidth: 1 });
        expect(windowWarning(result, run).line).toBe('The two windows hold only part of the Se shell');
        // 3.25 of 3.99: each order needs the bins of the other window.
        for (const [r12Min, r12Max, r23Min, r23Max] of [[2.35, 3.32, 2.38, 3.43], [2.38, 3.43, 2.35, 3.32]]) {
            const wide = await engine('triplets', { end1: 'Se', apex: 'Ga', end2: 'Se', r12Min, r12Max, r23Min, r23Max, binWidth: 1 });
            expect(windowWarning(wide, run)?.line).toBe('The two windows hold only part of the Se shell');
        }
    });

    it('two pairs, both cut: one line for two windows, one for the window they share', async () => {
        const seTaTa = async (params) => windowWarning(await engine('triplets', { end1: 'Se', apex: 'Ta', end2: 'Ta', binWidth: 1, ...params }), run);
        const each = await seTaTa({ r12Min: 2, r12Max: 2.5, r23Min: 2, r23Max: 3 });
        expect(each.line).toBe('Each window holds only part of its shell');
        expect(each.details).toHaveLength(4);
        expect((await seTaTa({ r12Min: 2, r12Max: 2.8 })).line).toBe('Only parts of the Se and Ta shells are counted');
    });

    it('a B–C of another element is read on its own pair', async () => {
        // Ta–Ta in 2–3 Å holds 1.42 of 2.75; Ta–Se in 2–3 Å is whole.
        const result = await engine('triplets', { end1: 'Se', apex: 'Ta', end2: 'Ta', r12Min: 2, r12Max: 3, binWidth: 1 });
        const { line, details } = windowWarning(result, run);
        expect(line).toBe('Only part of the Ta shell is counted');
        expect(details[0]).toBe('Some Ta neighbours of Ta lie just outside the window, so part of the shell is missing from the angle count and the mean angle.');
        const [held, whole] = heldAndWhole(details[1]);
        expect(held).toBeCloseTo(1.42, 1);
        expect(whole).toBeCloseTo(2.75, 1);
    });
});
