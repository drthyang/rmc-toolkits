// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// The Bond Geometry page's warning for a bond window that cuts through a
// coordination shell. Pure: the engine's result and the run's partial g(r)s
// in, words out.
//
// What a cut is comes from the app's one rule (llm windowCut): a window that
// meets the pair's first shell in g(r) holds fewer neighbours than the whole
// shell by max(0.5, 15 %); with no shell to compare, the spread of the A–B
// counts decides. The page warns on fewer windows than that, so that each
// sentence is true of the bonds the engine counted:
//   - the engine's own count, the one on the page, must fall short of the
//     shell by the same margin (g(r) is spread over its grid, and moves
//     bonds that lie at an end of the window across it);
//   - neighbours must lie just outside an end of the window. One that ends in
//     an empty gap cuts through nothing;
//   - A–B and B–C windows on the same pair that hold the shell between them
//     leave nothing out.

import { cnChanges, shellCatalogue, windowCut } from './llm';
import { formatWindow } from './bondGeometryInputs';

// "Just outside" an end of the window (Å), read from g(r), and the share of
// the shell (of the window's bonds, for a window apart from the shell) that
// must lie there. Checked by a separate count on 13,552 results (one window or
// two, up to 2.4 Å wide; 20 invented boxes, and the Demo's nine pairs from 2 to
// 6 Å): no warning, count or sentence was false.
export const OUTSIDE_STRIP_A = 0.1;
// Without g(r) only the bonds inside the window are known: the strip inside
// an end (Å) that must hold the same share of them.
export const INSIDE_STRIP_A = 0.05;
export const EDGE_SHARE = 0.01;

const overlap = ([a, b], [c, d]) => [Math.max(a, c), Math.min(b, d)];
const isInterval = ([lo, hi]) => hi - lo > 1e-9;
const total = (values) => values.reduce((sum, value) => sum + value, 0);
// One or two windows as separate intervals, in order.
const merged = (windows) => [...windows].sort((p, q) => p[0] - q[0]).reduce((out, [lo, hi]) => {
    const last = out.at(-1);
    if (last && lo <= last[1] + 1e-9) last[1] = Math.max(last[1], hi);
    else out.push([lo, hi]);
    return out;
}, []);

// What is left of a strip beside `window` (null: all of it).
const beside = (strip, window) => (window
    ? [[strip[0], Math.min(strip[1], window[0])], [Math.max(strip[0], window[1]), strip[1]]].filter(isInterval)
    : [strip]);

/**
 * The neighbours just outside the ends of `windows` (separate intervals),
 * within `bounds` and beside `other`: g(r)'s number there, less what it has
 * moved out of the windows (`held` is the engine's count in them).
 */
const justOutside = (cn, windows, held, { bounds = [0, Infinity], other = null } = {}) => {
    const strips = windows.flatMap(([lo, hi], i) => [
        [Math.max(lo - OUTSIDE_STRIP_A, windows[i - 1]?.[1] ?? 0), lo],
        [hi, Math.min(hi + OUTSIDE_STRIP_A, windows[i + 1]?.[0] ?? Infinity)]
    ]).map((strip) => overlap(strip, bounds)).filter(isInterval).flatMap((strip) => beside(strip, other));
    return total(merged(strips).map(cn)) - Math.max(0, held - total(windows.map(cn)));
};

/**
 * Whether bonds surely lie within INSIDE_STRIP_A of an end of the window: only
 * the histogram's bins that lie wholly in the strip count, so for a window
 * wider than 2 Å, whose bins are wider than the strip, the answer is no.
 */
const bondsAtEnd = (lengths, [lo, hi]) => {
    const counts = lengths?.counts ?? [];
    const bins = Math.floor((INSIDE_STRIP_A * counts.length) / (hi - lo) + 1e-6);
    if (!(lengths?.count > 0) || bins < 1) return false;
    return Math.max(total(counts.slice(0, bins)), total(counts.slice(-bins))) >= EDGE_SHARE * lengths.count;
};

const percent = (share) => (share < 1 && share > 0.99 ? 'Over 99 %' : `${Math.round(100 * share)} %`);
const andList = (items) => (items.length > 1 ? `${items.slice(0, -1).join(', ')} and ${items.at(-1)}` : items[0]);

/**
 * The warning for a shown result, or null: `{ line, details }`, one plain line
 * without numbers and the paragraphs behind its "?". `result` is the triplets
 * payload; `partials` the open run's parsed PDFpartials (null without one) and
 * `structure` its model, whose density turns g(r) into a neighbour count.
 */
export const windowWarning = (result, { partials = null, structure = null } = {}) => {
    if (!result) return null;
    const [a, b, c] = result.triplet;
    const catalogue = partials
        ? shellCatalogue({ plotFiles: [{ plotKind: 'pdf_partials', plotData: partials }], structure })
        : null;
    const cnIn = (partner) => (window) => catalogue.window(b, partner, window)?.cn ?? 0;
    const read = (role, partner, window, lengths, counts) => {
        const reading = catalogue?.window(b, partner, window) ?? null;
        // `held`: the engine's neighbours per central atom (for A–B, the coordination shown).
        return {
            role, partner, windows: [window], lengths, counts, reading,
            held: (lengths?.count ?? 0) / result.apexCount, verdict: windowCut(reading, counts)
        };
    };
    const ab = read('A–B', a, result.bond12, result.lengths12, result.coordinationSummary);
    // The engine counts how the atoms differ in the A–B window only.
    const bc = result.sharedEnds ? null : read('B–C', c, result.bond23, result.lengths23, null);
    const samePair = bc && a === c;

    // Two windows on one pair, neither of which holds the shell by itself, are read together.
    const together = () => {
        const { shell } = ab.reading ?? {};
        const cn = cnIn(a);
        const parts = [ab, bc].map(({ windows: [window] }) => overlap(window, shell?.window ?? [0, 0]));
        if (!parts.every((part) => isInterval(part) && cnChanges(cn(part), shell.cn))) return null;
        const windows = merged([result.bond12, result.bond23]);
        const nested = [result.bond12, result.bond23].some(([lo, hi]) => windows.length === 1 && lo === windows[0][0] && hi === windows[0][1]);
        return {
            ...ab,
            role: null,
            windows,
            // At most their sum: windows that overlap in part count some bonds twice.
            held: nested ? Math.max(ab.held, bc.held) : ab.held + bc.held,
            verdict: ab.verdict.cut ? ab.verdict : bc.verdict
        };
    };
    const both = samePair ? together() : null;
    const items = both ? [both] : [ab, bc].filter(Boolean);
    const cuts = items.filter(({ partner, windows, held, verdict, reading }) => verdict.cut && verdict.rule === 'cn-margin'
        && held < reading.shell.cn && cnChanges(held, reading.shell.cn)
        && justOutside(cnIn(partner), windows, held, { bounds: reading.shell.window }) >= EDGE_SHARE * reading.shell.cn);

    // With no whole shell to compare: the counts differ, and bonds go on past an end of the A–B window.
    const inGr = Number.isFinite(ab.reading?.cn);
    const doubt = !both && ab.held > 0 && ab.verdict.cut && ab.verdict.rule === 'counts' && (inGr
        ? justOutside(cnIn(a), ab.windows, ab.held, { other: samePair ? result.bond23 : null }) >= EDGE_SHARE * ab.held
        // A second window on the pair may hold what this one leaves out, unseen.
        : !samePair && bondsAtEnd(ab.lengths, result.bond12));
    if (!cuts.length && !doubt) return null;

    const twoWindows = result.bond12.some((bound, i) => bound !== result.bond23[i]);
    const missingFrom = ({ role }) => andList([
        // The coordination is counted in the A–B window.
        ...(role === 'B–C' ? [] : ['the coordination']),
        'the angle count',
        ...(result.angleCount > 0 ? ['the mean angle'] : [])
    ]);
    const nameOf = ({ role }) => (role === null ? 'both windows' : twoWindows ? `the ${role} window` : 'the window');
    const spanOf = ({ role, windows }) => `${twoWindows && role ? `${role} ` : ''}${formatWindow(...windows[0])}`;
    const cutText = (item) => {
        const { role, partner, held, reading: { shell } } = item;
        const holds = role === null
            ? `A–B ${formatWindow(...result.bond12)} holds ${ab.held.toFixed(2)} and B–C ${formatWindow(...result.bond23)} ${bc.held.toFixed(2)}`
            : `${spanOf(item)} holds ${held.toFixed(2)}`;
        return [
            `Some ${partner} neighbours of ${b} lie just outside ${nameOf(item)}, so part of the shell is missing from ${missingFrom(item)}.`,
            `${holds} ${partner} per ${b}; the whole shell, ${formatWindow(...shell.window)} in the partial g(r), `
                + `holds ${shell.cn.toFixed(2)}.`
        ];
    };
    const doubtText = () => {
        const { counts, verdict, reading } = ab;
        const outside = inGr
            ? `More ${a} neighbours of ${b} lie just outside ${nameOf(ab)}`
            : `Bonds reach up to an end of ${nameOf(ab)}, so more ${a} neighbours of ${b} may lie just outside it`;
        const counted = verdict.by === 'unbonded'
            ? `${percent(counts.unbondedShare)} of the ${b} atoms have no ${a} neighbour in ${spanOf(ab)}.`
            : `The ${b} atoms differ in how many ${a} neighbours they have in ${spanOf(ab)}: `
                + `the most common number, ${counts.modal}, holds for ${percent(counts.modalShare)}.`;
        const listed = partials?.series?.some(({ label }) => [`${a}-${b}`, `${b}-${a}`].includes(label));
        const compared = inGr
            ? `The first ${a} shell in the partial g(r), ${formatWindow(...reading.shell.window)}, lies outside it.`
            : listed
                ? 'The partial g(r) of this pair shows no first shell that closes, so there is no whole shell to compare with.'
                : 'There is no partial g(r) of this pair to compare the window with.';
        return [`${outside}, missing from ${missingFrom(ab)}.`, `${counted} ${compared}`];
    };
    const line = () => {
        if (!cuts.length) return `The ${twoWindows ? 'A–B window' : 'window'} may miss part of the ${a} shell`;
        const [{ role, partner }] = cuts;
        if (cuts.length > 1) {
            return twoWindows ? 'Each window holds only part of its shell' : `Only parts of the ${a} and ${c} shells are counted`;
        }
        if (role === null) return `The two windows hold only part of the ${partner} shell`;
        return twoWindows ? `The ${role} window holds only part of the ${partner} shell` : `Only part of the ${partner} shell is counted`;
    };
    return { line: line(), details: [...cuts.flatMap(cutText), ...(doubt ? doubtText() : [])] };
};
