// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// The Bond Geometry page's warning for a bond window that cuts through a
// coordination shell: the count and the mean angle then belong to a part of
// it. Pure: the engine's result and the run's partial g(r)s in, words out.
//
// What a cut is comes from the app's one rule (llm windowCut): a window that
// meets the pair's first shell in g(r) holds fewer neighbours than the whole
// shell by max(0.5, 15 %); with no shell to compare, the spread of the A–B
// counts decides. The page adds one condition, on the bonds the engine found:
// a window with (almost) no bond at either of its ends stands in empty gaps
// and cuts through nothing. Without it the counts would warn on every whole
// shell of an element with two kinds of site.

import { shellCatalogue, windowCut } from './llm';
import { formatWindow } from './bondGeometryInputs';

// The strip inside each end of the window that is looked at (Å), and the share
// of the window's bonds below which that strip is an empty gap. On the Demo at
// most 0.15 % lie there for the whole Ga–Se shell in 2–3 Å, and at least 11 %
// for every window (0.1 Å steps, six pairs) that cuts its shell in g(r).
export const EDGE_STRIP_A = 0.05;
export const EMPTY_EDGE_SHARE = 0.01;

/** Whether bonds lie at an end of the window [lo, hi], from its length histogram (`lengths12`). */
export const bondsAtEdge = (lengths, [lo, hi]) => {
    const counts = lengths?.counts ?? [];
    if (!(lengths?.count > 0) || !counts.length) return false;
    const bins = Math.max(1, Math.round((EDGE_STRIP_A * counts.length) / (hi - lo)));
    const share = (strip) => strip.reduce((sum, count) => sum + count, 0) / lengths.count;
    return Math.max(share(counts.slice(0, bins)), share(counts.slice(-bins))) >= EMPTY_EDGE_SHARE;
};

const percent = (share) => (share < 1 && share > 0.99 ? 'Over 99 %' : `${Math.round(100 * share)} %`);
const list = (names) => (names.length > 1 ? `${names.join(' and ')} shells` : `${names[0]} shell`);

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
    const cuts = [
        { role: 'A–B', partner: a, window: result.bond12, lengths: result.lengths12, counts: result.coordinationSummary },
        // The engine counts the neighbours in the A–B window only.
        ...(result.sharedEnds ? [] : [{ role: 'B–C', partner: c, window: result.bond23, lengths: result.lengths23, counts: null }])
    ].map((item) => {
        const reading = catalogue?.window(b, item.partner, item.window) ?? null;
        return { ...item, reading, verdict: windowCut(reading, item.counts) };
    }).filter(({ verdict, lengths, window }) => verdict.cut && bondsAtEdge(lengths, window));
    if (!cuts.length) return null;

    const measured = cuts.filter(({ verdict }) => verdict.rule === 'cn-margin');
    const partners = (items) => [...new Set(items.map(({ partner }) => partner))];
    const detail = ({ role, partner, window, reading, counts, verdict }) => {
        const span = `${result.sharedEnds ? '' : `${role} `}${formatWindow(...window)}`;
        if (verdict.rule === 'cn-margin') {
            const { shell, cn } = reading;
            return `From the partial g(r), ${span} holds ${cn.toFixed(2)} ${partner} per ${b}; `
                + `the whole shell, ${formatWindow(...shell.window)}, holds ${shell.cn.toFixed(2)}.`;
        }
        const spread = verdict.by === 'unbonded'
            ? `${percent(counts.unbondedShare)} of the ${b} atoms have no ${partner} neighbour in ${span}.`
            : `The ${b} atoms differ in how many ${partner} neighbours they have in ${span}: `
                + `the most common number, ${counts.modal}, holds for ${percent(counts.modalShare)}.`;
        return `${spread} ${reading
            ? `The first ${partner} shell in the partial g(r), ${formatWindow(...reading.shell.window)}, lies outside it.`
            : `There is no partial g(r) of this pair to compare the window with.`}`;
    };
    const names = partners(measured.length ? measured : cuts);
    return {
        line: measured.length
            ? `Only part of the ${list(names)} is counted`.replace('shells is', 'shells are')
            : `The window may miss part of the ${list(names)}`,
        details: [
            `Some ${partners(cuts).join(' and ')} neighbours of ${b} ${measured.length ? '' : 'probably '}lie just outside the window${cuts.length > 1 ? 's' : ''}, `
                + `so the coordination, the angle count and the mean angle ${measured.length ? '' : 'may '}belong to a part of the shell.`,
            ...cuts.map(detail)
        ]
    };
};
