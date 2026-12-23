// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// The atom count is taken from the occupancies as the file prints them, not from the numbers
// behind them: with a writer that printed four decimals only, a rare element's occupancy would
// be 0.0000 or a fifth off, and the export must refuse it. Only a share the writer reports as
// adjusted has room for the adjustment.

import { expect, it, vi } from 'vitest';

// The writer the count check sees: four decimals, or what a test puts in `prints`.
const prints = vi.hoisted(() => ({ site: null }));
vi.mock('../cifWriter.js', async (importOriginal) => ({
    ...(await importOriginal()),
    occupancyTexts: (elements) => elements.map(({ element, occupancy }) => prints.site?.[element]
        ?? { text: occupancy.toFixed(4), adjusted: 0 }),
}));

const { symmetryAveragedStructure } = await import('../averageStructure.js');

const mixed = (n, k) => ({
    source: 'mixed.rmc6f',
    latticeVectors: [0, 1, 2].map((i) => [0, 1, 2].map((j) => (i === j ? 4.1 * n : 0))),
    supercell: [n, n, n],
    totalAtoms: 2 * n ** 3,
    basis: [
        { el: 'Na', referenceNumber: 1, frac: [0, 0, 0], count: n ** 3, elementCounts: { Na: n ** 3 - k, K: k } },
        { el: 'Cl', referenceNumber: 2, frac: [0.5, 0.5, 0.5], count: n ** 3, elementCounts: { Cl: n ** 3 } },
    ],
});

it('refuses a rare element printed as none, or a fifth off', () => {
    expect(() => symmetryAveragedStructure(mixed(28, 1), 0.2)).toThrow(/K 0 instead of 0\.0000455/);
    expect(() => symmetryAveragedStructure(mixed(20, 1), 0.2)).toThrow(/K 0\.0001 instead of 0\.000125/);
    expect(() => symmetryAveragedStructure(mixed(12, 2), 0.2)).toThrow(/K 0\.0012 instead of 0\.001157/);   // 4 % off
    expect(() => symmetryAveragedStructure(mixed(10, 10), 0.2)).not.toThrow();
});

it('gives room for an adjustment to the adjusted share only, and no more than the adjustment', () => {
    // 0.95 Na and 0.05 K; two units of the last digit taken from Na.
    const write = (site) => () => {
        prints.site = site;
        try { return symmetryAveragedStructure(mixed(20, 400), 0.2); } finally { prints.site = null; }
    };
    const adjustedNa = { text: '0.9498', adjusted: 0.0002 };
    expect(write({ Na: adjustedNa, K: { text: '0.0500', adjusted: 0 } })).not.toThrow();
    expect(write({ Na: adjustedNa, K: { text: '0.0502', adjusted: 0 } })).toThrow(/\(K 0\.0502 instead of 0\.05\)/);
    expect(write({ Na: { text: '0.9498', adjusted: 0 }, K: { text: '0.0500', adjusted: 0 } })).toThrow(/\(Na 0\.9498 instead of 0\.95\)/);
    expect(write({ Na: { text: '0.9497', adjusted: 0.0002 }, K: { text: '0.0500', adjusted: 0 } })).toThrow(/\(Na 0\.9497 instead of 0\.95\)/);
});
