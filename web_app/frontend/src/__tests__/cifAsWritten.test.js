// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// The atom count is taken from the occupancies as the file prints them, not from the numbers
// behind them: with a writer that printed four decimals only, a rare element's occupancy would
// be 0.0000 or a fifth off, and the export must refuse it.

import { expect, it, vi } from 'vitest';

vi.mock('../cifWriter.js', async (importOriginal) => ({
    ...(await importOriginal()),
    occupancyTexts: (elements) => elements.map(({ occupancy }) => occupancy.toFixed(4)),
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
