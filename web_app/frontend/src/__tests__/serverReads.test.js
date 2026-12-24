// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// What the pages need of an answer (serverReads.js `usable`) is in every
// answer an engine gives, an empty one too: a check that refused a good answer
// would take a page away. The engines here are the browser's, whose payloads
// are the server's; the invented box has one bond, Kr–Ne at 1.9 Å.

import { describe, expect, it } from 'vitest';
import { structureFromRmc6f } from '../browserData';
import { usable } from '../serverReads';
import { inProcessEngine } from '../workers/pcaKdeWorker';
import { inventedRun } from './fixtures/twoRunFolders';

describe('usable', () => {
    const { file } = inventedRun('picked', 'box', 1.9).find(({ path }) => path.endsWith('.rmc6f'));
    // Each atom a little off its site, as in a real box: a site has a cloud.
    let moved = 0;
    const engine = inProcessEngine(async () => (await file.text()).replace(/\d\.\d{12}/g, (x) => {
        moved += 1;
        return (Number(x) + 0.004 * (1 + Math.sin(moved * 12.9898))).toFixed(12);
    }));
    const bonds = { end1: 'Kr', apex: 'Ne', end2: 'Kr', binWidth: 1 };

    it.each([
        ['sites', { probability: 0.5 }],
        ['kde', { referenceNumber: 1, grid: 16, cubicBox: true, projections: true }],
        ['orientation', { referenceNumber: 1, frequency: 1, geometry: true }],
        ['triplets', { ...bonds, r12Min: 1, r12Max: 4 }],
        ['triplets', { ...bonds, r12Min: 0.1, r12Max: 0.2 }],
    ])('passes on the engine\'s %s', async (kind, params) => {
        const answer = await engine(kind, params);
        expect(usable(kind)(answer)).toBe(answer);
    });

    it('passes on a structure', async () => {
        const answer = structureFromRmc6f({ path: 'picked/box.rmc6f', name: 'box.rmc6f', text: await file.text() }, 1000);
        expect(usable('structure')(answer)).toBe(answer);
    });
});
