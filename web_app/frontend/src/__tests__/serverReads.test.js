// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// What the pages need of an answer (serverReads.js `usable`) is in every
// answer an engine gives, an empty one too: a check that refused a good answer
// would take a page away. The engines here are the browser's, whose payloads
// are the server's; the invented box has one bond, Kr–Ne at 1.9 Å.

import axios from 'axios';
import { describe, expect, it, vi } from 'vitest';
import { structureFromRmc6f } from '../browserData';
import { beginListing, isNewest, listFolder, usable } from '../serverReads';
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

it('listFolder: a check that a Load overtakes gives the last listing of that folder, not another\'s', async () => {
    const answers = [];
    const get = vi.spyOn(axios, 'get').mockImplementation(() => new Promise((resolve) => { answers.push(resolve); }));
    const answer = (index, files) => answers[index]({ data: { files } });
    const [first, late] = [[{ path: 'a/1' }], [{ path: 'a/2' }]];
    beginListing('a');
    const isUsed = vi.fn(() => true);
    const opening = listFolder('a', isUsed);
    answer(0, first);
    expect(await opening).toBe(first);
    const check = listFolder('a', isUsed);
    beginListing('a');
    answer(1, late);
    expect(await check).toBe(first);
    const other = listFolder('b', isUsed);
    beginListing('b');
    answer(2, late);
    expect(await other).toBe(null);
    // One that nobody uses any more does not become the newest.
    const dropped = listFolder('b', () => false);
    answer(3, late);
    expect([await dropped, isNewest('b', late)]).toEqual([null, false]);
    get.mockRestore();
});
