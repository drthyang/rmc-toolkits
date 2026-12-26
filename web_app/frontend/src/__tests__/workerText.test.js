// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { afterEach, expect, it, vi } from 'vitest';
import * as browserData from '../browserData';
import * as pca from '../workers/pcaKde';
import { handlePcaMessage } from '../workers/pcaKdeWorker';

afterEach(() => vi.restoreAllMocks());

it('rebuilds sites when only the clustering threshold changes', async () => {
    const box = `Supercell dimensions 1 1 1
Lattice vectors (Ang):
10 0 0
0 10 0
0 0 10
Atoms:
1 X 0.40 0.50 0.50
2 X 0.50 0.50 0.50`;
    const read = (clusterThreshold) => handlePcaMessage({ kind: 'sites', clusterThreshold }, () => box);
    const separate = await read(0.5);
    expect(separate.reconstructed).toBe(true);
    expect(separate.sites).toHaveLength(2);
    expect((await read(1.5)).sites).toHaveLength(1);
});

const box = `Supercell dimensions 1 1 1
Lattice vectors (Ang):
10 0 0
0 10 0
0 0 10
Atoms:
1 X [1] 0.50 0.50 0.50 1 0 0 0
2 Y [2] 0.40 0.50 0.50 2 0 0 0
3 Y [3] 0.60 0.50 0.50 3 0 0 0`;
const distortion = { kind: 'distortion', centre: 'X', ligand: 'Y', rMin: 0, rMax: 2 };

it('parses separate reads of equal text once', async () => {
    const parse = vi.spyOn(pca, 'siteDisplacementsFromRmc6f');
    const file = new File([box, '\n'], 'box.rmc6f');
    await handlePcaMessage({ kind: 'sites' }, () => file.text());
    await handlePcaMessage({ kind: 'sites' }, () => file.text());
    expect(parse).toHaveBeenCalledTimes(1);
});

it('builds the average structure once for two distortion requests', async () => {
    const build = vi.spyOn(browserData, 'structureFromRmc6f');
    const file = new File([box], 'box.rmc6f');
    await handlePcaMessage(distortion, () => file.text());
    await handlePcaMessage(distortion, () => file.text());
    expect(build).toHaveBeenCalledTimes(1);
});

it('sees a one-digit move in both the configuration and its average structure', async () => {
    const before = await handlePcaMessage(distortion, () => box);
    const after = await handlePcaMessage(distortion, () => box.replace('0.60', '0.62'));
    for (const key of ['configuration', 'average']) {
        expect(before[key].bondLength.mean).toBeCloseTo(1);
        expect.soft(after[key].bondLength.mean, key).toBeCloseTo(1.1);
    }
});
