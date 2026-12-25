// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { expect, it } from 'vitest';
import { handlePcaMessage } from '../workers/pcaKdeWorker';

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

it('sees a one-digit move in both the configuration and its average structure', async () => {
    const box = `Supercell dimensions 1 1 1
Lattice vectors (Ang):
10 0 0
0 10 0
0 0 10
Atoms:
1 X [1] 0.50 0.50 0.50 1 0 0 0
2 Y [2] 0.40 0.50 0.50 2 0 0 0
3 Y [3] 0.60 0.50 0.50 3 0 0 0`;
    const read = (text) => handlePcaMessage(
        { kind: 'distortion', centre: 'X', ligand: 'Y', rMin: 0, rMax: 2 }, () => text
    );
    const before = await read(box);
    const after = await read(box.replace('0.60', '0.62'));
    for (const key of ['configuration', 'average']) {
        expect(before[key].bondLength.mean).toBeCloseTo(1);
        expect.soft(after[key].bondLength.mean, key).toBeCloseTo(1.1);
    }
});
