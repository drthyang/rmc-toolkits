// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// Volume Fit's reader (workers/volumeReader.js) against files RMCProfile wrote
// (fixtures/rmcprofile_volume) and against invented ones whose every voxel is
// known, with a different length and pattern along h, k and l.

import { readFileSync } from 'node:fs';
import { describe, expect, it } from 'vitest';

import {
    DiskBlob, INVENTED, fixtureBytes, hdf5Bytes, inventedPair, readBytes, readPair, readVolumePair
} from './volumeTestFiles.js';

const refusal = (promise) => promise.then(
    () => { throw new Error('was not refused'); },
    ({ name, code, message }) => ({ name, code, message })
);

const rwOf = ({ data, fitted, leftOut }) => {
    let above = 0;
    let below = 0;
    data.forEach((value, i) => {
        if (leftOut[i]) return;
        above += (value - fitted[i]) ** 2;
        below += value ** 2;
    });
    return Math.sqrt(above / below);
};

describe('files RMCProfile 6.9.0-rc.0 wrote', () => {
    // The numbers below were read from the files with h5py, not with this reader.
    it('gives the grid, the fitted signal and the Rw of an oblique box', async () => {
        const volume = await readBytes(fixtureBytes('box.h5'), fixtureBytes('box_calc.h5'));
        expect(volume.grid.size).toEqual([7, 5, 4]);
        expect(volume.grid.axes).toEqual(['h', 'k', 'l']);
        [[volume.grid.corner, [-0.7, 0.15, 0.35]], [volume.grid.step, [0.3, 0.25, 0.4]],
            [volume.grid.cell.lengths, [4.1, 5.3, 6.2]], [volume.grid.cell.angles, [82, 97, 105]]]
            .forEach(([found, known]) => found.forEach((value, i) => expect(value).toBeCloseTo(known[i], 8)));
        expect(volume.scale).toBeCloseTo(36.43989096161615, 12);
        expect(volume.offset).toBeCloseTo(1.9845958549447777, 12);
        expect(volume.rw).toBeCloseTo(0.21195204285104474, 14);
        expect(rwOf(volume)).toBeCloseTo(volume.rw, 13);
        expect([...volume.leftOut].flatMap((out, i) => (out ? [i] : []))).toEqual([28, 50, 110]);
        // The data were made by this formula of the three indices.
        const made = (h, k, l) => 3 + 2 * Math.sin(0.9 * h) + 1.1 * k + 0.35 * l * l + 0.2 * h * l;
        [[2, 3, 1], [6, 0, 2], [0, 1, 3]].forEach(([h, k, l]) => {
            expect(volume.data[h + 7 * (k + 5 * l)]).toBeCloseTo(made(h, k, l), 12);
        });
    });

    it('takes a plane of a logarithmic run with a weight: the stored sums carry no weight', async () => {
        const volume = await readBytes(fixtureBytes('logplane.h5'), fixtureBytes('logplane_calc.h5'));
        expect(volume.grid.size).toEqual([7, 1, 4]);
        expect(volume.grid.step[1]).toBe(0);
        expect(volume.rw).toBeCloseTo(0.12577979168224593, 14);
        expect(rwOf(volume)).toBeCloseTo(volume.rw, 13);
        expect(volume).not.toHaveProperty('logarithmic');
    });

    it('reads the parts it needs, not the whole file', async () => {
        const [data, calc] = [fixtureBytes('box.h5'), fixtureBytes('box_calc.h5')];
        DiskBlob.bytesRead = 0;
        await readBytes(data, calc);
        expect(DiskBlob.bytesRead).toBeGreaterThan(0);
        expect(DiskBlob.bytesRead).toBeLessThan(0.75 * (data.length + calc.length));
    });
});

describe('every voxel of an invented pair', () => {
    const expectKnown = (volume) => {
        const [nh, nk, nl] = INVENTED.size;
        for (let h = 0; h < nh; h += 1) {
            for (let k = 0; k < nk; k += 1) {
                for (let l = 0; l < nl; l += 1) {
                    const i = h + nh * (k + nk * l);
                    expect(volume.data[i]).toBe(INVENTED.measured(h, k, l));
                    expect(volume.fitted[i]).toBe(3 * INVENTED.calculated(h, k, l) + 0.5);
                    expect(volume.leftOut[i]).toBe(INVENTED.measured(h, k, l) === 0 ? 1 : 0);
                }
            }
        }
    };

    it('is at ih + nh·(ik + nk·il), with scale and offset in the calculated signal', async () => {
        const volume = await readPair();
        expectKnown(volume);
        expect(volume.scale).toBe(3);
        expect(volume.offset).toBe(0.5);
        expect(rwOf(volume)).toBeCloseTo(volume.rw, 14);
        expect(volume.grid.corner).toEqual([-1, 0.25, 2]);
        expect(volume.grid.step).toEqual([0.5, 0.25, -0.75]);
    });

    it('is the same when the files are read in several blocks, the last one shorter', async () => {
        const { data, calc } = await inventedPair();
        // 6 planes of 12 voxels: blocks of 1, of 2, and of 4 + 2 planes.
        for (const blockValues of [5, 25, 50]) expectKnown(await readBytes(data, calc, blockValues));
    });

    it('is the same from a packed data file', async () => {
        expectKnown(await readPair({ options: { chunks: [4, 2, 3], compression: 'gzip', compression_opts: 4 } }));
    });

    it('is the same from single-precision data', async () => {
        const single = (h, k, l) => Math.fround(INVENTED.measured(h, k, l));
        const volume = await readPair({ measured: single, options: { dtype: '<f' } });
        expect(volume.data[1 + 6 * (1 + 3 * 2)]).toBe(single(1, 1, 2));
    });

    it('takes a line, whose other axes have one point and an unused step', async () => {
        const volume = await readPair({
            size: [1, 3, 1], vectors: [0, 0, 0.2, 0, 0.25, 0.1, 0, 0, 0], axes: [1, 2, 3],
            measured: (h, k) => 2 + k
        });
        expect(volume.grid.step).toEqual([0, 0.25, 0]);
        expect([...volume.data]).toEqual([2, 3, 4]);
    });
});

describe('refusals, in words and never as a picture', () => {
    it('a calculated file without the fitted record', async () => {
        const { name, code, message } = await refusal(readPair({ fit: false }));
        expect([name, code]).toEqual(['VolumeFitError', 'no-fit']);
        expect(message).toContain('before scale and offset');
    });

    it('a fitted record of another kind', async () => {
        expect((await refusal(readPair({ stage: 'PRE_AFFINE' }))).code).toBe('layout');
    });

    it('two grids that differ in size, in place or in cell', async () => {
        const { data } = await inventedPair();
        const other = async (changes) => refusal(readBytes(data, (await inventedPair(changes)).calc));
        expect((await other({ size: [6, 4, 3] })).message).toContain('6 × 3 × 4 points in the data, 6 × 4 × 3');
        expect((await other({ corner: [-1, 0.5, 2] })).code).toBe('grid');
        expect((await other({ step: [0.5, 0.25, 0.75] })).code).toBe('grid');
        expect((await other({ lengths: [4, 5, 7.2] })).message).toContain('unit cells');
        expect((await other({ angles: [75, 100, 113] })).message).toContain('unit cells');
    });

    it('a grid that does not run along h, k, l: never read as if it did', async () => {
        // The steps are the COLUMNS: (½ ½ 0), (0 0 ¼) and (¼ −¼ 0), an HHL grid.
        const skew = await refusal(readPair({ vectors: [0.5, 0, 0.25, 0.5, 0, -0.25, 0, 0.25, 0] }));
        expect(skew.code).toBe('grid');
        expect(skew.message).toContain('HHL');
        // (½ ½ 0), (0 ¼ 0), (0 0 ¼): every step has its own component, one has another too.
        expect((await refusal(readPair({ vectors: [0.5, 0, 0, 0.5, 0.25, 0, 0, 0, 0.25] }))).code).toBe('grid');
        const exchanged = await refusal(readPair({ vectors: [0, 0.25, 0, 0, 0, 0.4, 0.3, 0, 0], axes: [3, 1, 2] }));
        expect(exchanged.code).toBe('grid');
        expect((await refusal(readPair({ axes: [2, 1, 3] }))).code).toBe('grid');
    });

    it('a file caught in the middle of a save, wherever the cut falls', async () => {
        const [data, calc] = [fixtureBytes('box.h5'), fixtureBytes('box_calc.h5')];
        for (const length of [0, 100, 4096, 20000, calc.length - 1]) {
            const { code, message } = await refusal(readBytes(data, calc.subarray(0, length)));
            expect([length, code]).toEqual([length, 'unfinished']);
            expect(message).toContain('Load it again');
        }
    });

    it('a file that is not HDF5', async () => {
        const text = new TextEncoder().encode('140 1\n1 1 1 0.1 0.2 0.3 4.5\n');
        expect(await refusal(readBytes(text, fixtureBytes('box_calc.h5')))).toMatchObject({
            code: 'not-hdf5', message: 'The data file is not an HDF5 file.'
        });
    });

    it('an unknown layout, and the two known ones it does not take', async () => {
        const calc = fixtureBytes('box_calc.h5');
        const from = async (write) => refusal(readBytes(await hdf5Bytes(write), calc));
        const cube = { data: new Float64Array(8), shape: [2, 2, 2], dtype: '<d' };
        expect(await from((file) => file.create_dataset({ name: 'other', ...cube })))
            .toMatchObject({ code: 'layout', message: expect.stringContaining('no 3D scattering volume') });
        expect(await from((file) => file.create_dataset({ name: 'data', ...cube })))
            .toMatchObject({ code: 'layout', message: expect.stringContaining('another layout') });
        expect((await refusal(readPair({ dimension: [4, 3, 6] }))).code).toBe('layout');
    });

    it('a result that belongs to other data, or a misfit the volumes do not give', async () => {
        const { calc } = await inventedPair();
        const { data } = await inventedPair({ measured: (h, k, l) => INVENTED.measured(h, k, l) * (h + k + l ? 1 : 1.0001) });
        expect(await refusal(readBytes(data, calc))).toMatchObject({
            code: 'mismatch', message: expect.stringContaining('not fitted to this data file')
        });
        expect((await refusal(readPair({ objective: 0.1 }))).code).toBe('mismatch');
        expect((await refusal(readPair({ measured: () => 0 }))).code).toBe('no-fit');
    });

    it('a damaged part: the HDF5 library reports it, and nothing is made up', async () => {
        const { data, calc } = await inventedPair({ options: { chunks: [6, 3, 4], compression: 'gzip', compression_opts: 4 } });
        const start = data.findIndex((byte, i) => byte === 0x78 && [0x01, 0x5e, 0x9c].includes(data[i + 1]) && i > 1000);
        data.fill(0xff, start, start + 60);
        expect((await refusal(readBytes(data, calc))).code).toBe('unreadable');
    });

    it('a file that changes on disk during the read', async () => {
        const [data, calc] = [fixtureBytes('box.h5'), fixtureBytes('box_calc.h5')];
        const changed = new DiskBlob(calc);
        changed.slice = () => { throw new Error('NotReadableError'); };
        expect(await refusal(readVolumePair({ data: new DiskBlob(data), calc: changed }))).toMatchObject({
            code: 'unreadable', message: expect.stringContaining('changed on disk')
        });
        // The library is usable again afterwards.
        expect((await readBytes(data, calc)).grid.size).toEqual([7, 5, 4]);
    });
});

it('the worker answers a message without two files with a refusal', async () => {
    const { handleVolumeMessage } = await import('../workers/volumeFitWorker.js');
    await expect(handleVolumeMessage(null)).rejects.toThrow();
    await expect(handleVolumeMessage({ data: 'v.h5' })).rejects.toMatchObject({ code: 'unreadable' });
});

it('publishes the licence of the HDF5 library it uses, unchanged', () => {
    const text = (path) => readFileSync(new URL(path, import.meta.url), 'utf8');
    expect(text('../../public/licenses/h5wasm.txt')).toBe(text('../../node_modules/h5wasm/LICENSE.txt'));
});
