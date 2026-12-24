// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// Volume Fit's reader (workers/volumeReader.js) against files RMCProfile wrote
// (fixtures/rmcprofile_volume) and against invented ones whose every voxel is
// known, with a different length and pattern along h, k and l.

import { readFileSync } from 'node:fs';
import { afterEach, describe, expect, it, vi } from 'vitest';

import {
    DiskBlob, INVENTED, fixtureBytes, hdf5Bytes, integersOf, inventedPair, library, readBytes, readPair, readVolumePair
} from './volumeTestFiles.js';

afterEach(() => vi.restoreAllMocks());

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

    it('puts a plane stored as [l, h, 1] on h and l', async () => {
        const volume = await readBytes(fixtureBytes('swapped.h5'), fixtureBytes('swapped_calc.h5'));
        const { grid } = volume;
        expect(grid.size).toEqual([7, 1, 4]);
        [[grid.corner, [-0.7, 0.15, 0.35]], [grid.step, [0.3, 0, 0.4]]]
            .forEach(([found, known]) => found.forEach((value, i) => expect(value).toBeCloseTo(known[i], 8)));
        expect(volume.rw).toBeCloseTo(0.2975453230700154, 14);
        expect([...volume.leftOut].flatMap((out, i) => (out ? [i] : []))).toEqual([3]); // h = 0.2, l = 0.35
        const made = (h, l) => Math.log(3 + 2 * Math.sin(0.9 * h) + 0.35 * l * l + 0.2 * h * l);
        // [h, l index, fitted signal], found in the file by the Q vector beside each value (q_cartesian).
        [[0, 0, 1.5717278054121508], [2, 2, 1.6672477174794798], [6, 1, 1.1340933960548012], [4, 3, 1.5850735670160203]]
            .forEach(([h, l, fitted]) => {
                expect(volume.fitted[h + 7 * l]).toBeCloseTo(fitted, 14);
                expect(volume.data[h + 7 * l]).toBeCloseTo(made(h, l), 14);
            });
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
        // 3: no whole l row of 4 fits, 5: one row, 9: two rows and then one.
        for (const blockValues of [3, 5, 9, 25, 50]) {
            const read = vi.spyOn(library, 'get_dataset_data');
            expectKnown(await readBytes(data, calc, blockValues));
            const volumes = read.mock.calls.filter(([, path]) => /data_values|fitted_signal$/.test(path));
            const largest = Math.max(...volumes.map(([, , count]) => count.reduce((product, n) => product * Number(n), 1)));
            expect(largest).toBeLessThanOrEqual(blockValues);
            read.mockRestore();
        }
    });

    it.each([
        ['<b', Int8Array], ['<B', Uint8Array], ['<h', Int16Array], ['<H', Uint16Array],
        ['<i', Int32Array], ['<I', Uint32Array], ['<q', BigInt64Array], ['<Q', BigUint64Array]
    ])('is the same when the whole numbers are stored as %s', async (dtype, Type) => {
        expectKnown(await readPair({ integers: [Type, dtype] }));
    });

    it('keeps the value of a whole number too large for its signed kind', () => {
        const read = (Type, value, signed) => Number(integersOf(Type.of(value).buffer, { size: Type.BYTES_PER_ELEMENT, signed })[0]);
        expect(read(Uint32Array, 2147483648, false)).toBe(2147483648);
        expect(read(BigUint64Array, 2n ** 63n, false)).toBe(2 ** 63);
        expect(read(Uint8Array, 200, false)).toBe(200);
        expect(read(Uint16Array, 40000, false)).toBe(40000);
        expect(read(Int32Array, -3, true)).toBe(-3);
    });

    // RMCProfile 6.9.0-rc.0 takes all six orders and writes its result in the order of the data.
    it.each([[[0, 2, 1]], [[1, 0, 2]], [[1, 2, 0]], [[2, 0, 1]], [[2, 1, 0]]])('is the same when the stored indices run along %j', async (order) => {
        const volume = await readPair({ order });
        expectKnown(volume);
        expect(volume.grid.size).toEqual(INVENTED.size);
        expect(volume.grid.corner).toEqual([-1, 0.25, 2]);
        expect(volume.grid.step).toEqual([0.5, 0.25, -0.75]);
        expect(volume.grid.axes).toEqual(['h', 'k', 'l']);
        const { data, calc } = await inventedPair({ order });
        for (const blockValues of [3, 5, 9, 25, 50]) expectKnown(await readBytes(data, calc, blockValues));
    });

    it.each([
        ['[h, l, 1]', [0, 2, 1], [6, 1, 4]], ['[l, h, 1]', [2, 0, 1], [6, 1, 4]], ['[1, l, h]', [1, 2, 0], [6, 1, 4]],
        ['[k, l, 1]', [1, 2, 0], [1, 3, 4]], ['[l, k, 1]', [2, 1, 0], [1, 3, 4]], ['[l, 1, k]', [2, 0, 1], [1, 3, 4]],
        ['[k, h, 1]', [1, 0, 2], [6, 3, 1]]
    ])('is the same in a plane stored as %s, whatever the unused step says', async (_, order, size) => {
        const inPlane = (h, k, l) => 2 + 0.3 * h + 0.05 * k * k + 0.01 * l * l * l;
        const [nh, nk] = size;
        const known = (volume) => {
            expect(volume.grid.size).toEqual(size);
            expect(volume.grid.step).toEqual([0.5, 0.25, -0.75].map((step, axis) => (size[axis] === 1 ? 0 : step)));
            volume.data.forEach((value, i) => {
                const [h, k, l] = [i % nh, Math.floor(i / nh) % nk, Math.floor(i / (nh * nk))];
                expect(value).toBe(inPlane(h, k, l));
                expect(volume.fitted[i]).toBe(3 * INVENTED.calculated(h, k, l) + 0.5);
            });
        };
        known(await readPair({ order, size, measured: inPlane }));
        // RMCProfile fills the column of an axis with one point with rounding noise along any direction.
        const single = order.findIndex((along) => size[along] === 1);
        const vectors = new Array(9).fill(0);
        order.forEach((along, j) => { vectors[3 * along + j] = j === single ? 0 : INVENTED.step[along]; });
        vectors[single] = 5e-17;
        known(await readPair({ order, size, measured: inPlane, vectors }));
    });

    it('is the same without data_axes', async () => {
        expectKnown(await readPair({ axes: null }));
    });

    it('comes with the cell of the calculated file, which is the configuration\'s', async () => {
        const { data } = await inventedPair({ lengths: [4.01, 5, 7], angles: [75.2, 100, 110] });
        const { grid } = await readBytes(data, (await inventedPair()).calc);
        expect(grid.cell).toEqual({ lengths: [4, 5, 7], angles: [75, 100, 110] });
    });

    it('has a finite Rw even for residuals near the largest squares a double holds', async () => {
        const volume = await readPair({ scale: 1, offset: 0, calculated: () => 1e149, measured: () => 1e-150 });
        expect(volume.rw / 1e299).toBeCloseTo(1, 12);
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
        expect((await other({ corner: [-1, 0.25 + 1e-5, 2] })).code).toBe('grid');
        expect((await other({ lengths: [4, 5, 7.2] })).message).toContain('unit cells');
        expect((await other({ angles: [75, 100, 113] })).message).toContain('unit cells');
    });

    it('two grids apart by less than 1e-6 r.l.u., where that is many of their small steps', async () => {
        const step = [1e-8, 0.25, 0.5];
        const { data } = await inventedPair({ step });
        const { calc } = await inventedPair({ step, corner: [-1 + 5e-7, 0.25, 2] });
        expect((await refusal(readBytes(data, calc))).code).toBe('grid');
        expect((await readBytes(data, (await inventedPair({ step })).calc)).grid.step).toEqual(step);
    });

    it.each([[[10, 10, 170]], [[120, 120, 120]], [[130, 120, 115]], [[60, 40, 100]]])('angles %j, which no cell has', async (angles) => {
        expect(await refusal(readPair({ angles }))).toMatchObject({ code: 'layout', message: expect.stringContaining('unit cell') });
    });

    it.each(['data_dimension', 'data_axes', 'data_corner', 'data_increment_vector', 'unit_cell_lengths', 'unit_cell_angles',
        'data_values', 'selected_fitted_signal', 'selected_fitted_signal_stage', 'scale', 'offset', 'objective', 'sum_ee'
    ])('a failed read of %s, in either file', async (field) => {
        const { data, calc } = await inventedPair();
        const real = library.get_dataset_data;
        const holders = field.startsWith('data_') || field.startsWith('unit_') ? 2 : 1;
        for (let failing = 0; failing < holders; failing += 1) {
            let seen = 0;
            const spy = vi.spyOn(library, 'get_dataset_data').mockImplementation((id, path, ...rest) => {
                if (path.endsWith(`/${field}`)) {
                    seen += 1;
                    if (seen > failing) return -1;
                }
                return real(id, path, ...rest);
            });
            expect((await refusal(readBytes(data, calc))).code).toBe('unreadable');
            expect(seen).toBe(failing + 1);
            spy.mockRestore();
        }
    });

    it('a fitted value that is not scale · calculated + offset, also where the sums do not look', async () => {
        const [nh, nk] = INVENTED.size;
        const leftOut = 1 + nh * (2 + nk * 3);
        for (const wrong of [NaN, Infinity, 1e6]) {
            expect((await refusal(readPair({ spoil: (fitted) => { fitted[leftOut] = wrong; } }))).code).toBe('mismatch');
        }
        expect((await refusal(readPair({ storedScale: 3.0000001 }))).code).toBe('mismatch');
        expect((await refusal(readPair({ storedOffset: 0.5000001 }))).code).toBe('mismatch');
    });

    it('numbers so large that the check of the fitted signal would overflow', async () => {
        const large = { scale: 1, offset: -1e308, calculated: () => 1e308, measured: () => 1 };
        expect((await refusal(readPair({ ...large, spoil: (fitted) => { fitted.fill(5); }, objective: 72 * 16 }))).code).toBe('mismatch');
    });

    it('a misfit a little off the stored one', async () => {
        await readPair({ objective: (known) => known * (1 + 1e-14) });
        for (const off of [1e-9, 1e-3, -1e-3]) {
            expect((await refusal(readPair({ objective: (known) => known * (1 + off) }))).code).toBe('mismatch');
        }
    });

    it('a fitted record in another order, where data without a pattern leave both sums the same', async () => {
        const flat = await refusal(readPair({ measured: () => 2, spoil: (fitted) => { fitted.reverse(); } }));
        expect(flat.code).toBe('mismatch');
    });

    it('data changed after the run, beside one voxel so large that it hides the others in the sum', async () => {
        const measured = (h, k, l) => (h + k + l === 0 ? 1e7 : 5);
        const { calc } = await inventedPair({ measured });
        const { data } = await inventedPair({ measured: (h, k, l) => (h > 2 ? 0 : measured(h, k, l)) });
        expect((await refusal(readBytes(data, calc))).code).toBe('mismatch');
    });

    it('a grid that does not run along h, k, l: never read as if it did', async () => {
        // The steps are the COLUMNS: (½ ½ 0), (0 0 ¼) and (¼ −¼ 0), an HHL grid.
        const skew = await refusal(readPair({ vectors: [0.5, 0, 0.25, 0.5, 0, -0.25, 0, 0.25, 0] }));
        expect(skew.code).toBe('grid');
        expect(skew.message).toContain('HHL');
        // (½ ½ 0), (0 ¼ 0), (0 0 ¼): every step has its own component, one has another too.
        expect((await refusal(readPair({ vectors: [0.5, 0, 0, 0.5, 0.25, 0, 0, 0, 0.25] }))).code).toBe('grid');
        // data_axes that contradict the steps, and two axes along h.
        expect((await refusal(readPair({ axes: [2, 1, 3] }))).code).toBe('grid');
        expect((await refusal(readPair({ order: [0, 2, 1], axes: [1, 2, 3] }))).code).toBe('grid');
        expect((await refusal(readPair({ vectors: [0.5, 0.25, 0, 0, 0, 0, 0, 0, 0.25], axes: null }))).code).toBe('grid');
        // A tilted plane, [h h l] with one point across.
        const tilted = await refusal(readPair({ size: [6, 3, 1], vectors: [0.5, 0, 0, 0.5, 0, 0, 0, 0.25, 0], axes: null }));
        expect([tilted.code, tilted.message]).toEqual(['grid', expect.stringContaining('HHL')]);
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
        expect((await refusal(readPair({ axes: 'group' }))).message).toContain('data_axes');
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
