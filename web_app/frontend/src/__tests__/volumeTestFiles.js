// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// Volume Fit's tests: the reader's own way into a file (h5wasm's WORKERFS over
// FileReaderSync, which exists only in a browser's worker), stood in for under
// Node so that the tests run the real path and can count the bytes it reads;
// and invented pairs of files in RMCProfile's layout, written here from their
// definition, voxel by voxel, not through the reader.

import { readFileSync } from 'node:fs';

/** A Blob over a buffer that can also be read synchronously, as a worker reads a File. */
export class DiskBlob {
    static bytesRead = 0;

    constructor(bytes) {
        this.bytes = bytes;
        this.size = bytes.length;
    }

    slice(start, end) { return new DiskBlob(this.bytes.subarray(start, end)); }

    async arrayBuffer() { return this.readNow(); }

    readNow() {
        DiskBlob.bytesRead += this.size;
        return new Uint8Array(this.bytes).buffer;
    }
}

globalThis.WorkerGlobalScope ??= class {};
globalThis.FileReaderSync ??= class {
    readAsArrayBuffer(blob) { return blob.readNow(); }
};

const { integersOf, readVolumePair } = await import('../workers/volumeReader.js');
const { File, ready } = await import('h5wasm');
export const library = await ready;
const { FS } = library;

export { integersOf, readVolumePair };

export const fixtureBytes = (name) => new Uint8Array(
    readFileSync(new URL(`./fixtures/rmcprofile_volume/${name}`, import.meta.url))
);

export const readBytes = (data, calc, ...more) => readVolumePair({ data: new DiskBlob(data), calc: new DiskBlob(calc) }, ...more);

/** Write an HDF5 file; `write(file)` fills it. */
export const hdf5Bytes = async (write) => {
    const file = new File('/made.h5', 'w');
    write(file);
    file.close();
    const bytes = FS.readFile('/made.h5').slice();
    FS.unlink('/made.h5');
    return bytes;
};

/** An invented pair: another length and another pattern along h, k and l, in an oblique cell. */
export const INVENTED = {
    size: [6, 3, 4],
    corner: [-1, 0.25, 2],
    step: [0.5, 0.25, -0.75],
    lengths: [4, 5, 7],
    angles: [75, 100, 110],
    scale: 3,
    offset: 0.5,
    // Before scale and offset; and the data, 0 at two voxels.
    calculated: (h, k, l) => 1 + 0.1 * h + 0.03 * k * k + 0.007 * l * l * l,
    measured: (h, k, l) => {
        if ((h === 1 && k === 2 && l === 3) || (h === 4 && k === 0 && l === 1)) return 0;
        return 3 * INVENTED.calculated(h, k, l) + 0.5 + 0.01 * (h - 2 * k + 3 * l);
    }
};

const eachVoxel = ([nh, nk, nl], visit) => {
    for (let h = 0; h < nh; h += 1) for (let k = 0; k < nk; k += 1) for (let l = 0; l < nl; l += 1) visit(h, k, l);
};

/** data_increment_vector: grid axis j in COLUMN j, its step on the row (h, k, l) it runs along. */
const columns = (step, order) => {
    const vectors = new Array(9).fill(0);
    order.forEach((along, j) => { vectors[3 * along + j] = step[along]; });
    return vectors;
};

/**
 * The bytes of the pair. `changes`: any key of INVENTED, all of them by h, k, l;
 * `order`, what the three stored indices run along ([0, 2, 1] is [h, l, k]), as
 * RMCProfile keeps it in both files, the record's first stored index fastest; `vectors`, `axes`
 * (data_axes; 'group' makes it one, null leaves it out), `dimension`; `fit` (false leaves the fitted record out),
 * `stage`, `sumEe`; `objective`, a value or a function of the true one; `integers`, the
 * [array type, HDF5 type] of data_dimension and data_axes; `spoil(fitted)`, which changes the fitted record after the
 * sums were taken, and `storedScale`, `storedOffset`, which only the file then holds; `datasets(name)` → h5wasm options for data_values.
 */
export const inventedPair = async (changes = {}) => {
    const order = changes.order ?? [0, 1, 2];
    const spec = { ...INVENTED, axes: order.map((along) => along + 1), fit: true, ...changes };
    const { size } = spec;
    const stored = order.map((along) => size[along]);
    const [nh, nk, nl] = size;
    const measured = new Float64Array(nh * nk * nl);
    const calculated = new Float64Array(nh * nk * nl);
    const fitted = new Float64Array(nh * nk * nl);
    let objective = 0;
    let sumEe = 0;
    eachVoxel(size, (h, k, l) => {
        const [a, b, c] = order.map((along) => [h, k, l][along]);
        const inFile = c + stored[2] * (b + stored[1] * a); // data_values[a, b, c], c fastest
        const inRecord = a + stored[0] * (b + stored[1] * c); // accepted_scattering, a fastest
        measured[inFile] = spec.measured(h, k, l);
        calculated[inFile] = spec.calculated(h, k, l);
        fitted[inRecord] = spec.scale * calculated[inFile] + spec.offset;
        if (measured[inFile] !== 0) {
            sumEe += measured[inFile] ** 2;
            objective += (measured[inFile] - fitted[inRecord]) ** 2;
        }
    });
    spec.spoil?.(fitted);
    const volume = (file, values, options = {}) => {
        const put = (name, data, shape, dtype = '<d') => file.create_dataset({ name: `entry/data/${name}`, data, shape, dtype });
        file.create_group('entry');
        file.create_group('entry/data');
        file.create_dataset({ name: 'entry/data/data_values', data: values, shape: stored, dtype: '<d', ...options });
        const integers = (name, values) => {
            const [Type, dtype] = spec.integers ?? [Int32Array, '<i'];
            const wide = Type === BigInt64Array || Type === BigUint64Array;
            put(name, Type.from(values, wide ? BigInt : Number), [3], dtype);
        };
        integers('data_dimension', spec.dimension ?? stored);
        put('data_corner', spec.corner, [3]);
        put('data_increment_vector', spec.vectors ?? columns(spec.step, order), [3, 3]);
        if (spec.axes === 'group') file.create_group('entry/data/data_axes');
        else if (spec.axes) integers('data_axes', spec.axes);
        put('unit_cell_lengths', spec.lengths, [3]);
        put('unit_cell_angles', spec.angles, [3]);
        return put;
    };
    const data = await hdf5Bytes((file) => volume(file, measured, spec.options));
    const calc = await hdf5Bytes((file) => {
        const put = volume(file, calculated);
        if (!spec.fit) return;
        file.create_group('entry/data/accepted_scattering');
        const record = (name, value) => put(`accepted_scattering/${name}`, [value], [1]);
        put('accepted_scattering/selected_calculated_signal', fitted.map((x) => (x - spec.offset) / spec.scale), [fitted.length]);
        put('accepted_scattering/selected_fitted_signal', fitted, [fitted.length]);
        file.create_dataset({
            name: 'entry/data/accepted_scattering/selected_fitted_signal_stage',
            data: [spec.stage ?? 'POST_AFFINE_SCALE_TIMES_CALCULATED_PLUS_OFFSET'], shape: [1], dtype: 'S46'
        });
        record('scale', spec.storedScale ?? spec.scale);
        record('offset', spec.storedOffset ?? spec.offset);
        record('objective', typeof spec.objective === 'function' ? spec.objective(objective) : spec.objective ?? objective);
        record('sum_ee', spec.sumEe ?? sumEe);
    });
    return { data, calc };
};

export const readPair = async (changes) => {
    const { data, calc } = await inventedPair(changes);
    return readBytes(data, calc);
};
