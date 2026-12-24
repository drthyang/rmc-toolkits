// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// Volume Fit, the reader: RMCProfile's 3D data file and the calculated file it
// writes beside it, read in parts through h5wasm (NIST; the HDF5 library as
// WebAssembly). Only volumeFitWorker.js loads this module, so the library never
// comes with the first page. Format, index order and checks, each measured on
// files RMCProfile wrote: docs/algorithms/volume-fit.md.

import { Dataset, File as Hdf5File, Module, ready } from 'h5wasm';
import { VolumeFitError } from '../volumeFiles.js';

const DATA = '/entry/data';
const FIT = `${DATA}/accepted_scattering`;
// What selected_fitted_signal holds, in RMCProfile's own words.
const FITTED_STAGE = 'POST_AFFINE_SCALE_TIMES_CALCULATED_PLUS_OFFSET';
// The most values read at once (8 MB): what the read costs in memory beside its result.
const BLOCK_VALUES = 1 << 20;
// Grid points agree to 1e-6 r.l.u., and to a thousandth of a step. RMCProfile itself takes a data file whose
// cell is a little off the configuration's (0.3 % and 0.5° pass, 1 % and 2° do
// not) and writes the configuration's cell, so the cells may differ that much.
const GRID_TOLERANCE = 1e-6;
const STEP_TOLERANCE = 1e-3;
const CELL_TOLERANCE = { lengths: 0.01, angles: 2 };
// RMCProfile 6.9.0-rc.0's own files pass every check below to the last bit; the
// tolerances are what another build may differ by. A sum of n doubles of one sign
// agrees to about n·2^-52 in ANY order of adding (8 more for the squares). The misfit
// also feels the rounding of the fitted signal, hence its floor.
const dataTolerance = (count) => (count + 8) * Number.EPSILON;
const misfitTolerance = (count) => Math.max(1e-12, dataTolerance(count));
// scale · c + offset, rounded twice or once (fused): 2^-52 (2 |scale · c| + |offset|) apart at most.
const signalTolerance = (scaled, offset) => 2 * Number.EPSILON * (Math.abs(scaled) + Math.abs(offset));

const refuse = (code, message) => {
    throw new VolumeFitError(code, message);
};

const isFloats = ({ metadata }) => (
    metadata.type === Module.H5T_class_t.H5T_FLOAT.value && (metadata.size === 8 || metadata.size === 4)
);

const SIGNED = { 1: Int8Array, 2: Int16Array, 4: Int32Array, 8: BigInt64Array };
const UNSIGNED = { 1: Uint8Array, 2: Uint16Array, 4: Uint32Array, 8: BigUint64Array };

const isIntegers = ({ metadata }) => (
    metadata.type === Module.H5T_class_t.H5T_INTEGER.value && Object.hasOwn(SIGNED, metadata.size)
);

/** The whole numbers in the bytes of a dataset, by their size in bytes and sign. */
export const integersOf = (bytes, { size, signed }) => new (signed ? SIGNED : UNSIGNED)[size](bytes);

/**
 * The bytes of one block of a dataset. Not h5wasm's .value or slice():
 * those ignore a failed read and return whatever the memory held.
 */
const readBytes = (dataset, offset, count, label) => {
    const bytes = dataset.metadata.size * count.reduce((product, n) => product * n, 1);
    const pointer = Module._malloc(bytes);
    if (!pointer) refuse('unreadable', `There is not enough memory to read the ${label} file.`);
    try {
        const status = Module.get_dataset_data(dataset.file_id, dataset.path,
            count.map(BigInt), offset.map(BigInt), count.map(() => 1n), BigInt(pointer));
        if (status < 0) {
            refuse('unreadable', `A part of the ${label} file cannot be read: it is damaged, or packed with a compression this reader does not know.`);
        }
        return Module.HEAPU8.buffer.slice(pointer, pointer + bytes);
    } finally {
        Module._free(pointer);
    }
};

const readBlock = (dataset, offset, count, label) => {
    const bytes = readBytes(dataset, offset, count, label);
    if (isIntegers(dataset)) return integersOf(bytes, dataset.metadata);
    return dataset.metadata.size === 8 ? new Float64Array(bytes) : new Float32Array(bytes);
};

const find = (file, path) => {
    const found = file.get(path);
    return found instanceof Dataset ? found : null;
};

/** `count` finite numbers of the kind `is` at `path`, or a refusal. */
const numbers = (file, path, count, label, is = isFloats) => {
    const dataset = find(file, path);
    if (!dataset || !is(dataset) || dataset.metadata.total_size !== count) {
        refuse('layout', `The ${label} file has no usable ${path}: this is not the layout RMCProfile writes.`);
    }
    const values = Array.from(readBlock(dataset, dataset.shape.map(() => 0), dataset.shape, label), Number);
    if (!values.every(Number.isFinite)) refuse('layout', `${path} of the ${label} file is not a number.`);
    return values;
};

/** The one fixed-length text at `path`, or null. */
const text = (file, path, label) => {
    const dataset = find(file, path);
    if (!dataset || dataset.metadata.type !== Module.H5T_class_t.H5T_STRING.value
        || dataset.metadata.vlen || dataset.metadata.total_size !== 1) return null;
    const bytes = readBytes(dataset, dataset.shape.map(() => 0), dataset.shape, label);
    return new TextDecoder().decode(bytes).split('\0')[0].trim();
};

/** A cell with a volume (its square over that of a box with these edges, above rounding). */
const isCell = (lengths, angles) => {
    const [a, b, c] = angles.map((x) => Math.cos((x * Math.PI) / 180));
    return lengths.every((x) => x > 0) && angles.every((x) => x > 0 && x < 180)
        && 1 - a * a - b * b - c * c + 2 * a * b * c > 1e-9;
};

const HDF5_SIGNATURE = [0x89, 0x48, 0x44, 0x46, 0x0d, 0x0a, 0x1a, 0x0a];

const open = async (blob, path, label) => {
    if (!blob.size) refuse('unfinished', `The ${label} file is empty: it may still be being saved. Load it again when the save is over.`);
    const file = new Hdf5File(path, 'r');
    if (file.file_id >= 0n) return file;
    const head = new Uint8Array(await blob.slice(0, 8).arrayBuffer());
    if (HDF5_SIGNATURE.every((byte, i) => head[i] === byte)) {
        refuse('unfinished', `The ${label} file is cut short or damaged: it may still be being saved or copied. Load it again when that is over.`);
    }
    return refuse('not-hdf5', `The ${label} file is not an HDF5 file.`);
};

/**
 * The grid of an /entry/data volume, or a refusal. `grid` is by h, k, l;
 * `order` says what the three stored indices run along (0, 1, 2 for h, k, l),
 * for RMCProfile takes them in any order.
 */
const readGrid = (file, label) => {
    const values = find(file, `${DATA}/data_values`);
    if (!values) {
        const other = find(file, '/data') || find(file, '/scattering/data/data');
        refuse('layout', other
            ? `The ${label} file holds its volume in another layout (DISCUS/Yell or NeXus) than ${DATA}, which this reader does not take yet.`
            : `The ${label} file holds no 3D scattering volume (no ${DATA}/data_values).`);
    }
    const stored = values.shape;
    const dimension = numbers(file, `${DATA}/data_dimension`, 3, label, isIntegers);
    if (!isFloats(values) || stored?.length !== 3 || !stored.every((n, i) => n > 0 && n === dimension[i])) {
        refuse('layout', `The volume of the ${label} file is not a 3D grid of the size its data_dimension names.`);
    }
    const corner = numbers(file, `${DATA}/data_corner`, 3, label);
    // One grid axis per COLUMN; the rows are h, k, l. The step of an axis with
    // one point is not used by RMCProfile, nor here: it stands for what is left.
    const vectors = numbers(file, `${DATA}/data_increment_vector`, 9, label);
    const axesPath = `${DATA}/data_axes`;
    const follows = file.get(axesPath) && numbers(file, axesPath, 3, label, isIntegers);
    const order = stored.map((n, j) => {
        if (n === 1) return null;
        const along = [0, 1, 2].map((row) => Math.abs(vectors[3 * row + j]));
        const axis = along.indexOf(Math.max(...along));
        const straight = along[axis] > 0 && along.every((x, row) => row === axis || x <= GRID_TOLERANCE * along[axis]);
        if (!straight) {
            refuse('grid', `The grid of the ${label} file is tilted: it does not run along h, k and l (a plane such as HHL), which this reader does not take yet.`);
        }
        if (follows && follows[j] !== axis + 1) {
            refuse('grid', `The grid of the ${label} file contradicts itself: its steps (data_increment_vector) and its data_axes name different axes.`);
        }
        return axis;
    });
    const free = [0, 1, 2].filter((axis) => !order.includes(axis));
    if (free.length !== order.filter((axis) => axis === null).length) {
        refuse('grid', `Two axes of the grid of the ${label} file run along the same direction.`);
    }
    order.forEach((axis, j) => { if (axis === null) order[j] = free.shift(); });
    const byAxis = (value) => [0, 1, 2].map((axis) => value(order.indexOf(axis), axis));
    const size = byAxis((j) => stored[j]);
    const step = byAxis((j, axis) => (stored[j] === 1 ? 0 : vectors[3 * axis + j]));
    const lengths = numbers(file, `${DATA}/unit_cell_lengths`, 3, label);
    const angles = numbers(file, `${DATA}/unit_cell_angles`, 3, label);
    if (!isCell(lengths, angles)) {
        refuse('layout', `The unit cell of the ${label} file is not one that can exist.`);
    }
    return { values, order, grid: { corner, step, size, axes: ['h', 'k', 'l'], cell: { lengths, angles } } };
};

const requireSameGrid = (a, b) => {
    const near = (x, y, tolerance) => x.every((value, i) => Math.abs(value - y[i]) <= tolerance);
    const nearPoint = (x, y) => x.every((value, i) => Math.abs(value - y[i])
        <= Math.min(GRID_TOLERANCE, a.step[i] ? STEP_TOLERANCE * Math.abs(a.step[i]) : Infinity));
    const far = ({ corner, step, size }) => corner.map((x, i) => x + (size[i] - 1) * step[i]);
    if (!a.size.every((n, i) => n === b.size[i])) {
        refuse('grid', `The two files have different grids: ${a.size.join(' × ')} points in the data, ${b.size.join(' × ')} in the calculated file.`);
    }
    if (!nearPoint(a.corner, b.corner) || !nearPoint(far(a), far(b))) {
        refuse('grid', 'The two files have different grids: their points are at different h, k, l.');
    }
    if (!near(a.cell.lengths.map((x, i) => x / b.cell.lengths[i]), [1, 1, 1], CELL_TOLERANCE.lengths)
        || !near(a.cell.angles, b.cell.angles, CELL_TOLERANCE.angles)) {
        refuse('grid', 'The two files have different unit cells.');
    }
};

/**
 * How far one step of each stored index moves in the arrays the reader returns,
 * where voxel (h, k, l) is at ih + nh·(ik + nk·il).
 */
const strides = ({ size }, order) => order.map((axis) => [1, size[0], size[0] * size[1]][axis]);

/**
 * Go through data_values, its last index fastest, in blocks of at most
 * `blockValues`: `visit(voxel, value)`, `voxel` being the place of the value in
 * the arrays the reader returns.
 */
const eachStoredVoxel = ({ values, grid, order }, blockValues, label, visit) => {
    const [n0, n1, n2] = values.shape;
    const [s0, s1, s2] = strides(grid, order);
    const most = (n, one) => Math.min(n, Math.max(1, Math.floor(blockValues / one)));
    const [rows0, rows1, rows2] = [most(n0, n1 * n2), most(n1, n2), most(n2, 1)];
    for (let a0 = 0; a0 < n0; a0 += rows0) {
        for (let b0 = 0; b0 < n1; b0 += rows1) {
            for (let c0 = 0; c0 < n2; c0 += rows2) {
                const [a1, b1, c1] = [Math.min(n0, a0 + rows0), Math.min(n1, b0 + rows1), Math.min(n2, c0 + rows2)];
                const block = readBlock(values, [a0, b0, c0], [a1 - a0, b1 - b0, c1 - c0], label);
                let next = 0;
                for (let a = a0; a < a1; a += 1) {
                    for (let b = b0; b < b1; b += 1) {
                        for (let c = c0; c < c1; c += 1, next += 1) visit(a * s0 + b * s1 + c * s2, block[next]);
                    }
                }
            }
        }
    }
};

/**
 * What the run fitted: scale · calculated + offset, with its numbers. The record
 * is one list, the FIRST stored index fastest.
 */
const readFit = (file, { values, grid, order }, blockValues) => {
    const count = values.metadata.total_size;
    const record = find(file, `${FIT}/selected_fitted_signal`);
    if (!record) {
        refuse('no-fit', 'The calculated file has no record of the fitted signal (accepted_scattering). What it does hold is the signal before scale and offset, which cannot be compared with the data. RMCProfile 6.9 writes the record.');
    }
    const stage = text(file, `${FIT}/selected_fitted_signal_stage`, 'calculated');
    if (stage !== FITTED_STAGE || !isFloats(record) || record.metadata.total_size !== count || record.shape.length !== 1) {
        refuse('layout', 'The fitted signal in the calculated file is not in the form this reader knows.');
    }
    const [scale, offset, objective, sumEe] = ['scale', 'offset', 'objective', 'sum_ee']
        .map((name) => numbers(file, `${FIT}/${name}`, 1, 'calculated')[0]);
    const [n0, n1] = values.shape;
    const [s0, s1, s2] = strides(grid, order);
    const fitted = new Float64Array(count);
    for (let start = 0; start < count; start += blockValues) {
        readBlock(record, [start], [Math.min(blockValues, count - start)], 'calculated').forEach((value, i) => {
            const place = start + i;
            const a = place % n0;
            const b = Math.floor(place / n0) % n1;
            fitted[a * s0 + b * s1 + Math.floor(place / (n0 * n1)) * s2] = value;
        });
    }
    return { fitted, scale, offset, objective, sumEe };
};

/**
 * The fitted record against the calculated file's own data_values: at every
 * voxel, left out of the fit or not, it must be scale · data_values + offset.
 * So a damaged value, scale or offset, or another order of the record, shows.
 */
const checkSignal = (calculated, { fitted, scale, offset }, blockValues) => {
    let wrong = 0;
    eachStoredVoxel(calculated, blockValues, 'calculated', (voxel, value) => {
        const scaled = scale * value;
        const tolerance = signalTolerance(scaled, offset);
        // Written so that a value that is not a number, or not finite, counts as wrong.
        if (!(tolerance < Infinity && Math.abs(fitted[voxel] - (scaled + offset)) <= tolerance)) wrong += 1;
    });
    if (wrong) refuse('mismatch', `The calculated file contradicts itself: at ${wrong} of its voxels the fitted signal is not scale · calculated + offset.`);
};

/**
 * The voxels left out (data exactly 0), after checking that the two files are
 * consistent: both sums that RMCProfile stored must come out of them again.
 */
const checkFit = (data, { fitted, objective, sumEe }) => {
    const leftOut = new Uint8Array(data.length);
    let squares = 0;
    let residual = 0;
    for (let i = 0; i < data.length; i += 1) {
        if (data[i] === 0) {
            leftOut[i] = 1;
        } else {
            squares += data[i] ** 2;
            residual += (data[i] - fitted[i]) ** 2;
        }
    }
    if (squares === 0) refuse('no-fit', 'Every voxel of the data is 0, which leaves it out of the fit: there is nothing to compare.');
    const agrees = (ours, stored, tolerance) => Math.abs(ours - stored) <= tolerance * stored;
    if (!agrees(squares, sumEe, dataTolerance(data.length))) {
        refuse('mismatch', 'The calculated file was not fitted to this data file: the data changed after the run, or the files are from different runs.');
    }
    if (!agrees(residual, objective, misfitTolerance(data.length))) {
        refuse('mismatch', 'The two volumes do not give the misfit RMCProfile stored with them, so they cannot be shown side by side.');
    }
    return leftOut;
};

/** Read the pair (two Blobs). See readVolumeFit (volumeFit.js) for the result. */
export const readVolumePair = async ({ data: dataBlob, calc: calcBlob }, blockValues = BLOCK_VALUES) => {
    const root = '/volumes';
    const opened = [];
    let mounted = false;
    try {
        await ready;
        const { FS } = Module;
        if (!FS.analyzePath(root).exists) FS.mkdir(root);
        FS.mount(FS.filesystems.WORKERFS, { blobs: [{ name: 'data', data: dataBlob }, { name: 'calc', data: calcBlob }] }, root);
        mounted = true;
        opened.push(await open(dataBlob, `${root}/data`, 'data'));
        opened.push(await open(calcBlob, `${root}/calc`, 'calculated'));
        const measured = readGrid(opened[0], 'data');
        const calculated = readGrid(opened[1], 'calculated');
        requireSameGrid(measured.grid, calculated.grid);
        const { grid } = calculated;
        const fit = readFit(opened[1], calculated, blockValues);
        checkSignal(calculated, fit, blockValues);
        const data = new Float64Array(fit.fitted.length);
        eachStoredVoxel(measured, blockValues, 'data', (voxel, value) => { data[voxel] = value; });
        const leftOut = checkFit(data, fit);
        const { fitted, scale, offset, objective, sumEe } = fit;
        return { grid, data, fitted, leftOut, scale, offset, rw: Math.sqrt(objective) / Math.sqrt(sumEe) };
    } catch (error) {
        if (error instanceof VolumeFitError) throw error;
        throw new VolumeFitError('unreadable', `The files could not be read to the end: one of them may have changed on disk since it was chosen (${error?.message || error}).`);
    } finally {
        opened.forEach((file) => file.close());
        if (mounted) Module.FS.unmount(root);
    }
};
