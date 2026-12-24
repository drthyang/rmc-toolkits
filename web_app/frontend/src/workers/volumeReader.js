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
// Values read at once (8 MB): what the read costs in memory beside its result.
const BLOCK_VALUES = 1 << 20;
// Grid points agree to 1e-6 r.l.u. RMCProfile itself takes a data file whose
// cell is a little off the configuration's (0.3 % and 0.5° pass, 1 % and 2° do
// not) and writes the configuration's cell, so the cells may differ that much.
const GRID_TOLERANCE = 1e-6;
const CELL_TOLERANCE = { lengths: 0.01, angles: 2 };
// The sums are of doubles, all of one sign, so in ANY order of adding they agree
// to n·2^-52; RMCProfile 6.9.0-rc.0's own files agree to the last bit.
const sumTolerance = (count) => Math.max(1e-9, count * Number.EPSILON);

const refuse = (code, message) => {
    throw new VolumeFitError(code, message);
};

const isFloats = ({ metadata }) => (
    metadata.type === Module.H5T_class_t.H5T_FLOAT.value && (metadata.size === 8 || metadata.size === 4)
);

/**
 * One block of a dataset of floats. Not h5wasm's own slice(): that ignores a
 * failed read and returns whatever the memory held.
 */
const readBlock = (dataset, offset, count, label) => {
    const bytes = dataset.metadata.size * count.reduce((product, n) => product * n, 1);
    const pointer = Module._malloc(bytes);
    if (!pointer) refuse('unreadable', `There is not enough memory to read the ${label} file.`);
    try {
        const status = Module.get_dataset_data(dataset.file_id, dataset.path,
            count.map(BigInt), offset.map(BigInt), count.map(() => 1n), BigInt(pointer));
        if (status < 0) {
            refuse('unreadable', `A part of the ${label} file cannot be read: it is damaged, or packed with a compression this reader does not know.`);
        }
        const buffer = Module.HEAPU8.buffer.slice(pointer, pointer + bytes);
        return dataset.metadata.size === 8 ? new Float64Array(buffer) : new Float32Array(buffer);
    } finally {
        Module._free(pointer);
    }
};

const find = (file, path) => {
    const found = file.get(path);
    return found instanceof Dataset ? found : null;
};

/** `count` finite numbers at `path`, or a refusal. */
const numbers = (file, path, count, label) => {
    const dataset = find(file, path);
    if (!dataset || !isFloats(dataset) || dataset.metadata.total_size !== count) {
        refuse('layout', `The ${label} file has no usable ${path}: this is not the layout RMCProfile writes.`);
    }
    const values = Array.from(readBlock(dataset, dataset.shape.map(() => 0), dataset.shape, label));
    if (!values.every(Number.isFinite)) refuse('layout', `${path} of the ${label} file is not a number.`);
    return values;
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

/** The grid of an /entry/data volume, h, k, l along its three indices, or a refusal. */
const readGrid = (file, label) => {
    const values = find(file, `${DATA}/data_values`);
    if (!values) {
        const other = find(file, '/data') || find(file, '/scattering/data/data');
        refuse('layout', other
            ? `The ${label} file holds its volume in another layout (DISCUS/Yell or NeXus) than ${DATA}, which this reader does not take yet.`
            : `The ${label} file holds no 3D scattering volume (no ${DATA}/data_values).`);
    }
    const size = values.shape;
    const dimension = find(file, `${DATA}/data_dimension`)?.value;
    if (!isFloats(values) || size?.length !== 3 || !size.every((n) => n > 0)
        || dimension?.length !== 3 || !size.every((n, i) => n === Number(dimension[i]))) {
        refuse('layout', `The volume of the ${label} file is not a 3D grid of the size its data_dimension names.`);
    }
    const corner = numbers(file, `${DATA}/data_corner`, 3, label);
    // One grid axis per COLUMN; the rows are h, k, l. The step of an axis with
    // one point is not used by RMCProfile, nor here.
    const vectors = numbers(file, `${DATA}/data_increment_vector`, 9, label);
    const follows = find(file, `${DATA}/data_axes`)?.value;
    const step = size.map((n, axis) => {
        if (n === 1) return 0;
        const along = vectors[3 * axis + axis];
        const straight = [0, 1, 2].every((row) => row === axis
            || Math.abs(vectors[3 * row + axis]) <= GRID_TOLERANCE * Math.abs(along));
        if (!along || !straight || (follows && Number(follows[axis]) !== axis + 1)) {
            refuse('grid', `The grid of the ${label} file does not run along h, k and l in that order (a plane such as HHL, or exchanged axes), which this reader does not take yet.`);
        }
        return along;
    });
    const lengths = numbers(file, `${DATA}/unit_cell_lengths`, 3, label);
    const angles = numbers(file, `${DATA}/unit_cell_angles`, 3, label);
    if (!lengths.every((x) => x > 0) || !angles.every((x) => x > 0 && x < 180)) {
        refuse('layout', `The unit cell of the ${label} file is not a cell.`);
    }
    return { values, grid: { corner, step, size: [...size], axes: ['h', 'k', 'l'], cell: { lengths, angles } } };
};

const requireSameGrid = (a, b) => {
    const near = (x, y, tolerance) => x.every((value, i) => Math.abs(value - y[i]) <= tolerance);
    const far = ({ corner, step, size }) => corner.map((x, i) => x + (size[i] - 1) * step[i]);
    if (!a.size.every((n, i) => n === b.size[i])) {
        refuse('grid', `The two files have different grids: ${a.size.join(' × ')} points in the data, ${b.size.join(' × ')} in the calculated file.`);
    }
    if (!near(a.corner, b.corner, GRID_TOLERANCE) || !near(far(a), far(b), GRID_TOLERANCE)) {
        refuse('grid', 'The two files have different grids: their points are at different h, k, l.');
    }
    if (!near(a.cell.lengths.map((x, i) => x / b.cell.lengths[i]), [1, 1, 1], CELL_TOLERANCE.lengths)
        || !near(a.cell.angles, b.cell.angles, CELL_TOLERANCE.angles)) {
        refuse('grid', 'The two files have different unit cells.');
    }
};

/** data_values, stored [h, k, l] with l fastest, in the order of the fitted record: h fastest. */
const readMeasured = (dataset, [nh, nk, nl], blockValues) => {
    const data = new Float64Array(nh * nk * nl);
    const rows = Math.max(1, Math.floor(blockValues / (nk * nl)));
    for (let start = 0; start < nh; start += rows) {
        const count = Math.min(rows, nh - start);
        const block = readBlock(dataset, [start, 0, 0], [count, nk, nl], 'data');
        let next = 0;
        for (let ih = start; ih < start + count; ih += 1) {
            for (let ik = 0; ik < nk; ik += 1) {
                for (let il = 0; il < nl; il += 1, next += 1) data[ih + nh * (ik + nk * il)] = block[next];
            }
        }
    }
    return data;
};

/** What the run fitted: scale · calculated + offset, h fastest, with its numbers. */
const readFit = (file, count, blockValues) => {
    const record = find(file, `${FIT}/selected_fitted_signal`);
    if (!record) {
        refuse('no-fit', 'The calculated file has no record of the fitted signal (accepted_scattering). What it does hold is the signal before scale and offset, which cannot be compared with the data. RMCProfile 6.9 writes the record.');
    }
    const stage = find(file, `${FIT}/selected_fitted_signal_stage`)?.value;
    if (stage?.[0] !== FITTED_STAGE || !isFloats(record) || record.metadata.total_size !== count || record.shape.length !== 1) {
        refuse('layout', 'The fitted signal in the calculated file is not in the form this reader knows.');
    }
    const [scale, offset, objective, sumEe] = ['scale', 'offset', 'objective', 'sum_ee']
        .map((name) => numbers(file, `${FIT}/${name}`, 1, 'calculated')[0]);
    const fitted = new Float64Array(count);
    for (let start = 0; start < count; start += blockValues) {
        fitted.set(readBlock(record, [start], [Math.min(blockValues, count - start)], 'calculated'), start);
    }
    return { fitted, scale, offset, objective, sumEe };
};

/**
 * The voxels left out (data exactly 0), after proving on the run's own numbers
 * that the two volumes belong together and are in one order: the sums that
 * RMCProfile stored must come out of them again.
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
    const agrees = (ours, stored) => Math.abs(ours - stored) <= sumTolerance(data.length) * stored;
    if (!agrees(squares, sumEe)) {
        refuse('mismatch', 'The calculated file was not fitted to this data file: the data changed after the run, or the files are from different runs.');
    }
    if (!agrees(residual, objective)) {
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
        const fit = readFit(opened[1], grid.size.reduce((product, n) => product * n, 1), blockValues);
        const data = readMeasured(measured.values, grid.size, blockValues);
        const leftOut = checkFit(data, fit);
        const { fitted, scale, offset, objective, sumEe } = fit;
        return { grid, data, fitted, leftOut, scale, offset, rw: Math.sqrt(objective / sumEe) };
    } catch (error) {
        if (error instanceof VolumeFitError) throw error;
        throw new VolumeFitError('unreadable', `The files could not be read to the end: one of them may have changed on disk since it was chosen (${error?.message || error}).`);
    } finally {
        opened.forEach((file) => file.close());
        if (mounted) Module.FS.unmount(root);
    }
};
