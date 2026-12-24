// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// Volume Fit, one plane of a measured and a calculated volume (pure; no HDF5
// library). Every number is a stored voxel: nothing is interpolated or smoothed.
// The volume is what readVolumeFit (volumeFit.js) returns, with voxel (h, k, l)
// at ih + nh·(ik + nk·il).

const AXES = ['h', 'k', 'l'];
// [across, up, fixed], as positions in AXES.
const PLANES = { HK: [0, 1, 2], HL: [0, 2, 1], KL: [1, 2, 0] };

/** The plane names and, for each, the positions in h, k, l of [across, up, fixed]. */
export const volumePlanes = PLANES;

/**
 * The planes a grid can be cut in: those with more than one point along both
 * axes, so one for a plane file; for a line, every plane that holds it.
 */
export const planesOf = ({ size }) => {
    const names = Object.keys(PLANES);
    const wide = names.filter((plane) => size[PLANES[plane][0]] > 1 && size[PLANES[plane][1]] > 1);
    const holding = names.filter((plane) => size[PLANES[plane][2]] === 1);
    return wide.length ? wide : holding;
};

/** The index of the plane to open: the one nearest 0 r.l.u. */
export const firstIndex = (grid, plane) => {
    const fixed = PLANES[plane][2];
    const { size, corner, step } = grid;
    if (size[fixed] === 1) return 0;
    return Math.min(size[fixed] - 1, Math.max(0, Math.round(-corner[fixed] / step[fixed])));
};

/** The value of grid point `index` along axis `axis` (0, 1, 2), in r.l.u. */
const gridValue = (grid, axis, index) => grid.corner[axis] + index * grid.step[axis];

/**
 * The angle in degrees between two axes of RECIPROCAL space, which is where
 * the volume lives: for HK it is γ*, from cos γ* = (cos α cos β − cos γ) /
 * (sin α sin β). Only in a cell with right angles is it the cell's own angle.
 */
export const planeAngle = (angles, plane) => {
    const [x, y, fixed] = PLANES[plane].map((axis) => (angles[axis] * Math.PI) / 180);
    const cosine = (Math.cos(x) * Math.cos(y) - Math.cos(fixed)) / (Math.sin(x) * Math.sin(y));
    return (Math.acos(cosine) * 180) / Math.PI;
};

/**
 * The plane HK, HL or KL at `index` along the third axis. Pixel (ix, iy) is at
 * ix + nx·iy in `data`, `calculated`, `difference` (data minus calculated) and
 * `leftOut`. A voxel left out of the fit is NaN in `data` and `difference`,
 * never 0; RMCProfile calculates it all the same, so `calculated` keeps it.
 *
 * `exponential`: the stored values are natural logarithms, and the slice gives
 * the intensities, exp() of both, and THEIR difference. Whether a voxel was left
 * out was decided on the stored value (0), so none becomes exp(0) = 1. A value
 * exp() cannot hold is Infinity, and so is a difference it is part of: too large
 * to show.
 */
export const sliceVolume = (volume, plane, index, { exponential = false } = {}) => {
    if (!Object.hasOwn(PLANES, plane)) throw new RangeError(`Unknown plane ${plane}: HK, HL or KL`);
    const [x, y, fixed] = PLANES[plane];
    const { grid } = volume;
    const { size } = grid;
    if (!Number.isInteger(index) || index < 0 || index >= size[fixed]) {
        throw new RangeError(`${AXES[fixed]} has ${size[fixed]} planes; there is no plane ${index}`);
    }
    const stride = [1, size[0], size[0] * size[1]];
    const count = size[x] * size[y];
    const shown = exponential ? Math.exp : (value) => value;
    const data = new Float64Array(count);
    const calculated = new Float64Array(count);
    const difference = new Float64Array(count);
    const leftOut = new Uint8Array(count);
    for (let iy = 0, pixel = 0; iy < size[y]; iy += 1) {
        for (let ix = 0; ix < size[x]; ix += 1, pixel += 1) {
            const voxel = ix * stride[x] + iy * stride[y] + index * stride[fixed];
            leftOut[pixel] = volume.leftOut[voxel];
            data[pixel] = leftOut[pixel] ? NaN : shown(volume.data[voxel]);
            calculated[pixel] = shown(volume.fitted[voxel]);
            difference[pixel] = data[pixel] === Infinity || (calculated[pixel] === Infinity && !leftOut[pixel])
                ? Infinity
                : data[pixel] - calculated[pixel];
        }
    }
    const axis = (which) => ({
        axis: AXES[which],
        values: Array.from({ length: size[which] }, (_, i) => gridValue(grid, which, i))
    });
    return {
        plane,
        x: axis(x),
        y: axis(y),
        fixed: { axis: AXES[fixed], index, value: gridValue(grid, fixed, index) },
        angle: planeAngle(grid.cell.angles, plane),
        data,
        calculated,
        difference,
        leftOut
    };
};

// The colour limits are taken from about this many voxels, and leave out this
// share of the values at either end: one bright voxel must not make the rest dark.
const LIMIT_SAMPLE = 200000;
const LIMIT_SHARE = 0.005;
// A logarithmic scale starts no lower than this share of its top.
const LOG_RANGE = 1e-4;

/** Numbers from 0 to 1 without a pattern, the same ones every time (mulberry32). */
const scattered = () => {
    let state = 41;
    return () => {
        state = (state + 0x6d2b79f5) | 0;
        let mixed = Math.imul(state ^ (state >>> 15), 1 | state);
        mixed = (mixed + Math.imul(mixed ^ (mixed >>> 7), 61 | mixed)) ^ mixed;
        return ((mixed ^ (mixed >>> 14)) >>> 0) / 4294967296;
    };
};

/** `value` with three digits, or as many as a scale `range` wide needs for its own three. */
const rounded = (value, range) => {
    const digits = Math.floor(Math.log10(Math.abs(value))) - Math.floor(Math.log10(range)) + 3;
    const short = Number(value.toPrecision(Math.min(17, Math.max(3, digits || 0))));
    return Number.isFinite(short) ? short : value;
};

/**
 * The colour limits a volume opens with, the same for every slice: `low`, `high`
 * for data and calculated together, `lowPositive` in place of `low` on a
 * logarithmic scale (null when nothing is positive), and `difference`, the size
 * of the largest difference on a scale centred on 0. All finite, low < high.
 * Taken from a scattered sample (every n-th voxel can miss whole planes of the
 * grid), without the voxels left out and the values too large to show; they
 * choose colours and enter no number.
 */
export const colourLimits = (volume, { exponential = false } = {}) => {
    const shown = exponential ? Math.exp : (value) => value;
    const fitted = volume.leftOut.reduce((count, out) => count + 1 - out, 0);
    const random = scattered();
    const values = [];
    const differences = [];
    for (let i = 0; i < volume.data.length; i += 1) {
        if (volume.leftOut[i] || (fitted > LIMIT_SAMPLE && random() * fitted >= LIMIT_SAMPLE)) continue;
        const data = shown(volume.data[i]);
        const calculated = shown(volume.fitted[i]);
        if (Number.isFinite(data)) values.push(data);
        if (Number.isFinite(calculated)) values.push(calculated);
        if (Number.isFinite(data - calculated)) differences.push(Math.abs(data - calculated));
    }
    const quantile = (sorted, share) => (sorted.length ? sorted[Math.round(share * (sorted.length - 1))] : 0);
    const sorted = Float64Array.from(values).sort();
    let [low, high] = [quantile(sorted, LIMIT_SHARE), quantile(sorted, 1 - LIMIT_SHARE)];
    // One value everywhere: from 0 to it.
    if (low === high) [low, high] = high ? [Math.min(low, 0), Math.max(high, 0)] : [0, 1];
    else [low, high] = [low, high].map((value) => rounded(value, high - low));
    const positive = sorted.filter((value) => value > 0);
    const least = Math.max(quantile(positive, LIMIT_SHARE), high * LOG_RANGE);
    const lowPositive = least < high ? rounded(least, high - least) : rounded(high * LOG_RANGE, high);
    const difference = quantile(Float64Array.from(differences).sort(), 1 - LIMIT_SHARE);
    return {
        low,
        high,
        lowPositive: positive.length && lowPositive > 0 ? lowPositive : null,
        difference: difference ? rounded(difference, difference) : 1
    };
};
