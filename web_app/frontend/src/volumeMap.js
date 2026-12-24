// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// Volume Fit, the picture of one slice (pure). One function says which voxel a
// pixel of the picture belongs to; the drawing and the readout under the
// pointer both go through its result, so they cannot disagree. Each voxel is one
// parallelogram in one colour: nothing is interpolated or smoothed.

import { sampleColormap } from './colormaps.js';
import { volumePlanes } from './volumeSlice.js';

const radians = (degrees) => (degrees * Math.PI) / 180;

/** The lengths of a*, b*, c* in 1/Å, without the factor 2π. */
export const reciprocalLengths = ({ lengths, angles }) => {
    const cosines = angles.map((angle) => Math.cos(radians(angle)));
    const [a, b, c] = cosines;
    const root = Math.sqrt(1 - a * a - b * b - c * c + 2 * a * b * c);
    return lengths.map((length, i) => Math.sin(radians(angles[i])) / (length * root));
};

// An axis with one point has no width of its own: it is drawn this share as long as the other.
const SINGLE_SHARE = 0.1;

/**
 * Where a slice lies in the plane, in 1/Å with equal lengths both ways: the
 * first axis to the right, the second up at the true angle between the two
 * reciprocal axes. Each axis: `from` and `to`, its ends in r.l.u. with half a
 * step beyond the outer points, `unit`, the length of 1 r.l.u., `start` and
 * `step`, by which a value finds its index. An axis stored downwards is still
 * drawn upwards.
 */
export const sliceGeometry = (slice, cell) => {
    const units = reciprocalLengths(cell);
    const sides = [slice.x, slice.y].map(({ axis, values }, side) => ({
        axis, count: values.length, first: values[0], unit: units[volumePlanes[slice.plane][side]],
        step: values.length > 1 ? (values.at(-1) - values[0]) / (values.length - 1) : 0
    }));
    const length = ({ count, step, unit }) => count * Math.abs(step) * unit;
    const [x, y] = sides.map((side, i) => {
        const other = length(sides[1 - i]) || 1;
        const step = side.step || (SINGLE_SHARE * other) / side.unit;
        const start = side.first - step / 2;
        const end = start + side.count * step;
        return { ...side, step, start, from: Math.min(start, end), to: Math.max(start, end) };
    });
    const [cos, sin] = [Math.cos(radians(slice.angle)), Math.sin(radians(slice.angle))];
    const [wide, tall] = [(x.to - x.from) * x.unit, (y.to - y.from) * y.unit];
    const lean = tall * cos;
    return { x, y, cos, sin, left: Math.min(0, lean), width: wide + Math.abs(lean), height: tall * sin };
};

/** The point (h, k), in r.l.u. of the two axes, in a picture `width` pixels wide; y down. */
export const pointAt = (geometry, width, [across, up]) => {
    const { x, y, cos, sin, left, height } = geometry;
    const scale = width / geometry.width;
    const [a, b] = [(across - x.from) * x.unit, (up - y.from) * y.unit];
    return [(a + b * cos - left) * scale, (height - b * sin) * scale];
};

/**
 * For each pixel of a picture `width` × `height`, row by row: the pixel of the
 * slice it shows (ix + nx·iy), plus the size of the slice where the pixel lies
 * above the diagonal from the upper left to the lower right corner, or −1
 * outside the grid. The centre of the pixel decides.
 */
export const pixelMap = (geometry, width, height) => {
    const { x, y, cos, sin, left } = geometry;
    const count = x.count * y.count;
    const map = new Int32Array(width * height);
    const scale = geometry.width / width;
    for (let row = 0, pixel = 0; row < height; row += 1) {
        const b = geometry.height / sin - ((row + 0.5) * scale) / sin;
        const up = y.from + b / y.unit;
        const iy = Math.floor((up - y.start) / y.step);
        const fromBelow = (up - y.from) / (y.to - y.from);
        for (let column = 0; column < width; column += 1, pixel += 1) {
            const across = x.from + ((column + 0.5) * scale + left - b * cos) / x.unit;
            const ix = Math.floor((across - x.start) / x.step);
            if (ix < 0 || iy < 0 || ix >= x.count || iy >= y.count) map[pixel] = -1;
            else map[pixel] = ix + x.count * iy + ((across - x.from) / (x.to - x.from) + fromBelow > 1 ? count : 0);
        }
    }
    return map;
};

export const VALUE_MAP = 'viridis';
export const DIFFERENCE_MAP = 'seismic';
/** Colours that no scale has: for a voxel left out of the fit, and for a value too large to show. */
export const LEFT_OUT = [150, 150, 150];
export const TOO_LARGE = [255, 0, 255];

/**
 * Where a value lies on a colour scale, 0 to 1; what is outside the limits is
 * at the nearer end. `scale`: `{ low, high, log }` with low < high; two limits
 * too close to be told apart part the values into below and above.
 */
export const onScale = (value, { low, high, log }) => {
    // Halves, for the width of a scale can be more than a number holds.
    const [at, from, to] = log ? [Math.log(value > 0 ? value : 0), Math.log(low), Math.log(high)] : [value / 2, low / 2, high / 2];
    if (!(to > from)) return value < high ? 0 : 1;
    return Math.min(1, Math.max(0, (at - from) / (to - from)));
};

const colourOf = (value, leftOut, scale, colormap) => {
    if (leftOut) return LEFT_OUT;
    if (value === Infinity) return TOO_LARGE;
    return sampleColormap(colormap, onScale(value, scale));
};

/** What each view shows below and above the diagonal, by the names of the slice's arrays. */
export const VIEWS = {
    data: ['data', 'data'],
    split: ['data', 'calculated'],
    calculated: ['calculated', 'calculated'],
    difference: ['difference', 'difference']
};

/**
 * The colours of a slice, one 32-bit RGBA pixel per entry of `pixelMap`'s
 * numbering: the part below the diagonal first, then the part above. A voxel
 * left out of the fit is grey in every view, also where a value was calculated.
 */
export const sliceColours = (slice, view, scales) => {
    const count = slice.leftOut.length;
    const bytes = new Uint8ClampedArray(8 * count);
    const difference = view === 'difference';
    VIEWS[view].forEach((name, half) => {
        for (let i = 0; i < count; i += 1) {
            const colour = colourOf(slice[name][i], slice.leftOut[i], difference ? scales.difference : scales.values,
                difference ? DIFFERENCE_MAP : VALUE_MAP);
            bytes.set(colour, 4 * (half * count + i));
            bytes[4 * (half * count + i) + 3] = 255;
        }
    });
    return new Uint32Array(bytes.buffer);
};

/**
 * How many voxels of the slice are drawn as too large to show. In the split view
 * each side counts what it shows: the data below the diagonal, the fit above it,
 * and a voxel the diagonal cuts, both.
 */
export const tooLargeDrawn = (slice, view) => {
    const [nx, ny] = [slice.x.values.length, slice.y.values.length];
    const [lower, upper] = VIEWS[view].map((name) => slice[name]);
    // Counted from the lower left, where an axis stored downwards ends.
    const place = (values, i) => (values.at(-1) < values[0] ? values.length - 1 - i : i);
    let count = 0;
    for (let pixel = 0; pixel < slice.leftOut.length; pixel += 1) {
        if (slice.leftOut[pixel] || (lower[pixel] !== Infinity && upper[pixel] !== Infinity)) continue;
        const ix = place(slice.x.values, pixel % nx);
        const iy = place(slice.y.values, Math.floor(pixel / nx));
        const below = ix * ny + iy * nx < nx * ny;
        const above = (ix + 1) * ny + (iy + 1) * nx > nx * ny;
        if ((below && lower[pixel] === Infinity) || (above && upper[pixel] === Infinity)) count += 1;
    }
    return count;
};

/** The picture's pixels (RGBA bytes); clear outside the grid. */
export const paintSlice = (map, colours) => {
    const pixels = new Uint32Array(map.length);
    for (let i = 0; i < map.length; i += 1) if (map[i] >= 0) pixels[i] = colours[map[i]];
    return new Uint8ClampedArray(pixels.buffer);
};

/** The step between marks, 1, 2 or 5 times a power of ten, for at most `most` of them over `range`. */
export const markStep = (range, most) => {
    const rough = range / most;
    const power = 10 ** Math.floor(Math.log10(rough));
    return power * [1, 2, 5, 10].find((times) => times * power >= rough * (1 - 1e-9));
};

/** The multiples of `step` from `from` to `to`. */
export const marksBetween = (from, to, step) => {
    const first = Math.ceil(from / step - 1e-9);
    const last = Math.floor(to / step + 1e-9);
    return Array.from({ length: Math.max(0, last - first + 1) }, (_, i) => Number(((first + i) * step).toPrecision(12)));
};
