// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// Volume Fit's picture (volumeMap.js) and what it shows of a logarithmic run
// (volumeSlice.js), on an invented volume: another length and pattern along h,
// k and l, an oblique cell, one axis stored downwards.

import { describe, expect, it } from 'vitest';

import { COLORMAP_NAMES, getLut, sampleColormap } from '../colormaps.js';
import {
    LEFT_OUT, TOO_LARGE, marksBetween, markStep, onScale, paintSlice, pixelMap, pointAt, reciprocalLengths, sliceColours, sliceGeometry, tooLargeDrawn
} from '../volumeMap.js';
import { colourLimits, firstIndex, planesOf, sliceVolume } from '../volumeSlice.js';

const CELL = { lengths: [4, 5, 7], angles: [75, 100, 110] };
const SIZE = [6, 4, 3];
const grid = { size: SIZE, corner: [-1, 0.5, 2], step: [0.5, 0.25, -0.4], axes: ['h', 'k', 'l'], cell: CELL };

/** A volume from two functions of the three indices, as readVolumeFit gives it. */
const volumeOf = (measured, fittedTo, size = SIZE, more = {}) => {
    const count = size[0] * size[1] * size[2];
    const volume = {
        grid: { ...grid, size, ...more }, data: new Float64Array(count), fitted: new Float64Array(count), leftOut: new Uint8Array(count)
    };
    for (let i = 0; i < count; i += 1) {
        const at = [i % size[0], Math.floor(i / size[0]) % size[1], Math.floor(i / (size[0] * size[1]))];
        volume.data[i] = measured(...at);
        volume.fitted[i] = fittedTo(...at);
        volume.leftOut[i] = volume.data[i] === 0 ? 1 : 0;
    }
    return volume;
};
const measured = (h, k, l) => (h === 2 && k === 1 && l === 1 ? 0 : 1 + h + 10 * k + 100 * l);
const invented = () => volumeOf(measured, (h, k, l) => 1000 + h + 10 * k + 100 * l);

// The Cartesian reciprocal axes, written out here on their own: a* along b × c and so on.
const reciprocalAxes = ({ lengths: [a, b, c], angles }) => {
    const [ca, cb, cg] = angles.map((x) => Math.cos((x * Math.PI) / 180));
    const sg = Math.sin((angles[2] * Math.PI) / 180);
    const cy = (ca - cb * cg) / sg;
    const [A, B, C] = [[a, 0, 0], [b * cg, b * sg, 0], [c * cb, c * cy, c * Math.sqrt(1 - cb * cb - cy * cy)]];
    const cross = (u, v) => [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
    const volume = cross(B, C).reduce((sum, x, i) => sum + x * A[i], 0);
    return [cross(B, C), cross(C, A), cross(A, B)].map((v) => v.map((x) => x / volume));
};
const norm = (v) => Math.hypot(...v);

describe('the picture has the shape of the plane in reciprocal space', () => {
    it('knows the lengths of a*, b*, c*', () => {
        const known = reciprocalAxes(CELL).map(norm);
        reciprocalLengths(CELL).forEach((length, i) => expect(length).toBeCloseTo(known[i], 12));
    });

    it.each([['HK', [0, 1]], ['HL', [0, 2]], ['KL', [1, 2]]])('%s: distances in the picture are distances in 1/Å', (plane, [i, j]) => {
        const axes = reciprocalAxes(CELL);
        const geometry = sliceGeometry(sliceVolume(invented(), plane, 0), CELL);
        const width = 640;
        const scale = width / geometry.width;
        const from = [geometry.x.from, geometry.y.from];
        const [x0, y0] = pointAt(geometry, width, from);
        [[1, 0], [0, 1], [1, 1], [-0.3, 0.7]].forEach(([u, v]) => {
            const [x, y] = pointAt(geometry, width, [from[0] + u, from[1] + v]);
            const known = norm(axes[i].map((value, n) => u * value + v * axes[j][n]));
            expect(Math.hypot(x - x0, y - y0) / scale).toBeCloseTo(known, 10);
        });
        // The first axis to the right, the second upwards.
        expect(pointAt(geometry, width, [from[0] + 1, from[1]])[1]).toBeCloseTo(y0, 9);
        expect(pointAt(geometry, width, [from[0], from[1] + 1])[1]).toBeLessThan(y0);
    });
});

describe('pixelMap: which voxel a pixel shows', () => {
    it.each([['HK', 1], ['HL', 2], ['KL', 3]])('%s: the middle of every voxel is that voxel, below and above the diagonal', (plane, index) => {
        const slice = sliceVolume(invented(), plane, index);
        const geometry = sliceGeometry(slice, CELL);
        const width = 500;
        const height = Math.round((width * geometry.height) / geometry.width);
        const map = pixelMap(geometry, width, height);
        const [nx, ny] = [slice.x.values.length, slice.y.values.length];
        const ends = (values) => [Math.min(values[0], values.at(-1)), Math.max(values[0], values.at(-1))];
        const [[x0, x1], [y0, y1]] = [ends(slice.x.values), ends(slice.y.values)];
        const seen = { lower: 0, upper: 0 };
        slice.y.values.forEach((up, iy) => slice.x.values.forEach((across, ix) => {
            const [px, py] = pointAt(geometry, width, [across, up]);
            const shown = map[Math.floor(px) + width * Math.floor(py)];
            expect(shown % (nx * ny)).toBe(ix + nx * iy);
            // By the drawn position: right and up of the line from the upper left to the lower right corner.
            const place = (across - x0) / (x1 - x0) + (up - y0) / (y1 - y0);
            if (Math.abs(place - 1) < 0.05) return;
            expect(shown >= nx * ny).toBe(place > 1);
            seen[place > 1 ? 'upper' : 'lower'] += 1;
        }));
        expect(seen.lower).toBeGreaterThan(2);
        expect(seen.upper).toBeGreaterThan(2);
    });

    it('gives each voxel the same area, and nothing outside the grid', () => {
        const slice = sliceVolume(invented(), 'HK', 0);
        const geometry = sliceGeometry(slice, CELL);
        const [width, height] = [800, Math.round((800 * geometry.height) / geometry.width)];
        const map = pixelMap(geometry, width, height);
        const areas = new Array(24).fill(0);
        let outside = 0;
        map.forEach((value) => { if (value < 0) outside += 1; else areas[value % 24] += 1; });
        const mean = areas.reduce((sum, n) => sum + n, 0) / 24;
        areas.forEach((area) => expect(Math.abs(area / mean - 1)).toBeLessThan(0.02));
        expect(map[0] < 0 || map[width - 1] < 0).toBe(true); // an oblique plane leaves two corners empty
        const shear = Math.abs(geometry.cos / geometry.sin) * geometry.height;
        expect(outside / map.length).toBeCloseTo(shear / geometry.width, 2);
    });

    it('draws an axis stored downwards upwards', () => {
        const slice = sliceVolume(invented(), 'KL', 0); // l: 2, 1.6, 1.2
        const geometry = sliceGeometry(slice, CELL);
        const map = pixelMap(geometry, 300, Math.round((300 * geometry.height) / geometry.width));
        const bottom = map.slice(-300).filter((value) => value >= 0);
        expect(new Set(bottom.map((value) => Math.floor((value % 12) / 4)))).toEqual(new Set([2]));
    });

    it('draws a line as a strip', () => {
        const line = volumeOf((h, k) => 1 + k, () => 2, [1, 4, 1]);
        expect(planesOf(line.grid)).toEqual(['HK', 'KL']);
        const slice = sliceVolume(line, 'HK', 0);
        const geometry = sliceGeometry(slice, CELL);
        const map = pixelMap(geometry, 60, Math.round((60 * geometry.height) / geometry.width));
        expect(new Set(map)).toContain(3);
        expect(geometry.width / geometry.height).toBeLessThan(0.8);
    });
});

describe('the colours', () => {
    const scales = { values: { low: 0, high: 400, log: false }, difference: { low: -50, high: 50, log: false } };
    const rgb = (colours, i) => [...new Uint8Array(colours.buffer, 4 * i, 3)];

    it('are those of the data below and of the fit above the diagonal in the split view', () => {
        const slice = sliceVolume(volumeOf(measured, (h, k, l) => 2 * measured(h, k, l) + 1), 'HK', 1);
        const colours = sliceColours(slice, 'split', scales);
        const colour = (value) => sampleColormap('viridis', value / 400);
        for (let i = 0; i < 24; i += 1) {
            if (slice.leftOut[i]) continue;
            expect(rgb(colours, i)).toEqual(colour(slice.data[i]));
            expect(rgb(colours, 24 + i)).toEqual(colour(slice.calculated[i]));
        }
        expect(rgb(sliceColours(slice, 'data', scales), 24 + 5)).toEqual(colour(slice.data[5]));
        expect(rgb(sliceColours(slice, 'calculated', scales), 5)).toEqual(colour(slice.calculated[5]));
    });

    it('show a voxel left out in grey in every view, a colour of no scale; nor is the one for a value too large', () => {
        const slice = sliceVolume(invented(), 'HK', 1);
        const out = 2 + 6 * 1;
        expect(slice.leftOut[out]).toBe(1);
        ['data', 'split', 'calculated', 'difference'].forEach((view) => {
            const colours = sliceColours(slice, view, scales);
            expect(rgb(colours, out)).toEqual(LEFT_OUT);
            expect(rgb(colours, 24 + out)).toEqual(LEFT_OUT);
        });
        [LEFT_OUT, TOO_LARGE].forEach((own) => ['viridis', 'seismic'].forEach((name) => {
            expect(COLORMAP_NAMES).toContain(name);
            const lut = getLut(name);
            for (let i = 0; i < 256; i += 1) {
                expect(Math.hypot(...own.map((x, c) => x - lut[3 * i + c]))).toBeGreaterThan(30);
            }
        }));
    });

    it('are centred on 0 for the difference: data above the fit red, below blue', () => {
        const slice = sliceVolume(volumeOf(() => 10, (h) => 10 + [20, -20, 0, 80, -80, 1][h]), 'HK', 0);
        const [below, above, none, farBelow, farAbove] = [0, 1, 2, 3, 4].map((i) => rgb(sliceColours(slice, 'difference', scales), i));
        expect(above[0]).toBeGreaterThan(above[2] + 100);
        expect(below[2]).toBeGreaterThan(below[0] + 100);
        none.forEach((channel) => expect(channel).toBeGreaterThan(250));
        expect(farBelow).toEqual(sampleColormap('seismic', 0));
        expect(farAbove).toEqual(sampleColormap('seismic', 1));
    });

    it('have 0 in the middle of the difference scale, however wide it is', () => {
        [1e-300, 3.73, 1e154, 1e308, Number.MAX_VALUE].forEach((high) => {
            expect([-high, 0, high].map((value) => onScale(value, { low: -high, high, log: false }))).toEqual([0, 0.5, 1]);
            expect(onScale(high / 2, { low: -high, high, log: false })).toBeCloseTo(0.75, 12);
        });
    });

    it('follow the decades on a logarithmic scale; a value at or below 0 is at the low end', () => {
        const scale = { low: 0.01, high: 100, log: true };
        [[0.01, 0], [0.1, 0.25], [1, 0.5], [10, 0.75], [100, 1], [1e5, 1], [1e-5, 0], [0, 0], [-3, 0]]
            .forEach(([value, place]) => expect(onScale(value, scale)).toBeCloseTo(place, 12));
    });

    it('land in the picture where pixelMap says, and nowhere else', () => {
        const pixels = new Uint32Array(paintSlice(Int32Array.of(-1, 0, 3, 1), Uint32Array.of(7, 8, 9, 10)).buffer);
        expect([...pixels]).toEqual([0, 7, 10, 8]);
    });
});

describe('a logarithmic run shown as intensity', () => {
    // ln I: 0.5 h + 0.1 k; (1, 0) was left out, (2, 0) is ln 10^-300, (3, 0) and the fit at (4, 0) exp() cannot hold.
    const stored = (h, k) => (k ? 0.5 * h + 0.1 * k : [0.7, 0, Math.log(1e-300), 800, 2, 0.1][h]);
    const fitted = (h, k) => (k ? 0.4 * h : [0.6, 0, 1, 1, 900, 0.1][h]);
    const slice = () => sliceVolume(volumeOf(stored, fitted), 'HK', 0, { exponential: true });

    it('is exp() of the data and of the fit, and the difference of the two intensities', () => {
        const { data, calculated, difference } = slice();
        const i = 3 + 6 * 2;
        expect(data[i]).toBe(Math.exp(1.7));
        expect(calculated[i]).toBe(Math.exp(0.4 * 3));
        expect(difference[i]).toBeCloseTo(Math.exp(1.7) - Math.exp(1.2), 12);
    });

    it('never makes 1 of a voxel left out', () => {
        const { data, calculated, difference, leftOut } = slice();
        expect(leftOut[1]).toBe(1);
        expect(data[1]).toBeNaN();
        expect(difference[1]).toBeNaN();
        expect(calculated[1]).toBe(1); // the fit there is ln 1, a true value
    });

    it('shows an intensity of about 0 as the very small number it is', () => {
        expect(slice().data[2]).toBeGreaterThan(0);
        expect(slice().data[2]).toBeLessThan(1.1e-300);
    });

    it('marks a value that exp() cannot hold, on either side, never as the top colour', () => {
        const { data, calculated, difference } = slice();
        expect([data[3], difference[3], calculated[4], difference[4]]).toEqual([Infinity, Infinity, Infinity, Infinity]);
        const scales = { values: { low: 0, high: 10, log: false }, difference: { low: -1, high: 1, log: false } };
        const at = (view, i) => [...new Uint8Array(sliceColours(slice(), view, scales).buffer, 4 * i, 3)];
        expect(at('split', 3)).toEqual(TOO_LARGE);
        expect(at('split', 24 + 4)).toEqual(TOO_LARGE);
        expect(at('difference', 4)).toEqual(TOO_LARGE);
        expect(at('data', 4)).not.toEqual(TOO_LARGE);
    });

    it.each([['HK', 0], ['HL', 1], ['KL', 2]])('%s: counts the voxels too large that are drawn, each side of the split its own', (plane, index) => {
        // Both files hold some; l runs downwards.
        const large = (every) => (h, k, l) => ((h + 2 * k + 3 * l) % every ? 1 : 800);
        const cut = sliceVolume(volumeOf(large(4), large(5)), plane, index, { exponential: true });
        const geometry = sliceGeometry(cut, CELL);
        const map = pixelMap(geometry, 900, Math.round((900 * geometry.height) / geometry.width));
        const count = cut.leftOut.length;
        ['data', 'split', 'calculated', 'difference'].forEach((view) => {
            const colours = sliceColours(cut, view, { values: { low: 0, high: 5 }, difference: { low: -1, high: 1 } });
            const magenta = new Uint32Array(new Uint8Array([...TOO_LARGE, 255]).buffer)[0];
            const drawn = new Set([...new Set(map)].filter((value) => value >= 0 && colours[value] === magenta).map((value) => value % count));
            expect([view, tooLargeDrawn(cut, view)]).toEqual([view, drawn.size]);
        });
    });

    it('has colour limits that follow the intensities, not the left-out, the too large or the smallest one', () => {
        const limits = colourLimits(volumeOf(stored, fitted), { exponential: true });
        expect(limits.high).toBeLessThan(Math.exp(3.1));
        expect(limits.high).toBeGreaterThan(5);
        expect(limits.lowPositive).toBeGreaterThanOrEqual(0.99e-4 * limits.high);
        expect(limits.difference).toBeLessThan(20);
    });
});

describe('colour limits and the plane to open', () => {
    it('one bright voxel does not set the top of the scale', () => {
        const volume = volumeOf((h, k) => 1 + ((h + k) % 7), () => 3, [20, 20, 20]);
        volume.data[4321] = 1e9;
        const limits = colourLimits(volume);
        expect([limits.low, limits.high, limits.difference]).toEqual([1, 7, 4]);
    });

    // A pattern along one axis alone: its limits over all voxels follow from the values along that axis.
    it.each([
        [[100, 100, 100]], [[60, 60, 60]], [[90, 90, 90]], [[120, 40, 60]], [[50, 120, 60]], [[70, 60, 100]]
    ])('are those of all voxels for %j points, whatever the pattern along h, k or l', (size) => {
        [[0, 0.2, 1], [0, 1 / 3, 1], [0, 0.1, 0.5], [1, 0.2, 1], [1, 0.05, 0.5], [2, 0.1, 1]].forEach(([axis, step, period]) => {
            const along = Array.from({ length: size[axis] }, (_, i) => {
                const place = (i * step) / period;
                return 1 + 23 * Math.exp(-(((place - Math.floor(place) - 0.5) / 0.2) ** 2));
            });
            const all = along.flatMap((value) => [value, 0.5]).sort((a, b) => a - b); // the fit is 0.5 everywhere
            const top = all[Math.round(0.995 * (all.length - 1))];
            const limits = colourLimits(volumeOf((...at) => along[at[axis]], () => 0.5, size));
            expect([axis, step, period, limits.low, limits.high]).toEqual([axis, step, period, 0.5, Number(top.toPrecision(3))]);
        });
    });

    it('are the same every time, and found where nearly all voxels are left out', () => {
        // Scattered values with a long tail: another sample would give other limits.
        const uneven = volumeOf((h, k, l) => Math.tan(1.57 * ((Math.sin(12.9898 * h + 78.233 * k + 37.719 * l) * 43758.5453) % 1)), () => 1, [80, 80, 80]);
        expect(colourLimits(uneven)).toEqual(colourLimits(uneven));
        const few = () => volumeOf((h, k, l) => (h === 7 && k % 9 === 0 && l % 9 === 0 ? 3 + l / 10 : 0), () => 3, [80, 80, 80]);
        expect(colourLimits(few())).toEqual(colourLimits(few()));
        expect(colourLimits(few())).toMatchObject({ low: 3, high: 10.2 });
    });

    it('do not look at a voxel left out, though something was calculated there', () => {
        const volume = volumeOf((h) => (h % 4 ? 1 + h : 0), (h) => (h % 4 ? 2 : 1e6), [20, 20, 20]);
        expect(colourLimits(volume)).toMatchObject({ low: 2, high: 20 });
        const large = volumeOf((h) => (h % 4 ? 1 + h : 0), (h) => (h % 4 ? 2 : 1e6), [80, 60, 60]);
        expect(colourLimits(large)).toMatchObject({ low: 2, high: 80 });
    });

    it('are not widened by the rounding, and stay finite', () => {
        const over = (low, high) => colourLimits(volumeOf((h) => low + ((high - low) * h) / 19, () => low, [20, 20, 20]));
        expect(over(100000, 100100)).toMatchObject({ low: 100000, high: 100100, lowPositive: 100000 });
        [[123456, 123500], [-100100, -100000], [1, 1 + 1e-9], [1e-300, 3e-300], [5e153, 5.0001e153]].forEach(([low, high]) => {
            const found = over(low, high);
            expect(found.low).toBeLessThan(found.high);
            expect(Math.abs(found.low - low) + Math.abs(found.high - high)).toBeLessThan(0.02 * (high - low));
        });
        [[709.7827, 709.7827], [709.7, 709.7827], [-745, 709.7827], [-745, -745], [-900, -900]].forEach(([data, fit]) => {
            const found = colourLimits(volumeOf(() => data, () => fit), { exponential: true });
            Object.values(found).filter((value) => value !== null).forEach((value) => expect(Number.isFinite(value)).toBe(true));
            expect(found.low).toBeLessThan(found.high);
            expect(found.difference).toBeGreaterThan(0);
            if (found.lowPositive !== null) expect(found.lowPositive).toBeLessThan(found.high);
        });
    });

    it('are a range also where all values are the same, or none is positive', () => {
        expect(colourLimits(volumeOf(() => 5, () => 5))).toEqual({ low: 0, high: 5, lowPositive: 0.0005, difference: 1 });
        expect(colourLimits(volumeOf(() => -5, () => -5))).toMatchObject({ low: -5, high: 0 });
        expect(colourLimits(volumeOf(() => -5, () => -5)).lowPositive).toBeNull();
    });

    it('have low < high on both scales, also for values that nearly all agree', () => {
        const cases = [
            [(h) => (h % 10 ? -1 : 5), () => -1], // the only positive value is the top one
            [() => 5, () => 5], [() => 1e-320, () => 1e-320], [(h) => (h ? 1e-9 : 1), () => 1e-9], [() => -5, () => 2]
        ];
        for (let positive = 1; positive < 90; positive += 1) cases.push([(h, k, l) => (h + 20 * k + 400 * l < positive ? 1 + h : -3), () => -3]);
        cases.forEach(([data, fit], i) => {
            const { low, high, lowPositive } = colourLimits(volumeOf(data, fit, [20, 20, 20]));
            expect([i, low < high]).toEqual([i, true]);
            if (lowPositive !== null) expect([i, lowPositive > 0 && lowPositive < high]).toEqual([i, true]);
        });
    });

    it('give every value a place even where the two limits cannot be told apart', () => {
        [{ low: 1e10, high: 1e10 + 1e-5, log: true }, { low: 5, high: 5, log: false }].forEach((scale) => {
            expect([0, scale.low - 1, scale.high, 1e12].map((value) => onScale(value, scale))).toEqual([0, 0, 1, 1]);
        });
    });

    it('opens at 0 where the grid holds it, else at the nearest end', () => {
        const at = (corner, step, size = [9, 9, 9]) => firstIndex({ size, corner: [0, 0, corner], step: [1, 1, step] }, 'HK');
        expect([at(-2, 0.5), at(2, -0.5), at(1, 0.5), at(-9, 0.5), at(3, 0, [9, 9, 1])]).toEqual([4, 4, 0, 8, 0]);
    });

    it('offers only the plane a plane file holds', () => {
        expect(planesOf({ size: [7, 1, 4] })).toEqual(['HL']);
        expect(planesOf({ size: [7, 5, 4] })).toEqual(['HK', 'HL', 'KL']);
    });
});

it('puts marks at round values', () => {
    expect([markStep(8, 10), markStep(0.3, 6), markStep(161, 8), markStep(1, 5)].map((x) => Number(x.toPrecision(6)))).toEqual([1, 0.05, 50, 0.2]);
    expect(marksBetween(-1.25, 1.25, 1)).toEqual([-1, 0, 1]);
    expect(marksBetween(0.1, 0.65, 0.2)).toEqual([0.2, 0.4, 0.6]);
});
