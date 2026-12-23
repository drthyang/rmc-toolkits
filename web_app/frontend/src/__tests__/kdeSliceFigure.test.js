// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// The names, ticks and colour-scale labels around the KDE map (kdeSliceFigure.js).

import { describe, expect, it } from 'vitest';
import { axisTicks, captionLines, planeAxis, scaleTicks, scaleTitle } from '../kdeSliceFigure';
import { freePlaneBasis } from '../workers/slabSelection';

const unit = (vector) => vector.map((value) => value / Math.hypot(...vector));
const axesOf = (hkl) => {
    const { u, v } = freePlaneBasis(unit(hkl));
    return [planeAxis(u, 'u'), planeAxis(v, 'v')];
};

describe('planeAxis', () => {
    it('names the cell axes', () => {
        expect(planeAxis([1, 0, 0], 'u')).toEqual({ name: 'a', length: 1 });
        expect(planeAxis([0, 1, 0], 'u')).toEqual({ name: 'b', length: 1 });
        expect(planeAxis([0, 0, 1], 'v')).toEqual({ name: 'c', length: 1 });
        expect(planeAxis([0, 0, -1], 'v')).toEqual({ name: '[0 0 -1]', length: 1 });
    });

    it.each([
        [[1, 1, 0], '[1 -1 0]', '[0 0 -1]'],
        [[1, 0, 1], '[1 0 -1]', '[0 1 0]'],
        [[1, 1, 1], '[2 -1 -1]', '[0 1 -1]'],
        [[1, 2, 3], '[13 -2 -3]', '[0 3 -2]'],
        [[1, 0.5, 0], '[-1 2 0]', '[0 0 1]'], // near a: the frame starts from b
    ])('names the in-plane lattice directions of the custom plane %j', (hkl, uName, vName) => {
        const axes = axesOf(hkl);
        const spelled = (name) => ({ a: '[1 0 0]', b: '[0 1 0]', c: '[0 0 1]' })[name] ?? name;
        expect(axes.map(({ name }) => spelled(name))).toEqual([uName, vName]);
        // Each direction lies in the plane (h . direction = 0), whatever the
        // cell, and `length` turns the page's coordinate into counts of it.
        axes.forEach(({ name, length }) => {
            const direction = spelled(name).slice(1, -1).split(' ').map(Number);
            expect(direction.reduce((sum, value, i) => sum + value * hkl[i], 0)).toBeCloseTo(0, 12);
            expect(length).toBeCloseTo(Math.hypot(...direction), 12);
        });
    });

    it('invents no direction for a plane without a simple one', () => {
        const [u] = axesOf([1, 0.3333, 0]);
        expect(u).toEqual({ name: 'u = [-0.316 0.949 0]', length: 1 });
    });
});

describe('axis and colour-scale ticks', () => {
    it('puts round values inside the range', () => {
        expect(axisTicks(0, 1).map(({ label }) => label)).toEqual(['0.0', '0.2', '0.4', '0.6', '0.8', '1.0']);
        expect(axisTicks(-0.5, 0.5).map(({ label }) => label)).toEqual(['-0.4', '-0.2', '0.0', '0.2', '0.4']);
        expect(axisTicks(-0.18, 0.32).map(({ label }) => label)).toEqual(['-0.1', '0.0', '0.1', '0.2', '0.3']);
        expect(axisTicks(1, 1)).toEqual([]);
    });

    it('starts and ends at the map\'s own vmin and vmax', () => {
        const ticks = scaleTicks(-12, 2.0145718740364793);
        expect(ticks[0].value).toBe(-12);
        expect(ticks.at(-1).value).toBe(2.0145718740364793);
        expect(ticks.map(({ label }) => label)).toEqual(['-12.0', '-8.50', '-4.99', '-1.49', '2.01']);
    });

    it('tells the ends of a nearly flat map apart', () => {
        const labels = scaleTicks(1.23456, 1.23478).map(({ label }) => label);
        expect(new Set(labels).size).toBe(5);
    });

    it('writes thousands without an exponent', () => {
        expect(scaleTicks(0, 1240).map(({ label }) => label)).toEqual(['0', '310', '620', '930', '1240']);
    });

    it('says whether the density is logarithmic', () => {
        expect(scaleTitle(true)).toBe('log₁₀ density (per unit fractional area)');
        expect(scaleTitle(false)).toBe('density (per unit fractional area)');
        expect(scaleTitle(true, true)).toBe('log₁₀ density (per unit (u, v) area)');
    });
});

it('wraps the caption at the canvas width', () => {
    const ctx = { measureText: (text) => ({ width: text.length }) };
    expect(captionLines(ctx, ['status', 'aaaa', 'bbbb', 'cccc'], 12)).toEqual(['status', 'aaaa   bbbb', 'cccc']);
});
