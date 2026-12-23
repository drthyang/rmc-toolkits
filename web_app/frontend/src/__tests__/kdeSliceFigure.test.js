// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// The names, ticks and colour-scale labels around the KDE map (kdeSliceFigure.js).

import { afterEach, describe, expect, it, vi } from 'vitest';
import {
    BAR_GAP, FIGURE_INSETS, axisRoom, axisTicks, captionHeight, captionLines, drawAxes, drawCaption, drawColorScale,
    planeAxis, scaleRoom, scaleTicks, scaleTitle
} from '../kdeSliceFigure';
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
        expect(u).toEqual({ name: 'u = [-0.316 0.949 0]', length: 1, shorter: ['u = [-0.32 0.95 0]', 'u'] });
    });

    it('never shortens a component to 0, nor a lattice direction to a letter', () => {
        // Two decimals would read [1 0 0], another direction.
        expect(planeAxis([0.999988, 0.0049, 0], 'u')).toEqual({ name: 'u = [1 0.005 0]', length: 1, shorter: ['u'] });
        // Its ticks count [13 -2 -3]; those of `u` would count unit lengths.
        expect(planeAxis(unit([13, -2, -3]), 'u').shorter).toBeUndefined();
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

// Every axis name inside the canvas and off every other label. The widths are
// those Chromium measures for Inter 500 at 11 px, so a name is as long here as
// on the page.
describe('axis names among the other labels', () => {
    const INTER = {
        0: 7.098, 1: 4.564, 2: 6.781, 3: 6.896, 4: 7.217, 5: 6.631, 6: 6.93, 7: 6.282, 8: 6.924, 9: 6.93,
        '=': 7.341, '[': 4.058, ']': 4.058, '(': 4.058, ')': 4.058, ' ': 2.931, '-': 5.089, '.': 3.337,
        f: 4.174, r: 4.254, t: 3.742, i: 2.77, l: 2.77, '₁': 3.11, '₀': 4.173,
    };
    const textWidth = (text, size) => [...text].reduce((sum, char) => sum + (INTER[char] ?? 6.8), 0) * (size / 11);

    // A canvas that keeps each text's centre, direction and size.
    const makeContext = () => {
        let state = { x: 0, y: 0, angle: 0, font: '', textAlign: 'left', textBaseline: 'alphabetic' };
        const stack = [];
        const texts = [];
        const size = () => Number(state.font.match(/([\d.]+)px/)[1]);
        const ctx = {
            save: () => stack.push({ ...state }),
            restore: () => { state = stack.pop(); },
            translate: (x, y) => { state.x += x; state.y += y; },
            rotate: (angle) => { state.angle += angle; },
            measureText: (text) => ({ width: textWidth(text, size()) }),
            fillText: (text, x, y) => {
                const width = textWidth(text, size());
                const along = x + { left: 0.5, center: 0, right: -0.5 }[state.textAlign] * width;
                const across = y + { top: 0.5, middle: 0, alphabetic: -0.36 }[state.textBaseline] * size();
                const [cos, sin] = [Math.cos(state.angle), Math.sin(state.angle)];
                texts.push({
                    text, width, height: size(), angle: state.angle,
                    x: state.x + along * cos - across * sin, y: state.y + along * sin + across * cos,
                });
            },
            texts,
        };
        ['font', 'textAlign', 'textBaseline'].forEach((key) => Object.defineProperty(ctx, key, {
            get: () => state[key], set: (value) => { state[key] = value; },
        }));
        ['beginPath', 'moveTo', 'lineTo', 'stroke', 'strokeRect', 'drawImage'].forEach((name) => { ctx[name] = () => {}; });
        return ctx;
    };
    afterEach(() => vi.unstubAllGlobals());

    const cellOf = ([a, b, c], [alpha, beta, gamma]) => {
        const [ca, cb, cg] = [alpha, beta, gamma].map((angle) => Math.cos((angle * Math.PI) / 180));
        const sg = Math.sqrt(1 - cg * cg);
        const cy = (ca - cb * cg) / sg;
        return [[a, 0, 0], [b * cg, b * sg, 0], [c * cb, c * cy, c * Math.sqrt(1 - cb * cb - cy * cy)]];
    };
    const dot = (p, q) => p.reduce((sum, value, i) => sum + value * q[i], 0);

    // The page's layout for a slice at `depth` (0..1) of the cell.
    const draw = (cell, hkl, width, height, depth = 0.5) => {
        const [vmin, vmax] = [-3, 1.5];
        vi.stubGlobal('document', {
            createElement: () => ({ getContext: () => ({ createImageData: () => ({ data: new Uint8ClampedArray(1024) }), putImageData: () => {} }) }),
        });
        const ctx = makeContext();
        const normal = unit(hkl);
        const { u, v } = freePlaneBasis(normal);
        const corners = [0, 1].flatMap((x) => [0, 1].flatMap((y) => [0, 1].map((z) => [x, y, z])));
        const depths = corners.map((corner) => dot(corner, normal));
        const level = Math.min(...depths) + depth * (Math.max(...depths) - Math.min(...depths));
        const section = corners.flatMap((p) => corners.flatMap((q) => {
            const [dp, dq] = [p, q].map((corner) => dot(corner, normal) - level);
            const isEdge = p.filter((value, i) => value !== q[i]).length === 1;
            return isEdge && dp <= 0 && dq > 0 ? [p.map((value, i) => value + ((q[i] - value) * dp) / (dp - dq))] : [];
        }));
        const [us, vs] = [u, v].map((axis) => section.map((point) => dot(point, axis)));
        const frame = [Math.min(...us), Math.max(...us), Math.min(...vs), Math.max(...vs)];
        const [U, V] = [u, v].map((axis) => [0, 1, 2].map((i) => axis.reduce((sum, value, k) => sum + value * cell[k][i], 0)));
        const uLength = Math.hypot(...U);
        const lean = dot(U, V) / uLength;
        const rise = Math.sqrt(dot(V, V) - lean * lean);
        const flat = (p, q) => [p * uLength + q * lean, q * rise];
        const box = [[0, 2], [1, 2], [0, 3], [1, 3]].map(([i, j]) => flat(frame[i], frame[j]));
        const [xs, ys] = [0, 1].map((k) => box.map((corner) => corner[k]));
        const [spanX, spanY] = [Math.max(...xs) - Math.min(...xs), Math.max(...ys) - Math.min(...ys)];
        const [uAxis, vAxis] = [planeAxis(u, 'u'), planeAxis(v, 'v')];
        ctx.font = '500 12px Inter';
        const caption = captionLines(ctx, ['1234 atoms in slab (fit 5678)', `(${hkl.join(' ')})=0.500`, 'd=0.080 (0.327 Å)', 'bw=0.03', 'kernel σ 0.12 × 0.34 Å'], width - 28);
        const top = Math.max(FIGURE_INSETS.top, captionHeight(caption, 1));
        const left = axisRoom(ctx, frame, vAxis, 1);
        const right = scaleRoom(ctx, vmin, vmax, 1);
        const zoom = Math.min((width - left - right) / spanX, (height - top - FIGURE_INSETS.bottom) / spanY);
        const map = (p, q) => {
            const [x, y] = flat(p, q);
            return {
                x: (width + left - right - spanX * zoom) / 2 + (x - Math.min(...xs)) * zoom,
                y: (height + top - FIGURE_INSETS.bottom - spanY * zoom) / 2 + (Math.max(...ys) - y) * zoom,
            };
        };
        const scale = drawColorScale(ctx, {
            x: Math.max(...[[0, 2], [1, 2], [0, 3], [1, 3]].map(([i, j]) => map(frame[i], frame[j]).x)) + BAR_GAP,
            top: map(frame[0], frame[3]).y, bottom: map(frame[0], frame[2]).y,
            height, lut: new Uint8Array(768), vmin, vmax, title: scaleTitle(true, true), s: 1,
        });
        const before = ctx.texts.length;
        drawAxes(ctx, { map, frame, uAxis, vAxis, top, width, height, scale, s: 1 });
        const names = ctx.texts.slice(before).filter(({ text }) => !/^-?[\d.]+$/.test(text));
        drawCaption(ctx, caption, { x: 14, s: 1 });
        return { names, texts: ctx.texts, axes: [uAxis, vAxis] };
    };

    // Points all over a name, asked one by one whether they lie outside the
    // canvas or on another text.
    const faults = ({ names, texts }, width, height) => names.flatMap((name) => {
        const [cos, sin] = [Math.cos(name.angle), Math.sin(name.angle)];
        const hit = new Set();
        for (let i = 0; i <= 60; i += 1) {
            for (let j = -1; j <= 1; j += 1) {
                const [along, across] = [(i / 60 - 0.5) * name.width, (j * name.height) / 2];
                const [x, y] = [name.x + along * cos - across * sin, name.y + along * sin + across * cos];
                if (x < 0 || x > width || y < 0 || y > height) hit.add('the edge');
                texts.filter((other) => other !== name).forEach((other) => {
                    const [c, s] = [Math.cos(other.angle), Math.sin(other.angle)];
                    const [dx, dy] = [x - other.x, y - other.y];
                    if (Math.abs(dx * c + dy * s) < other.width / 2 && Math.abs(dy * c - dx * s) < other.height / 2) hit.add(other.text);
                });
            }
        }
        return [...hit].map((other) => `${name.text} on ${other}`);
    });

    it('a long cell and a plane named by components, on the smallest canvas', () => {
        const drawn = draw(cellOf([1, 1, 20], [90, 90, 90]), [1, 1, 1.23], 320, 260);
        expect(faults(drawn, 320, 260)).toEqual([]);
        // Moved, not shortened: there is room for the whole direction.
        expect(drawn.names.map(({ text }) => text)).toEqual(['u = [0.846 -0.337 -0.414] (fractional)', 'v = [0 0.776 -0.631] (fractional)']);
    });

    it('a lattice direction loses only its unit, never its indices', () => {
        const drawn = draw(cellOf([1, 20, 1], [90, 90, 90]), [1, 1, 1], 320, 260, 0.06);
        expect(faults(drawn, 320, 260)).toEqual([]);
        expect(drawn.names.map(({ text }) => text)).toEqual(['[2 -1 -1]', '[0 1 -1] (fractional)']);
    });

    it.each([[320, 260], [360, 300], [560, 420], [900, 700]])('names of every cell and plane at %i x %i', (width, height) => {
        const wrong = [];
        [[1, 1, 1], [1, 1, 20], [20, 1, 1], [1, 20, 1], [1, 4, 9]].forEach((lengths) => {
            [[90, 90, 90], [90, 90, 120], [90, 120, 90], [70, 80, 65], [90, 90, 30], [90, 90, 150]].forEach((angles) => {
                [[1, 1, 0], [13, -7, 5], [1, 1, 1.23], [0.37, 1, 2.71], [-1.3, 0.7, 0.21]].forEach((hkl) => {
                    const drawn = draw(cellOf(lengths, angles), hkl, width, height);
                    faults(drawn, width, height).forEach((fault) => wrong.push(`${lengths} ${angles} (${hkl}): ${fault}`));
                    expect(drawn.names).toHaveLength(2);
                    drawn.names.forEach(({ text }, i) => {
                        const { name, shorter } = drawn.axes[i];
                        expect([name, ...(shorter ?? [])]).toContain(text.replace(' (fractional)', ''));
                    });
                });
            });
        });
        expect(wrong).toEqual([]);
    });
});
