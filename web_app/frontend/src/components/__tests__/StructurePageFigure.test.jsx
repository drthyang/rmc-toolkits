// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang
/* @vitest-environment jsdom */

// The KDE Slice card: what it draws around the map, and that a map or a "No
// atoms in this slab" is only ever shown for the settings it was computed for.
// The KDE worker is a stand-in the test answers by hand.

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import React, { act } from 'react';
import { createRoot } from 'react-dom/client';

vi.mock('three', async (original) => ({
    ...(await original()),
    WebGLRenderer: class {
        domElement = document.createElement('div');
        setPixelRatio() {} setSize() {} render() {} dispose() {} forceContextLoss() {}
    },
}));
vi.mock('three/examples/jsm/controls/OrbitControls.js', async () => {
    const { Vector3 } = await import('three');
    return { OrbitControls: class { target = new Vector3(); update() {} dispose() {} addEventListener() {} } };
});
vi.mock('../ModelSummary', () => ({ default: () => null }));
vi.mock('../AppFooter', () => ({ default: () => null }));
vi.mock('../../figureExport', async (original) => ({
    ...(await original()), canvasToPngBlob: vi.fn(async () => 'png'), downloadBlob: vi.fn(),
}));

vi.mock('axios', () => ({ default: { get: vi.fn(), isCancel: (error) => error?.code === 'ERR_CANCELED' } }));

const { default: axios } = await import('axios');
const { IssueScope, IssueStoreProvider } = await import('../../ui/Issues');
const { default: StructurePage } = await import('../StructurePage');
const { downloadBlob } = await import('../../figureExport');
const { getLut } = await import('../../colormaps');

// Every 2D context records what is drawn on its canvas since its last clear.
const recorders = new WeakMap();
const makeContext = (canvas) => {
    let shift = null;
    let angle = 0;
    const stack = [];
    const drawn = { texts: [], images: [], lines: [], pixels: null };
    let clipped = false;
    const ctx = {
        canvas, drawn, globalAlpha: 1, textAlign: 'left',
        clearRect: () => { drawn.texts = []; drawn.images = []; drawn.lines = []; },
        fillText: (text, x, y) => drawn.texts.push({ text, x: shift ? shift.x : x, y: shift ? shift.y : y, align: ctx.textAlign, angle }),
        measureText: (text) => ({ width: text.length * 6 }),
        clip: () => { clipped = true; },
        lineTo: (x, y) => { drawn.lines.push({ x, y, clipped }); },
        rotate: (by) => { angle = by; },
        translate: (x, y) => { shift = { x, y }; },
        save: () => { stack.push([shift, ctx.globalAlpha, ctx.textAlign, clipped, angle]); },
        restore: () => { [shift, ctx.globalAlpha, ctx.textAlign, clipped, angle] = stack.pop(); },
        transform: (...matrix) => { drawn.map = matrix; },
        drawImage: (image) => drawn.images.push({ image, alpha: ctx.globalAlpha }),
        createImageData: (width, height) => ({ data: new Uint8ClampedArray(width * height * 4) }),
        putImageData: (image) => { drawn.pixels = image.data; },
    };
    ['fillRect', 'strokeRect', 'beginPath', 'moveTo', 'closePath', 'stroke', 'fill',
        'setTransform', 'strokeText'].forEach((name) => { ctx[name] ??= () => {}; });
    return ctx;
};

const workers = [];
class FakeWorker {
    constructor(url) { this.url = String(url); this.posted = []; workers.push(this); }
    postMessage(message) { this.posted.push(message); }
    terminate() {}
}

// An invented box: two sites of A and B, 2 x 2 x 2 cells, monoclinic-like gamma.
const lattice = (gamma) => {
    const angle = (gamma * Math.PI) / 180;
    return [[12, 0, 0], [10 * Math.cos(angle), 10 * Math.sin(angle), 0], [0, 0, 16]];
};
const makeRun = (gamma = 90, latticeVectors = lattice(gamma)) => ({
    runId: `run-${gamma}`,
    structure: {
        source: 'run/box.rmc6f',
        points: [0.1, 0.12, 0.6].flatMap((z, i) => [
            { x: 0.2 + i / 50, y: 0.3, z, element: 'A' }, { x: 0.7, y: 0.6 + i / 50, z, element: 'B' },
        ]),
        elements: ['A', 'B'], elementCounts: { A: 3, B: 3 }, latticeVectors, supercell: [2, 2, 2],
    },
});

let container;
let root;
const kdeWorker = () => workers.findLast(({ url }) => url.includes('localKdeWorker'));
const card = (id) => container.querySelector(`[data-copilot-card="${id}"]`);
const drawnOn = (id) => recorders.get(card(id).querySelector('canvas')).drawn;
const texts = () => drawnOn('kde-slice').texts.map(({ text }) => text);
const said = (part) => texts().some((text) => text.includes(part));

const answerTo = (request, extra = {}) => {
    const project = (corner, axis) => corner.reduce((sum, value, i) => sum + value * axis[i], 0);
    const corners = [0, 1].flatMap((x) => [0, 1].flatMap((y) => [0, 1].map((z) => [x, y, z])));
    const us = corners.map((corner) => project(corner, request.uVector));
    const vs = corners.map((corner) => project(corner, request.vVector));
    return {
        density: [[-3, -1], [0, 1.5]], grid: 2, vmin: -3, vmax: 1.5, contours: [], warnings: [], message: null, messageCode: null,
        extent: [Math.min(...us), Math.max(...us), Math.min(...vs), Math.max(...vs)], planePolygon: [],
        uVector: request.uVector, vVector: request.vVector, center: request.zCenter, thickness: request.thickness,
        bw: request.bandwidth, log: request.logScale, slabCount: 4, fitCount: 9, kernel: null, ...extra,
    };
};
const EMPTY = { density: [[-12, -12], [-12, -12]], vmin: -12, vmax: -12, slabCount: 0, fitCount: 0, messageCode: 'empty', message: 'No atoms in this slab.' };

const wait = (ms) => act(() => { vi.advanceTimersByTime(ms); });
const reply = (request, extra) => act(() => {
    kdeWorker().onmessage({ data: { id: request.id, result: answerTo(request, extra) } });
});
const latest = () => kdeWorker().posted.at(-1);
const answerLatest = (extra) => { wait(100); reply(latest(), extra); };
const slide = (label, value) => act(() => {
    const input = [...container.querySelectorAll('label')].find((node) => node.textContent.startsWith(label)).querySelector('input, select');
    const prototype = input.tagName === 'SELECT' ? HTMLSelectElement.prototype : HTMLInputElement.prototype;
    Object.getOwnPropertyDescriptor(prototype, 'value').set.call(input, String(value));
    input.dispatchEvent(new Event(input.tagName === 'SELECT' ? 'change' : 'input', { bubbles: true }));
});
const press = (node) => act(() => { node.dispatchEvent(new MouseEvent('click', { bubbles: true })); });
const chooseNormal = (label) => {
    press(container.querySelector('.ui-dropdown__button'));
    press([...container.querySelectorAll('[role=option]')].find((node) => node.textContent === label));
};
const inScope = (page) => (
    <IssueStoreProvider><IssueScope page="structure">{page}</IssueScope></IssueStoreProvider>
);
const mount = (run) => act(() => {
    root.render(inScope(<StructurePage localRun={run} theme="light" />));
 });

beforeEach(() => {
    globalThis.IS_REACT_ACT_ENVIRONMENT = true;
    vi.useFakeTimers();
    workers.length = 0;
    document.documentElement.style.fontSize = '15px'; // uiScale() = 1
    vi.stubGlobal('Worker', FakeWorker);
    vi.stubGlobal('ResizeObserver', class { observe() {} disconnect() {} });
    vi.spyOn(HTMLCanvasElement.prototype, 'getContext').mockImplementation(function context() {
        if (!recorders.has(this)) recorders.set(this, makeContext(this));
        return recorders.get(this);
    });
    downloadBlob.mockClear();
    container = document.createElement('div');
    document.body.appendChild(container);
    root = createRoot(container);
});
afterEach(() => {
    act(() => root.unmount());
    container.remove();
    vi.useRealTimers();
    vi.restoreAllMocks();
    vi.unstubAllGlobals();
    vi.unstubAllEnvs();
});

describe('a map belongs to the settings it was computed for', () => {
    it('says "No atoms" only for the slab on screen', () => {
        mount(makeRun());
        expect(said('No atoms')).toBe(false);
        expect(said('Computing KDE…')).toBe(true);
        slide('Slice', 0.4);
        answerLatest(EMPTY);
        expect(said('No atoms in this slab')).toBe(true);

        // From the first redraw, before the debounce has even sent the request.
        slide('Slice', 0.6);
        expect(said('No atoms')).toBe(false);
        expect(said('previous map shown')).toBe(false);
        expect(said('Computing KDE…')).toBe(true);
        wait(100);
        expect(said('No atoms')).toBe(false);
        reply(latest());
        expect(said('Computing')).toBe(false);
        expect(said('4 atoms in slab (fit 9)')).toBe(true);
    });

    it('keeps the previous map under its own numbers, faint and marked, while a slider moves', () => {
        mount(makeRun());
        slide('Slice', 0.1);
        answerLatest();
        slide('Slice', 0.6);
        expect(said('previous map shown')).toBe(true);
        expect(said('c=0.100')).toBe(true);
        expect(said('c=0.600')).toBe(false);
        expect(said('atoms in slab')).toBe(false);
        expect(drawnOn('kde-slice').images.every(({ alpha }) => alpha < 1)).toBe(true);
        answerLatest();
        expect(said('previous map shown')).toBe(false);
        expect(said('c=0.600')).toBe(true);
        expect(drawnOn('kde-slice').images.map(({ alpha }) => alpha)).toEqual([1, 1]);
    });

    it('never puts an old map under another plane or element', () => {
        mount(makeRun());
        answerLatest();
        chooseNormal('a');
        expect(drawnOn('kde-slice').images).toEqual([]);
        expect(said('Computing KDE…')).toBe(true);
        expect(texts().some((text) => /^[abc]=/.test(text))).toBe(false);
        answerLatest();
        slide('Element', 'A');
        expect(drawnOn('kde-slice').images).toEqual([]);
        expect(said('Computing KDE…')).toBe(true);
    });

    it('is not fooled by quick changes: a late answer stays marked as old', () => {
        mount(makeRun());
        slide('Slice', 0.1);
        wait(100);
        const first = latest();
        slide('Slice', 0.4);
        reply(first); // within the debounce of the second request
        expect(said('previous map shown')).toBe(true);
        expect(said('c=0.100')).toBe(true);
        wait(100);
        const second = latest();
        slide('Slice', 0.6);
        wait(100);
        reply(second, EMPTY); // superseded: dropped
        expect(said('No atoms')).toBe(false);
        reply(latest());
        expect(said('c=0.600')).toBe(true);
        expect(said('previous map shown')).toBe(false);
    });

    it('saves no picture under the name of a slice that is not drawn yet', async () => {
        mount(makeRun());
        answerLatest();
        const save = async () => {
            press(card('kde-slice').querySelector('.ui-save__trigger'));
            await act(async () => { press([...card('kde-slice').querySelectorAll('[role=menuitem]')][0]); });
        };
        slide('Slice', 0.6);
        await save();
        expect(downloadBlob).not.toHaveBeenCalled();
        expect(container.textContent).toContain('still being computed');
        answerLatest();
        await save();
        expect(downloadBlob).toHaveBeenCalledTimes(1);
    });

    it('holds for the server\'s answers too', async () => {
        vi.stubEnv('VITE_STATIC_MODE', 'false');
        const asked = [];
        axios.get.mockImplementation((url, { params, signal }) => (url.endsWith('/api/structure')
            ? Promise.resolve({ data: makeRun().structure })
            : new Promise((resolve, reject) => {
                asked.push({ params, resolve });
                signal.addEventListener('abort', () => reject(Object.assign(new Error('canceled'), { code: 'ERR_CANCELED' })));
            })));
        const settle = (ms) => act(async () => { await vi.advanceTimersByTimeAsync(ms); });
        const answer = (extra) => act(async () => {
            const { params, resolve } = asked.at(-1);
            resolve({ data: answerTo({
                uVector: [1, 0, 0], vVector: [0, 1, 0], zCenter: params.z, thickness: params.dz, bandwidth: params.bw, logScale: params.log,
            }, extra) });
        });
        await act(async () => { root.render(<StructurePage directory="run" theme="light" />); });
        slide('Slice', 0.4);
        await settle(200);
        await answer(EMPTY);
        expect(said('No atoms in this slab')).toBe(true);
        slide('Slice', 0.1);
        expect(said('No atoms')).toBe(false);
        await settle(200);
        slide('Slice', 0.6); // aborts the request for 0.1
        await settle(200);
        expect(said('Computing KDE…')).toBe(true);
        await answer();
        expect(said('c=0.600')).toBe(true);
        slide('Slice', 0.1);
        await settle(200);
        expect(said('previous map shown')).toBe(true);
        expect(said('c=0.600')).toBe(true);
    });

    it('waits for the structure of the folder on screen, and keeps no other folder\'s map', async () => {
        vi.stubEnv('VITE_STATIC_MODE', 'false');
        const slow = {};
        const maps = [];
        let structures = 0;
        axios.get.mockImplementation((url, { params }) => new Promise((resolve) => {
            if (!url.endsWith('/api/structure')) {
                maps.push(params);
                resolve({ data: answerTo({
                    uVector: [1, 0, 0], vVector: [0, 1, 0], zCenter: params.z, thickness: params.dz, bandwidth: params.bw, logScale: params.log,
                }) });
                return;
            }
            const answer = () => { structures += 1; resolve({ data: makeRun(params.dir === 'new' ? 60 : 90).structure }); };
            if (structures === 0) answer();
            else slow.answer = answer;
        }));
        const settle = (ms) => act(async () => { await vi.advanceTimersByTimeAsync(ms); });
        const show = (directory, epoch = 0) => act(async () => {
            root.render(<StructurePage directory={directory} dataEpoch={epoch} theme="light" />);
        });
        await show('old');
        await settle(400);
        expect(said('4 atoms in slab')).toBe(true);

        await show('new');
        await settle(1000);
        expect(maps.every(({ dir }) => dir === 'old')).toBe(true);
        expect(drawnOn('kde-slice').images).toEqual([]);
        expect(said('Computing KDE…')).toBe(true);
        await act(async () => { slow.answer(); });
        await settle(400);
        expect(maps.at(-1).dir).toBe('new');
        expect(said('4 atoms in slab')).toBe(true);

        // Live Data: the same folder with a new configuration. No Save while it
        // is read: the map may already be of the new file, on the old cell.
        await show('new', 1);
        expect(said('4 atoms in slab')).toBe(true);
        press(card('kde-slice').querySelector('.ui-save__trigger'));
        await act(async () => { press(card('kde-slice').querySelector('[role=menuitem]')); });
        expect(downloadBlob).not.toHaveBeenCalled();
        await act(async () => { slow.answer(); });
        expect(drawnOn('kde-slice').images).toEqual([]);
        expect(said('Computing KDE…')).toBe(true);
    });

    it('does not promise a new slice when changing element on a previous read', async () => {
        vi.stubEnv('VITE_STATIC_MODE', 'false');
        const { structure } = makeRun();
        axios.get.mockClear().mockResolvedValueOnce({ data: structure }).mockResolvedValueOnce({
            data: { ...structure, parseReport: { parsedAtoms: 3, declaredAtoms: 6 } }
        });
        const show = (epoch) => act(async () => {
            root.render(<StructurePage directory="run" dataEpoch={epoch} theme="light" />);
        });
        await show(0);
        await show(1);
        slide('Element', 'B');
        await act(async () => { await vi.advanceTimersByTimeAsync(400); });
        expect(axios.get).toHaveBeenCalledTimes(2);
        expect(said('Computing')).toBe(false);
        expect(said('No density drawn for this slab')).toBe(true);
        expect(card('kde-slice').querySelector('.ui-save__trigger').disabled).toBe(true);
    });

    it('leaves a failed browser worker behind when a server folder opens', async () => {
        vi.stubEnv('VITE_STATIC_MODE', 'false');
        axios.get.mockImplementation((url) => (url.endsWith('/api/structure')
            ? Promise.resolve({ data: makeRun().structure }) : new Promise(() => {})));
        mount(makeRun());
        wait(100);
        act(() => { kdeWorker().onerror({}); });
        expect(container.textContent).toContain('Browser KDE worker failed');
        await act(async () => { root.render(inScope(<StructurePage directory="run" theme="light" />)); });
        await act(async () => { await vi.advanceTimersByTimeAsync(400); });
        expect(container.textContent).not.toContain('Browser KDE worker failed');
        expect(said('Computing KDE…')).toBe(true);
    });

    it('lists a server failure and ends the wait', async () => {
        vi.stubEnv('VITE_STATIC_MODE', 'false');
        axios.get.mockImplementation((url) => (url.endsWith('/api/structure')
            ? Promise.resolve({ data: makeRun().structure })
            : Promise.reject(Object.assign(new Error('500'), { response: { data: { error: 'the engine broke' } } }))));
        await act(async () => { root.render(inScope(<StructurePage directory="run" theme="light" />)); });
        await act(async () => { await vi.advanceTimersByTimeAsync(400); });
        expect(container.textContent).toContain('the engine broke');
        expect(said('Computing')).toBe(false);
        expect(said('No atoms')).toBe(false);
    });

    it.each([['before the first request', 20], ['after it', 100]])(
        'a worker that fails %s says so, and the next change tries a new one', async (_, delay) => {
            mount(makeRun());
            wait(delay);
            const fail = () => act(() => { kdeWorker().onerror({}); });
            fail();
            expect(container.textContent).toContain('Browser KDE worker failed');
            expect(said('Computing')).toBe(false);
            wait(1000); // the request that was still waiting gets its own try
            if (latest()) fail();
            const tried = workers.length;
            wait(5000);
            expect(workers).toHaveLength(tried); // and no loop
            expect(container.textContent).toContain('Browser KDE worker failed');
            expect(said('Computing')).toBe(false);
            press(card('kde-slice').querySelector('.ui-save__trigger'));
            await act(async () => { press(card('kde-slice').querySelector('[role=menuitem]')); });
            expect(container.textContent).toContain('No map to save: Browser KDE worker failed');

            slide('Slice', 0.6);
            answerLatest();
            expect(said('c=0.600')).toBe(true);
            expect(said('4 atoms in slab')).toBe(true);
            expect(card('kde-slice').querySelector('.ui-save')).toBeTruthy();
        }
    );

    it('asks the engine for exactly what it asked before', () => {
        mount(makeRun());
        slide('Slice', 0.6);
        wait(100);
        const { points, ...request } = latest();
        expect(points).toHaveLength(6);
        expect(request).toEqual({
            id: request.id, normal: [0, 0, 1], uVector: [1, 0, 0], vVector: [0, 1, 0], range: [0, 1],
            zCenter: 0.6, thickness: 0.08, bandwidth: 0.03, gridSize: 120, logScale: true,
        });
    });
});

describe('axes, colour scale and caption', () => {
    it.each([['a', 'b', 'c'], ['b', 'a', 'c'], ['c', 'a', 'b'], ['Plane (hkl)', '[1 -1 0]', '[0 0 -1]']])(
        'normal %s: the axes are %s and %s, in fractions', (normal, u, v) => {
            mount(makeRun());
            if (normal !== 'c') chooseNormal(normal);
            answerLatest();
            expect(texts().filter((text) => text.endsWith('(fractional)'))).toEqual([`${u} (fractional)`, `${v} (fractional)`]);
        }
    );

    it('labels the scale with the drawn map\'s own range, colours and scaling', () => {
        mount(makeRun());
        answerLatest();
        expect(texts()).toEqual(expect.arrayContaining(['-3.00', '1.50', 'log₁₀ density (per unit fractional area)']));
        const [map, bar] = drawnOn('kde-slice').images.map(({ image }) => recorders.get(image).drawn.pixels);
        const lut = getLut('viridis');
        expect([...map.slice(0, 3)]).toEqual([...lut.slice(0, 3)]); // vmin node
        expect([...map.slice(12, 15)]).toEqual([...lut.slice(-3)]); // vmax node
        expect([...bar.slice(0, 3)]).toEqual([...lut.slice(-3)]); // top of the bar
        expect([...bar.slice(-4, -1)]).toEqual([...lut.slice(0, 3)]); // bottom

        // The log switch: the old map keeps its own title until the new one lands.
        press([...container.querySelectorAll('label')].find((node) => node.textContent.includes('Log scale')).querySelector('input'));
        expect(said('log₁₀')).toBe(true);
        answerLatest({ vmin: 0, vmax: 31.4 });
        expect(said('log₁₀')).toBe(false);
        expect(texts()).toEqual(expect.arrayContaining(['0', '31.4', 'density (per unit fractional area)']));
        slide('Bandwidth', 0.1);
        answerLatest({ vmin: 0, vmax: 7.25 });
        expect(said('31.4')).toBe(false);
        expect(said('7.25')).toBe(true);
    });

    it('puts the scale\'s labels at their own heights: vmin at the bottom', () => {
        mount(makeRun());
        answerLatest();
        const { map: [, , , vy, , y0], texts: all } = drawnOn('kde-slice');
        const at = (label) => all.find(({ text }) => text === label).y;
        expect(at('-3.00')).toBeCloseTo(y0, 6);
        expect(at('1.50')).toBeCloseTo(y0 + vy, 6);
        expect(at('-0.750')).toBeCloseTo(y0 + vy / 2, 6);
    });

    it.each([[-0.505, 0.42], [0, 1240], [0, 123456], [1.23456, 1.23478]])(
        'keeps the unit on the canvas beside wide labels (%f to %f)', (vmin, vmax) => {
            mount(makeRun());
            answerLatest({ vmin, vmax });
            const all = drawnOn('kde-slice').texts;
            const title = all.findLast(({ text }) => text.includes('density (per'));
            const labels = all.filter(({ x, align }) => align === 'left' && x > 160);
            expect(labels).toHaveLength(5);
            expect(title.x + 7).toBeLessThanOrEqual(320);
            labels.forEach(({ text, x }) => expect(x + text.length * 6 + 6).toBeLessThanOrEqual(title.x));
        }
    );

    it('a custom plane: ticks count lattice vectors, the unit is (u, v), the help relates them', () => {
        mount(makeRun());
        expect(container.textContent).not.toContain('u and v run along');
        chooseNormal('Plane (hkl)');
        answerLatest();
        const { map: [ux, , , , x0], texts: all } = drawnOn('kde-slice');
        expect(texts()).toContain('log₁₀ density (per unit (u, v) area)');
        // The frame spans -0.5 .. 0.5 of [1 -1 0], which is -0.707 .. 0.707 in u.
        expect(all.find(({ text, align }) => text === '0.0' && align === 'center').x).toBeCloseTo(x0 + ux / 2, 6);
        expect(all.find(({ text, align }) => text === '0.4' && align === 'center').x).toBeCloseTo(x0 + 0.9 * ux, 6);
        expect(container.textContent).toContain('u and v run along [1 -1 0] and [0 0 -1] with length 1 in fractional coordinates; per unit of tick area the density is 1.41 × as large');
        expect(container.textContent).toContain('its peak may not be visible');
    });

    it('a custom plane: the vertical ticks count lattice vectors too', () => {
        mount(makeRun());
        chooseNormal('Plane (hkl)');
        act(() => {
            const input = container.querySelector('[aria-label="Miller index l"]');
            Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set.call(input, '1');
            input.dispatchEvent(new Event('input', { bubbles: true }));
        });
        answerLatest();
        const { map: [, , , vy, , y0], texts: all } = drawnOn('kde-slice');
        expect(texts()).toContain('[0 1 -1] (fractional)');
        // -0.5 .. 0.5 of [0 1 -1], which is -0.707 .. 0.707 in v.
        expect(all.find(({ text, align }) => text === '0.4' && align === 'right').y).toBeCloseTo(y0 + 0.9 * vy, 6);
    });

    // Flat sections: a long a, a short b, upright and leaning.
    it.each([90, 45, 120, 150])('a flat map keeps its labels apart and its names on the canvas (gamma = %i)', (gamma) => {
        const [a, b] = [20, 2];
        const lean = (gamma * Math.PI) / 180;
        mount(makeRun(gamma, [[a, 0, 0], [b * Math.cos(lean), b * Math.sin(lean), 0], [0, 0, 6]]));
        answerLatest({ kernel: { covariance: [[1e-4, 0], [0, 1e-4]], sigmaMinor: 0.01, sigmaMajor: 0.01 } });
        const all = drawnOn('kde-slice').texts;
        const apart = (labels) => {
            const heights = labels.map(({ y }) => y).sort((p, q) => p - q);
            heights.slice(1).forEach((y, i) => expect(y - heights[i]).toBeGreaterThanOrEqual(12));
        };
        const vertical = all.filter(({ align }) => align === 'right');
        expect(vertical.length).toBeGreaterThanOrEqual(1);
        apart(vertical);
        const scale = all.filter(({ x, align }) => align === 'left' && x > 160);
        expect(scale).toHaveLength(5);
        expect(scale.map(({ text }) => text)).toEqual(expect.arrayContaining(['-3.00', '1.50']));
        apart(scale);
        all.filter(({ align }) => align === 'center').forEach(({ text, x, y, angle }) => {
            const [half, thick] = [text.length * 3, 6];
            const wide = half * Math.abs(Math.cos(angle)) + thick * Math.abs(Math.sin(angle));
            const high = half * Math.abs(Math.sin(angle)) + thick * Math.abs(Math.cos(angle));
            expect(x - wide, text).toBeGreaterThanOrEqual(0);
            expect(x + wide, text).toBeLessThanOrEqual(320);
            expect(y - high, text).toBeGreaterThanOrEqual(0);
            expect(y + high, text).toBeLessThanOrEqual(260);
        });
        // The upright name stays clear of the tick labels.
        const name = all.find(({ text }) => text === 'b (fractional)');
        vertical.forEach(({ text, x }) => expect(name.x + 6).toBeLessThanOrEqual(x - text.length * 6));
    });

    // Names written from their components, in a long cell and in leaning ones.
    it.each([
        [[1, 1, 20], 90, 1.23], [[1, 1, 3], 150, 1.23], [[20, 1, 1], 60, 1.23], [[1, 1, 1], 30, 2.71],
    ])('a custom plane without a simple direction: its names are on the canvas and off the other labels (%j, gamma = %i)', ([a, b, c], gamma, l) => {
        const lean = (gamma * Math.PI) / 180;
        mount(makeRun(gamma, [[8 * a, 0, 0], [8 * b * Math.cos(lean), 8 * b * Math.sin(lean), 0], [0, 0, 8 * c]]));
        chooseNormal('Plane (hkl)');
        act(() => {
            const input = container.querySelector('[aria-label="Miller index l"]');
            Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set.call(input, String(l));
            input.dispatchEvent(new Event('input', { bubbles: true }));
        });
        answerLatest({ kernel: { covariance: [[1e-4, 0], [0, 1e-4]], sigmaMinor: 0.01, sigmaMajor: 0.01 } });
        const all = drawnOn('kde-slice').texts;
        const names = all.filter(({ text }) => /^[uv]( = \[.*\])? \(fractional\)$/.test(text));
        expect(names.map(({ text }) => text[0])).toEqual(['u', 'v']);
        // Points along the middle of each text, 12 px high.
        const pointsOf = ({ text, x, y, align, angle }) => {
            const width = text.length * 6;
            const start = { left: 0, center: -width / 2, right: -width }[align];
            return Array.from({ length: text.length + 1 }, (_, i) => ({
                x: x + (start + i * 6) * Math.cos(angle), y: y + (start + i * 6) * Math.sin(angle),
            }));
        };
        names.forEach((name) => pointsOf(name).forEach((point) => {
            expect(point.x >= 0 && point.x <= 320 && point.y >= 0 && point.y <= 260, name.text).toBe(true);
            all.filter((other) => other !== name).forEach((other) => pointsOf(other).forEach((at) => {
                expect(Math.hypot(point.x - at.x, point.y - at.y), `${name.text} on ${other.text}`).toBeGreaterThan(6);
            }));
        }));
        // The whole direction stays readable in the help.
        expect(container.textContent).toMatch(/u and v run along u = \[[-\d.]+ [-\d.]+ [-\d.]+\] and v = \[/);
    });

    it('ends the contour lines at the section', () => {
        mount(makeRun());
        answerLatest({ contours: [{ level: 0, lines: [[[0.13, 0.17], [0.87, 0.91]]] }] });
        const { map: [ux, , vx, vy, x0, y0], lines } = drawnOn('kde-slice');
        const end = { x: x0 + 0.87 * ux + 0.91 * vx, y: y0 + 0.91 * vy };
        const contour = lines.filter(({ x, y }) => Math.hypot(x - end.x, y - end.y) < 1e-6);
        expect(contour.map(({ clipped }) => clipped)).toEqual([true]);
    });

    it('draws no scale without a map', () => {
        mount(makeRun());
        slide('Slice', 0.4);
        answerLatest(EMPTY);
        expect(said('density (per')).toBe(false);
        expect(said('a (fractional)')).toBe(true);
    });

    it.each([90, 60, 120])('keeps every text off the map and inside the canvas (gamma = %i)', (gamma) => {
        mount(makeRun(gamma));
        answerLatest({ kernel: { covariance: [[1e-4, 0], [0, 1e-4]], sigmaMinor: 0.01, sigmaMajor: 0.01 } });
        const { map: [ux, uy, vx, vy, x0, y0], texts: all } = drawnOn('kde-slice');
        expect(uy).toBeCloseTo(0, 9);
        expect(Math.atan2(-vy, vx) * (180 / Math.PI)).toBeCloseTo(gamma, 6);
        const inside = ({ x, y }) => {
            const v = (y - y0) / vy;
            const u = (x - x0 - v * vx) / ux;
            return u > 0.001 && u < 0.999 && v > 0.001 && v < 0.999;
        };
        all.forEach((entry) => {
            const width = /fractional/.test(entry.text) ? 0 : entry.text.length * 6; // the names are rotated or centred
            const start = { left: 0, center: -width / 2, right: -width }[entry.align];
            [0, 0.5, 1].forEach((part) => {
                const at = { x: entry.x + start + part * width, y: entry.y };
                expect(inside(at), entry.text).toBe(false);
                expect(at.x >= 0 && at.x <= 320 && at.y >= 0 && at.y <= 260, entry.text).toBe(true);
            });
        });
        // Ticks sit where the map has that coordinate, along the leaning edge too.
        const tick = all.filter(({ text, align }) => text === '0.4' && align === 'right')[0];
        expect(tick.y).toBeCloseTo(y0 + 0.4 * vy, 6);
        expect(tick.x).toBeCloseTo(x0 + 0.4 * vx - 7, 6);
        expect(all.find(({ text }) => text.startsWith('kernel σ'))).toBeTruthy();
    });

    it('Slab In Cell: the caption stands under the cell', () => {
        mount(makeRun());
        slide('Slice', 0.5);
        const caption = drawnOn('slab-in-cell').texts.find(({ text }) => text.startsWith('c=0.500'));
        expect(caption.y).toBeGreaterThan(260 - 30);
        expect(drawnOn('slab-in-cell').texts.map(({ text }) => text)).toEqual(['c', 'c=0.500   d=0.080', 'a']);
    });
});
