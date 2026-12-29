// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang
/* @vitest-environment jsdom */

// The analysis pages of a server folder after a request of theirs failed: the
// whole app, its server a stand-in. What failed is asked for again by the
// Dashboard's check of the folder, at the Dashboard's pace with Live Data and
// at once on a Load, on the page in view only; nothing else is asked twice.

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import React, { act } from 'react';
import { createRoot } from 'react-dom/client';

const server = vi.hoisted(() => ({ files: {}, asked: [], curves: [], fail: null, hold: null, isUp: true, isUndrawable: false }));

vi.mock('three', async (original) => ({
    ...(await original()),
    WebGLRenderer: class {
        domElement = document.createElement('div');
        setPixelRatio() {} setSize() {} render() {} dispose() {} forceContextLoss() {}
    },
}));
vi.mock('axios', () => ({
    default: {
        get: vi.fn(async (url, { params }) => {
            const kind = url.split('/api/')[1];
            server.asked.push(kind);
            if (server.hold) await server.hold(kind, params);
            if (!server.isUp) throw new Error('Network Error');
            const dir = params.dir ?? params.path.split('/')[0];
            const status = server.fail?.(kind, params);
            if (status === 'cut off') return { data: '{"sites": [' };
            if (status?.shape !== undefined) return { data: status.shape };
            if (status) throw Object.assign(new Error('failed'), { response: { status, data: { error: `${kind} failed` } } });
            return { data: await server.answer(kind, dir) };
        }),
        post: vi.fn(),
        isCancel: () => false,
    },
}));
vi.mock('../browserData', async (importOriginal) => ({
    ...(await importOriginal()), isStaticMode: () => false, supportsFileSystemAccess: () => false,
}));
vi.mock('../llm', async (importOriginal) => ({
    ...(await importOriginal()), WatchdogBadge: () => null,
    CopilotChat: (props) => { server.dock = props; return null; },
}));
// What each page draws, as the text of its cards: which save of which folder.
vi.mock('../components/ModelSummary', () => ({ default: ({ structure, stale }) => (structure ? <i data-has="structure" data-stale={stale}>{structure.of}</i> : null) }));
vi.mock('../components/FoldedCellPanel', () => ({ default: ({ sites }) => (sites ? <i data-has="pca/sites">{sites.of}</i> : null) }));
vi.mock('../components/SiteStructurePanel', () => ({ default: ({ sites }) => (sites ? <i data-has="pca/sites">{sites.of}</i> : null) }));
vi.mock('../components/OrientationView', async () => {
    const { useIssue } = await import('../ui');
    return {
        default: function View({ result, error }) {
            useIssue('orientation', error, { source: 'Direction sphere' });
            return result ? <i data-has="pca/orientation">{result.of}</i> : null;
        },
    };
});
// The partials curve's second point names its save.
vi.mock('../components/InteractivePlot', () => ({
    default: ({ file, plotData }) => {
        if (file.path.startsWith('geometry:partial')) return <i data-has="plot/data">{server.curves[plotData.series[0].y[1]]}</i>;
        if (server.isUndrawable && !file.path.startsWith('geometry:')) throw new Error('Cannot draw plot');
        return file.path.startsWith('geometry:') ? null : <i data-has="plot">{file.name}</i>;
    },
}));

const { default: App } = await import('../App');
const { WATCH_INTERVAL_MS } = await import('../browserData');

const cell = { latticeVectors: [[8, 0, 0], [0, 8, 0], [0, 0, 8]], supercell: [2, 2, 2], elements: ['A', 'B'] };
const UNIT = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
const site = (referenceNumber, element) => ({
    referenceNumber, element, count: 8, copiesPerCell: 8, siteFractional: [0, 0, 0], axes: UNIT, rms: [0.1, 0.1, 0.1],
    semiAxes: [0.2, 0.2, 0.2], covariance: UNIT, eigenvalues: [0.01, 0.01, 0.01], uIso: 0.01, bIso: 0.8, anisotropy: 1,
});
const ANSWERS = {
    structure: { ...cell, elementCounts: { A: 1, B: 1 }, atomCount: 2, pointCount: 2, points: [{ element: 'A', x: 0, y: 0, z: 0 }, { element: 'B', x: 0.5, y: 0.5, z: 0.5 }] },
    'pca/sites': { ...cell, sites: [site(1, 'A'), site(2, 'B')] },
    'pca/kde': {
        referenceNumber: 1, element: 'A', grid: 2, axes: UNIT, mean: [0, 0, 0], halfWidths: [1, 1, 1], vmax: 1,
        axisCoords: [[-1, 1], [-1, 1], [-1, 1]], density: [0, 0, 0, 0, 0, 0, 0, 1], massLevels: {}, projections: null, count: 8, fitCount: 8, mass: 1,
    },
    'pca/orientation': { frequency: 1, polygons: [], centers: [], counts: [], enhancement: [] },
    triplets: {
        triplet: ['A', 'B', 'A'], bond12: [2, 3], bond23: [2, 3], sharedEnds: true, binCenters: [90], binWidth: 180, sinCorrected: [1], density: [1],
        angleCount: 8, apexCount: 8, coordination: [0, 8], coordinationSummary: { mean: 1, modal: 1, modalShare: 1 }, lengths12: { count: 8, uniqueBonds: 8, meanLength: 2.5 },
    },
    'kde/slice': { density: [[-12, -12], [-12, -12]], grid: 2, vmin: -12, vmax: -12, contours: [], warnings: [], extent: [0, 1, 0, 1], planePolygon: [], slabCount: 0, fitCount: 0, messageCode: 'empty', message: 'No atoms in this slab.', bw: 0.03, center: 0.5, thickness: 0.08, log: true, kernel: null, uVector: [1, 0, 0], vVector: [0, 1, 0] },
    'plot/data': { title: 'partials' },
    'plot/metadata': { title: 't', metrics: {} },
};
const PAGES = {
    'Atomic Density': ['structure', 'kde/slice'],
    'Bond Geometry': ['pca/sites', 'structure', 'files', 'plot/data'],
    'PCA Ellipsoid': ['pca/sites', 'pca/kde'],
    'Displacement Directions': ['pca/sites', 'pca/orientation'],
};
const CASES = Object.entries(PAGES).flatMap(([page, kinds]) => kinds.filter((kind) => kind !== 'files').map((kind) => [page, kind]));

describe('App: an analysis request that failed on a server folder', () => {
    let container;
    let root;

    const folder = (dir, save = 1, log = 1) => [
        { name: 'box.rmc6f', path: `${dir}/box.rmc6f`, type: 'file', plotKind: null, modified: save, size: 9, modelSave: `${dir}${save}` },
        { name: 'box_PDFpartials.csv', path: `${dir}/box_PDFpartials.csv`, type: 'file', plotKind: 'pdf_partials', modified: 1, size: 9 },
        { name: 'box-00.log', path: `${dir}/box-00.log`, type: 'file', plotKind: 'r_value', modified: log, size: log },
    ];
    const label = (dir) => server.files[dir].find((file) => file.name.endsWith('.rmc6f'))?.modelSave;

    const curveOf = (name) => ({ label: 'A-B', x: [1, 2, 3], y: [0, server.curves.push(name) - 1, 0] });

    beforeEach(async () => {
        globalThis.IS_REACT_ACT_ENVIRONMENT = true;
        vi.useFakeTimers();
        vi.stubGlobal('ResizeObserver', class { observe() {} disconnect() {} });
        // A 2D context that takes every call and draws nothing.
        const pen = new Proxy({}, { get: (own, key) => own[key] ?? (() => ({ width: 1, data: new Uint8ClampedArray(64), addColorStop() {} })) });
        vi.spyOn(HTMLCanvasElement.prototype, 'getContext').mockImplementation((type) => (type === '2d' ? pen : null));
        Object.assign(server, {
            files: { data: folder('data'), b: folder('b') }, asked: [], curves: [], fail: null, hold: null, isUp: true, isUndrawable: false,
            answer: (kind, dir) => (kind === 'files'
                ? { files: server.files[dir] }
                : { ...ANSWERS[kind], of: label(dir), modelSave: label(dir), source: `${dir}/box.rmc6f`, ...(kind === 'plot/data' ? { series: [curveOf(label(dir))] } : {}) }),
        });
        container = document.body.appendChild(document.createElement('div'));
        root = createRoot(container);
        await act(async () => { root.render(<App />); });
        await settle();
    });
    afterEach(() => {
        act(() => root.unmount());
        container.remove();
        vi.useRealTimers();
        vi.restoreAllMocks();
        vi.unstubAllGlobals();
    });

    // Longer than the KDE slice's 160 ms pause, shorter than a check.
    const settle = () => act(async () => { await vi.advanceTimersByTimeAsync(200); });
    const click = async (element) => { await act(async () => { element.click(); }); await settle(); };
    const open = (name) => click([...container.querySelectorAll('nav[aria-label="Workspace pages"] button')].find((tab) => tab.textContent.trim() === name));
    // Bond Geometry with its g(r) tab in front, where the partials are drawn.
    const openPage = async (name) => {
        await open(name);
        const tab = inView().querySelector('#geom-tab-gr');
        if (tab) await click(tab);
    };
    const liveData = () => click(container.querySelector('label.ui-switch-outline input[type="checkbox"]'));
    const load = () => click(container.querySelector('form.path-bar button[type="submit"]'));
    const loadFolder = async (dir) => {
        const box = container.querySelector('form.path-bar input');
        act(() => {
            Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set.call(box, dir);
            box.dispatchEvent(new Event('input', { bubbles: true }));
        });
        await load();
    };
    const check = () => act(async () => { await vi.advanceTimersByTimeAsync(WATCH_INTERVAL_MS); });
    const inView = () => container.querySelector('.workspace-page.is-active');
    const problems = () => [...inView().querySelectorAll('.ui-issue')];
    const drawn = (kind) => [...inView().querySelectorAll(`[data-has="${kind}"]`)].map((node) => node.textContent);
    // The requests of the pages: the checks' own listings are counted apart.
    const asked = (kind) => server.asked.filter((one) => one === kind).length;
    const askedBy = async (action) => {
        server.asked = [];
        await action();
        return server.asked.filter((kind) => kind !== 'files' && !kind.startsWith('plot/meta'));
    };
    const failing = (kind, status = 500) => { server.fail = (one) => (one === kind ? status : null); };

    const reload = () => [...container.querySelectorAll('button')].find((button) => button.textContent === 'Load new model');
    const context = () => [server.dock.structure?.of, server.dock.pcaSites?.of];

    it.each(['structure', 'pca/sites'])('keeps the previous save out of Copilot while %s is late', async (late) => {
        await act(async () => server.dock.onOpenChange(true));
        await open('PCA Ellipsoid');
        expect(context()).toEqual(['data1', 'data1']);
        const pending = Promise.withResolvers();
        server.hold = (kind) => kind === late && pending.promise;
        server.files.data = folder('data', 2);
        await load();
        expect(context()).toEqual(late === 'structure' ? [undefined, 'data2'] : ['data2', undefined]);
        await act(async () => pending.resolve());
        expect(context()).toEqual(['data2', 'data2']);
    });

    it('reports a late Dashboard answer after a second Load of the same save', async () => {
        expect(drawn('structure')).toEqual(['data1']);
        const pending = Promise.withResolvers();
        server.hold = (kind) => kind === 'structure' && pending.promise;
        server.files.data = folder('data', 2);
        await load();
        await load();
        server.hold = null;
        await open('Atomic Density');
        expect(drawn('structure')).toEqual(['data2']);
        await open('Dashboard');
        expect(reload()).toBeUndefined();
        server.files.data = folder('data', 3);
        await act(async () => pending.resolve());
        expect(drawn('structure')).toEqual(['data1']);
        expect(reload()).toBeDefined();
    });

    const listBeforeModel = () => {
        server.files.b = folder('b').slice(1);
        saveAfterListing(() => { server.files.b = folder('b'); });
    };

    it.each([
        ['Dashboard', 'structure', 'Atomic Density', 'structure'],
        ['PCA Ellipsoid', 'pca/sites', 'Atomic Density', 'structure'],
        ['Atomic Density', 'structure', 'Displacement Directions', 'pca/sites'],
    ])('without a listed model, checks %s %s against %s', async (first, initial, later, kind) => {
        if (first === 'Dashboard') listBeforeModel();
        else failing('files', 403);
        await loadFolder('b');
        await open(first);
        expect(drawn(initial)).toEqual(['b1']);
        expect(reload()).toBeUndefined();
        server.files.b = folder('b', 2);
        await open(later);
        expect(drawn(kind)).toEqual([]);
        expect(container.textContent).toContain('RMCProfile saved a new model.');
    });

    it('keeps the first page visible when the unlisted Dashboard model arrives late, then changes folders', async () => {
        await act(async () => server.dock.onOpenChange(true));
        listBeforeModel();
        const pending = Promise.withResolvers();
        server.hold = (kind) => kind === 'structure' && pending.promise;
        await loadFolder('b');
        await open('PCA Ellipsoid');
        expect(drawn('pca/sites')).toEqual(['b1']);
        const reads = await askedBy(() => act(async () => pending.resolve()));
        expect(reads).toEqual([]);
        expect(drawn('pca/sites')).toEqual(['b1']);
        expect(context()).toEqual(['b1', 'b1']);
        expect(reload()).toBeUndefined();
        failing('files', 403);
        await loadFolder('data');
        expect(drawn('pca/sites')).toEqual(['data1']);
        expect(reload()).toBeUndefined();
    });

    it.each([
        [false, false], [true, false], [true, true],
    ])('loads the new model after a refused listing (first save listed: %s, retry succeeds: %s)', async (listed, recovers) => {
        await act(async () => server.dock.onOpenChange(true));
        if (!listed) failing('files', 403);
        await loadFolder('b');
        await open('Atomic Density');
        expect(drawn('structure')).toEqual(['b1']);
        if (recovers) listingFails();
        else if (listed) failing('files', 403);
        server.files.b = folder('b', 2);
        await open('PCA Ellipsoid');
        expect(drawn('pca/sites')).toEqual([]);
        expect(container.textContent).toContain('RMCProfile saved a new model.');

        await askedBy(() => click(reload()));
        expect(reload()).toBeUndefined();
        expect(drawn('pca/sites')).toEqual(['b2']);
        await open('Atomic Density');
        expect(drawn('structure')).toEqual(['b2']);
        await open('Dashboard');
        expect(drawn('structure')).toEqual(listed ? ['b2'] : []);
        expect(context()).toEqual([listed ? 'b2' : undefined, 'b2']);
        expect(asked('pca/sites')).toBe(1);
        expect(asked('pca/kde')).toBe(1);
        expect(asked('kde/slice')).toBe(1);
        expect(asked('structure')).toBe(listed ? 2 : 1); // Atomic Density and any existing Dashboard model.
    });

    it.each([
        ['Atomic Density', 'structure'], ['PCA Ellipsoid', 'pca/sites'],
        ['Displacement Directions', 'pca/sites'], ['Bond Geometry', 'pca/sites'],
    ])('%s keeps the notice when a save lands while a Load lists the folder', async (page, kind) => {
        const [answer, listing] = [Promise.withResolvers(), Promise.withResolvers()];
        server.hold = (one) => one === kind && answer.promise;
        await open(page);
        server.hold = (one) => one === 'files' && listing.promise;
        await load();
        server.files.data = folder('data', 2);
        await act(async () => answer.resolve());
        server.files.data = folder('data');
        await act(async () => listing.resolve());
        server.hold = null;
        expect(drawn(kind)).toEqual([]);
        expect(reload()).toBeDefined();
        server.files.data = folder('data', 2);
        await click(reload());
        expect(drawn(kind)).toEqual(['data2']);
        expect(reload()).toBeUndefined();
    });

    it('loads the new save when Load is clicked again during the retry of a refused listing', async () => {
        failing('files', 403);
        await loadFolder('b');
        await open('Atomic Density');
        server.files.b = folder('b', 2);
        await open('PCA Ellipsoid');
        const retry = Promise.withResolvers();
        let listings = 0;
        server.hold = (kind) => kind === 'files' && (listings += 1) === 2 && retry.promise;
        await click(reload());
        await load();
        await act(async () => retry.resolve());
        expect(drawn('pca/sites')).toEqual(['b2']);
        expect(reload()).toBeUndefined();
    });

    it('warns when Bond Geometry withholds the model after a refused listing', async () => {
        failing('files', 403);
        await loadFolder('b');
        const pending = Promise.withResolvers();
        server.hold = (kind) => kind === 'structure' && pending.promise;
        await open('Bond Geometry');
        expect(drawn('pca/sites')).toEqual(['b1']);
        server.files.b = folder('b', 2);
        await act(async () => pending.resolve());
        expect(drawn('structure')).toEqual([]);
        expect(reload()).toBeDefined();
    });

    it('warns when the only model was empty at Load and complete at the structure read', async () => {
        await act(async () => server.dock.onOpenChange(true));
        await open('Atomic Density');
        await open('PCA Ellipsoid');
        server.files.data = folder('data', 2);
        server.files.data[0].size = 0;
        saveAfterListing(() => { server.files.data = folder('data', 3); });
        await load();
        await open('Dashboard');
        expect(container.textContent.match(/Load new model/g)).toHaveLength(1);
        expect(context()).toEqual([undefined, undefined]);
        await open('Atomic Density');
        expect(drawn('structure')).toEqual([]);
        expect(reload()).toBeDefined();
        await click(reload());
        expect(context()).toEqual(['data3', 'data3']);
        expect(await everyPage()).toEqual(everyPageAt('data3'));
    });

    it('warns when the volume and sites name different saves after a refused listing', async () => {
        failing('files', 403);
        await loadFolder('b');
        server.hold = (kind) => {
            if (kind === 'pca/kde') server.files.b = folder('b', 2);
        };
        await open('PCA Ellipsoid');
        expect(drawn('pca/sites')).toEqual(['b1']);
        expect(inView().textContent).not.toContain('Volume 2³');
        expect(reload()).toBeDefined();
    });

    it('a refused listing leaves the model answers visible without a save notice', async () => {
        failing('files');
        await loadFolder('b');
        // The Dashboard needs the listing before it can ask for anything else.
        expect(await everyPage()).toEqual({ ...everyPageAt('b1'), Dashboard: [] });
        expect(problems()[0].textContent).toContain('files failed');
        expect(container.textContent).not.toContain('Load new model');
        server.files.b = folder('b', 2);
        await open('Bond Geometry');
        await click(inView().querySelector('button[type=submit]'));
        expect(asked('triplets')).toBe(1);
        expect(inView().querySelector('[aria-label="Triplet result"]').textContent).not.toContain('1.0');
    });

    it.each([['Copilot', 500], ['Atomic Density', 403]])('without a listing, %s checks the first save the Copilot reads', async (reader, status) => {
        failing('files', status);
        await loadFolder('b');
        await act(async () => server.dock.onOpenChange(true));
        const tool = server.dock.tools.find(({ name }) => name === 'list_sites');
        await tool.run({});
        server.files.b = folder('b', 2);
        if (reader === 'Copilot') {
            await act(async () => {
                await expect(tool.run({})).rejects.toThrow('a new configuration of the run was saved');
            });
        } else {
            await open(reader);
            expect(drawn('structure')).toEqual([]);
        }
        expect(reload()).toBeDefined();
    });

    it.each(['Dashboard', 'Atomic Density', 'Bond Geometry'])('%s marks the previous read while the model is being written', async (page) => {
        await open(page);
        await liveData();
        for (const save of [2, 3]) {
            server.files.data = folder('data', save);
            const short = { ...server.answer('structure', 'data'), parseReport: { parsedAtoms: 1, declaredAtoms: 2 } };
            failing('structure', save === 2 ? 409 : { shape: short });
            await check();
            expect(drawn('structure')).toEqual(['data1']);
            expect(inView().querySelector('[data-has="structure"]').dataset.stale).toBe('true');
            expect(drawn('pca/sites')).not.toContain(label('data'));
        }
        server.fail = null;
        server.files.data = folder('data', 4);
        await check();
        expect(drawn('structure')).toEqual(['data4']);
        expect(inView().querySelector('[data-has="structure"]').dataset.stale).not.toBe('true');
    });

    it('opening PCA after a save waits for Load and then moves the whole run', async () => {
        await act(async () => server.dock.onOpenChange(true));
        server.files.data = folder('data', 2);
        const previous = server.dock.configKey;
        server.files.data[0].modified = 1; // same rounded time and size, different nanoseconds
        await open('PCA Ellipsoid');
        await check();
        expect(context()).toEqual(['data1', undefined]);
        expect(server.dock.configKey).toBe(previous);
        expect(container.textContent).toContain('RMCProfile saved a new model.');
        await click(reload());
        expect(server.dock.configKey).not.toBe(previous);
        expect(reload()).toBeUndefined();
        expect(context()).toEqual(['data2', 'data2']);
    });

    it.each([
        ['PCA Ellipsoid', 'pca/kde'], ['Displacement Directions', 'pca/orientation'],
    ])('%s clears site 1 and reports the missing site 2', async (page, kind) => {
        await open(page);
        const save = inView().querySelector('.pca-canvas')?.closest('.ui-card').querySelector('.ui-save__trigger');
        if (kind === 'pca/kde') expect(save.disabled).toBe(false);
        else expect(drawn(kind)).toEqual(['data1']);
        server.files.data = folder('data', 2);
        const pending = Promise.withResolvers();
        server.hold = (one, params) => one === kind && params.referenceNumber === 2 && pending.promise;
        const pick = inView().querySelector('select[aria-label="Site"]');
        act(() => {
            pick.value = '2';
            pick.dispatchEvent(new Event('change', { bubbles: true }));
        });
        if (save) expect.soft(save.disabled).toBe(true);
        const error = 'Unknown reference number 2';
        await act(async () => pending.reject(Object.assign(new Error(error), { response: { status: 400, data: { error } } })));
        if (save) {
            expect.soft(inView().textContent).not.toContain('Volume 2³');
            expect.soft(save.disabled).toBe(true);
        } else expect.soft(drawn(kind)).toEqual([]);
        expect(problems().map((issue) => issue.textContent).join()).toContain(error);
    });

    it.each(['triplets', 'Copilot'])('does not revive a %s notice when the original file returns', async (source) => {
        await act(async () => server.dock.onOpenChange(true));
        await open('Bond Geometry');
        server.files.data = folder('data', 2);
        if (source === 'triplets') await click(inView().querySelector('button[type=submit]'));
        else await act(async () => {
            const tool = server.dock.tools.find(({ name }) => name === 'list_sites');
            await expect(tool.run({})).rejects.toThrow('a new configuration of the run was saved');
        });
        expect(container.textContent).toContain('Load new model');
        await load();
        expect(container.textContent).not.toContain('Load new model');
        server.files.data = folder('data');
        await load();
        expect(drawn('structure')).toEqual(['data1']);
        expect(container.textContent).not.toContain('Load new model');
    });

    it('set_bond_geometry stops before approval as soon as the sites meet another save', async () => {
        await act(async () => server.dock.onOpenChange(true));
        const change = server.dock.tools.find(({ name }) => name === 'set_bond_geometry');
        server.files.data = folder('data', 2);
        await open('Bond Geometry');
        const approve = vi.fn();
        const outcome = change.run({ r12_max: 2.8 }, { approve }).catch((error) => error.message);
        await settle();
        expect(await Promise.race([outcome, 'still waiting'])).toBe('a new configuration of the run was saved');
        expect(approve).not.toHaveBeenCalled();
    });

    it('a Copilot analysis keeps the save of the question, even after a Load', async () => {
        await act(async () => server.dock.onOpenChange(true));
        const tool = server.dock.tools.find(({ name }) => name === 'list_sites');
        const change = server.dock.tools.find(({ name }) => name === 'set_bond_geometry');
        server.files.data = folder('data', 2);
        const ask = () => act(async () => {
            await expect(tool.run({})).rejects.toThrow('a new configuration of the run was saved');
        });
        await click(container.querySelector('form.path-bar .ui-fieldbar__ghost'));
        await ask();
        expect(container.textContent).toContain('Could not open the folder picker');
        expect(container.textContent).toContain('Load new model');
        await load();
        await ask();
        expect(container.textContent).not.toContain('Load new model');
        await open('Bond Geometry');
        const approve = vi.fn();
        await act(async () => {
            await expect(change.run({ r12_max: 2.8 }, { approve })).rejects.toThrow('another run or configuration is open');
        });
        expect(approve).not.toHaveBeenCalled();
    });

    it.each(['pca/sites', 'pca/kde'])('waits without a notice when %s arrives last on Load', async (late) => {
        await open('PCA Ellipsoid');
        expect(inView().textContent).toContain('Volume 2³');
        const pending = Promise.withResolvers();
        server.hold = (kind) => kind === late && pending.promise;
        server.files.data = folder('data', 2);
        await load();
        expect(inView().textContent).not.toContain('Volume 2³');
        expect(reload()).toBeUndefined();
        await act(async () => pending.resolve());
        expect(inView().textContent).toContain('Volume 2³');
        expect(reload()).toBeUndefined();
    });

    it.each(['raw counts', 'smoothed map'])('withholds directions on a save before the %s', async (part) => {
        const pending = Promise.withResolvers();
        server.hold = (kind, params) => kind === 'pca/orientation' && Boolean(params.smoothing) === (part === 'smoothed map') && pending.promise;
        await open('Displacement Directions');
        server.files.data = folder('data', 2);
        await act(async () => pending.resolve());
        expect(drawn('pca/orientation')).toEqual([]);
        expect(reload()).toBeDefined();
        await liveData();
        expect(reload()).toBeUndefined();
        expect(drawn('pca/orientation')).toEqual(['data2']);
    });

    it.each(['PCA Ellipsoid', 'Displacement Directions'])('%s withholds details if another save overtakes Load', async (page) => {
        await open(page);
        server.files.data = folder('data', 2);
        saveAfterListing(() => { server.files.data = folder('data', 3); });
        await load();
        expect(reload()).toBeDefined();
        expect(drawn('pca/sites')).toEqual([]);
        expect(drawn('pca/orientation')).toEqual([]);
        expect(inView().textContent).not.toContain('Volume 2³');
    });

    it.each([
        ['PCA Ellipsoid', 'pca/kde'], ['Atomic Density', 'kde/slice'], ['Atomic Density', 'structure'],
        ['Displacement Directions', 'pca/sites'], ['PCA Ellipsoid', 'pca/sites'], ['Bond Geometry', 'pca/sites'],
        ['Bond Geometry', 'structure'], ['Bond Geometry', 'triplets'], ['Dashboard', 'structure'],
    ])('%s waits for Load if the save changes before %s', async (page, detail) => {
        const pending = Promise.withResolvers();
        server.hold = (kind) => kind === detail && pending.promise;
        await open(page);
        if (page === 'Dashboard') await loadFolder('b');
        if (detail === 'triplets') await click(inView().querySelector('button[type=submit]'));
        const dir = page === 'Dashboard' ? 'b' : 'data';
        server.files[dir] = folder(dir, 2);
        await act(async () => pending.resolve());
        expect(reload()).toBeDefined();
        if (detail === 'pca/kde') expect(inView().textContent).not.toContain('Volume 2³');
        if (detail === 'structure') expect(drawn('structure')).toEqual([]);
        if (detail === 'triplets') expect(inView().querySelector('[aria-label="Triplet result"]').textContent).not.toContain('1.0');
        if (page === 'Bond Geometry' && detail === 'structure') {
            await click(inView().querySelector('#geom-tab-gr'));
            expect(inView().textContent).not.toContain('Looking for a partials file');
            expect(drawn('plot/data')).toEqual([]);
        }
        const slow = Promise.withResolvers();
        server.hold = (kind) => kind === 'structure' && slow.promise;
        // A flash before effects run disappears again before click() settles.
        const flashes = [];
        const observer = new MutationObserver((records) => {
            for (const record of records) {
                for (const node of record.addedNodes) {
                    if (node.textContent?.includes('Load new model')) flashes.push(node.textContent);
                }
            }
        });
        observer.observe(container, { childList: true, subtree: true });
        await click(reload());
        expect(reload()).toBeUndefined();
        await act(async () => slow.resolve());
        observer.disconnect();
        expect(flashes).toEqual([]);
        expect(reload()).toBeUndefined();
    });

    it.each(CASES)('%s: %s is asked for again at the next check, once, and shows', async (page, kind) => {
        await liveData();
        failing(kind);
        await openPage(page);
        expect(problems()).toHaveLength(1);
        expect(problems()[0].textContent).toContain(`${kind} failed`);
        server.fail = null;
        const again = await askedBy(check);
        expect(again.filter((one) => one === kind)).toHaveLength(kind === 'pca/orientation' ? asked(kind) : 1);
        expect(again).toContain(kind);
        await settle();
        expect(problems()).toHaveLength(0);
        if (!['pca/kde', 'kde/slice'].includes(kind)) expect(drawn(kind)).toEqual(['data1']);
        expect(await askedBy(async () => { await check(); await check(); })).toEqual([]);
    });

    it.each(CASES)('%s: %s keeps to the Dashboard\'s pace while it fails, one line that stays', async (page, kind) => {
        await liveData();
        failing(kind);
        await openPage(page);
        const [line] = problems();
        const at = [];
        for (let i = 1; i <= 36; i += 1) {
            if ((await askedBy(check)).includes(kind)) at.push(i);
            expect(problems()).toEqual([line]);
        }
        expect(at).toEqual([1, 3, 7, 15, 25, 35]);
    });

    it.each(CASES)('%s: %s is not asked for with Live Data off, until a Load', async (page, kind) => {
        failing(kind);
        await openPage(page);
        expect(await askedBy(async () => { for (let i = 0; i < 5; i += 1) await check(); })).toEqual([]);
        expect(problems()[0].textContent).toContain(`${kind} failed`);
        expect(await askedBy(load)).toContain(kind);
        // Each Load asks at once, whatever the pace.
        expect(await askedBy(load)).toContain(kind);
        server.fail = null;
        expect(await askedBy(load)).toContain(kind);
        await settle();
        expect(problems()).toHaveLength(0);
    });

    it.each(CASES)('%s: %s is asked for by no hidden page, and at once when the page is opened again', async (page, kind) => {
        await liveData();
        failing(kind);
        await openPage(page);
        await open('Dashboard');
        expect(await askedBy(async () => { for (let i = 0; i < 9; i += 1) await check(); })).toEqual([]);
        server.fail = null;
        expect(await askedBy(() => openPage(page))).toContain(kind);
        await settle();
        expect(problems()).toHaveLength(0);
        expect(await askedBy(async () => { await open('Dashboard'); await openPage(page); })).toEqual([]);
    });

    it('a Load made on another page counts when the failed page is opened, once', async () => {
        failing('pca/kde');
        await openPage('PCA Ellipsoid');
        await open('Dashboard');
        await open('PCA Ellipsoid');
        await open('Dashboard');
        expect(await askedBy(load)).not.toContain('pca/kde');
        expect(await askedBy(() => open('PCA Ellipsoid'))).toEqual(['pca/kde']);
        expect(await askedBy(async () => { await open('Dashboard'); await open('PCA Ellipsoid'); })).toEqual([]);
    });

    it.each([1, 3, 5])('shows the answer after %i failures, and then asks no more', async (failures) => {
        await liveData();
        let left = failures;
        server.fail = (kind) => (kind === 'pca/sites' && left-- > 0 ? 503 : null);
        await openPage('PCA Ellipsoid');
        // Attempts at checks 1, 3, 7, 15, 25.
        const last = [1, 3, 7, 15, 25][failures - 1];
        for (let i = 1; i < last; i += 1) await check();
        expect(problems()).toHaveLength(1);
        await check();
        await settle();
        expect(problems()).toHaveLength(0);
        expect(drawn('pca/sites')).toEqual(['data1']);
        expect(await askedBy(async () => { for (let i = 0; i < 11; i += 1) await check(); })).toEqual([]);
    });

    it.each(CASES)('%s: %s is not asked for again when the server refused it', async (page, kind) => {
        await liveData();
        failing(kind, 400);
        await openPage(page);
        expect(await askedBy(async () => { for (let i = 0; i < 4; i += 1) await check(); })).toEqual([]);
        expect(problems()).toHaveLength(1);
        // A new save is another file.
        server.fail = null;
        server.files.data = folder('data', 2);
        await check();
        await settle();
        expect(problems()).toHaveLength(0);
    });

    // Not the JSON this request is answered with: an error page, a proxy's own reply, a body cut off.
    const SHAPES = ['cut off', { shape: {} }, { shape: [] }, { shape: null }, { shape: 7 }, { shape: { source: 'x', elements: ['A'], sites: 3, points: {}, density: 'no' } }];
    it.each(CASES)('%s: an answer for %s without its fields counts as a failure', async (page, kind) => {
        await liveData();
        for (const shape of SHAPES) {
            failing(kind, shape);
            await openPage(page);
            expect(problems()).toHaveLength(1);
            server.fail = null;
            await check();
            await settle();
            expect(problems()).toHaveLength(0);
            expect(PAGES[page].flatMap(drawn).every((text) => text === label('data'))).toBe(true);
            // Asked anew, for the next shape.
            await open('Dashboard');
            failing(kind, shape);
            server.files.data = folder('data', server.files.data[0].modified + 1);
            await check();
            await settle();
        }
    });

    it('Compute: an answer without its fields is a line on the page, and is not repeated', async () => {
        await openPage('Bond Geometry');
        await click(inView().querySelector('#geom-tab-sin'));
        const compute = () => act(async () => { inView().querySelector('form').dispatchEvent(new Event('submit', { bubbles: true, cancelable: true })); });
        await liveData();
        for (const shape of SHAPES) {
            failing('triplets', shape);
            await compute();
            expect(problems()).toHaveLength(1);
            expect(await askedBy(async () => { for (let i = 0; i < 3; i += 1) await check(); })).toEqual([]);
            server.fail = null;
            await compute();
            expect(problems()).toHaveLength(0);
            expect(inView().querySelector('[aria-label="Triplet result"]').textContent).toContain('1.0');
        }
    });

    // RMCProfile saves the model first; the page asks for the partials while
    // that file is still being written, and the server refuses it.
    const partials = (extra) => { server.files.data = server.files.data.map((file) => (file.name.includes('partials') ? { ...file, ...extra } : file)); };
    const gr = () => drawn('plot/data');
    const watchGr = async () => {
        await liveData();
        await openPage('Bond Geometry');
    };
    const withoutPartials = () => server.files.data.filter((file) => !file.name.includes('partials'));
    const peak = (name) => { server.fail = (kind) => (kind === 'plot/data' ? { shape: { series: [curveOf(name)] } } : null); };

    it('keeps the open model when only the Dashboard sees another log on repeated checks', async () => {
        const other = folder('data').map((file) => ({
            ...file, name: file.name.replace('box', 'a'), path: file.path.replace('box', 'a'),
        }));
        const before = [...folder('data'), ...other.slice(0, 2)];
        server.files.data = before;
        await load();
        server.fail = (kind, { path }) => {
            if (kind !== 'plot/data') return null;
            const file = server.files.data.find((entry) => entry.path === path);
            return { shape: { series: [curveOf(`${path} ${file.modified}`)] } };
        };
        await watchGr();
        expect(gr()).toEqual(['data/box_PDFpartials.csv 1']);

        server.files.data = [...before, other[2]];
        const answer = server.answer;
        server.answer = (kind, dir) => {
            if (kind === 'files' && asked('files') === 2) return { files: before };
            if (kind === 'structure') return { ...answer(kind, dir), source: 'data/a.rmc6f', of: 'a' };
            return answer(kind, dir);
        };
        for (let i = 0; i < 3; i += 1) {
            await askedBy(check);
            expect(drawn('structure')).toEqual(['data1']);
            expect(gr()).toEqual(['data/box_PDFpartials.csv 1']);
            expect(asked('plot/data')).toBe(0);
        }

        server.files.data = server.files.data.map((file) => (
            file.name === 'box_PDFpartials.csv' ? { ...file, modified: 2 } : file
        ));
        let reads = 0;
        for (let i = 0; i < 2; i += 1) {
            await askedBy(check);
            expect(drawn('structure')).toEqual(['data1']);
            reads += asked('plot/data');
        }
        expect.soft(reads).toBe(1);
        expect(gr()).toEqual(['data/box_PDFpartials.csv 2']);
    });

    it('asks once for a changed file after a failure and stops following it on switching folders', async () => {
        await watchGr();
        expect(gr()).toEqual(['data1']);
        const paths = [];
        server.fail = (kind, { path }) => {
            if (kind !== 'plot/data') return null;
            paths.push(path);
            return path.startsWith('data/') ? 500 : null;
        };
        for (const modified of [2, 3]) {
            partials({ modified });
            await check();
            expect(paths.splice(0)).toEqual(['data/box_PDFpartials.csv']);
            expect(problems()).toHaveLength(1);
        }
        await loadFolder('b');
        expect(gr()).toEqual(['b1']);
        for (let i = 0; i < 3; i += 1) {
            await check();
            expect(paths).toEqual(['b/box_PDFpartials.csv']);
            expect(gr()).toEqual(['b1']);
        }
    });

    it.each([200, 500])('drops the old folder listing when it answers %i after a switch', async (status) => {
        const old = Promise.withResolvers();
        let listings = 0;
        server.hold = (kind, { dir }) => {
            if (kind !== 'files' || dir !== 'data') return null;
            listings += 1;
            return old.promise;
        };
        await openPage('Bond Geometry');
        expect(listings).toBe(1);
        await loadFolder('b');
        expect(gr()).toEqual(['b1']);
        server.fail = (kind, { dir }) => (kind === 'files' && dir === 'data' && status === 500 ? 500 : null);
        await act(async () => { old.resolve(); });
        expect.soft(gr()).toEqual(['b1']);
        server.fail = null;
        await load();
        expect.soft(listings).toBe(1);
        expect(gr()).toEqual(['b1']);
    });

    it('uses the newer listing when partials appear without a model during a slow first listing', async () => {
        server.files.data = [];
        failing('structure', 404);
        await load();
        await liveData();
        const first = Promise.withResolvers();
        const answer = server.answer;
        let listings = 0;
        server.answer = (kind, dir) => {
            if (kind === 'files' && ++listings === 1) return first.promise;
            if (kind === 'plot/data') return { series: [curveOf('only curve')] };
            return answer(kind, dir);
        };
        await askedBy(() => openPage('Bond Geometry'));
        expect(asked('files')).toBe(1);
        server.files.data = [folder('data')[1]];
        await check();
        expect(asked('files')).toBe(3);
        await act(async () => { first.resolve({ files: [] }); });
        expect(gr()).toEqual(['only curve']);
        expect(asked('plot/data')).toBe(1);
    });

    it('waits for the server to name a listed model after a structure failure', async () => {
        failing('structure');
        await watchGr();
        expect(asked('plot/data')).toBe(0);
        const model = Promise.withResolvers();
        server.fail = null;
        server.hold = (kind) => (kind === 'structure' ? model.promise : null);
        await check();
        expect(asked('plot/data')).toBe(0);
        await act(async () => { model.resolve(); });
        expect(asked('plot/data')).toBe(1);
        expect(gr()).toEqual(['data1']);
    });

    it.each(['Load', 'Live Data'])('uses the recovered structure after a hidden failure on %s', async (mode) => {
        const live = mode === 'Live Data';
        if (live) await liveData();
        await openPage('Bond Geometry');
        expect(gr()).toEqual(['data1']);
        await open('Dashboard');
        failing('structure');
        server.asked = [];
        if (live) {
            server.files.data = folder('data', 2);
            await check();
        } else {
            await loadFolder('b');
        }
        server.fail = null;
        await (live ? check() : load());
        expect(asked('plot/data')).toBe(0);
        await openPage('Bond Geometry');
        const expected = live ? 'data2' : 'b1';
        expect(drawn('structure')).toEqual([expected]);
        expect.soft(asked('plot/data')).toBe(1);
        expect.soft(gr()).toEqual([expected]);
        expect(problems().map((line) => line.textContent)).toEqual([]);
    });

    // On a Live Data tick the Dashboard lists first, then App: here App gets the listing before the save.
    const saveBetweenListings = (both) => {
        const before = server.files.data;
        server.files.data = folder('data', 2);
        if (both) partials({ modified: 2 });
        const answer = server.answer;
        server.answer = (kind, dir) => {
            if (kind === 'files' && asked('files') === 2) return { files: before };
            return answer(kind, dir);
        };
    };

    it('uses a recovered structure when only the Dashboard has seen the first save', async () => {
        server.files.data = [folder('data')[2]];
        await load();
        failing('structure');
        await watchGr();
        expect(asked('plot/data')).toBe(0);
        server.fail = null;
        saveBetweenListings(true);
        await askedBy(check);
        expect(drawn('structure')).toEqual(['data2']);
        expect(asked('plot/data')).toBe(1);
        expect(gr()).toEqual(['data2']);
    });

    it('starts the plot when a new listing arrives between the model answer and render', async () => {
        const model = Promise.withResolvers();
        const listing = Promise.withResolvers();
        const answer = server.answer;
        server.answer = (kind, dir) => (kind === 'structure' ? model.promise : answer(kind, dir));
        await watchGr();
        const before = server.files.data;
        server.files.data = folder('data', 2);
        partials({ modified: 2 });
        server.answer = (kind, dir) => {
            if (kind === 'files') return asked('files') === 2 ? { files: before } : listing.promise;
            return answer(kind, dir);
        };
        await askedBy(check);
        expect(asked('files')).toBe(2);
        expect(asked('plot/data')).toBe(0);
        await act(async () => {
            model.resolve({ ...ANSWERS.structure, source: 'data/box.rmc6f', of: 'data1' });
            await vi.advanceTimersByTimeAsync(0);
            listing.resolve({ files: server.files.data });
            await vi.advanceTimersByTimeAsync(0);
        });
        expect(drawn('structure')).toEqual(['data1']);
        expect.soft(asked('plot/data')).toBe(1);
        expect.soft(gr()).toEqual(['data2']);
        expect(inView().querySelector('#geom-panel-gr').textContent).not.toContain('Looking for a partials file');
    });

    it('counts a successful retry against the save seen by the Dashboard on two checks', async () => {
        failing('plot/data');
        await watchGr();
        expect(problems()).toHaveLength(1);
        server.fail = null;
        saveBetweenListings(true);
        await askedBy(check);
        expect(asked('plot/data')).toBe(1);
        expect(gr()).toEqual(['data2']);
        await askedBy(check);
        expect(asked('plot/data')).toBe(0);
        expect(gr()).toEqual(['data2']);
    });

    it('remembers a deferred change even if the previous file time returns', async () => {
        await watchGr();
        saveBetweenListings(true);
        await askedBy(check);
        expect(gr()).toEqual(['data1']);
        partials({ modified: 1 });
        await askedBy(check);
        expect(asked('plot/data')).toBe(1);
        expect(gr()).toEqual(['data2']);
    });

    // The files change as the server has answered one listing.
    const saveAfterListing = (save) => {
        const answer = server.answer;
        server.answer = (kind, dir) => {
            if (kind !== 'files') return answer(kind, dir);
            server.answer = answer;
            const listed = answer(kind, dir);
            save();
            return listed;
        };
    };
    const logGrew = () => { server.files.data = server.files.data.map((file) => (file.name.endsWith('.log') ? { ...file, modified: 2, size: 2 } : file)); };
    // Which save each page shows, the Dashboard's model card included.
    const everyPage = async () => {
        const shown = {};
        for (const page of [...Object.keys(PAGES), 'Dashboard']) {
            await openPage(page);
            shown[page] = [...new Set(['pca/sites', 'structure', 'pca/orientation', 'plot/data'].flatMap(drawn))];
        }
        return shown;
    };
    const everyPageAt = (model, curve = model) => ({
        'Atomic Density': [model], 'Bond Geometry': [...new Set([model, curve])], 'PCA Ellipsoid': [model],
        'Displacement Directions': [model], Dashboard: [model],
    });

    it.each([
        ['the model alone', ['.rmc6f'], false], ['the partials alone', ['partials.csv'], false], ['both files', ['.rmc6f', 'partials.csv'], false],
        ['the model alone, with a log that grew', ['.rmc6f'], true], ['the partials alone, with a log that grew', ['partials.csv'], true],
        ['both files, with a log that grew', ['.rmc6f', 'partials.csv'], true],
    ])('a save during a Load leaves every page on the save before, and the next Load moves them all once: %s', async (_, names, hasLog) => {
        server.fail = (kind) => (kind === 'plot/data' ? { shape: { series: [curveOf(`data${server.files.data[0].modified} curve${server.files.data[1].modified}`)] } } : null);
        const first = everyPageAt('data1', 'data1 curve1');
        expect(await everyPage()).toEqual(first);
        if (hasLog) logGrew();
        saveAfterListing(() => {
            server.files.data = server.files.data.map((file) => {
                if (!names.some((name) => file.name.endsWith(name))) return file;
                return file.modelSave ? folder('data', 2)[0] : { ...file, modified: 2 };
            });
        });
        // One listing, and nothing read again.
        expect(await askedBy(load)).toEqual([]);
        expect(asked('files')).toBe(1);
        expect(await everyPage()).toEqual(first);
        const [model, curve] = [names.includes('.rmc6f') ? 2 : 1, names.includes('partials.csv') ? 2 : 1];
        await askedBy(load);
        expect(await everyPage()).toEqual(everyPageAt(`data${model}`, `data${model} curve${curve}`));
        expect(asked('plot/data')).toBe(1);
        expect(asked('pca/kde')).toBe(model - 1);
        expect(await askedBy(load)).toEqual([]);
        expect(await askedBy(everyPage)).toEqual([]);
    });

    it('a save during a Load shows at the next check with Live Data on', async () => {
        // The first Load restarts App's checks with one at once.
        await load();
        await liveData();
        await everyPage();
        saveAfterListing(() => { server.files.data = folder('data', 2); partials({ modified: 2 }); });
        await load();
        expect(await everyPage()).toEqual(everyPageAt('data1'));
        await check();
        await settle();
        expect(await everyPage()).toEqual(everyPageAt('data2'));
    });

    it('keeps the curve for the check before App sees the new save', async () => {
        await watchGr();
        saveBetweenListings(true);
        await askedBy(check);
        expect(drawn('structure')).toEqual(['data1']);
        expect.soft(gr()).toEqual(['data1']);
        await check();
        expect(gr()).toEqual(['data2']);
        expect(asked('plot/data')).toBe(1);
    });

    it('finishes the read for the open model and follows the next listing without an epoch', async () => {
        const plot = Promise.withResolvers();
        server.hold = (kind) => (kind === 'plot/data' ? plot.promise : null);
        await watchGr();
        expect(asked('plot/data')).toBe(1);
        saveBetweenListings(true);
        await askedBy(check);
        peak('first');
        await act(async () => { plot.resolve(); });
        expect.soft(gr()).toEqual(['first']);
        // App still sees the old save on a second check.
        peak('second');
        await askedBy(check);
        expect(drawn('structure')).toEqual(['data1']);
        expect.soft(asked('plot/data')).toBe(1);
        expect(gr()).toEqual(['second']);
    });

    it('notices a missing file before App sees the save and reads its same-stamp return', async () => {
        await watchGr();
        saveBetweenListings(false);
        const whole = server.files.data;
        server.files.data = withoutPartials();
        await askedBy(check);
        expect.soft(inView().querySelector('#geom-panel-gr').textContent).toContain('No PDFpartials.csv');
        server.files.data = whole;
        await askedBy(check);
        expect(asked('plot/data')).toBe(1);
        expect(gr()).toEqual(['data2']);
    });

    it.each([{ size: 10 }, { modified: 3 }])('reads partials written after the model once when %o changes', async (change) => {
        await watchGr();
        peak('first');
        server.files.data = folder('data', 2);
        await check();
        expect(gr()).toEqual(['first']);
        peak('second');
        partials(change);
        server.asked = [];
        await check();
        await check();
        expect.soft(asked('plot/data')).toBe(1);
        expect(gr()).toEqual(['second']);
    });

    it.each([false, true])('finds the first partials after opening without them (first model save %s)', async (firstSave) => {
        server.files.data = firstSave ? [] : withoutPartials();
        if (firstSave) failing('structure', 404);
        await watchGr();
        server.fail = null;
        if (firstSave) {
            server.files.data = folder('data', 2).filter((file) => !file.name.includes('partials'));
            await check();
        }
        expect(inView().textContent).toContain('No PDFpartials.csv in this run.');
        server.files.data = folder('data', firstSave ? 2 : 1);
        server.asked = [];
        await check();
        await check();
        expect.soft(asked('plot/data')).toBe(1);
        expect(gr()).toEqual([firstSave ? 'data2' : 'data1']);
    });

    it('remembers a second absence while the returning file is being refused', async () => {
        failing('plot/data', 400);
        await watchGr();
        const whole = server.files.data;
        server.files.data = withoutPartials();
        await check();
        const { promise, resolve } = Promise.withResolvers();
        server.hold = (kind) => (kind === 'plot/data' ? promise : null);
        server.files.data = whole;
        await check();
        expect(asked('plot/data')).toBe(2);
        server.files.data = withoutPartials();
        await check();
        await act(async () => { resolve(); });
        server.hold = null;
        server.fail = null;
        server.files.data = whole;
        server.asked = [];
        await check();
        await check();
        expect.soft(asked('plot/data')).toBe(1);
        expect(gr()).toEqual(['data1']);
    });

    it('drops a missing curve and reads its return with the same size and time', async () => {
        await watchGr();
        const whole = server.files.data;
        server.files.data = withoutPartials();
        await check();
        expect(gr()).toEqual([]);
        expect(inView().textContent).toContain('No PDFpartials.csv in this run.');
        peak('back');
        server.files.data = whole;
        await check();
        expect(gr()).toEqual(['back']);
    });

    it('keeps the last of two quick saves when the slow answer comes later', async () => {
        await watchGr();
        const held = [];
        const answer = server.answer;
        server.answer = (kind, dir) => {
            if (kind !== 'plot/data') return answer(kind, dir);
            const series = [curveOf(String(server.files.data[1].modified))];
            return new Promise((resolve) => { held.push(() => resolve({ series })); });
        };
        for (const modified of [2, 3]) {
            partials({ modified });
            await check();
        }
        expect(held).toHaveLength(2);
        await act(async () => { held[1](); });
        expect(gr()).toEqual(['3']);
        await act(async () => { held[0](); });
        expect(gr()).toEqual(['3']);
    });

    it.each([1, 2])('waits to list a new save while hidden (checks %i)', async (checks) => {
        await watchGr();
        await open('Dashboard');
        server.files.data = folder('data', 2);
        for (let i = 0; i < checks; i += 1) {
            await askedBy(check);
            expect(asked('files')).toBe(2); // App and the Dashboard
            expect(asked('plot/data')).toBe(0);
        }
        await askedBy(() => openPage('Bond Geometry'));
        expect(asked('files')).toBe(checks === 1 ? 1 : 0);
        expect(asked('plot/data')).toBe(1);
        expect(gr()).toEqual(['data2']);
    });

    it('reads only the last change on showing a hidden page', async () => {
        await watchGr();
        await open('Dashboard');
        server.asked = [];
        for (const modified of [2, 3]) {
            partials({ modified });
            peak(String(modified));
            await check();
        }
        expect(asked('plot/data')).toBe(0);
        await openPage('Bond Geometry');
        expect(asked('plot/data')).toBe(1);
        expect(gr()).toEqual(['3']);
    });

    it('keeps following the model the server opened when a new log confirms it', async () => {
        // The first model by name has no atoms. The server opened box.
        server.files.data = [
            { ...folder('data')[0], name: 'a.rmc6f', path: 'data/a.rmc6f' },
            { ...folder('data')[1], name: 'a_PDFpartials.csv', path: 'data/a_PDFpartials.csv' },
            ...folder('data').slice(0, 2),
        ];
        await load();
        await watchGr();
        expect(gr()).toEqual(['data1']);
        server.files.data = [...server.files.data, folder('data')[2]];
        partials({ modified: 2 });
        peak('second');
        await check();
        expect(gr()).toEqual(['second']);
    });

    it('waits for the new model when a log switches runs during a read', async () => {
        const both = folder('data').slice(0, 2).map((file) => ({
            ...file, name: file.name.replace('box', 'a'), path: file.path.replace('box', 'a'),
        }));
        server.files.data = [...folder('data'), ...both];
        await watchGr();
        const old = Promise.withResolvers();
        const next = Promise.withResolvers();
        const paths = [];
        server.hold = (kind, params) => {
            if (kind === 'plot/data') {
                paths.push(params.path);
                if (params.path.includes('box_')) return old.promise;
            }
            return kind === 'structure' && paths.length ? next.promise : null;
        };
        partials({ modified: 2 });
        await check();
        expect(paths).toEqual(['data/box_PDFpartials.csv']);
        const answer = server.answer;
        server.answer = (kind, dir) => (kind === 'structure'
            ? { ...answer(kind, dir), source: 'data/a.rmc6f' } : answer(kind, dir));
        server.files.data = [...server.files.data, { ...folder('data')[2], name: 'a-00.log', path: 'data/a-00.log' }];
        await check();
        await act(async () => { old.resolve(); });
        expect(gr()).toEqual([]);
        expect(paths).toHaveLength(1);
        await act(async () => { next.resolve(); });
        expect(paths).toEqual(['data/box_PDFpartials.csv', 'data/a_PDFpartials.csv']);
        expect(gr()).toEqual(['data1']);
    });

    it('ignores the old folder while the new one waits for its model', async () => {
        await watchGr();
        const old = Promise.withResolvers();
        const next = Promise.withResolvers();
        server.hold = (kind, params) => {
            if (kind === 'plot/data' && params.path.startsWith('data/')) return old.promise;
            return kind === 'structure' && params.dir === 'b' ? next.promise : null;
        };
        partials({ modified: 2 });
        await check();
        expect(asked('plot/data')).toBe(2);
        await loadFolder('b');
        expect(gr()).toEqual([]);
        await act(async () => { old.resolve(); });
        expect(gr()).toEqual([]);
        await act(async () => { next.resolve(); });
        expect(gr()).toEqual(['b1']);
    });

    it.each(['a check', 'a Load', 'opening the page again'])('asks for a refused file once more when it changed: %s', async (how) => {
        if (how !== 'a Load') await liveData();
        await openPage('Bond Geometry');
        failing('plot/data', 400);
        server.files.data = folder('data', 2, 2);
        partials({ modified: 2, size: 0 });
        await (how === 'a Load' ? load() : check());
        await settle();
        expect(problems()).toHaveLength(1);
        // Nothing of that file changed: not asked again, by a log line, a check or a Load.
        expect((await askedBy(async () => {
            for (let i = 3; i < 6; i += 1) {
                server.files.data = server.files.data.map((file) => (file.name.endsWith('.log') ? { ...file, size: i } : file));
                await (how === 'a Load' ? load() : check());
            }
            await load();
        })).filter((kind) => kind !== 'structure')).toEqual([]);
        // Gone for a moment, then whole.
        const whole = server.files.data;
        server.files.data = whole.filter((file) => !file.name.includes('partials'));
        await (how === 'a Load' ? load() : check());
        server.files.data = whole;
        partials({ modified: 3, size: 500 });
        server.fail = null;
        if (how === 'opening the page again') await open('Dashboard');
        const again = await askedBy(() => (how === 'a Load' ? load() : check()));
        expect(again.filter((kind) => kind === 'plot/data')).toHaveLength(how === 'opening the page again' ? 0 : 1);
        if (how === 'opening the page again') await openPage('Bond Geometry');
        expect(problems()).toHaveLength(0);
        expect(drawn('plot/data')).toEqual(['data2']);
        expect((await askedBy(async () => { await check(); await check(); })).filter((kind) => kind !== 'structure')).toEqual([]);
    });

    it('a refused file that changes and is refused again keeps its line', async () => {
        await liveData();
        failing('plot/data', 400);
        await openPage('Bond Geometry');
        for (let i = 2; i < 5; i += 1) {
            partials({ modified: i });
            expect((await askedBy(check)).filter((kind) => kind === 'plot/data')).toHaveLength(1);
            expect(problems()).toHaveLength(1);
        }
    });

    it('the readout and the map end together before they are asked again', async () => {
        await liveData();
        const held = [];
        // The readout is asked with smoothing 0; the map takes its time.
        server.fail = (kind, params) => (kind === 'pca/orientation' && !params.smoothing ? 500 : null);
        server.hold = (kind, params) => (kind === 'pca/orientation' && params.smoothing ? new Promise((resolve) => { held.push(resolve); }) : null);
        await openPage('Displacement Directions');
        for (let i = 0; i < 8; i += 1) await check();
        expect(held).toHaveLength(1);
        await act(async () => { held[0](); });
        expect(problems()).toHaveLength(1);
        server.fail = null;
        await check();
        expect(held).toHaveLength(2);
        await act(async () => { held[1](); });
        expect(problems()).toHaveLength(0);
        expect(drawn('pca/orientation')).toEqual(['data1']);
    });

    it.each([
        ['map', 'readout', 400, 500], ['map', 'readout', 500, 400], ['readout', 'map', 400, 500], ['readout', 'map', 500, 400],
    ])('a refusal of either direction request is the outcome: the %s first, then the %s (%i, %i)', async (first, _, early, late) => {
        await liveData();
        const isFirst = (params) => Boolean(params.smoothing) === (first === 'map');
        let release;
        server.fail = (kind, params) => (kind === 'pca/orientation' ? (isFirst(params) ? early : late) : null);
        server.hold = (kind, params) => (kind === 'pca/orientation' && !isFirst(params) ? new Promise((resolve) => { release = resolve; }) : null);
        await openPage('Displacement Directions');
        await act(async () => { release(); });
        expect(problems()).toHaveLength(1);
        expect(await askedBy(async () => { for (let i = 0; i < 4; i += 1) await check(); })).toEqual([]);
    });

    it('a refused file that was gone from a listing is asked for once when it is back, though it looks the same', async () => {
        await liveData();
        failing('plot/data', 400);
        await openPage('Bond Geometry');
        const whole = server.files.data;
        server.files.data = whole.filter((file) => !file.name.includes('partials'));
        const ofPartials = async (action) => (await askedBy(action)).filter((kind) => kind === 'plot/data');
        expect(await ofPartials(async () => { await check(); await check(); })).toEqual([]);
        server.files.data = whole;
        expect(await ofPartials(check)).toHaveLength(1);
        // Refused again, and there all the time since.
        expect(await ofPartials(async () => { await check(); await check(); })).toEqual([]);
        server.files.data = whole.filter((file) => !file.name.includes('partials'));
        await check();
        server.files.data = whole;
        server.fail = null;
        await check();
        expect(problems()).toHaveLength(0);
        expect(drawn('plot/data')).toEqual(['data1']);
    });

    it.each(CASES)('%s: a Load while %s is on its way counts when that request fails, once', async (page, kind) => {
        const held = [];
        server.hold = (one) => (one === kind ? new Promise((resolve) => { held.push(resolve); }) : null);
        await openPage(page);
        let left = held.length;
        expect(left).toBeGreaterThan(0);
        // The Dashboard asks for its own structure.
        server.hold = null;
        await load();
        await load();
        // What was on its way fails; what is asked after it does not.
        server.fail = (one) => (one === kind && left-- > 0 ? 500 : null);
        const again = await askedBy(async () => { await act(async () => { held.forEach((answer) => answer()); }); await settle(); });
        expect(again).toContain(kind);
        expect(problems()).toHaveLength(0);
        expect(await askedBy(async () => { await check(); await check(); })).toEqual([]);
    });

    it('a Load while a request is on its way that fails for good adds one request, not more', async () => {
        const held = [];
        server.hold = (kind) => (kind === 'pca/sites' ? new Promise((resolve) => { held.push(resolve); }) : null);
        failing('pca/sites');
        await openPage('PCA Ellipsoid');
        await load();
        server.hold = null;
        expect(await askedBy(async () => { await act(async () => { held[0](); }); await settle(); await check(); })).toEqual(['pca/sites']);
        expect(problems()).toHaveLength(1);
    });

    it('drops the old sites and shows the refusal when a new save has no table', async () => {
        await liveData();
        await open('Displacement Directions');
        expect(drawn('pca/sites')).toEqual(['data1']);
        failing('pca/sites', 400);
        server.files.data = folder('data', 2);
        await check();
        expect(drawn('pca/sites')).toEqual([]);
        expect(problems()[0].textContent).toContain('pca/sites failed');
    });

    it('a bad lattice row stops only the PCA page until the next save', async () => {
        const logged = vi.spyOn(console, 'error').mockImplementation(() => {});
        await liveData();
        failing('pca/sites', { shape: { ...ANSWERS['pca/sites'], latticeVectors: [null, UNIT[1], UNIT[2]] } });
        await open('PCA Ellipsoid');
        expect(logged).toHaveBeenCalled();
        expect(inView().textContent).toContain('Try again');
        expect(asked('pca/sites')).toBe(1);
        await open('Dashboard');
        await check();
        await open('PCA Ellipsoid');
        expect(asked('pca/sites')).toBe(1);
        server.fail = null;
        server.files.data = folder('data', 2);
        await check();
        await settle();
        expect(drawn('pca/sites')).toEqual(['data2']);
        expect(asked('pca/sites')).toBe(2);
    });

    it.each(['Bond Geometry', 'PCA Ellipsoid', 'Displacement Directions'])(
        '%s keeps sites for a save and clears them for another folder', async (page) => {
            await liveData();
            await open(page);
            expect(drawn('pca/sites')).toEqual(['data1']);
            let release;
            server.hold = (kind) => (kind === 'pca/sites' ? new Promise((resolve) => { release = resolve; }) : null);
            server.files.data = folder('data', 2);
            await check();
            expect(drawn('pca/sites')).toEqual(['data1']);
            await act(async () => { release(); });
            expect(drawn('pca/sites')).toEqual(['data2']);
            await loadFolder('b');
            expect(drawn('pca/sites')).toEqual([]);
            await act(async () => { release(); });
            expect(drawn('pca/sites')).toEqual(['b1']);
        }
    );

    it('Bond Geometry keeps the model card until the sites change, and clears it on a folder switch', async () => {
        await liveData();
        await openPage('Bond Geometry');
        expect(drawn('structure')).toEqual(['data1']);
        const held = [];
        const sites = Promise.withResolvers();
        server.hold = (kind) => {
            if (kind === 'pca/sites') return sites.promise;
            if (kind === 'structure') return new Promise((resolve) => { held.push(resolve); });
        };
        server.files.data = folder('data', 2);
        await check();
        expect(drawn('structure')).toEqual(['data1']);
        await act(async () => sites.resolve());
        expect(drawn('structure')).toEqual([]);
        expect(reload()).toBeUndefined();
        await act(async () => { held.splice(0).forEach((answer) => answer()); });
        expect(drawn('structure')).toEqual(['data2']);
        await loadFolder('b');
        expect(drawn('structure')).toEqual([]);
        await act(async () => { held.splice(0).forEach((answer) => answer()); });
        await settle();
        expect(drawn('structure')).toEqual(['b1']);
    });

    it.each([500, 'cut off'])('Bond Geometry: a listing that failed (%s) is no word on the partials', async (status) => {
        failing('files', status);
        await openPage('Bond Geometry');
        expect(problems()).toHaveLength(1);
        expect(inView().textContent).toContain('The partial g(r) could not be loaded.');
        server.fail = null;
        await load();
        expect(problems()).toHaveLength(0);
        expect(drawn('plot/data')).toEqual(['data1']);
    });

    it.each(Object.keys(PAGES))('%s comes back after the server was away', async (page) => {
        await liveData();
        server.isUp = false;
        await openPage(page);
        // One line, not one for each request.
        expect(problems()).toHaveLength(1);
        for (let i = 0; i < 3; i += 1) await check();
        server.isUp = true;
        await check();
        await settle();
        expect(problems()).toHaveLength(0);
        expect(PAGES[page].flatMap(drawn).every((text) => text === 'data1')).toBe(true);
        expect(PAGES[page].flatMap(drawn).length).toBeGreaterThan(0);
    });

    it('asks nothing of a folder without a model', async () => {
        server.files.data = folder('data').slice(1);
        server.fail = (kind) => (['files', 'plot/metadata'].includes(kind) ? null : 404);
        await load();
        await liveData();
        await open('PCA Ellipsoid');
        expect(await askedBy(async () => { for (let i = 0; i < 4; i += 1) await check(); })).toEqual([]);
        expect(problems()).toHaveLength(1);
    });

    it('asks once while the answer is on its way', async () => {
        await liveData();
        failing('pca/sites');
        await open('PCA Ellipsoid');
        const held = [];
        server.hold = (kind) => (kind === 'pca/sites' ? new Promise((resolve) => { held.push(resolve); }) : null);
        const [line] = problems();
        for (let i = 0; i < 6; i += 1) await check();
        expect(held).toHaveLength(1);
        // What failed stays said, in the same line, until the answer comes.
        expect(problems()[0]).toBe(line);
        server.fail = null;
        await act(async () => { held[0](); });
        await settle();
        expect(drawn('pca/sites')).toEqual(['data1']);
    });

    it.each(Object.keys(PAGES))('%s: never shows a folder left while it was asked for again', async (page) => {
        await liveData();
        server.fail = (kind) => (PAGES[page].includes(kind) && kind !== 'files' ? 500 : null);
        await openPage(page);
        const held = [];
        server.fail = null;
        server.hold = (kind) => (PAGES[page].includes(kind) && kind !== 'files' ? new Promise((resolve) => { held.push(resolve); }) : null);
        await check();
        expect(held.length).toBeGreaterThan(0);
        server.hold = null;
        await loadFolder('b');
        await settle();
        await act(async () => { held.forEach((answer) => answer()); });
        await settle();
        const shown = PAGES[page].flatMap(drawn);
        expect(shown.length).toBeGreaterThan(0);
        expect(shown.every((text) => text === 'b1')).toBe(true);
    });

    it('asks as often as before while nothing fails: pages opened, a slider moved, saves', async () => {
        const opened = {};
        for (const page of Object.keys(PAGES)) {
            await askedBy(() => open(page));
            opened[page] = [...server.asked].sort();
        }
        expect(opened).toEqual({
            'Atomic Density': ['kde/slice', 'structure'],
            'Bond Geometry': ['files', 'pca/sites', 'plot/data', 'structure'],
            'PCA Ellipsoid': ['pca/kde', 'pca/sites'],
            'Displacement Directions': ['pca/orientation', 'pca/orientation', 'pca/sites'],
        });
        await liveData();
        const slide = () => act(async () => {
            const slider = container.querySelector('.workspace-page.is-active input[type="range"]');
            Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set.call(slider, slider.min);
            slider.dispatchEvent(new Event('input', { bubbles: true }));
            await vi.advanceTimersByTimeAsync(200);
        });
        await open('Atomic Density');
        expect(await askedBy(slide)).toEqual(['kde/slice']);
        server.files.data = folder('data', 1, 2);
        // A log line: the Dashboard's own plot, no page and no model.
        expect(await askedBy(check)).toEqual([]);
        const counts = (list) => Object.fromEntries([...new Set(list)].sort().map((kind) => [kind, list.filter((one) => one === kind).length]));
        const saves = await askedBy(async () => {
            for (let i = 2; i < 5; i += 1) {
                server.files.data = folder('data', i, i);
                await check();
                await settle();
            }
        });
        expect(counts(saves)).toEqual({
            'kde/slice': 3, 'pca/kde': 3, 'pca/orientation': 6, 'pca/sites': 9, structure: 12,
        });
        // Bond Geometry was hidden for all three saves.
        expect(await askedBy(() => openPage('Bond Geometry'))).toEqual(['plot/data']);
        expect(gr()).toEqual(['data4']);
    });

    // The Dashboard page shows its error; a new log line made it draw again.
    const failDashboard = async (next) => {
        vi.spyOn(console, 'error').mockImplementation(() => {});
        server.isUndrawable = true;
        server.files.data = folder('data', 1, 2);
        await next();
        await settle();
        expect(container.textContent).toContain('This page could not be displayed.');
    };

    it.each(['Live Data', 'Load'])('follows partials rewritten alone while the Dashboard has failed: %s', async (mode) => {
        const next = mode === 'Load' ? load : check;
        if (mode === 'Live Data') await liveData();
        await openPage('Bond Geometry');
        await failDashboard(next);
        for (const modified of [2, 3]) {
            partials({ modified });
            peak(`save ${modified}`);
            await askedBy(next);
            await settle();
            expect.soft(gr()).toEqual([`save ${modified}`]);
            expect.soft(asked('plot/data')).toBe(1);
            // App's; the Dashboard that tries again takes it.
            expect(asked('files')).toBe(1);
        }
        expect(await askedBy(next)).toEqual(mode === 'Load' ? ['structure'] : []);
        // The Dashboard is back: one read for one save, as before.
        server.isUndrawable = false;
        await load();
        expect(container.textContent).not.toContain('This page could not be displayed.');
        partials({ modified: 4 });
        peak('save 4');
        const again = await askedBy(async () => { await next(); await next(); await settle(); });
        expect(again.filter((kind) => kind === 'plot/data')).toHaveLength(1);
        expect(gr()).toEqual(['save 4']);
        if (mode === 'Load') return;
        // And one that fails keeps its pace: at the save, then 1, 3 and 7 checks later.
        failing('plot/data');
        partials({ modified: 5 });
        const at = [];
        for (let i = 0; i < 9; i += 1) if ((await askedBy(check)).includes('plot/data')) at.push(i);
        expect(at).toEqual([0, 1, 3, 7]);
    });

    it('asks nothing more of a folder left while the Dashboard has failed', async () => {
        await failDashboard(load);
        failing('pca/sites');
        await openPage('PCA Ellipsoid');
        expect((await askedBy(() => loadFolder('b'))).filter((kind) => kind === 'pca/sites')).toHaveLength(1);
    });

    it.each(CASES)('%s: %s is asked for again while the Dashboard has failed', async (page, kind) => {
        await liveData();
        await failDashboard(check);
        failing(kind);
        await openPage(page);
        expect(problems()).toHaveLength(1);
        server.fail = null;
        expect(await askedBy(check)).toContain(kind);
        await settle();
        expect(problems()).toHaveLength(0);
    });

    const recover = () => { server.isUndrawable = false; };
    const listingFails = () => {
        const answer = server.answer;
        server.answer = (kind, dir) => {
            if (kind !== 'files') return answer(kind, dir);
            server.answer = answer;
            throw new Error('busy');
        };
    };

    it('a request that keeps failing is asked for once on each Load while the Dashboard has failed', async () => {
        await failDashboard(load);
        failing('pca/sites');
        await openPage('PCA Ellipsoid');
        for (let i = 0; i < 5; i += 1) expect((await askedBy(load)).filter((kind) => kind === 'pca/sites')).toHaveLength(1);
    });

    it.each([false, true])('the Dashboard that is back on a Load brings the partials rewritten alone (App\'s listing fails: %s)', async (fails) => {
        await openPage('Bond Geometry');
        await failDashboard(load);
        recover();
        partials({ modified: 2 });
        peak('new');
        if (fails) listingFails();
        await askedBy(load);
        await settle();
        expect(container.textContent).not.toContain('This page could not be displayed.');
        expect(gr()).toEqual(['new']);
        expect(asked('plot/data')).toBe(1);
    });

    it.each([false, true])('the Dashboard that is back on a Load asks again for what failed (App\'s listing fails: %s)', async (fails) => {
        await failDashboard(load);
        failing('pca/sites');
        await openPage('PCA Ellipsoid');
        // Once more in vain: a check would now let it wait, a Load does not.
        await load();
        server.fail = null;
        recover();
        if (fails) listingFails();
        expect((await askedBy(load)).filter((kind) => kind === 'pca/sites')).toHaveLength(1);
        await settle();
        expect(problems()).toHaveLength(0);
    });

    it('a Dashboard that failed in one folder asks nothing twice in the next', async () => {
        await failDashboard(load);
        recover();
        await openPage('PCA Ellipsoid');
        // Nobody can list folder b, then the Load after it can.
        server.fail = (kind) => (['files', 'pca/sites'].includes(kind) ? 500 : null);
        await loadFolder('b');
        failing('pca/sites');
        expect((await askedBy(load)).filter((kind) => kind === 'pca/sites')).toHaveLength(1);
    });

    it('a failed Dashboard: a new save asks once for a request that failed', async () => {
        await liveData();
        await failDashboard(check);
        failing('pca/sites');
        await openPage('PCA Ellipsoid');
        server.files.data = folder('data', 2, 2);
        expect((await askedBy(check)).filter((kind) => kind === 'pca/sites')).toHaveLength(1);
    });

    // A Dashboard's own listing, asked for because App got none, that answers late with the first save.
    const listingLate = () => {
        const late = Promise.withResolvers();
        const answer = server.answer;
        let listings = 0;
        server.answer = (kind, dir) => {
            if (kind !== 'files') return answer(kind, dir);
            listings += 1;
            if (listings === 1) throw new Error('busy');
            server.answer = answer;
            return late.promise;
        };
        return (dir) => late.resolve({ files: folder(dir, 1) });
    };

    it.each([false, true])('a late listing of an opening counts no older state (first file restored: %s)', async (restored) => {
        await openPage('PCA Ellipsoid');
        const release = listingLate();
        await loadFolder('b');
        server.files.b = folder('b', 2);
        await liveData();
        await liveData();
        expect(drawn('pca/sites')).toEqual(['b2']);
        expect(await askedBy(() => act(async () => { release('b'); }))).not.toContain('pca/sites');
        if (restored) server.files.b = folder('b', 1);
        const again = await askedBy(load);
        expect(drawn('pca/sites')).toEqual([restored ? 'b1' : 'b2']);
        expect(again.filter((kind) => kind === 'pca/sites')).toHaveLength(restored ? 1 : 0);
    });

    it('two quick Loads: the older answer, before React draws the newer one, counts nothing', async () => {
        await openPage('PCA Ellipsoid');
        const release = listingLate();
        await load();
        server.files.data = folder('data', 2);
        const newer = Promise.withResolvers();
        server.hold = (kind) => (kind === 'files' ? newer.promise : null);
        await load();
        server.hold = null;
        const again = await askedBy(async () => {
            await act(async () => {
                newer.resolve();
                await vi.advanceTimersByTimeAsync(0);
                release('data');
                await vi.advanceTimersByTimeAsync(0);
            });
            await settle();
        });
        expect(again.filter((kind) => kind === 'pca/sites')).toHaveLength(1);
        expect(drawn('pca/sites')).toEqual(['data2']);
        expect(await askedBy(load)).toEqual([]);
    });

    // The listings of these numbers, from now on, wait: each answers with the folder as it was when it was asked for.
    const lateListings = (...numbers) => {
        const { answer } = server;
        const late = {};
        let listings = 0;
        server.answer = (kind, dir) => {
            const now = answer(kind, dir);
            if (kind !== 'files') return now;
            listings += 1;
            if (!numbers.includes(listings)) return now;
            const { promise, resolve } = Promise.withResolvers();
            late[listings] = () => resolve(now);
            return promise;
        };
        return (number) => askedBy(async () => { await act(async () => { late[number](); }); await settle(); });
    };
    const newPlot = () => { server.files.data = [...server.files.data, { ...folder('data')[0], name: 'box_FQ1.csv', path: 'data/box_FQ1.csv', plotKind: 'xray_sq' }]; };
    const pcaReads = (kinds) => kinds.filter((kind) => kind === 'pca/sites').length;

    it('a Load that answers after a newer check takes no plot off the screen and counts no save again', async () => {
        await load();
        await openPage('PCA Ellipsoid');
        await open('Dashboard');
        await liveData();
        const release = lateListings(1);
        await load();
        server.files.data = folder('data', 2);
        newPlot();
        expect(pcaReads(await askedBy(check))).toBe(1);
        expect(drawn('plot')).toContain('box_FQ1.csv');
        expect(await release(1)).toEqual([]);
        await liveData();
        expect(drawn('plot')).toContain('box_FQ1.csv');
        expect(await askedBy(load)).toEqual([]);
        await openPage('PCA Ellipsoid');
        expect(drawn('pca/sites')).toEqual(['data2']);
    });

    it('an opening\'s listing without partials that answers last leaves the curve of a newer one', async () => {
        const whole = folder('b', 2);
        server.files.b = folder('b').filter((file) => !file.name.includes('partials'));
        const release = lateListings(1);
        listingFails();
        await loadFolder('b');
        server.files.b = whole;
        await liveData();
        await liveData();
        await openPage('Bond Geometry');
        expect(gr()).toEqual(['b2']);
        expect(await release(1)).not.toContain('plot/data');
        expect(gr()).toEqual(['b2']);
        await load();
        expect(gr()).toEqual(['b2']);
    });

    // Its answer to `kind` waits, and it fails to draw meanwhile: what it still says is about the files before.
    const goneDashboard = async (kind) => {
        vi.spyOn(console, 'error').mockImplementation(() => {});
        const late = Promise.withResolvers();
        server.isUndrawable = true;
        server.hold = (one) => (one === kind ? late.promise : null);
        server.files.data = folder('data', 2, 2);
        await load();
        expect(container.textContent).toContain('This page could not be displayed.');
        server.hold = null;
        recover();
        return () => askedBy(async () => { await act(async () => { late.resolve(); }); await settle(); });
    };

    it('a Dashboard that failed counts no save again when its last answers come', async () => {
        await openPage('PCA Ellipsoid');
        const release = await goneDashboard('plot/metadata');
        server.files.data = folder('data', 3, 2);
        listingFails();
        expect(pcaReads(await askedBy(load))).toBe(1);
        expect(pcaReads(await release())).toBe(0);
        expect(pcaReads(await askedBy(load))).toBe(0);
        expect(drawn('pca/sites')).toEqual(['data3']);
    });

    it.each([
        ['before App\'s listing', false, true], ['after App\'s listing', false, false],
        ['before the Dashboard\'s own listing', true, true], ['after the Dashboard\'s own listing', true, false],
    ])('a folder left and opened again takes no answer to the Dashboard of the first time: %s', async (_, fails, isBefore) => {
        await openPage('PCA Ellipsoid');
        const release = await goneDashboard('structure');
        await loadFolder('b');
        server.files.data = folder('data', 3, 2);
        const listed = lateListings(1);
        if (fails) listingFails();
        await loadFolder('data');
        if (isBefore) expect(pcaReads(await release())).toBe(0);
        await listed(1);
        if (!isBefore) expect(await release()).toEqual([]);
        expect(await askedBy(load)).toEqual([]);
        expect(await everyPage()).toEqual({ ...everyPageAt('data3') });
    });

    it('a folder that no Load can list says so, also when an older listing of it comes last', async () => {
        const release = lateListings(1);
        listingFails();
        await loadFolder('b');
        await open('Dashboard');
        failing('files');
        await load();
        await release(1);
        expect(problems()[0].textContent).toContain('files failed');
        expect(container.textContent).not.toContain('Loading');
    });

    // Two models: `a` is the open one while its log is there.
    const twoModels = () => {
        const { answer } = server;
        const rename = (file) => ({ ...file, name: file.name.replace('box', 'a'), path: file.path.replace('box', 'a') });
        const [model, , log] = folder('data').map(rename);
        const show = (hasLog) => { server.files.data = [...folder('data'), model, ...(hasLog ? [log] : [])]; };
        const open = (dir) => (server.files[dir].some((file) => file.name === 'a-00.log') ? 'a' : 'box');
        server.answer = (kind, dir) => (kind === 'files' ? answer(kind, dir) : { ...answer(kind, dir), of: open(dir), source: `${dir}/${open(dir)}.rmc6f` });
        show(false);
        return show;
    };

    it('every page is back on the first model when the log of a second one goes while the titles are slow', async () => {
        const show = twoModels();
        await load();
        await openPage('PCA Ellipsoid');
        const titles = Promise.withResolvers();
        server.hold = (kind) => (kind === 'plot/metadata' ? titles.promise : null);
        show(true);
        await load();
        expect(drawn('pca/sites')).toEqual(['a']);
        server.hold = null;
        show(false);
        await load();
        await act(async () => { titles.resolve(); });
        await load();
        await openPage('Dashboard');
        expect(drawn('structure')).toEqual(['box']);
        await openPage('PCA Ellipsoid');
        expect(drawn('pca/sites')).toEqual(['box']);
    });

    // The app has no listing of its own; the late one is of a check that Live Data, switched off again, ended.
    it.each([['the app\'s', 1], ['the Dashboard\'s', 2]])('every page follows the model on screen after %s check was dropped', async (_, late) => {
        const show = twoModels();
        await load();
        await openPage('PCA Ellipsoid');
        const structure = Promise.withResolvers();
        server.hold = (kind) => (kind === 'structure' ? structure.promise : null);
        show(true);
        listingFails();
        await load();
        server.files.data = server.files.data.map((file) => (file.name === 'a-00.log' ? { ...file, size: 2 } : file));
        let listings = 0;
        server.fail = (kind) => (kind === 'files' && (listings += 1) !== late ? 500 : null);
        const release = lateListings(1);
        await liveData();
        if (late > 1) await check();
        await liveData();
        await release(1);
        await act(async () => { structure.resolve(); });
        await settle();
        expect(drawn('pca/sites')).toEqual(['a']);
        await openPage('Dashboard');
        expect(drawn('structure')).toEqual(['a']);
    });

    it('a new save whose model the server refuses is asked for once', async () => {
        await openPage('PCA Ellipsoid');
        failing('structure', 400);
        server.files.data = folder('data', 2);
        listingFails();
        const kinds = await askedBy(load);
        expect(kinds.filter((kind) => kind === 'structure')).toHaveLength(1);
        expect(drawn('pca/sites')).toEqual(['data2']);
        // Refused again, and only the log grew: the next save is read as soon as the app sees it.
        server.files.data = folder('data', 2, 2);
        listingFails();
        await load();
        server.fail = null;
        server.files.data = folder('data', 3, 2);
        await liveData();
        await openPage('Dashboard');
        expect(drawn('structure')).toEqual(['data3']);
    });

    it('a new save is read once on the Dashboard when its own check answers after the app\'s', async () => {
        await load();
        await openPage('PCA Ellipsoid');
        await liveData();
        const release = lateListings(1);
        server.files.data = folder('data', 2);
        const kinds = [...await askedBy(check), ...await release(1)];
        expect([kinds.filter((kind) => kind === 'structure').length, pcaReads(kinds)]).toEqual([1, 1]);
        expect(drawn('pca/sites')).toEqual(['data2']);
    });

    it('asks a failing request no more than twice on an opening that the Dashboard had to list itself', async () => {
        await openPage('PCA Ellipsoid');
        failing('pca/sites');
        listingFails();
        // The page's own, and the count of the first save read.
        expect(pcaReads(await askedBy(() => loadFolder('b')))).toBe(2);
    });

    it('a Dashboard that is back and lists a new save itself asks once for a request that failed', async () => {
        await failDashboard(load);
        failing('pca/sites');
        await openPage('PCA Ellipsoid');
        server.fail = null;
        recover();
        server.files.data = folder('data', 2, 2);
        listingFails();
        expect(pcaReads(await askedBy(load))).toBe(1);
        expect(drawn('pca/sites')).toEqual(['data2']);
    });

    it('asks once per save with both files changing and never for a growing log', async () => {
        await watchGr();
        for (let i = 2; i <= 4; i += 1) {
            server.files.data = folder('data', i, i);
            partials({ modified: i });
            await askedBy(check);
            expect(asked('plot/data')).toBe(1);
            expect(gr()).toEqual([`data${i}`]);
            server.files.data = folder('data', i, i + 1);
            partials({ modified: i });
            await askedBy(check);
            expect(asked('plot/data')).toBe(0);
        }
    });

    it('ends with the open folder\'s last save on the page in view, whatever failed in what order', async () => {
        let seed = 11;
        const random = (below) => { seed = (seed * 16807) % 2147483647; return seed % below; };
        const names = Object.keys(PAGES);
        await liveData();
        let page = names[0];
        let dir = 'data';
        let save = 1;
        // The partials' file is being written: refused, until it is whole and its entry another one.
        let isWriting = false;
        let share = 0;
        let stamp = 1;
        const write = (writing) => {
            isWriting = writing;
            stamp += 1;
            server.files[dir] = server.files[dir].map((file) => (file.name.includes('partials') ? { ...file, modified: stamp, size: writing ? 0 : 9 } : file));
        };
        server.fail = (kind) => (isWriting && kind === 'plot/data' ? 400 : random(3) < share ? 500 : null);
        await openPage(page);
        for (let round = 0; round < 4; round += 1) {
            for (let i = 0; i < 8; i += 1) {
                const event = random(8);
                if (event < 2) share = random(3);
                else if (event === 6) write(!isWriting);
                else if (event === 2) { page = names[random(4)]; await openPage(page); }
                else if (event === 3) { save += 1; server.files[dir] = folder(dir, save); }
                else if (event === 4) { dir = dir === 'b' ? 'data' : 'b'; await loadFolder(dir); }
                else if (event === 5) await load();
                await check();
            }
            share = 0;
            if (isWriting) write(false);
            // The longest pause is ten checks.
            for (let i = 0; i < 11; i += 1) await check();
            await settle();
            expect(problems()).toHaveLength(0);
            const shown = PAGES[page].flatMap(drawn);
            expect(shown.length).toBeGreaterThan(0);
            expect(new Set(shown)).toEqual(new Set([label(dir)]));
        }
    });
});
