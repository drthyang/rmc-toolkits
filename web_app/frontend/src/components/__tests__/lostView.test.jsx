// @vitest-environment jsdom
// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// A 3D view whose WebGL context the browser took away (or never gave) says so,
// comes back with the same content and camera, and saves no empty picture:
// useSceneRenderer.js and LostView.jsx under each of the app's 3D views. jsdom
// has no WebGL, so the renderer is a stand-in whose context the test takes.

import React, { act } from 'react';
import { createRoot } from 'react-dom/client';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import * as THREE from 'three';

const gl = vi.hoisted(() => ({ made: [], refuse: false }));
vi.mock('three', async (original) => {
    const three = await original();
    return {
        ...three,
        WebGLRenderer: class {
            domElement = document.createElement('canvas');
            lost = false;
            closed = false;
            renders = 0;
            constructor() {
                if (gl.refuse) throw new Error('Error creating WebGL context.');
                gl.made.push(this);
            }
            getContext() { return { isContextLost: () => this.lost }; }
            render(scene, camera) { this.renders += 1; this.scene = scene; this.camera = camera; }
            getSize() { return new three.Vector2(300, 200); }
            getPixelRatio() { return 1; }
            setPixelRatio() {} setSize() {} setScissorTest() {} setViewport() {} setScissor() {}
            dispose() { this.closed = true; }
            // As in a browser: lost at once, the event a task later.
            forceContextLoss() { this.lost = true; setTimeout(() => this.lose(), 0); }
            lose() { this.lost = true; this.domElement.dispatchEvent(new Event('webglcontextlost')); }
            giveBack() { this.lost = false; this.domElement.dispatchEvent(new Event('webglcontextrestored')); }
        },
    };
});
const cloud = vi.hoisted(() => ({ value: null }));
vi.mock('../../useSiteCloud', () => ({ default: () => cloud.value }));
vi.mock('../ModelSummary', () => ({ default: () => null }));
vi.mock('../AppFooter', () => ({ default: () => null }));
vi.mock('../../figureExport', async (original) => ({
    ...(await original()), downloadBlob: vi.fn(), saveCanvasAsPng: vi.fn(async () => 'png'),
}));

const { downloadBlob, saveCanvasAsPng } = await import('../../figureExport');
const { IssueScope, IssueStoreProvider, PageIssues } = await import('../../ui');
const { getViewer } = await import('../../viewer3d');
const { default: FoldedCellPanel } = await import('../FoldedCellPanel');
const { default: SiteStructurePanel } = await import('../SiteStructurePanel');
const { default: OrientationView } = await import('../OrientationView');
const { default: PcaKdePage } = await import('../PcaKdePage');
const { default: StructurePage } = await import('../StructurePage');

// An invented 2 × 2 × 2 box of a 4 Å cubic cell: A at the corner, B at the centre.
const cell = { latticeVectors: [[8, 0, 0], [0, 8, 0], [0, 0, 8]], supercell: [2, 2, 2], elements: ['A', 'B'] };
const structure = {
    ...cell, atomCount: 2, pointCount: 2, points: [{ element: 'A', x: 0, y: 0, z: 0 }, { element: 'B', x: 0.5, y: 0.5, z: 0.5 }],
};
const IDENTITY = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
const site = (referenceNumber, element, at) => ({
    referenceNumber, element, count: 8, siteFractional: at, axes: IDENTITY, rms: [0.1, 0.1, 0.1], semiAxes: [0.2, 0.2, 0.2],
    covariance: IDENTITY, eigenvalues: [0.01, 0.01, 0.01], uIso: 0.01, bIso: 0.8, anisotropy: 1,
});
const sites = { ...cell, sites: [site(1, 'A', [0, 0, 0]), site(2, 'B', [0.5, 0.5, 0.5])] };
const colors = { A: '#aa3333', B: '#3333aa' };
const kde = {
    referenceNumber: 1, element: 'A', grid: 2, axes: IDENTITY, mean: [0, 0, 0], halfWidths: [1, 1, 1], vmax: 1,
    axisCoords: [[-1, 1], [-1, 1], [-1, 1]], density: [0, 0, 0, 0, 0, 0, 0, 1], massLevels: {}, projections: null,
    count: 8, fitCount: 8, mass: 1,
};
const sphere = {
    cellCount: 1, polygons: [[[1, 0, 0], [0, 1, 0], [0, 0, 1]]], centers: [[0.6, 0.6, 0.6]], counts: [4], enhancement: [1],
    zScore: [0], vmax: 1, weight: 'count', smoothing: 0,
};
const noop = () => {};
const run = { name: 'run', files: [], structure, structureFile: null, structurePath: 'run/box.rmc6f' };

// One A–B bond window, and a picked angle range with one bond of each kind.
const bond = new Float32Array([0, 0, 0, 2, 2, 2]);
const network = { sets: [{ segments: bond, window: [3, 4], color: '#2266cc', elements: ['A', 'B'] }], shown: 1, total: 1, limited: false };
const highlight = { lo: 80, hi: 100, ab: bond, abShare: [1], bc: bond, bcShare: [0.5], arcs: null, shown: 1, total: 1 };

const VIEWS = {
    'Bond Geometry: folded cell': <FoldedCellPanel structure={structure} sites={sites} network={network} highlight={highlight} elementColors={colors} />,
    'site picker': <SiteStructurePanel sites={sites} selectedRef={1} elementColors={colors} onSelectSite={noop} />,
    'direction sphere': (
        <OrientationView
            result={sphere} selectedRef={1} frame="cartesian" onFrameChange={noop} colormap="viridis" contrast={1}
            relief={0} showOutline showAxes
        />
    ),
    'PCA density': <PcaKdePage directory="." />,
    'Atomic Density: folded cell': <StructurePage localRun={run} theme="light" />,
};

// A 2D context that takes every call and draws nothing.
const pen = () => new Proxy({}, {
    get: (own, key) => own[key] ?? (() => ({ width: 1, data: new Uint8ClampedArray(64), addColorStop: noop })),
});

// The key listeners OrbitControls puts on the document (capturing ones). One
// left behind pins its canvas, and with it a context Safari still counts.
const keys = new Set();
const watchKeys = () => {
    const { addEventListener: add, removeEventListener: remove } = document;
    vi.spyOn(document, 'addEventListener').mockImplementation(function on(type, listener, options) {
        if (/^key/.test(type) && options?.capture) keys.add(listener);
        return add.call(this, type, listener, options);
    });
    vi.spyOn(document, 'removeEventListener').mockImplementation(function off(type, listener, options) {
        keys.delete(listener);
        return remove.call(this, type, listener, options);
    });
};

let container;
let root;
const settle = () => act(async () => { await new Promise((resolve) => { setTimeout(resolve, 0); }); });
const show = async (page) => {
    act(() => root.render(<IssueStoreProvider><IssueScope page="p"><PageIssues />{page}</IssueScope></IssueStoreProvider>));
    await settle();
};
const live = () => gl.made.filter(({ closed }) => !closed);
const inView = (renderer) => renderer.domElement.closest('.ui-stage');
const notice = (stage) => stage.querySelector('.ui-stage-notice');
const press = (node) => act(async () => { node.click(); });
const drawAgain = (stage) => press(notice(stage).querySelector('button'));
const content = ({ scene }) => {
    const types = [];
    scene.traverse((object) => types.push(object.type));
    return types;
};
const save = async (renderer, option) => {
    const card = inView(renderer).closest('.ui-card');
    await press(card.querySelector('.ui-save__trigger'));
    await press(card.querySelectorAll('[role=menuitem]')[option]);
};

beforeEach(() => {
    globalThis.IS_REACT_ACT_ENVIRONMENT = true;
    gl.made.length = 0;
    gl.refuse = false;
    downloadBlob.mockClear();
    saveCanvasAsPng.mockClear();
    cloud.value = {
        sites, sitesError: null, loadingSites: false, selectedRef: 1, setSelectedRef: noop, selectedEllipsoid: sites.sites[0],
        requestPca: async () => kde, localFile: null, rmc6fText: 'x', ready: true, unitCell: [[4, 0, 0], [0, 4, 0], [0, 0, 4]],
        datasetKey: 'k',
    };
    vi.stubGlobal('Worker', class { postMessage() {} terminate() {} });
    vi.stubGlobal('ResizeObserver', class { observe() {} disconnect() {} });
    vi.spyOn(HTMLElement.prototype, 'clientWidth', 'get').mockReturnValue(300);
    vi.spyOn(HTMLElement.prototype, 'clientHeight', 'get').mockReturnValue(200);
    vi.spyOn(HTMLCanvasElement.prototype, 'getContext').mockImplementation((type) => (type === '2d' ? pen() : null));
    vi.spyOn(HTMLCanvasElement.prototype, 'toBlob').mockImplementation((done) => done(new Blob(['x'])));
    keys.clear();
    watchKeys();
    container = document.body.appendChild(document.createElement('div'));
    root = createRoot(container);
});
afterEach(() => {
    act(() => root.unmount());
    container.remove();
    vi.restoreAllMocks();
    vi.unstubAllGlobals();
});

describe.each(Object.keys(VIEWS))('%s', (name) => {
    // The view's own canvas: the PCA page shows the site picker too.
    const main = () => live().find((r) => (name === 'PCA density' ? inView(r).matches('.pca-canvas') : true));

    it('says that the browser stopped it, and draws the same view again from the same side', async () => {
        await show(VIEWS[name]);
        const first = main();
        const stage = inView(first);
        expect(notice(stage)).toBeNull();
        const before = content(first);
        expect(before.length).toBeGreaterThan(3);
        first.camera.position.multiplyScalar(1.5);
        const position = first.camera.position.toArray();

        act(() => first.lose());
        expect(notice(stage).textContent).toContain('The browser stopped this 3D view.');
        expect(notice(stage).getAttribute('role')).toBe('status');
        await drawAgain(stage);
        await settle();
        const second = main();
        expect(second).not.toBe(first);
        expect(first.closed).toBe(true);
        expect(notice(stage)).toBeNull();
        expect([...stage.querySelectorAll('canvas')]).toEqual([second.domElement]);
        expect(content(second)).toEqual(before);
        second.camera.position.toArray().forEach((value, i) => expect(value).toBeCloseTo(position[i], 9));
    });

    it('leaves no key listener behind: not when it is drawn again, not when it goes', async () => {
        await show(VIEWS[name]);
        const held = keys.size;
        expect(held).toBeGreaterThan(0);
        for (let i = 0; i < 3; i += 1) {
            act(() => main().lose());
            await drawAgain(container.querySelector('.ui-stage-notice').closest('.ui-stage'));
            await settle();
            expect(keys.size).toBe(held);
        }
        await show(null);
        expect(keys.size).toBe(0);
    });

    it('takes the line away when the browser gives the context back', async () => {
        await show(VIEWS[name]);
        const view = main();
        act(() => view.lose());
        act(() => view.giveBack());
        expect(notice(inView(view))).toBeNull();
        expect(main()).toBe(view);
    });

    it.each([['1×', 0], ['3×', 1]])('saves no empty picture of a stopped view (%s)', async (_, option) => {
        await show(VIEWS[name]);
        const view = main();
        act(() => view.lose());
        await save(view, option);
        expect(downloadBlob).not.toHaveBeenCalled();
        expect(saveCanvasAsPng).not.toHaveBeenCalled();
        expect(container.querySelector('.ui-issues').textContent).toContain('no picture was saved');
    });

    it('nor when the context goes while the 3× picture is taken', async () => {
        await show(VIEWS[name]);
        const view = main();
        HTMLCanvasElement.prototype.toBlob.mockImplementation((done) => { view.lost = true; done(new Blob(['x'])); });
        await save(view, 1);
        expect(downloadBlob).not.toHaveBeenCalled();
        expect(container.querySelector('.ui-issues').textContent).toContain('no picture was saved');
    });

    it('says what helps when the browser gives no context at all, and tries again', async () => {
        gl.refuse = true;
        await show(VIEWS[name]);
        const stages = [...container.querySelectorAll('.ui-stage')].filter(notice);
        expect(stages.length).toBeGreaterThan(0);
        stages.forEach((stage) => expect(stage.textContent).toContain('Close other tabs with 3D views, or reload the page.'));
        await drawAgain(stages[0]);
        expect(notice(stages[0])).not.toBeNull();
        const save1 = stages[0].closest('.ui-card').querySelector('.ui-save__trigger');
        if (save1) {
            await press(save1);
            await press(stages[0].closest('.ui-card').querySelector('[role=menuitem]'));
            expect(container.querySelector('.ui-issues').textContent).toContain('no picture was saved');
        }
        gl.refuse = false;
        await drawAgain(stages[0]);
        expect(notice(stages[0])).toBeNull();
        expect(content(live()[0]).length).toBeGreaterThan(3);
    });

    it('closes its contexts when it leaves the page, without a word', async () => {
        await show(VIEWS[name]);
        const all = live();
        await show(null);
        expect(all.every(({ closed, lost }) => closed && lost)).toBe(true);
        expect(live()).toEqual([]);
    });
});

describe('the axis views beside the direction sphere', () => {
    const mini = () => live().find(({ domElement }) => domElement.matches('.orient-multiview-canvas'));

    it('redraws all three panes empty when the histogram is withheld', async () => {
        const page = VIEWS['direction sphere'];
        await show(page);
        const view = mini();
        const before = view.renders;
        expect(content(view)).toContain('Mesh');
        await show(React.cloneElement(page, { result: null, loading: true }));
        expect(view.renders).toBe(before + 3);
        expect(content(view)).not.toContain('Mesh');
        await show(React.cloneElement(page, { result: null, loading: false }));
        expect(content(view)).not.toContain('Mesh');
    });

    it('are drawn again when their context comes back, though nothing redraws them each frame', async () => {
        await show(VIEWS['direction sphere']);
        const view = mini();
        act(() => view.lose());
        expect(notice(inView(view))).not.toBeNull();
        const before = view.renders;
        act(() => view.giveBack());
        expect(view.renders).toBe(before + 3);
    });

    it('and on Draw again', async () => {
        await show(VIEWS['direction sphere']);
        const first = mini();
        const stage = inView(first);
        act(() => first.lose());
        await drawAgain(stage);
        expect(notice(stage)).toBeNull();
        expect(mini()).not.toBe(first);
        expect(mini().renders).toBeGreaterThanOrEqual(3);
    });
});

const slideSlab = (value) => act(() => {
    const slider = [...container.querySelectorAll('label')].find((node) => node.textContent.startsWith('Slice')).querySelector('input');
    Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set.call(slider, String(value));
    slider.dispatchEvent(new Event('input', { bubbles: true }));
});

it('moving the slab redraws the density page\'s cell in the one context it has', async () => {
    await show(VIEWS['Atomic Density: folded cell']);
    const [view] = live();
    const slab = () => content(view).length;
    const before = slab();
    const { scene } = view;
    [0.2, 0.4, 0.6].forEach(slideSlab);
    expect(gl.made).toEqual([view]);
    expect(view.lost).toBe(false);
    expect(view.scene).not.toBe(scene);
    expect(slab()).toBe(before);
    expect(container.querySelectorAll('.three-mount canvas')).toHaveLength(1);
});

it('and lets go of each scene it replaces', async () => {
    await show(VIEWS['Atomic Density: folded cell']);
    const kept = new Set();
    live()[0].scene.traverse(({ geometry, material }) => [geometry, material].filter(Boolean).forEach((part) => {
        kept.add(part);
        part.addEventListener('dispose', () => kept.delete(part));
    }));
    expect(kept.size).toBeGreaterThan(6);
    const held = keys.size;
    slideSlab(0.4);
    expect(kept.size).toBe(0);
    expect(keys.size).toBe(held);
});

// "Draw again" fails once (no context to be had), the content changes, and
// the next one works: `first` and `second` are the two contents.
const failThenChange = async (first, second, stageOf) => {
    await show(first);
    const stage = stageOf();
    const view = live().find((r) => inView(r) === stage);
    view.camera.position.set(7, 8, 9);
    act(() => view.lose());
    gl.refuse = true;
    await drawAgain(stage);
    await show(second());
    gl.refuse = false;
    await drawAgain(stage);
    await settle();
    return live().find((r) => inView(r) === stage).camera.position.toArray();
};
const freshly = async (page, stageOf) => {
    await show(null);
    await show(page);
    return live().find((r) => inView(r) === stageOf()).camera.position.toArray();
};
const bigger = { latticeVectors: [[20, 0, 0], [0, 20, 0], [0, 0, 20]] };
const near = (got, want) => got.forEach((value, i) => expect(value).toBeCloseTo(want[i], 9));

it.each([
    ['folded cell', () => <FoldedCellPanel structure={{ ...structure, ...bigger }} sites={{ ...sites, ...bigger }} elementColors={colors} />,
        <FoldedCellPanel key="a" structure={structure} sites={sites} elementColors={colors} />],
    ['site picker', () => <SiteStructurePanel sites={{ ...sites, ...bigger }} selectedRef={1} elementColors={colors} onSelectSite={noop} />,
        <SiteStructurePanel key="a" sites={sites} selectedRef={1} elementColors={colors} onSelectSite={noop} />],
])('%s: a camera kept for one run is not put on another', async (_, other, first) => {
    const stageOf = () => container.querySelector('.ui-stage');
    const second = () => React.cloneElement(other(), { key: 'a' });
    const back = await failThenChange(first, second, stageOf);
    near(back, await freshly(second(), stageOf));
});

it('PCA density: a camera kept for one site is not put on another', async () => {
    const stageOf = () => container.querySelector('.pca-canvas');
    const second = () => {
        const [, other] = sites.sites;
        cloud.value = {
            ...cloud.value, selectedRef: 2, selectedEllipsoid: other, requestPca: async () => ({ ...kde, referenceNumber: 2, mean: [2, 2, 2] }),
        };
        return <PcaKdePage directory=".." />;
    };
    const back = await failThenChange(<PcaKdePage directory="." />, second, stageOf);
    near(back, await freshly(second(), stageOf));
});

it('the kept camera is used once: a later change of projection does not bring it back', async () => {
    await show(VIEWS['PCA density']);
    const stage = container.querySelector('.pca-canvas');
    const main = () => live().find((r) => inView(r) === stage);
    act(() => main().lose());
    await drawAgain(stage);
    await settle();
    const { camera } = main();
    camera.position.multiplyScalar(2);
    const there = camera.position.toArray();
    await press([...stage.querySelectorAll('button')].find((b) => b.textContent === 'Orthographic'));
    await vi.waitFor(() => expect(main().camera).toBeInstanceOf(THREE.OrthographicCamera));
    near(main().camera.position.toArray(), there);
});

it('the site picker keeps the halos the Copilot drew', async () => {
    await show(<SiteStructurePanel sites={sites} selectedRef={1} elementColors={colors} onSelectSite={noop} cardId="picker" />);
    const plain = content(live()[0]).length;
    act(() => { getViewer('picker').highlightSites([2]); });
    const ringed = content(live()[0]).length;
    expect(ringed).toBeGreaterThan(plain);
    act(() => live()[0].lose());
    await drawAgain(container.querySelector('.ui-stage'));
    expect(content(live()[0])).toHaveLength(ringed);
});

it('the PCA density comes back in the projection and zoom it had', async () => {
    await show(VIEWS['PCA density']);
    const main = () => live().find((r) => inView(r).matches('.pca-canvas'));
    const stage = inView(main());
    await press([...stage.querySelectorAll('button')].find((b) => b.textContent === 'Orthographic'));
    await vi.waitFor(() => expect(main().camera).toBeInstanceOf(THREE.OrthographicCamera));
    const { camera } = main();
    camera.zoom = 2.5;
    act(() => main().lose());
    await drawAgain(stage);
    await vi.waitFor(() => expect(main().camera).toBeInstanceOf(THREE.OrthographicCamera));
    expect(main().camera.zoom).toBe(2.5);
    expect(main().camera.top).toBeCloseTo(camera.top, 9);
});
