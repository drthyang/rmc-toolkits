// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang
/* @vitest-environment jsdom */

// A bond window that cuts through a shell says so in the angle card's header,
// for a run opened in the browser and one on the server, with partial g(r)s
// and without. The page's default window, 2–3 Å, cuts the invented octahedra
// (6 Ne at 2.00 Å); 1.6–2.6 Å holds them whole and ends in an empty gap.

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { act } from 'react';
import { createRoot } from 'react-dom/client';
import { cutShellBox, OCTAHEDRA } from '../../__tests__/fixtures/cutShellBox';

const BOX = cutShellBox(OCTAHEDRA);
const state = vi.hoisted(() => ({ partials: true, hold: null, holdModel: null, holdPartials: null }));
const PARTIALS = { name: 'box_PDFpartials.csv', path: 'run/box_PDFpartials.csv', type: 'file', plotKind: 'pdf_partials' };
// The same partials as the text of a picked file, read when its hold is released.
const PARTIALS_FILE = {
    text: async () => {
        await state.holdPartials;
        const [{ x, y }] = BOX.partials.series;
        return `r (Ang), Kr-Kr, Kr-Ne, Ne-Ne\n${x.map((r, i) => [r, 0, y[i], 0].join(' , ')).join('\n')}\n`;
    }
};

// The engine's answer, held back while `state.hold` is set (a slow Compute).
const answer = async (params) => {
    if (state.hold) await state.hold;
    return BOX.triplets(params);
};

vi.mock('axios', () => ({
    default: {
        get: vi.fn(async (url, config) => {
            if (url.endsWith('/api/pca/sites')) return { data: BOX.sites };
            if (url.endsWith('/api/triplets')) return { data: await answer(config.params) };
            if (url.endsWith('/api/files')) return { data: { files: state.partials ? [PARTIALS] : [] } };
            if (url.endsWith('/api/plot/data')) {
                await state.holdPartials;
                return { data: BOX.partials };
            }
            if (url.endsWith('/api/structure')) {
                await state.holdModel;
                return { data: { points: [], ...BOX.structure, elements: ['Kr', 'Ne'], source: 'run/box.rmc6f' } };
            }
            throw new Error(`unexpected ${url}`);
        }),
    },
}));
vi.mock('../../browserData', async (importOriginal) => ({ ...(await importOriginal()), isStaticMode: () => false }));
vi.mock('../../useSiteCloud', async (importOriginal) => {
    const actual = await importOriginal();
    return {
        ...actual,
        default: (props) => (props.localRun
            ? {
                sites: BOX.sites, sitesError: null, loadingSites: false, requestPca: (_, params) => answer(params),
                localFile: {}, rmc6fText: 'model', ready: true, datasetKey: 'local-1',
            }
            : actual.default(props)),
    };
});
// The folded cell's bonds are not under test.
vi.mock('../../bondNetwork', async (importOriginal) => ({ ...(await importOriginal()), foldedCellNetwork: () => null }));
vi.mock('../../useAngleHighlight', () => ({ default: () => ({ highlight: null, onHoverX: null }) }));
vi.mock('../FoldedCellPanel', () => ({ default: () => null }));
vi.mock('../InteractivePlot', () => ({ default: () => null }));
vi.mock('../ModelSummary', () => ({ default: () => null }));

const { default: BondGeometryPage } = await import('../BondGeometryPage');

describe.each(['browser', 'server'])('a bond window that cuts a shell, %s run', (runtime) => {
    let container;
    let root;

    beforeEach(() => {
        globalThis.IS_REACT_ACT_ENVIRONMENT = true;
        state.partials = true;
        state.hold = null;
        state.holdModel = null;
        state.holdPartials = null;
        // The browser run's model reader, for a run whose structure is not read yet.
        globalThis.Worker = class {
            addEventListener(_, listener) { this.listener = listener; }
            removeEventListener() {}
            postMessage({ id }) { state.holdModel.then(() => this.listener({ data: { id, result: BOX.structure } })); }
            terminate() {}
        };
        container = document.createElement('div');
        document.body.appendChild(container);
        root = createRoot(container);
    });

    afterEach(() => {
        act(() => root.unmount());
        container.remove();
        delete globalThis.Worker;
    });

    const localRun = () => ({
        runId: 'local-1',
        structure: state.holdModel ? null : BOX.structure,
        structureFile: { path: 'run/box.rmc6f' },
        files: state.partials ? [{ ...PARTIALS, plotData: state.holdPartials ? undefined : BOX.partials, sourceFile: PARTIALS_FILE }] : [],
    });
    const render = (run) => act(async () => {
        root.render(<BondGeometryPage directory="run" localRun={runtime === 'browser' ? run : null} />);
    });
    const type = (label, value) => act(async () => {
        const element = container.querySelector(`input[aria-label="${label}"]`);
        Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set.call(element, value);
        element.dispatchEvent(new Event('input', { bubbles: true }));
    });
    const compute = () => act(async () => {
        container.querySelector('form').dispatchEvent(new Event('submit', { bubbles: true, cancelable: true }));
    });
    const open = async ({ window = null, partials = true } = {}) => {
        state.partials = partials;
        await render(localRun());
        if (window) {
            await type('A-B window minimum', window[0]);
            await type('A-B window maximum', window[1]);
        }
        await compute();
    };
    const warning = () => container.querySelector('.geom-hero .ui-card__header .geom-window-cut');
    const line = () => warning()?.querySelector('.ui-chip').textContent ?? null;
    const help = () => warning().querySelector('[role="tooltip"]').textContent.replace(/\s+/g, ' ');
    const coordination = () => container.querySelectorAll('[aria-label="Triplet result"] .ui-kpi__value')[1].textContent;

    it('says that only part of the shell is counted, the numbers behind its ?', async () => {
        await open();
        expect(Number.parseFloat(coordination())).toBeCloseTo(BOX.neighbours(2, 3), 2);
        expect(BOX.neighbours(1.6, 2.6)).toBe(6);
        expect(line()).toBe('Only part of the Ne shell is counted');
        expect(line()).not.toMatch(/\d/);
        const text = help();
        expect(text).toContain('Some Ne neighbours of Kr lie just outside the window');
        const [, held, whole] = text.match(/2\.00–3\.00 Å holds (\d\.\d+) Ne per Kr; the whole shell, [\d.]+–[\d.]+ Å in the partial g\(r\), holds (\d\.\d+)/);
        expect(held).toBe(coordination().match(/\d\.\d+/)[0]);
        expect(Math.abs(Number(whole) - 6)).toBeLessThan(0.05);
    });

    it('without partials, says that the window may miss part of it', async () => {
        await open({ partials: false });
        expect(line()).toBe('The window may miss part of the Ne shell');
        expect(help()).toContain('no partial g(r)');
    });

    it.each([true, false])('says nothing for a window that ends in an empty gap (partials: %s)', async (partials) => {
        await open({ window: ['1.6', '2.6'], partials });
        expect(coordination()).toContain('6.00');
        expect(warning()).toBeNull();
    });

    it('says nothing while a new result is computed, then what the new one is', async () => {
        await open();
        expect(warning()).not.toBeNull();
        let release;
        state.hold = new Promise((resolve) => { release = resolve; });
        // The same inputs again, so that only the running compute hides it.
        await compute();
        expect(warning()).toBeNull();
        await act(async () => { release(); });
        expect(warning()).not.toBeNull();
        state.hold = null;
        await type('A-B window minimum', '1.6');
        await compute();
        expect(coordination()).toContain('6.00');
        expect(warning()).toBeNull();
    });

    it.each(['holdModel', 'holdPartials'])('waits for what it compares with (%s), rather than judge by the counts first', async (key) => {
        let release;
        state[key] = new Promise((resolve) => { release = resolve; });
        await open();
        expect(Number.parseFloat(coordination())).toBeLessThan(4);
        expect(warning()).toBeNull();
        await act(async () => {
            release();
            await new Promise((resolve) => { setTimeout(resolve, 10); });
        });
        expect(line()).toBe('Only part of the Ne shell is counted');
    });

    it('goes with the result, on every tab: none before Compute, and none once the inputs changed', async () => {
        await render(localRun());
        expect(warning()).toBeNull();
        await compute();
        expect(warning()).not.toBeNull();
        await act(async () => { container.querySelector('#geom-tab-gr').click(); });
        expect(warning()).not.toBeNull();
        await act(async () => { container.querySelector('#geom-tab-sin').click(); });
        await type('A-B window minimum', '1.6');
        expect(warning()).toBeNull();
        expect(container.querySelector('.geom-hero .ui-card__header').textContent).toContain('inputs changed');
        await type('A-B window minimum', '2');
        expect(warning()).not.toBeNull();
    });
});
