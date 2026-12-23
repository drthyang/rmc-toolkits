// @vitest-environment jsdom
// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// Before any run is open: one line says what the app opens, that Demo shows an
// example and where the files are read. A server started without its default
// "data" folder (a fresh clone) shows that line too, not an error about a
// folder nobody chose; a folder the user asked for is still an error.

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { act, useEffect } from 'react';
import { createRoot } from 'react-dom/client';

const state = vi.hoisted(() => ({ staticMode: false, folders: {}, failure: null, chat: null }));

vi.mock('axios', () => ({
    default: {
        get: vi.fn(async (url, { params } = {}) => {
            if (!url.endsWith('/api/files')) throw { response: { status: 404, data: { error: 'No .rmc6f file found' } } };
            if (state.failure) throw state.failure;
            const files = state.folders[params.dir];
            if (!files) throw { response: { status: 404, data: { error: 'Directory not found' } } };
            return { data: { files } };
        }),
        post: vi.fn(async () => ({ data: { path: '/runs/picked' } })),
        isCancel: () => false,
    },
}));
vi.mock('../browserData', async (importOriginal) => ({
    ...(await importOriginal()),
    isStaticMode: () => state.staticMode,
    supportsFileSystemAccess: () => false,
    loadDemoRun: async () => ({
        name: 'Demo run', files: [{ name: 'box_SQ1.csv', path: 'box/box_SQ1.csv', type: 'file', plotKind: 'neutron_sq', plotData: { series: [] } }],
        allFiles: [], structureFile: null, structureError: 'No model structure detected',
    }),
}));
const namedPage = (name) => ({ default: () => <p>{name} page</p> });
vi.mock('../components/StructurePage', () => namedPage('Density'));
vi.mock('../components/BondGeometryPage', () => ({
    default: ({ request }) => <p>Geometry page, asked {request ? request.params.apex : 'nothing'}</p>,
}));
vi.mock('../components/PcaKdePage', () => ({
    default: function EllipsoidPage({ localRun, onSitesChange }) {
        useEffect(() => { if (localRun) onSitesChange({ sites: ['of the Demo'] }); }, [localRun, onSitesChange]);
        return <p>Ellipsoid page</p>;
    },
}));
vi.mock('../components/OrientationPage', () => namedPage('Directions'));
vi.mock('../components/InteractivePlot', () => ({ default: () => null }));
vi.mock('../components/PlotViewer', () => ({ default: () => null }));
vi.mock('../llm', () => ({ CopilotChat: (props) => { state.chat = props; return null; } }));

const { default: App } = await import('../App');
const { detectPlotKind, WATCH_INTERVAL_MS } = await import('../browserData');

globalThis.IS_REACT_ACT_ENVIRONMENT = true;

let host;
let root;
const open = async () => { await act(async () => { root.render(<App />); }); };
const click = async (element) => { await act(async () => { element.click(); }); };
const button = (label) => [...host.querySelectorAll('button')].find((b) => b.textContent.trim() === label);
const line = () => host.querySelector('.first-screen');
const load = async (folder) => {
    const field = host.querySelector('#data-path');
    await act(async () => {
        Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set.call(field, folder);
        field.dispatchEvent(new Event('input', { bubbles: true }));
    });
    await click(button('Load'));
};

beforeEach(() => {
    Object.assign(state, { staticMode: false, folders: {}, failure: null, chat: null });
    host = document.body.appendChild(document.createElement('div'));
    root = createRoot(host);
});
afterEach(async () => {
    await act(async () => { root.unmount(); });
    host.remove();
    vi.useRealTimers();
});

describe('the first screen in the browser build', () => {
    beforeEach(() => { state.staticMode = true; });

    it('names the files, the Demo and where the files are read', async () => {
        await open();
        const text = line().textContent;
        ['.rmc6f', '.log', '.csv', 'Demo', 'read in this browser, not uploaded'].forEach((part) => expect(text).toContain(part));
        expect(text).toContain('A cloud AI model, if you choose one, receives your questions, summaries, analysis results '
            + 'and names (folder or its path, title, material, files), never the files themselves.');
        expect(text).not.toContain('server');
    });

    it('names a file of every kind the Dashboard plots, and none it would not open', async () => {
        await open();
        const names = [...line().querySelectorAll('.ui-info__popover code')].map((code) => code.textContent);
        const kinds = names.filter((name) => !name.endsWith('.rmc6f')).map((name) => detectPlotKind(name.startsWith('name') ? name : `name${name}`));
        expect(new Set(kinds)).toEqual(new Set([
            'r_value', 'xray_sq', 'neutron_sq', 'npdf', 'xpdf', 'pdf_partials', 'bragg', 'exafs_q', 'exafs_r',
        ]));
        // Two names of one kind: neutron and X-ray PDFs.
        expect(names).toEqual(expect.arrayContaining(['_PDF1.csv', '_Xray_PDF1.csv']));
    });

    it('stands in for the Dashboard only: the other pages show themselves', async () => {
        await open();
        for (const [tab, page] of [['Atomic Density', 'Density'], ['Bond Geometry', 'Geometry'], ['PCA Ellipsoid', 'Ellipsoid'], ['Displacement Directions', 'Directions']]) {
            await click(button(tab));
            const shown = host.querySelectorAll('.workspace-page.is-active');
            expect(shown).toHaveLength(1);
            expect(shown[0].textContent).toContain(`${page} page`);
            expect(shown[0].querySelector('.first-screen')).toBeNull();
        }
    });

    it('gives way to a run and comes back when the Demo is closed', async () => {
        await open();
        await click(button('Demo'));
        expect(line()).toBeNull();
        expect(host.textContent).toContain('Loaded 1 plot file');
        await click(button('Demo'));
        expect(line()).not.toBeNull();
    });

    it('leaves the Copilot nothing of a Demo that was closed', async () => {
        await open();
        await act(async () => { state.chat.onOpenChange(true); });
        await click(button('Demo'));
        expect(state.chat.plotFiles).toHaveLength(1);
        await click(button('Demo'));
        expect(state.chat.plotFiles).toHaveLength(0);
    });
});

describe('the first screen with the local server', () => {
    it('shows instead of an error when the default folder does not exist, on every page', async () => {
        await open();
        expect(line().textContent).toContain('read by the app’s own server, not uploaded');
        expect(host.textContent).not.toContain('Directory not found');
        for (const tab of ['Atomic Density', 'Bond Geometry', 'PCA Ellipsoid', 'Displacement Directions']) {
            await click(button(tab));
            expect(line()).not.toBeNull();
            expect(host.textContent).not.toMatch(/(Density|Geometry|Ellipsoid|Directions) page/);
        }
    });

    it('opens the default folder when it exists', async () => {
        state.folders.data = [{ name: 'run', path: '/runs/data/run', type: 'directory', plotKind: null }];
        await open();
        expect(line()).toBeNull();
        expect(host.textContent).toContain('No plot files in this folder.');
    });

    it.each(['no/such/folder', 'data'])('a folder the user loads (%s) and that does not exist is an error', async (folder) => {
        await open();
        await load(folder);
        expect(line()).toBeNull();
        expect(host.textContent).toContain('Directory not found');
    });

    it('a picked folder that has gone since is an error', async () => {
        await open();
        await click(button('Select Folder'));
        expect(line()).toBeNull();
        expect(host.textContent).toContain('Directory not found');
    });

    it('closing the Demo forgets the folder loaded before it, so the missing default is no error', async () => {
        state.folders['runs/a'] = [];
        await open();
        await load('runs/a');
        expect(line()).toBeNull();
        await click(button('Demo'));
        await click(button('Demo'));
        expect(line()).not.toBeNull();
        expect(host.textContent).not.toContain('Directory not found');
    });

    it('closing the Demo keeps none of its site table for the Copilot and no "Show in" for the pages', async () => {
        await open();
        await act(async () => { state.chat.onOpenChange(true); });
        await click(button('Demo'));
        await click(button('PCA Ellipsoid'));
        expect(state.chat.pcaSites).toEqual({ sites: ['of the Demo'] });
        await act(async () => { state.chat.onOpenPage('geometry', { apex: 'B' }); });
        expect(host.textContent).toContain('asked B');
        await click(button('Demo'));
        expect(state.chat.pcaSites ?? null).toBeNull();
        await click(button('Demo'));
        await click(button('Bond Geometry'));
        expect(host.textContent).toContain('asked nothing');
    });

    it.each([
        ['a failing disk', 500, { error: 'Disk failure' }, 'Disk failure'],
        ['a server without this route', 404, { error: 'API endpoint not found: /api/files' }, 'API endpoint not found'],
        ['the 404 page of a proxy', 404, '<html>404 Not Found</html>', 'Could not list the run folder'],
    ])('any other failure of the listing is still reported: %s', async (_, status, data, message) => {
        state.failure = { response: { status, data } };
        await open();
        expect(line()).toBeNull();
        expect(host.textContent).toContain(message);
    });

    it('returns after the Demo, and a default folder that vanishes while open is an error', async () => {
        vi.useFakeTimers();
        await open();
        await click(button('Demo'));
        expect(line()).toBeNull();
        await click(button('Demo'));
        expect(line()).not.toBeNull();

        // Live Data sees the folder appear, then go.
        await click(host.querySelector('.ui-switch-outline input'));
        state.folders.data = [];
        await act(async () => { await vi.advanceTimersByTimeAsync(WATCH_INTERVAL_MS); });
        expect(line()).toBeNull();
        delete state.folders.data;
        await act(async () => { await vi.advanceTimersByTimeAsync(WATCH_INTERVAL_MS); });
        expect(line()).toBeNull();
        expect(host.textContent).toContain('Directory not found');
    });
});
