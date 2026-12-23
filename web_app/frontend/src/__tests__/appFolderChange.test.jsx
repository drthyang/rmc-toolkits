// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang
/* @vitest-environment jsdom */

// Which run App.jsx hands its pages when the folder changes: a wrong pick or a
// walk that failed does not end Live Data, a folder opened after the Demo
// replaces it, and another model opened by another run's log is a new
// configuration of the same run, in both runtimes.

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { act } from 'react';
import { createRoot } from 'react-dom/client';
import { inventedRun } from './fixtures/twoRunFolders';

const state = vi.hoisted(() => ({ static: false, dashboard: null, epoch: null, density: null, copilot: null, demo: null }));

vi.mock('axios', () => ({
    default: {
        get: vi.fn(async () => ({ data: { files: [] } })),
        post: vi.fn(async () => ({ data: { path: '/runs/browsed' } })),
        isCancel: () => false,
    },
}));
vi.mock('../browserData', async (importOriginal) => ({
    ...(await importOriginal()),
    isStaticMode: () => state.static,
    supportsFileSystemAccess: () => state.static,
    loadDemoRun: () => state.demo(),
}));
vi.mock('../components/Dashboard', () => ({ default: (props) => { state.dashboard = props; return null; } }));
vi.mock('../components/StructurePage', () => ({ default: ({ dataEpoch, localRun }) => { state.epoch = dataEpoch; state.density = localRun; return null; } }));
vi.mock('../components/BondGeometryPage', () => ({ default: () => null }));
vi.mock('../components/PcaKdePage', () => ({ default: () => null }));
vi.mock('../components/OrientationPage', () => ({ default: () => null }));
vi.mock('../components/AutoStogPage', () => ({ default: () => null }));
vi.mock('../llm', () => ({ CopilotChat: ({ runKey, configKey }) => { state.copilot = { runKey, configKey }; return null; } }));
vi.mock('../useCopilotRun', () => ({
    default: () => ({ props: { plotFiles: [], rValueFile: null, symmetry: null }, tools: [] }),
}));

const { default: App } = await import('../App');
const { makeRunFromEntries, WATCH_INTERVAL_MS } = await import('../browserData');

describe('App: the run after a folder change', () => {
    let container;
    let root;

    beforeEach(async () => {
        globalThis.IS_REACT_ACT_ENVIRONMENT = true;
        vi.useFakeTimers();
        Object.assign(state, {
            static: false, dashboard: null, epoch: null, copilot: null,
            demo: () => makeRunFromEntries(inventedRun('Demo', 'demo', 1.9)),
        });
        container = document.createElement('div');
        document.body.appendChild(container);
        root = createRoot(container);
    });

    afterEach(() => {
        act(() => root.unmount());
        container.remove();
        vi.useRealTimers();
        delete window.showDirectoryPicker;
    });

    const click = (element) => act(async () => { element.click(); await vi.advanceTimersByTimeAsync(1); });
    const button = (label) => [...container.querySelectorAll('button')].find((element) => element.textContent.trim() === label);
    const demoButton = () => container.querySelector('button.demo-button');
    const liveData = () => container.querySelector('label.ui-switch-outline input[type="checkbox"]');
    const poll = () => act(async () => { await vi.advanceTimersByTimeAsync(WATCH_INTERVAL_MS); });
    const start = (isStatic) => act(async () => {
        state.static = isStatic;
        root.render(<App />);
        await vi.advanceTimersByTimeAsync(1);
    });

    // A picked folder: `entries` can change, and `fail` makes a walk throw.
    const handleOf = (name, entries) => {
        const handle = { name, list: entries, fail: 0 };
        handle.entries = async function* walk() {
            if (handle.fail > 0) {
                handle.fail -= 1;
                throw new DOMException('A requested file could not be found.', 'NotFoundError');
            }
            for (const { path, file } of handle.list) yield [path.split('/').at(-1), { kind: 'file', getFile: async () => file }];
        };
        return handle;
    };
    const pick = async (handle) => {
        window.showDirectoryPicker = async () => handle;
        await click(button('Select Folder'));
    };
    const names = () => state.dashboard.localRun.files.map((file) => file.name);
    const run = () => inventedRun('picked', 'box', 1.77, { withLog: false });
    const logOf = (stem) => inventedRun('picked', stem, 1.9).find(({ path }) => path.endsWith('.log'));

    describe('a picked folder with Live Data', () => {
        it('keeps watching the open run after a pick that cannot be read', async () => {
            await start(true);
            const open = handleOf('picked', run());
            await pick(open);
            await click(liveData());
            await pick(handleOf('photos', [{ path: 'photos/cat.jpg', file: new File(['x'], 'cat.jpg') }]));
            expect(container.querySelector('.ui-status').textContent).toContain('No supported RMCProfile files');
            await poll();
            expect(liveData().checked).toBe(true);
            open.list = [...run(), logOf('box')];
            await poll();
            expect(names()).toContain('box-00.log');
        });

        it('goes on after a walk that failed once, and says so when it keeps failing', async () => {
            await start(true);
            const open = handleOf('picked', run());
            await pick(open);
            await click(liveData());
            open.fail = 2;
            open.list = [...run(), logOf('box')];
            await poll();
            await poll();
            expect(liveData().checked).toBe(true);
            expect(container.querySelector('.ui-status')).toBeNull();
            await poll();
            expect(names()).toContain('box-00.log');
            // Two more, not in a row with the first two.
            open.fail = 2;
            await poll();
            await poll();
            expect(liveData().checked).toBe(true);
            await poll();
            open.fail = 3;
            await poll();
            await poll();
            await poll();
            expect(liveData().checked).toBe(false);
            expect(container.querySelector('.ui-status').textContent).toContain('could not be found');
        });

        it('is a new configuration when a log makes another model the open one', async () => {
            await start(true);
            const two = [...run(), ...inventedRun('picked', 'other', 1.97, { withLog: false })];
            const open = handleOf('picked', two);
            await pick(open);
            await click(liveData());
            const first = state.copilot;
            expect(state.dashboard.localRun.structureFile.name).toBe('box.rmc6f');
            open.list = [...two, logOf('other')];
            await poll();
            expect(state.dashboard.localRun.structureFile.name).toBe('other.rmc6f');
            expect(state.copilot.runKey).toBe(first.runKey);
            expect(state.copilot.configKey).not.toBe(first.configKey);
        });

        it('hands the pages the model file they have already read while it is unchanged', async () => {
            await start(true);
            const open = handleOf('picked', run());
            await pick(open);
            await click(liveData());
            await click(button('Atomic Density'));
            const { sourceFile } = state.dashboard.localRun.structureFile;
            const { density } = state;
            // Every walk gives new File objects, as getFile() does.
            open.list = [...run(), logOf('box')];
            await poll();
            expect(names()).toContain('box-00.log');
            expect(state.dashboard.localRun.structureFile.sourceFile).toBe(sourceFile);
            // Atomic Density reads the model of every run object it is handed.
            expect(state.density).toBe(density);
            const [model, ...others] = run();
            open.list = [{ ...model, file: new File([model.file], model.file.name, { lastModified: 2 }) }, ...others];
            await poll();
            expect(state.dashboard.localRun.structureFile.sourceFile).toBe(open.list[0].file);
            expect(state.density).toBe(state.dashboard.localRun);
        });
    });

    describe('a server folder', () => {
        const read = (directory, path) => act(async () => { state.dashboard.onServerModel(directory, path); });

        it('is a new configuration for every page when the server reads another model', async () => {
            await start(false);
            await click(button('Atomic Density'));
            const { runKey, configKey } = state.copilot;
            await read('data', '/runs/data/box.rmc6f');
            await read('data', '/runs/data/box.rmc6f');
            expect([state.epoch, state.copilot]).toEqual([0, { runKey, configKey }]);
            await read('data', '/runs/data/other.rmc6f');
            expect(state.epoch).toBe(1);
            expect(state.dashboard.dataEpoch).toBe(1);
            expect(state.copilot.runKey).toBe(runKey);
            expect(state.copilot.configKey).not.toBe(configKey);
            // Another folder's model is another run's, not a new configuration.
            await read('elsewhere', '/runs/elsewhere/box.rmc6f');
            expect(state.epoch).toBe(1);
        });

        it.each([['Load', '/runs/typed'], ['Select Folder', '/runs/browsed']])('%s closes the Demo', async (label, path) => {
            await start(false);
            await click(demoButton());
            expect(state.dashboard.localRun.name).toBe('Demo');
            const input = container.querySelector('#data-path');
            await act(async () => {
                Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set.call(input, '/runs/typed');
                input.dispatchEvent(new Event('input', { bubbles: true }));
            });
            await click(button(label));
            expect(state.dashboard).toMatchObject({ localRun: null, directory: path });
            expect(demoButton().getAttribute('aria-pressed')).toBe('false');
        });

        it('a Demo that arrives after another folder was loaded does not replace it', async () => {
            await start(false);
            let arrive;
            const demo = await state.demo();
            state.demo = () => new Promise((resolve) => { arrive = () => resolve(demo); });
            await click(demoButton());
            await click(button('Load'));
            await act(async () => { arrive(); await vi.advanceTimersByTimeAsync(1); });
            expect(state.dashboard).toMatchObject({ localRun: null, directory: 'data' });
            expect(demoButton().textContent).toBe('Demo');
            expect(container.querySelector('.ui-status')).toBeNull();
        });
    });
});
