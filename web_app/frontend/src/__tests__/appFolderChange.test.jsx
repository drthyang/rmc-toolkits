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

const state = vi.hoisted(() => ({ static: false, dashboard: null, epoch: null, density: null, page: null, copilot: null, demo: null, files: [], asked: [], hold: null }));

vi.mock('axios', () => ({
    default: {
        get: vi.fn(async (_, { params }) => {
            state.asked.push(params.dir);
            const { files } = state;
            if (state.hold) await state.hold;
            if (files instanceof Error) throw files;
            return { data: { files } };
        }),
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
vi.mock('../components/StructurePage', () => ({ default: ({ dataEpoch, localRun, directory }) => { Object.assign(state, { epoch: dataEpoch, density: localRun, page: directory }); return null; } }));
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
const { markUnread } = await import('../modelFile');

describe('App: the run after a folder change', () => {
    let container;
    let root;

    beforeEach(async () => {
        globalThis.IS_REACT_ACT_ENVIRONMENT = true;
        vi.useFakeTimers();
        Object.assign(state, {
            static: false, dashboard: null, epoch: null, copilot: null, files: [], asked: [], hold: null,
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

        it('counts the failures of one folder, not of the one before', async () => {
            await start(true);
            const [first, second] = [handleOf('picked', run()), handleOf('picked', run())];
            await pick(first);
            await click(liveData());
            first.fail = 2;
            await poll();
            await poll();
            await pick(second);
            second.fail = 2;
            await poll();
            await poll();
            expect(liveData().checked).toBe(true);
            // The third failure in a row, but of a folder that was closed meanwhile.
            second.fail = 1;
            let end;
            const walk = second.entries;
            second.entries = async function* late() { await new Promise((resolve) => { end = resolve; }); yield* walk(); };
            await poll();
            await pick(handleOf('picked', run()));
            await act(async () => { end(); await vi.advanceTimersByTimeAsync(1); });
            expect(liveData().checked).toBe(true);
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
            // A page could not read it: a new object at the next change, to try again.
            markUnread(open.list[0].file);
            const again = new File([model.file], model.file.name, { lastModified: 2 });
            open.list = [{ ...model, file: again }, ...others, logOf('box')];
            await poll();
            expect(state.density.structureFile.sourceFile).toBe(again);
            // No usable model any more: the page's line says why.
            open.list = others;
            await poll();
            open.list = [{ ...model, file: new File([], 'box.rmc6f') }, ...others];
            await poll();
            expect(state.density.structureError).toContain('box.rmc6f (empty');
        });
    });

    describe('a server folder', () => {
        const listing = (...entries) => entries.map(([name, modified = 1]) => ({
            name, path: `/runs/data/${name}`, type: 'file', plotKind: null, modified, size: 9
        }));
        const read = (name) => act(async () => { state.dashboard.onServerRead(state.dashboard.directory, state.files, `/runs/data/${name}`); });
        const load = async (path) => {
            const input = container.querySelector('#data-path');
            await act(async () => {
                Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set.call(input, path);
                input.dispatchEvent(new Event('input', { bubbles: true }));
            });
            await click(button('Load'));
        };
        const watch = async (...entries) => {
            state.files = listing(...entries);
            await start(false);
            await click(button('Atomic Density'));
            await click(liveData());
        };

        it('is a new configuration for every page when a log opens another model, before any structure answer', async () => {
            await watch(['box.rmc6f'], ['other.rmc6f']);
            const { runKey, configKey } = state.copilot;
            state.files = listing(['box.rmc6f'], ['other.rmc6f'], ['other-00.log']);
            await poll();
            expect([state.epoch, state.dashboard.dataEpoch]).toEqual([1, 1]);
            expect(state.copilot.runKey).toBe(runKey);
            expect(state.copilot.configKey).not.toBe(configKey);
            await read('other.rmc6f');
            await poll();
            expect(state.epoch).toBe(1);
        });

        // One listing that waits: `answer()` sends it, with the files of the moment it was asked for.
        const holdListing = () => {
            let answer;
            state.hold = new Promise((resolve) => { answer = resolve; });
            return async () => { state.hold = null; await act(async () => { answer(); await vi.advanceTimersByTimeAsync(1); }); };
        };

        it('is handed to the pages after its listing, so a change in between is seen', async () => {
            await watch(['box.rmc6f']);
            state.files = listing(['a.rmc6f'], ['b.rmc6f']);
            const answer = holdListing();
            await load('/runs/two');
            // Nothing of the new folder is asked for by a page yet.
            expect([state.page, state.dashboard.directory]).toEqual(['data', 'data']);
            state.files = listing(['a.rmc6f'], ['b.rmc6f'], ['b-00.log']);
            await answer();
            // The pages may read either model now; the check that follows settles it.
            expect(state.page).toBe('/runs/two');
            await poll();
            expect(state.epoch).toBe(1);
            await poll();
            expect(state.epoch).toBe(1);
        });

        it('is no new configuration only because another folder opens', async () => {
            await watch(['box.rmc6f']);
            state.files = listing(['other.rmc6f']);
            await load('/runs/two');
            await poll();
            expect([state.page, state.epoch]).toEqual(['/runs/two', 0]);
        });

        it('opens the folder asked for last, whichever listing comes first', async () => {
            await start(false);
            const answer = holdListing();
            await load('/runs/slow');
            state.hold = null;
            await load('/runs/fast');
            await answer();
            expect([state.dashboard.directory, container.querySelector('#data-path').value]).toEqual(['/runs/fast', '/runs/fast']);
        });

        it('says that a slow folder opens, and opens one that cannot be listed', async () => {
            await start(false);
            const answer = holdListing();
            await load('/runs/slow');
            expect(container.querySelector('.ui-status')).toBeNull();
            await act(async () => { await vi.advanceTimersByTimeAsync(400); });
            expect(container.querySelector('.ui-status').textContent).toContain('Opening the folder…');
            await answer();
            expect(container.querySelector('.ui-status')).toBeNull();
            state.files = new Error('busy');
            await load('/runs/gone');
            expect(state.dashboard.directory).toBe('/runs/gone');
            await act(async () => { await vi.advanceTimersByTimeAsync(400); });
            expect(container.querySelector('.ui-status')).toBeNull();
        });

        it('is the same configuration after a Load that failed, and one slow check asks once', async () => {
            await watch(['box.rmc6f']);
            const { files } = state;
            state.files = new Error('busy');
            await load('data');
            state.files = files;
            state.asked = [];
            const answer = holdListing();
            await poll();
            await poll();
            expect(state.asked).toEqual(['data']);
            await answer();
            expect(state.epoch).toBe(0);
        });

        it('shows the default folder once Live Data finds it', async () => {
            const missing = Object.assign(new Error('404'), { response: { status: 404, data: { error: 'Directory not found' } } });
            state.files = missing;
            await start(false);
            expect(state.dashboard).toBeNull();
            await click(liveData());
            state.files = listing(['box.rmc6f']);
            await poll();
            expect(state.dashboard.directory).toBe('data');
        });

        it('Load under a Demo opened before the first listing came opens the default folder', async () => {
            holdListing();
            await start(false);
            state.hold = null;
            await click(demoButton());
            await click(button('Load'));
            expect(state.dashboard).toMatchObject({ localRun: null, directory: 'data' });
        });

        it('a check that answers late tells nothing about what was opened meanwhile', async () => {
            await watch(['box.rmc6f']);
            state.files = listing(['box.rmc6f', 2]);
            const late = holdListing();
            await poll();
            state.hold = null;
            await click(demoButton());
            await late();
            expect([state.dashboard.localRun.name, state.epoch]).toEqual(['Demo', 0]);
            // The same for a folder: the check does not replace its listing.
            await load('/runs/two');
            const older = holdListing();
            await poll();
            state.hold = null;
            await load('/runs/two');
            state.files = listing(['box.rmc6f', 3]);
            await older();
            const { epoch } = state;
            await poll();
            expect(state.epoch).toBe(epoch + 1);
        });

        // A check of the folder before that starts while the next opening waits for its listing.
        const checkDuring = async (openNext) => {
            const opening = holdListing();
            await openNext();
            const check = holdListing();
            await poll();
            return { opening, check };
        };

        it('a check of the folder before, started while the next one opens, does not replace its listing', async () => {
            await watch(['box.rmc6f']);
            const { opening, check } = await checkDuring(async () => {
                state.files = listing(['a.rmc6f'], ['b.rmc6f']);
                await load('/runs/two');
                state.files = listing(['box.rmc6f']);
            });
            state.files = listing(['a.rmc6f'], ['b.rmc6f']);
            await opening();
            expect(state.page).toBe('/runs/two');
            await check();
            state.files = listing(['a.rmc6f'], ['b.rmc6f'], ['b-00.log']);
            await poll();
            expect(state.epoch).toBe(1);
            // Nor does it lead Load back to the folder before.
            state.asked = [];
            await click(button('Load'));
            expect([state.page, state.asked.includes('data')]).toEqual(['/runs/two', false]);
        });

        it('nor when it answers before the new folder is on screen', async () => {
            await watch(['box.rmc6f']);
            let opening;
            state.hold = new Promise((resolve) => { opening = resolve; });
            state.files = listing(['a.rmc6f'], ['b.rmc6f']);
            await load('/runs/two');
            state.files = listing(['box.rmc6f']);
            let check;
            state.hold = new Promise((resolve) => { check = resolve; });
            await poll();
            state.hold = null;
            // The log comes just after the opening's listing, as the pages begin to read.
            state.files = listing(['a.rmc6f'], ['b.rmc6f'], ['b-00.log']);
            await act(async () => { opening(); check(); await vi.advanceTimersByTimeAsync(1); });
            await poll();
            expect([state.page, state.epoch]).toEqual(['/runs/two', 1]);
        });

        it('a check that answers after Live Data was switched off, or in a Demo pressed meanwhile, tells nothing', async () => {
            await watch(['box.rmc6f']);
            state.files = listing(['box.rmc6f', 2]);
            const off = holdListing();
            await poll();
            await click(liveData());
            await off();
            expect(state.epoch).toBe(0);

            state.files = listing(['box.rmc6f']);
            await click(liveData());
            const run = await state.demo();
            let arrive;
            state.demo = () => new Promise((resolve) => { arrive = () => resolve(run); });
            await click(demoButton());
            state.files = listing(['box.rmc6f', 3]);
            const during = holdListing();
            await poll();
            await act(async () => { arrive(); await vi.advanceTimersByTimeAsync(1); });
            await during();
            expect([state.dashboard.localRun.name, state.epoch]).toEqual(['Demo', 0]);
        });

        it('a check from before a Load of the same folder does not count its change twice', async () => {
            await watch(['box.rmc6f']);
            await click(button('Load'));
            const check = holdListing();
            await poll();
            state.hold = null;
            state.files = listing(['box.rmc6f', 2]);
            await click(button('Load'));
            await check();
            await poll();
            expect(state.epoch).toBe(1);
        });

        it('an opening that was replaced never says that it opens', async () => {
            const later = () => act(async () => { await vi.advanceTimersByTimeAsync(1000); });
            const status = () => container.querySelector('.ui-status')?.textContent ?? null;
            await start(false);
            holdListing();
            await load('/runs/slow');
            state.hold = null;
            await load('/runs/fast');
            await later();
            expect(status()).toBeNull();

            holdListing();
            await load('/runs/slow');
            const { demo } = state;
            state.demo = () => new Promise(() => {});
            await click(demoButton());
            await later();
            expect(status()).toContain('Loading demo dataset…');
            await act(async () => { root.unmount(); });
            root = createRoot(container);
            state.hold = null;
            state.demo = demo;
            await start(false);
            holdListing();
            await load('/runs/slow');
            state.hold = null;
            await click(demoButton());
            await later();
            expect(status()).toBeNull();

            holdListing();
            await load('/runs/slow');
            state.hold = null;
            await click(button('Select Folder'));
            await later();
            expect([state.dashboard.directory, status()]).toEqual(['/runs/browsed', null]);
        });

        it.each([
            ['a log opened another model', [['box.rmc6f'], ['other.rmc6f'], ['other-00.log']], 'other.rmc6f'],
            ['the model was saved again', [['box.rmc6f', 2], ['other.rmc6f']], 'box.rmc6f'],
        ])('after a Load without a listing the Dashboard\'s word counts: %s', async (_, entries, name) => {
            state.files = listing(['box.rmc6f'], ['other.rmc6f']);
            await start(false);
            await click(button('Atomic Density'));
            await read('box.rmc6f');
            const before = state.files;
            state.files = new Error('busy');
            await load('data');
            // An answer still on its way about the listing before settles nothing for good.
            state.files = before;
            await read('box.rmc6f');
            expect(state.epoch).toBe(0);
            state.files = listing(...entries);
            await read(name);
            await read(name);
            expect(state.epoch).toBe(1);
            // Nor does the next good listing count it again.
            await click(liveData());
            await poll();
            expect(state.epoch).toBe(1);
        });

        it('takes no word about another folder than the one that opens', async () => {
            await watch(['box.rmc6f']);
            await click(liveData());
            const { files } = state;
            state.files = new Error('busy');
            await load('/runs/two');
            await act(async () => { state.dashboard.onServerRead('data', files, '/runs/data/box.rmc6f'); });
            expect(state.epoch).toBe(0);
            // The first good word about this one counts.
            state.files = listing(['a.rmc6f']);
            await read('a.rmc6f');
            expect(state.epoch).toBe(1);
        });

        it('is told at once when the server read another model for the last listing', async () => {
            state.files = listing(['box.rmc6f'], ['other.rmc6f']);
            await start(false);
            await click(button('Atomic Density'));
            await read('box.rmc6f');
            expect(state.epoch).toBe(0);
            // With Live Data off, no later check would.
            await read('other.rmc6f');
            await read('other.rmc6f');
            expect(state.epoch).toBe(1);
        });

        // The Dashboard's word on a listing it got, before any structure answer.
        const tellListing = (files, directory = 'data') => act(async () => { state.dashboard.onServerRead(directory, files); });

        it('counts a save that only the Dashboard listed at once with Live Data off, once', async () => {
            state.files = listing(['box.rmc6f']);
            await start(false);
            await click(button('Atomic Density'));
            const first = state.files;
            await tellListing(first);
            expect(state.epoch).toBe(0);
            state.files = listing(['box.rmc6f', 2]);
            await tellListing(state.files);
            expect(state.epoch).toBe(1);
            await read('box.rmc6f');
            await tellListing(state.files);
            expect(state.epoch).toBe(1);
            // A structure answer that was asked for with the listing before.
            state.files = first;
            await read('box.rmc6f');
            expect(state.epoch).toBe(1);
            // The model the server read for the new listing still settles it, and the next Load counts nothing again.
            state.files = listing(['box.rmc6f', 2], ['other.rmc6f']);
            await tellListing(state.files);
            await read('other.rmc6f');
            const { epoch } = state;
            await click(button('Load'));
            expect(state.epoch).toBe(epoch);
        });

        it('takes no listing of another folder than the one that is open', async () => {
            state.files = listing(['box.rmc6f']);
            await start(false);
            await click(button('Atomic Density'));
            await load('/runs/two');
            await tellListing(listing(['box.rmc6f', 2]));
            expect(state.epoch).toBe(0);
        });

        it('leaves a save that the Dashboard listed to the next check with Live Data on', async () => {
            await watch(['box.rmc6f']);
            const saved = listing(['box.rmc6f', 2]);
            await tellListing(saved);
            expect(state.epoch).toBe(0);
            // A check that crossed it, with the files before.
            await poll();
            expect(state.epoch).toBe(0);
            state.files = saved;
            await poll();
            expect(state.epoch).toBe(1);
        });

        it('leaves the Demo for the default folder after listing it', async () => {
            await start(false);
            await click(demoButton());
            state.asked = [];
            const answer = holdListing();
            await click(demoButton());
            expect(state.dashboard.localRun.name).toBe('Demo');
            await answer();
            expect(state.asked).toEqual(['data']);
            expect(state.dashboard).toMatchObject({ localRun: null, directory: 'data' });
            expect(demoButton().getAttribute('aria-pressed')).toBe('false');
        });

        it('is one new configuration when a new model and its log arrive together', async () => {
            await watch(['box.rmc6f']);
            await read('box.rmc6f');
            state.files = listing(['box.rmc6f'], ['other.rmc6f'], ['other-00.log']);
            await poll();
            await read('other.rmc6f');
            await poll();
            expect(state.epoch).toBe(1);
        });

        it('is one new configuration when the structure answer comes before the check', async () => {
            await watch(['box.rmc6f']);
            state.files = listing(['box.rmc6f'], ['other.rmc6f'], ['other-00.log']);
            await read('other.rmc6f');
            expect(state.epoch).toBe(0);
            await poll();
            await poll();
            expect(state.epoch).toBe(1);
            // Also where the listing would name another model than the server read.
            state.files = listing(['box.rmc6f'], ['other.rmc6f'], ['other-00.log'], ['x.log']);
            await read('box.rmc6f');
            await poll();
            await poll();
            expect(state.epoch).toBe(2);
        });

        it('settles once where the server read another model than the listing says', async () => {
            await watch(['box.rmc6f'], ['other.rmc6f']);
            await read('other.rmc6f');
            await poll();
            await poll();
            expect(state.epoch).toBe(1);
        });

        it('reads the pages again after a first listing that failed', async () => {
            await start(false);
            await click(liveData());
            await click(button('Atomic Density'));
            state.files = new Error('busy');
            await load('/runs/data');
            await poll();
            state.files = listing(['other.rmc6f']);
            await poll();
            expect(state.epoch).toBe(1);
            await poll();
            expect(state.epoch).toBe(1);
        });

        it('reads the pages again when the first listing was given up', async () => {
            await start(false);
            await click(button('Atomic Density'));
            state.hold = new Promise(() => {});
            await load('/runs/data');
            state.hold = null;
            state.files = listing(['other.rmc6f']);
            await click(liveData());
            expect(state.epoch).toBe(1);
        });

        it('Load under the Demo, its name still in the box, goes back to the folder before it', async () => {
            await start(false);
            await load('/runs/typed');
            await click(demoButton());
            const input = container.querySelector('#data-path');
            expect(input.value).toBe('Demo');
            await click(button('Load'));
            expect([state.dashboard.directory, input.value, state.asked.at(-1)]).toEqual(['/runs/typed', '/runs/typed', '/runs/typed']);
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
