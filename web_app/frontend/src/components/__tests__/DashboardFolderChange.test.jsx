// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang
/* @vitest-environment jsdom */

// A server folder (Flask mode) that changes under the Dashboard: another
// folder, one that is not there, answers that fail or come late, a model that
// another run's log makes the open one. The plots and the model on screen are
// always the open folder's, and no failure ends the updates.

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { act } from 'react';
import { createRoot } from 'react-dom/client';

const state = vi.hoisted(() => ({
    // { [dir]: { files, structure } }; an Error in either place is thrown.
    folders: {},
    // Set: an answer waits here for the test: { url, dir, send }.
    hold: null,
    held: [],
    asked: [],
    card: null,
    metadataFails: [],
    titleFails: null,
    workers: [],
}));

const kindOf = (url) => url.split('/api/')[1];

vi.mock('axios', () => ({
    default: {
        get: vi.fn(async (url, { params }) => {
            const kind = kindOf(url);
            if (kind === 'plot/metadata') {
                const dir = params.path.split('/')[0];
                state.asked.push(`metadata ${dir}`);
                const status = state.titleFails === params.path ? 500 : state.metadataFails.shift();
                if (state.hold?.('metadata', dir)) await new Promise((resolve) => { state.held.push(resolve); });
                if (status) throw Object.assign(new Error('failed'), { response: { status, data: {} } });
                return { data: { title: state.folders[dir]?.title ?? `title of ${params.path}`, metrics: state.folders[dir]?.metrics } };
            }
            state.asked.push(`${kind} ${params.dir}`);
            const folder = state.folders[params.dir];
            const answer = kind === 'files' ? folder?.files : folder?.structure;
            const send = () => {
                if (!answer) throw Object.assign(new Error('404'), { response: { status: 404, data: { error: 'Directory not found' } } });
                if (answer instanceof Error) throw answer;
                if (answer === 'cut off') return { data: '{"files": [' };
                return { data: kind === 'files' ? { files: answer } : answer };
            };
            if (state.hold?.(kind, params.dir)) {
                return new Promise((resolve, reject) => {
                    state.held.push(() => { try { resolve(send()); } catch (error) { reject(error); } });
                });
            }
            return send();
        }),
    },
}));

vi.mock('../../browserData', async (importOriginal) => ({
    ...(await importOriginal()),
    isStaticMode: () => false,
}));
vi.mock('../InteractivePlot', () => ({ default: ({ file, figureName }) => <div className="interactive-plot" data-figure-name={figureName}>{file.path}</div> }));
vi.mock('../ModelSummary', () => ({
    default: ({ structure, stale }) => {
        state.card = structure ? `${structure.source}${stale ? ' (previous read)' : ''}` : null;
        return null;
    },
}));
vi.mock('../../llm', () => ({ WatchdogBadge: () => null, useWatchdogEnabled: () => false }));

const { default: Dashboard } = await import('../Dashboard');
const { IssueScope, IssueStoreProvider } = await import('../../ui');
const { beginListing } = await import('../../serverReads');
const { fileSignature, WATCH_INTERVAL_MS } = await import('../../browserData');

const file = (dir, name, modified = 1) => ({
    name, path: `${dir}/${name}`, type: 'file', plotKind: name.endsWith('.csv') ? 'xray_sq' : null, modified, size: 10,
});
const model = (path, atoms = 8) => ({ source: path, parseReport: { declaredAtoms: 8, parsedAtoms: atoms } });
const folder = (dir, extra = []) => ({
    files: [file(dir, 'box.rmc6f'), file(dir, 'box_FQ1.csv'), ...extra],
    structure: model(`${dir}/box.rmc6f`),
});
const failed = (status, message) => Object.assign(new Error('failed'), status ? { response: { status, data: { error: message } } } : {});

describe('Dashboard: a server folder that changes', () => {
    let container;
    let root;
    let props;
    let models;
    let listings;

    beforeEach(() => {
        globalThis.IS_REACT_ACT_ENVIRONMENT = true;
        vi.useFakeTimers();
        state.folders = { a: folder('a'), b: folder('b') };
        state.hold = null;
        state.held = [];
        state.asked = [];
        state.card = null;
        state.metadataFails = [];
        state.titleFails = null;
        state.workers = [];
        models = [];
        listings = [];
        const onServerRead = (dir, files, path) => (path
            ? models.push([dir, fileSignature(files), path])
            : files && listings.push([dir, fileSignature(files), state.asked.at(-1)]));
        globalThis.Worker = class {
            constructor() { state.workers.push(this); }
            postMessage() {}
            terminate() { this.ended = true; }
        };
        props = { directory: 'a', localRun: null, loadRequest: 0, onServerRead };
        container = document.createElement('div');
        document.body.appendChild(container);
        root = createRoot(container);
    });

    afterEach(() => {
        act(() => root.unmount());
        container.remove();
        delete globalThis.Worker;
        vi.useRealTimers();
    });

    const settle = () => act(async () => { await vi.advanceTimersByTimeAsync(1); });
    const show = async (next = {}) => {
        props = { ...props, ...next };
        act(() => root.render(
            <IssueStoreProvider><IssueScope page="dashboard"><Dashboard {...props} /></IssueScope></IssueStoreProvider>
        ));
        await settle();
    };
    // Load pressed in the path bar: the folder, and one more request.
    const load = (directory) => show({ directory, loadRequest: props.loadRequest + 1 });
    const poll = () => act(async () => { await vi.advanceTimersByTimeAsync(WATCH_INTERVAL_MS); });
    const release = async (index) => { await act(async () => { state.held[index](); }); await settle(); };
    const plots = () => [...container.querySelectorAll('.interactive-plot')].map((plot) => plot.textContent);
    const button = (label) => [...container.querySelectorAll('button')]
        .find((element) => element.getAttribute('aria-label') === label || element.textContent.trim() === label);
    const problems = () => [...container.querySelectorAll('.ui-issue__text')].map((row) => row.textContent);

    it('keeps the server figure name when a chart with the same title is hidden', async () => {
        state.folders.a = { ...folder('a', [{ ...file('a', 'box_SQ1.csv'), plotKind: 'neutron_sq' }]), title: 'F(Q)' };
        const names = () => [...container.querySelectorAll('.interactive-plot')].map((plot) => plot.dataset.figureName);
        await show();
        expect(names()).toEqual(['box_FQ1', 'box_SQ1']);
        act(() => button('Show').click());
        act(() => button('Hide box_FQ1.csv chart').click());
        expect(names()).toEqual(['box_SQ1']);
        expect(state.asked).toEqual(['files a', 'metadata a', 'metadata a', 'structure a']);
    });

    it('names every log the server joins, including a hidden log, in sequence', async () => {
        const logs = ['box-100.log', 'box-01.log', 'other-00.log', 'box-00.log', 'box-11.log']
            .map((name) => ({ ...file('a', name), plotKind: 'r_value' }));
        state.folders.a = folder('a', logs);
        await show();
        const names = () => container.querySelector('.r-value-card .ui-card__source').textContent;
        const joined = 'box-00.log, box-01.log, box-11.log, box-100.log';
        expect(names()).toBe(joined);
        act(() => button('Show').click());
        act(() => button('Hide box-00.log chart').click());
        expect(names()).toBe(joined);
        expect(state.asked).toHaveLength(2 + state.folders.a.files.filter((entry) => entry.plotKind).length);

        const sourceFile = { text: async () => 'Time chi\nweights\n1 2\n' };
        await show({ localRun: { runId: 'picked', files: logs.map((log) => ({ ...log, sourceFile })) } });
        expect(names()).toBe(joined);
        act(() => button('Show').click());
        act(() => button('Hide box-00.log chart').click());
        expect(names()).toBe('box-01.log, box-11.log, box-100.log');
    });

    it('distinguishes an empty listing from a folder that never opened', async () => {
        const line = () => container.querySelector('.ui-empty').textContent;
        await show({ directory: 'missing' });
        expect(line()).toBe('Open a run folder.');
        state.folders.empty = { files: [], structure: failed(404, 'No .rmc6f file found') };
        await load('empty');
        expect(line()).toBe('No supported RMCProfile files found in this folder.');
    });

    it('shows Rwp in the plot header without a verdict', async () => {
        state.folders.a.metrics = { rwp: 1.586 };
        await show();
        const chip = container.querySelector('.plot-grid .ui-card__header-flush .ui-chip');
        expect(chip.textContent).toBe('Rwp 1.586');
        expect(chip.className).toBe('ui-chip ui-chip--strong');
    });

    it('shows no plot of the run before when the folder is not there', async () => {
        await show();
        expect([plots(), state.card]).toEqual([['a/box_FQ1.csv'], 'a/box.rmc6f']);
        await load('typo');
        expect([plots(), state.card, problems()]).toEqual([[], null, ['Directory not found']]);
        expect(container.textContent).not.toContain('Save all figures');
    });

    it('opens a folder that was not there when Load is pressed again', async () => {
        await show();
        await load('typo');
        state.folders.typo = folder('typo');
        await load('typo');
        expect([plots(), state.card, problems()]).toEqual([['typo/box_FQ1.csv'], 'typo/box.rmc6f', []]);
    });

    it('opens a folder that was open before once a failed listing of it works again', async () => {
        await show();
        await load('typo');
        const { files } = state.folders.a;
        state.folders.a.files = failed(500, 'busy');
        await load('a');
        expect([plots(), state.card, problems()]).toEqual([[], null, ['busy']]);
        state.folders.a.files = files;
        await load('a');
        expect([plots(), state.card, problems()]).toEqual([['a/box_FQ1.csv'], 'a/box.rmc6f', []]);
    });

    it('opens a folder that was not there once Live Data finds it', async () => {
        await show({ watchFiles: true });
        await load('typo');
        state.folders.typo = folder('typo');
        await poll();
        expect([plots(), state.card, problems()]).toEqual([['typo/box_FQ1.csv'], 'typo/box.rmc6f', []]);
    });

    it('never shows one folder\'s plots beside the model of the folder before', async () => {
        await show();
        state.hold = (kind) => kind === 'structure';
        await load('b');
        expect([plots(), state.card]).toEqual([['b/box_FQ1.csv'], null]);
        await release(0);
        expect(state.card).toBe('b/box.rmc6f');
    });

    it('never shows the folder before\'s model when its plot titles answer late', async () => {
        state.hold = (kind, dir) => kind === 'metadata' && dir === 'a';
        await show();
        await load('b');
        await release(0);
        expect([plots(), state.card]).toEqual([['b/box_FQ1.csv'], 'b/box.rmc6f']);
        expect(container.textContent).toContain('title of b/box_FQ1.csv');
        expect(state.asked).not.toContain('structure a');
    });

    it('says that it loads until the listing is there', async () => {
        const line = () => container.querySelector('.ui-empty')?.textContent;
        state.folders.a = { files: [file('a', 'box.rmc6f')], structure: model('a/box.rmc6f') };
        state.hold = () => true;
        await show();
        expect(line()).toBe('Loading…');
        await release(0);
        expect(line()).toBe('No plot files in this folder.');
        await load('typo');
        expect(line()).toBe('Loading…');
        await release(2);
        expect(line()).toBe('Open a run folder.');
    });

    it('says that a folder could not be listed when the answer is no listing', async () => {
        state.folders.a = { files: 'cut off' };
        await show();
        expect(problems()).toEqual(['Could not list the run folder']);
        expect(listings).toEqual([]);
        await load('a');
        expect(listings).toEqual([]);
    });

    it('drops the failure of a listing after another folder was opened', async () => {
        state.folders.a.files = failed(500, 'busy');
        state.hold = (kind, dir) => dir === 'a';
        await show();
        await load('b');
        await release(0);
        expect([plots(), problems()]).toEqual([['b/box_FQ1.csv'], []]);
    });

    it('starts another folder without the problems and hidden charts of the one before', async () => {
        state.folders.a.structure = failed(400, 'No atoms could be read');
        await show();
        act(() => button('Show').click());
        act(() => button('Hide box_FQ1.csv chart').click());
        await load('typo');
        expect(problems()).toEqual(['Directory not found']);
        await load('a');
        expect(plots()).toEqual(['a/box_FQ1.csv']);
    });

    it('asks once for the listing of a folder that is loaded', async () => {
        await show();
        state.asked = [];
        await load('b');
        expect(state.asked).toEqual(['files b', 'metadata b', 'structure b']);
    });

    it('drops a listing that answers after another folder was opened', async () => {
        state.hold = (kind, dir) => dir === 'a';
        await show();
        await load('b');
        await release(0);
        expect([plots(), state.card]).toEqual([['b/box_FQ1.csv'], 'b/box.rmc6f']);
    });

    it('drops a Live Data listing, or its failure, of the folder before', async () => {
        for (const late of [folder('a', [file('a', 'new_FQ1.csv')]), { files: failed(500, 'busy') }]) {
            state.folders.a = folder('a');
            state.hold = null;
            state.held = [];
            await show({ directory: 'a', watchFiles: true });
            state.folders.a = late;
            state.hold = (kind, dir) => dir === 'a';
            await poll();
            await load('b');
            await release(0);
            expect([plots(), state.card, problems()]).toEqual([['b/box_FQ1.csv'], 'b/box.rmc6f', []]);
        }
    });

    it('drops a listing that answers after a browser-loaded run was opened', async () => {
        state.hold = (kind) => kind === 'files';
        await show();
        await show({ localRun: { runId: 1, files: [file('Demo', 'box_FQ1.csv')], structureFile: null } });
        await release(0);
        expect(plots().join()).not.toContain('a/box');
        expect(container.textContent).not.toContain('a/box_FQ1.csv');
    });

    it('drops a server structure that answers after the Demo was opened, and the Demo\'s model after a folder was', async () => {
        const demo = { runId: 1, files: [], structureFile: { ...file('Demo', 'box.rmc6f'), sourceFile: {} } };
        state.hold = (kind) => kind === 'structure';
        await show();
        await show({ localRun: demo });
        const [worker] = state.workers;
        act(() => worker.onmessage({ data: { result: model('Demo/box.rmc6f') } }));
        await release(0);
        expect(state.card).toBe('Demo/box.rmc6f');

        state.hold = null;
        await show({ localRun: { ...demo, runId: 2 } });
        await show({ localRun: null, directory: 'b' });
        act(() => state.workers[1].onmessage({ data: { result: model('Demo/box.rmc6f') } }));
        expect([state.workers[1].ended, state.card]).toEqual([true, 'b/box.rmc6f']);
    });

    it.each([
        ['no answer', undefined, 'No usable answer from the server about the model structure'],
        ['a cut-off answer', 'cut', 'No usable answer from the server about the model structure'],
        ['a server error', 500, 'busy'],
    ])('reads the structure at a later poll after %s, though no file changed', async (_, status, line) => {
        state.folders.a.structure = status === 'cut' ? '{"source": "a/bo' : failed(status, 'busy');
        await show({ watchFiles: true });
        expect([state.card, problems()]).toEqual([null, [line]]);
        expect(models).toEqual([]);
        state.folders.a.structure = model('a/box.rmc6f');
        await poll();
        expect([state.card, problems()]).toEqual(['a/box.rmc6f', []]);
        // Read: not asked for again.
        const { length } = state.asked.filter((call) => call.startsWith('structure'));
        await poll();
        expect(state.asked.filter((call) => call.startsWith('structure'))).toHaveLength(length);
    });

    it('does not ask again for a model file the server read and refused, until it changes', async () => {
        state.folders.a.structure = failed(400, 'No atoms could be read');
        await show({ watchFiles: true });
        await poll();
        expect(state.asked.filter((call) => call === 'structure a')).toHaveLength(1);
        state.folders.a = { files: [file('a', 'box.rmc6f', 2)], structure: model('a/box.rmc6f') };
        await poll();
        expect(state.card).toBe('a/box.rmc6f');
    });

    it('asks again for a plot title that failed, not for one the server refused', async () => {
        state.metadataFails = [500];
        await show({ watchFiles: true });
        expect(container.textContent).not.toContain('title of');
        await poll();
        expect(container.textContent).toContain('title of a/box_FQ1.csv');
        state.metadataFails = [400];
        state.folders.a = folder('a', [file('a', 'new.csv')]);
        await poll();
        state.asked = [];
        await poll();
        expect(state.asked).toEqual(['files a']);
    });

    it('asks for a lasting failure less and less often, and only for what failed', async () => {
        const names = ['one.csv', 'two.csv', 'three.csv'];
        state.folders.a = { files: [file('a', 'box.rmc6f'), ...names.map((name) => file('a', name))], structure: failed(500, 'busy') };
        state.titleFails = 'a/two.csv';
        await show({ watchFiles: true });
        // The checks, 3 s apart, at which anything but the listing is asked for.
        const asked = [];
        for (let check = 1; check <= 36; check += 1) {
            state.asked = [];
            await poll();
            const [listing, ...rest] = state.asked;
            expect(listing).toBe('files a');
            if (rest.length) {
                expect(rest).toEqual(['metadata a', 'structure a']);
                asked.push(check);
            }
        }
        expect(asked).toEqual([1, 3, 7, 15, 25, 35]);

        // A Load asks at once, and what works again is not asked for any more.
        state.titleFails = null;
        state.asked = [];
        await load('a');
        expect(state.asked).toEqual(['files a', 'metadata a', 'structure a']);
        expect(container.textContent).toContain('title of a/two.csv');
        state.folders.a.structure = model('a/box.rmc6f');
        await poll();
        await poll();
        expect(state.card).toBe('a/box.rmc6f');
        state.asked = [];
        await poll();
        expect(state.asked).toEqual(['files a']);

        // The next failure starts over.
        state.folders.a = { files: [...state.folders.a.files, file('a', 'four.csv')], structure: failed(500, 'busy') };
        await poll();
        state.asked = [];
        await poll();
        expect(state.asked).toEqual(['files a', 'structure a']);
    });

    it('drops the titles of a folder closed while they were asked for again', async () => {
        state.titleFails = 'a/box_FQ1.csv';
        state.folders.a.structure = failed(500, 'busy');
        await show({ watchFiles: true });
        state.titleFails = null;
        state.hold = (kind) => kind === 'metadata';
        await poll();
        state.hold = null;
        await load('b');
        await release(0);
        expect(state.card).toBe('b/box.rmc6f');
        expect(state.asked.at(-1)).toBe('structure b');
    });

    it('never asks again for what failed of a folder that is closed', async () => {
        const only = async (rest) => {
            state.asked = [];
            await poll();
            expect(state.asked).toEqual(['files b', ...rest]);
        };
        // Its titles fail after another folder opened: the first request, then a repeated one.
        for (const repeated of [false, true]) {
            state.titleFails = 'a/box_FQ1.csv';
            state.held = [];
            state.hold = (kind, dir) => !repeated && dir === 'a' && kind === 'metadata';
            await show({ directory: 'a', watchFiles: true });
            state.hold = (kind, dir) => dir === 'a' && kind === 'metadata';
            if (repeated) await poll();
            await load('b');
            await release(0);
            await only([]);
        }
        // Its structure had failed, and the next folder's is still on its way.
        state.titleFails = null;
        state.folders.a.structure = failed(500, 'busy');
        state.hold = null;
        await show({ directory: 'a' });
        state.hold = (kind) => kind === 'structure';
        await load('b');
        await only([]);
    });

    it('a quiet poll asks for the listing alone, once, with a model or without', async () => {
        state.folders.b = { files: [file('b', 'box_FQ1.csv')], structure: failed(404, 'No .rmc6f file found') };
        for (const directory of ['a', 'b']) {
            await show({ directory, watchFiles: true });
            state.asked = [];
            await poll();
            await poll();
            expect(state.asked).toEqual([`files ${directory}`, `files ${directory}`]);
        }
        // A slow listing is not asked for over again.
        state.asked = [];
        state.hold = () => true;
        await poll();
        await poll();
        expect(state.asked).toEqual(['files b']);
    });

    it('clears a failed poll\'s line at the next good one', async () => {
        await show({ watchFiles: true });
        const { files } = state.folders.a;
        state.folders.a.files = failed(500, 'busy');
        await poll();
        expect(problems()).toEqual(['busy']);
        state.folders.a.files = files;
        await poll();
        expect([problems(), plots()]).toEqual([[], ['a/box_FQ1.csv']]);
    });

    it('Load of the same folder brings its new plots, keeping a hidden chart hidden', async () => {
        await show();
        act(() => button('Show').click());
        act(() => button('Hide box_FQ1.csv chart').click());
        state.folders.a = folder('a', [file('a', 'box_FQ2.csv')]);
        await load('a');
        expect(plots()).toEqual(['a/box_FQ2.csv']);
        // Nothing new: only the listing is asked for.
        state.asked = [];
        await load('a');
        expect(state.asked).toEqual(['files a']);
    });

    it('tells the app which model the server read, and for which listing', async () => {
        await show({ watchFiles: true });
        const before = fileSignature(state.folders.a.files);
        state.folders.a = { files: [...state.folders.a.files, file('a', 'other-00.log')], structure: model('a/other.rmc6f') };
        await poll();
        expect(models).toEqual([['a', before, 'a/box.rmc6f'], ['a', fileSignature(state.folders.a.files), 'a/other.rmc6f']]);
    });

    it('tells the app each listing, once, when the server has refused the structure', async () => {
        const failure = failed(500, 'busy');
        state.folders.a.structure = failure;
        await show();
        const before = fileSignature(state.folders.a.files);
        state.folders.a = { files: [file('a', 'box.rmc6f', 2)], structure: failure };
        await load('a');
        expect(listings).toEqual([['a', before, 'structure a'], ['a', fileSignature(state.folders.a.files), 'structure a']]);
        expect(models).toEqual([]);
    });

    it('takes the listing of the app on an opening and on a Load, and asks for none', async () => {
        await show({ listing: state.folders.a.files });
        expect(state.asked).toEqual(['metadata a', 'structure a']);
        state.asked = [];
        state.folders.a = folder('a', [file('a', 'box_FQ2.csv')]);
        await show({ listing: state.folders.a.files, loadRequest: 1 });
        expect(plots()).toEqual(['a/box_FQ1.csv', 'a/box_FQ2.csv']);
        expect(state.asked.filter((what) => what.startsWith('files'))).toEqual([]);
        expect(listings).toEqual([]);
    });

    it('reads the structure again for a saved, added or unread model, not for a log that grows', async () => {
        const log = (size) => ({ ...file('a', 'box-00.log', size), size });
        const files = (save, size) => [file('a', 'box.rmc6f', save), log(size)];
        state.folders.a.files = files(1, 1);
        await show({ watchFiles: true });
        const readsAfter = async (next, look = poll) => {
            state.folders.a.files = next;
            state.asked = [];
            await look();
            return state.asked.filter((what) => what === 'structure a').length;
        };
        expect(await readsAfter(files(1, 2))).toBe(0);
        // The app hears of that listing, too.
        expect(models.at(-1)).toEqual(['a', fileSignature(state.folders.a.files), 'a/box.rmc6f']);
        expect(await readsAfter(files(2, 2))).toBe(1);
        // Caught mid-write: the last whole model stays, and any change is a reason to read again.
        state.folders.a.structure = model('a/box.rmc6f', 5);
        expect(await readsAfter(files(3, 2))).toBe(1);
        expect(state.card).toBe('a/box.rmc6f (previous read)');
        state.folders.a.structure = model('a/box.rmc6f');
        expect(await readsAfter(files(3, 3))).toBe(1);
        expect(state.card).toBe('a/box.rmc6f');
        expect(await readsAfter(files(3, 4))).toBe(0);
        expect(await readsAfter([...files(3, 4), { ...file('a', 'other-00.log'), type: 'directory', size: null }])).toBe(0);
        // The folder of that name becomes a log.
        expect(await readsAfter([...files(3, 4), file('a', 'other-00.log')])).toBe(1);
        // The file is put back while its next save is read: a Load reads it again.
        state.hold = (kind) => kind === 'structure';
        const whole = state.folders.a.files;
        await readsAfter(files(4, 4));
        expect(await readsAfter(whole, () => load('a'))).toBe(1);
    });

    it('reads a model that was incomplete on the opening again when a log grows', async () => {
        const files = (size) => [file('a', 'box.rmc6f'), { ...file('a', 'box-00.log', size), size }];
        state.folders.a = { files: files(1), structure: model('a/box.rmc6f', 5) };
        await show();
        state.folders.a = { files: files(2), structure: model('a/box.rmc6f') };
        state.asked = [];
        await load('a');
        expect(state.asked).toContain('structure a');
    });

    it('names no model for a listing that came while the structure was read', async () => {
        state.hold = (kind) => kind === 'structure';
        await show({ watchFiles: true });
        state.hold = (kind) => kind !== 'files';
        state.folders.a = { files: [file('a', 'other.rmc6f', 2), file('a', 'box_FQ1.csv', 2)], structure: model('a/other.rmc6f') };
        await poll();
        // The answer to the first request, while the new plot's title is slow.
        await release(0);
        expect(models).toEqual([]);
        await release(1);
        await release(2);
        expect(models).toEqual([['a', fileSignature(state.folders.a.files), 'a/other.rmc6f']]);
    });

    it('a check that a first Load of the folder overtakes is no failure', async () => {
        await show({ watchFiles: true });
        state.hold = (kind) => kind === 'files';
        await poll();
        beginListing('b');
        beginListing('a');
        await release(0);
        expect(problems()).toEqual([]);
        expect(plots()).toEqual(['a/box_FQ1.csv']);
    });

    it('tells the app no listing of a folder left', async () => {
        state.hold = (kind) => kind === 'files';
        await show();
        await load('a');
        for (const index of [0, 1]) await release(index);
        // Checks and an opening of folder a, answered once b is open.
        await load('a');
        await load('b');
        await load('a');
        await load('b');
        models = [];
        for (const index of [2, 3, 4]) await release(index);
        expect([listings, models]).toEqual([[], []]);
        await release(5);
        expect([listings, models.map(([dir]) => dir)]).toEqual([[], ['b']]);
    });

    it('keeps a previous read only of the same model', async () => {
        await show({ watchFiles: true });
        state.folders.a = { files: [file('a', 'box.rmc6f', 2)], structure: model('a/box.rmc6f', 5) };
        await poll();
        expect(state.card).toBe('a/box.rmc6f (previous read)');
        state.folders.a = { files: [file('a', 'other.rmc6f', 3)], structure: model('a/other.rmc6f', 5) };
        await poll();
        expect(state.card).toBe('a/other.rmc6f');
    });
});
