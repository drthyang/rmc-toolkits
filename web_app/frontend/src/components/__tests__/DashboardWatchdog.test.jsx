// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang
/* @vitest-environment jsdom */

import { afterEach, beforeEach, expect, it, vi } from 'vitest';
import { act, Profiler } from 'react';
import { createRoot } from 'react-dom/client';
import axios from 'axios';
import { combineRValueFiles, plotDataFromText, rValueGroupKey, WATCH_INTERVAL_MS } from '../../browserData';
import { forgetServers } from '../../llm/provider/contextGuard';
import { DEFAULT_SETTINGS, saveSettings } from '../../llm/settings';
import { clearPlotDataCache, hasRetryablePlot } from '../../plotDataCache';
import { beginListing, listFolder } from '../../serverReads';
import { IssueScope, IssueStoreProvider } from '../../ui';
import Dashboard from '../Dashboard';

vi.mock('axios', () => ({ default: { get: vi.fn() } }));
vi.mock('../../browserData', async (original) => ({ ...(await original()), isStaticMode: () => false }));
vi.mock('../ModelSummary', () => ({ default: () => null }));

// Only the first term changes. Judging the charted column alone would give Stalled.
const falling = Array.from({ length: 20 }, (_, i) => 50 - i);
const rising = [...falling].reverse();
const drop = Array.from({ length: 30 }, (_, i) => 60 - i);
const flat = [...drop, ...Array(30).fill(31)];
const climb = Array.from({ length: 40 }, (_, i) => 30 + i);
const log = (folder, name, values, modified = 1) => {
    const text = 'Time moves_acc moves_gen first last\nweights\n'
        + values.map((value, i) => `${i} 1 2 ${value} 2\n`).join('');
    return { name, path: `${folder}/${name}`, type: 'file', plotKind: 'r_value', size: text.length, modified, text };
};
const logs = (folder = 'a', values = falling, modified = 1) => [
    log(folder, 'box-00.log', rising),
    log(folder, 'box-01.log', values, modified),
];
const history = (files, charted = files[0].path) => combineRValueFiles(files
    .filter((file) => file.plotKind === 'r_value' && rValueGroupKey(file.path) === rValueGroupKey(charted))
    .map((file) => ({ ...file, plotData: plotDataFromText(file) }))).plotData;
const path = 'a/box-00.log';
const fit = { name: 'box_FQ1.csv', path: 'a/box_FQ1.csv', plotKind: 'xray_sq', modified: 1 };
const box = { type: 'file', name: 'box.rmc6f', path: 'a/box.rmc6f', modified: 1 };
const can = { type: 'file', name: 'can.rmc6f', path: 'a/can.rmc6f', modified: 1 };
const twoRuns = [
    log('a', 'box-00.log', Array.from({ length: 40 }, (_, i) => 10 + i)),
    log('a', 'can-00.log', Array.from({ length: 60 }, (_, i) => 100 - i)),
];
const rewritten = log('a', 'box-00.log', Array.from({ length: 25 }, (_, i) => 30 + i), 2);
const pickedRun = (entries, runId = 1, model = null) => ({
    runId,
    files: entries.map(({ text, ...file }) => ({ ...file, sourceFile: { text: async () => text } })),
    structureFile: model && { path: `a/${model}.rmc6f`, sourceFile: {} },
});

let files, structure, requests, replies, fitReplies, notes, noteReplies, container, root, renders, titles, published;
const badge = () => container.querySelector('.llm-watchdog-badge');
const status = () => badge()?.textContent;
const problems = () => [...container.querySelectorAll('.ui-issue__text')].map((row) => row.textContent);
const show = async (props = {}) => {
    await act(async () => root.render(
        <IssueStoreProvider><IssueScope page="dashboard">
            <Profiler id="badge" onRender={() => { renders.push(status()); titles.push(badge()?.title); }}>
                <Dashboard directory="a" watchFiles onRunChange={published} {...props} />
            </Profiler>
        </IssueScope></IssueStoreProvider>
    ));
};
const wait = (ms) => act(async () => { await vi.advanceTimersByTimeAsync(ms); });
const poll = () => wait(WATCH_INTERVAL_MS);
const enable = (watchdogEnabled) => act(async () => { saveSettings({ watchdogEnabled }); });
const openChart = () => act(async () => container.querySelector('.r-value-card button[aria-expanded]').click());
const withNotes = () => {
    saveSettings({ baseUrl: 'http://box.test/v1', model: 'box' });
    vi.advanceTimersByTime(3000);
};

beforeEach(() => {
    globalThis.IS_REACT_ACT_ENVIRONMENT = true;
    vi.useFakeTimers();
    clearPlotDataCache();
    forgetServers();
    saveSettings({ ...DEFAULT_SETTINGS, watchdogEnabled: true });
    files = logs();
    structure = null;
    requests = [];
    replies = [];
    fitReplies = [500];
    notes = [];
    noteReplies = [];
    renders = [];
    titles = [];
    published = vi.fn();
    axios.get.mockImplementation(async (url, { params }) => {
        if (url.endsWith('/api/files')) return { data: { files: files.map(({ text, ...file }) => file) } };
        if (url.endsWith('/api/structure')) return structure || { data: { source: `${params.dir}/box.rmc6f` } };
        if (url.endsWith('/api/plot/metadata')) return { data: { title: params.path } };
        if (!url.endsWith('/api/plot/data')) throw new Error(url);
        requests.push(params.path);
        const isFit = params.path.endsWith('.csv');
        const reply = isFit ? fitReplies.shift() : replies.shift();
        if (typeof reply === 'number') throw Object.assign(new Error('busy'), { response: { status: reply, data: { error: 'busy' } } });
        if (isFit && reply) await reply;
        if (isFit) return { data: { series: [{ label: 'fit', x: [1, 2], y: [1, 2] }] } };
        return { data: reply ? await reply : history(files, params.path) };
    });
    vi.stubGlobal('fetch', vi.fn(async (url, { body } = {}) => {
        if (!url.endsWith('/chat/completions')) return Response.json({});
        const prompt = JSON.parse(body).messages.at(-1).content;
        notes.push({ url, steps: Number(/"n_steps":(\d+)/.exec(prompt)?.[1]) });
        const number = notes.length;
        await noteReplies.shift();
        return Response.json({ choices: [{ message: { content: `STATUS: improving — note ${number}` }, finish_reason: 'stop' }] });
    }));
    container = document.createElement('div');
    document.body.appendChild(container);
    root = createRoot(container);
});

afterEach(() => {
    act(() => root.unmount());
    container.remove();
    saveSettings(DEFAULT_SETTINGS);
    vi.unstubAllGlobals();
    vi.useRealTimers();
});

it('judges the joined logs as in a picked folder, even with the card closed', async () => {
    await show({ directory: 'picked', localRun: pickedRun(files) });
    const verdict = status();
    expect(verdict).toBe('Improving');
    expect(requests).toEqual([]);
    await show();
    expect([status(), requests]).toEqual([verdict, [path]]);
    expect(badge().title).toContain('every χ² term');
    expect(published.mock.calls).toEqual([[null]]);
});

it('waits for the model to choose between runs before reading a history or asking for a note', async () => {
    withNotes();
    files = [...twoRuns, can];
    const pending = Promise.withResolvers();
    structure = pending.promise;
    await show();
    await wait(2000);
    const before = status();
    await act(async () => pending.resolve({ data: { source: can.path } }));
    await wait(100);
    expect({ before, after: status(), requests, steps: notes.map((note) => note.steps) }).toEqual({
        before: undefined, after: 'ImprovingAI', requests: ['a/can-00.log'], steps: [60],
    });
});

it('lets the chart read the first run while the badge waits for the model', async () => {
    files = [...twoRuns, can];
    const pending = Promise.withResolvers();
    structure = pending.promise;
    await show();
    await openChart();
    expect(container.querySelector('.r-value-card .interactive-plot svg')).not.toBeNull();
    expect([requests, status()]).toEqual([[path], undefined]);
    await act(async () => pending.resolve({ data: { source: can.path } }));
    expect([requests, status()]).toEqual([[path, 'a/can-00.log'], 'Improving']);
});

it('shows the only run while its model is still loading', async () => {
    files = [...logs(), { ...can, name: 'box.rmc6f', path: 'a/box.rmc6f' }];
    structure = new Promise(() => {});
    await show();
    expect([status(), requests]).toEqual(['Improving', [path]]);
});

it('uses the first charted run immediately when there is no model file', async () => {
    files = twoRuns;
    structure = new Promise(() => {});
    await show();
    expect([status(), requests]).toEqual(['Diverging', [path]]);
});

it('uses the charted run when the model cannot be read', async () => {
    files = [...twoRuns, can];
    const pending = Promise.withResolvers();
    structure = pending.promise;
    await show();
    await act(async () => pending.reject(new Error('unreadable model')));
    expect([status(), requests]).toEqual(['Diverging', [path]]);
    await poll();
    expect(status()).toBe('Diverging');
});

it('keeps the selected run and its note while Live Data reads the model again', async () => {
    withNotes();
    files = [...twoRuns, can];
    structure = { data: { source: can.path } };
    await show();
    await wait(100);
    const first = badge()?.title;
    files = [...twoRuns, { ...can, modified: 2 }];
    const pending = Promise.withResolvers();
    structure = pending.promise;
    axios.get.mockClear();
    renders = [];
    await poll();
    expect(axios.get.mock.calls.some(([url]) => url.endsWith('/api/structure'))).toBe(true);
    expect(status()).toBe('ImprovingAI');
    expect(badge().title).toBe(first);
    await act(async () => pending.resolve({ data: { source: can.path } }));
    expect(renders).not.toContain(undefined);
    expect([badge().title, notes.length, requests]).toEqual([first, 1, ['a/can-00.log']]);
});

it('chart, badge and Copilot share one read of the newest log when an older listing answers last', async () => {
    beginListing('a');
    await show({ wantAssistantData: true });
    await openChart();
    expect([status(), requests]).toEqual(['Improving', [path]]);
    const answer = axios.get.getMockImplementation();
    const older = Promise.withResolvers();
    axios.get.mockImplementationOnce(() => older.promise);
    const before = files.map(({ text, ...file }) => file);
    await poll();
    // The app asks later and hears first.
    files = logs('a', rising, 2);
    await act(async () => { await listFolder('a', () => true); });
    axios.get.mockImplementation(answer);
    await act(async () => older.resolve({ data: { files: before } }));
    expect([status(), requests]).toEqual(['Diverging', [path, path]]);
    expect(published.mock.lastCall[0].files.find((file) => file.plotKind === 'r_value').plotData.chiTerms)
        .toEqual(history(files).chiTerms);
    await poll();
    expect(requests).toHaveLength(2);
});

it('never requests a picked path on returning to the same server folder', async () => {
    await show();
    const { text, ...file } = log('picked', 'other-00.log', rising);
    const picked = { ...file, sourceFile: { text: async () => text } };
    await show({ directory: 'picked', localRun: { runId: 1, files: [picked] } });
    expect(status()).toBe('Diverging');
    await show();
    expect([status(), requests]).toEqual(['Improving', [path]]);
});

it('with the watchdog off only the open chart asks, once per version', async () => {
    await enable(false);
    await show();
    files = logs('a', falling, 2);
    await poll();
    expect(requests).toEqual([]);
    await openChart();
    await poll();
    expect(requests).toEqual([path]);
    files = logs('a', rising, 3);
    await poll();
    expect(requests).toEqual([path, path]);
    expect(badge()).toBeNull();
});

it('stops asking when switched off with a read in flight', async () => {
    const late = Promise.withResolvers();
    replies.push(late.promise);
    await show();
    await enable(false);
    await act(async () => late.resolve(history(files)));
    files = logs('a', rising, 2);
    await poll();
    expect([status(), requests]).toEqual([undefined, [path]]);
});

it.each(['chart', 'Copilot'])('shares the history already read by the %s and each new version', async (reader) => {
    await enable(false);
    await show({ wantAssistantData: reader === 'Copilot' });
    if (reader === 'chart') await openChart();
    expect(requests).toEqual([path]);
    const before = published.mock.calls.length;
    await enable(true);
    await poll();
    expect(published).toHaveBeenCalledTimes(before);
    const first = status();
    files = logs('a', [...falling, ...rising], 2);
    await poll();
    await poll();
    expect(requests).toEqual([path, path]);
    if (reader === 'Copilot') {
        const run = published.mock.lastCall[0];
        expect(run.files.map((file) => file.plotData)).toEqual([history(files), undefined]);
    }
    expect([first, status()]).toEqual(['Improving', 'Diverging']);
});

it.each([2, 1])('takes the saved history when the chart succeeds after %i failures', async (count) => {
    files = [log('a', 'box-00.log', drop)];
    await show();
    expect(status()).toBe('Improving');
    files = [log('a', 'box-00.log', flat, 2)];
    replies.push(...Array(count).fill(500));
    for (let i = 0; i < count; i += 1) await poll();
    expect(status()).toBe('Improving');
    await openChart();
    expect(requests).toEqual(Array(count + 2).fill(path));
    expect(status()).toBe('Converged');
});

it.each(['chart', 'Copilot'])('takes the first history from the %s with Live Data off', async (reader) => {
    replies.push(500);
    await show({ watchFiles: false });
    expect(badge()).toBeNull();
    if (reader === 'chart') await openChart();
    else await show({ watchFiles: false, wantAssistantData: true });
    expect([requests, status()]).toEqual([[path, path], 'Improving']);
});

it('takes the saved history when a model save makes the Copilot try again', async () => {
    files = [log('a', 'box-00.log', drop), box];
    await show({ wantAssistantData: true });
    replies.push(500, 500);
    files = [log('a', 'box-00.log', flat, 2), box];
    await poll();
    await poll();
    expect([status(), requests]).toEqual(['Improving', [path, path, path]]);
    files = [files[0], { ...box, modified: 2 }];
    await poll();
    expect(requests).toEqual([path, path, path, path]);
    expect(published.mock.lastCall[0].files[0].plotData).toEqual(history(files));
    expect(status()).toBe('Converged');
});

it.each(['chart', 'Copilot'])('clears the %s failure when the badge gets the log', async (reader) => {
    await enable(false);
    replies.push(500);
    await show({ wantAssistantData: reader === 'Copilot' });
    if (reader === 'chart') await openChart();
    expect(problems()).toEqual(['busy']);
    await enable(true);
    expect([requests, status()]).toEqual([[path, path], 'Improving']);
    expect(problems()).toEqual([]);
    if (reader === 'chart') expect(container.querySelector('.r-value-card .interactive-plot svg')).not.toBeNull();
    else expect(published.mock.lastCall[0].files[0].plotData).toEqual(history(files));
});

it('publishes a retried log with the rest of the Copilot round', async () => {
    replies.push(500);
    files = [log('a', 'box-00.log', drop)];
    await show({ wantAssistantData: true });
    const pending = Promise.withResolvers();
    fitReplies = [pending.promise];
    files = [log('a', 'box-00.log', flat, 2), fit];
    await poll();
    expect(status()).toBe('Converged');
    expect(published.mock.lastCall[0].files[0].plotData).toBeUndefined();
    await act(async () => pending.resolve());
    expect(published.mock.lastCall[0].files.every((file) => file.plotData)).toBe(true);
});

it('shares a refusal until the log changes, even with a new reader', async () => {
    replies.push(400);
    await show();
    await openChart();
    await show({ wantAssistantData: true });
    expect([requests, status()]).toEqual([[path], undefined]);
    files = logs('a', falling, 2);
    await poll();
    expect([requests, status(), problems()]).toEqual([[path, path], 'Improving', []]);
});

it('ignores a failed log while another run is read', async () => {
    files = [...twoRuns, fit, box];
    replies.push(500);
    fitReplies = [400, 400, 400];
    await show();
    await act(async () => [...container.querySelectorAll('.loaded-files-card button[aria-expanded]')].at(-1).click());
    await act(async () => container.querySelector('[aria-label="Hide box-00.log chart"]').click());
    expect(status()).toBe('Improving');
    expect([...requests].sort()).toEqual([path, fit.path, 'a/can-00.log']);
    requests = [];
    for (let i = 0; i < 4; i += 1) await poll();
    expect(requests).toEqual([]);
});

it.each(['absent', 'hidden'])('keeps the only chartable run through a failed model re-read with box %s', async (boxLog) => {
    withNotes();
    files = [log('a', 'can-00.log', drop), can];
    if (boxLog === 'hidden') files.unshift(rewritten);
    structure = { data: { source: can.path } };
    await show();
    if (boxLog === 'hidden') {
        await act(async () => container.querySelector('.loaded-files-card button[aria-expanded]').click());
        await act(async () => container.querySelector('[aria-label="Hide box-00.log chart"]').click());
    }
    expect(status()).toBe('ImprovingAI');
    const first = badge().title;
    files = files.map((file) => file === can ? { ...can, modified: 2 } : file);
    const pending = Promise.withResolvers();
    structure = pending.promise;
    titles = [];
    await poll();
    await act(async () => pending.reject({ response: { status: 500 } }));
    const during = status();
    structure = { data: { source: can.path } };
    await poll();
    expect(during).toBe('ImprovingAI');
    expect(new Set(titles)).toEqual(new Set([first]));
    expect(notes.map((note) => note.steps)).toEqual([30]);
});

it('waits for the selected run through two failed model re-reads', async () => {
    withNotes();
    files = [rewritten, log('a', 'can-00.log', drop), can];
    structure = { data: { source: can.path } };
    await show();
    expect(status()).toBe('ImprovingAI');
    files = [files[0], files[1], { ...can, modified: 2 }];
    const pending = Promise.withResolvers();
    structure = pending.promise;
    renders = [];
    await poll();
    await act(async () => pending.reject({ response: { status: 500 } }));
    await wait(100);
    const during = status();
    await poll();
    await wait(100);
    expect(status()).toBeUndefined();
    structure = { data: { source: can.path } };
    await poll(); // The next retry is two checks later.
    await poll();
    await wait(100);
    expect({ during, after: status(), steps: notes.map((note) => note.steps), requests }).toEqual({
        during: undefined, after: 'ImprovingAI', steps: [30], requests: ['a/can-00.log'],
    });
    expect(renders.join()).not.toContain('Diverging');
    expect(badge().title).toContain('note 1');
});

it.each(['badge', 'chart'])('retries the newer failure for the %s after a late success', async (reader) => {
    files = [log('a', 'box-00.log', drop)];
    const old = history(files);
    const late = Promise.withResolvers();
    replies.push(late.promise, 500);
    if (reader === 'chart') await enable(false);
    await show();
    if (reader === 'chart') await openChart();
    files = [rewritten];
    await poll();
    expect(requests).toEqual([path, path]);
    await act(async () => late.resolve(old));
    replies.push({ ...history(files), title: 'box save' });
    requests = [];
    for (let i = 0; i < 12; i += 1) await poll();
    expect(requests).toEqual([path]);
    if (reader === 'badge') expect(status()).toBe('Diverging');
    else expect(container.querySelector('.r-value-card .interactive-plot svg')?.getAttribute('aria-label')).toBe('box save');
});

it('ignores a late failure after the newer log succeeded', async () => {
    const late = Promise.withResolvers();
    replies.push(late.promise);
    await show();
    files = [rewritten];
    await poll();
    await act(async () => late.reject({ response: { status: 500 } }));
    for (let i = 0; i < 12; i += 1) await poll();
    expect([requests, status()]).toEqual([[path, path], 'Diverging']);
    expect(hasRetryablePlot(files)).toBe(false);
});

it('keeps the verdict while the second log grows and drops a late version', async () => {
    await show();
    await poll();
    const late = Promise.withResolvers();
    replies.push(late.promise);
    files = logs('a', [...falling, 30], 2);
    await poll();
    const during = status();
    files = logs('a', [...falling, 30, ...rising], 3);
    await poll();
    await act(async () => late.resolve(history(logs())));
    expect([during, status(), requests]).toEqual(['Improving', 'Diverging', [path, path, path]]);
});

it('drops a late save and its run’s note across folders with the same log names', async () => {
    withNotes();
    await show();
    const old = badge()?.title;
    const late = Promise.withResolvers();
    const next = Promise.withResolvers();
    replies.push(late.promise, next.promise);
    files = logs('a', falling, 2);
    await poll();
    files = logs('b', rising);
    await show({ directory: 'b' });
    expect(badge()).toBeNull();
    await act(async () => next.resolve(history(files)));
    await act(async () => late.resolve(history(logs())));
    await wait(100);
    expect(requests).toEqual([path, path, 'b/box-00.log']);
    expect(old).toContain('note 1');
    expect(status()).toBe('DivergingAI');
    expect(badge().title).toContain('note 2');
});

it('clears the old verdict and note when another run is charted in the folder', async () => {
    withNotes();
    await show();
    files = [log('a', 'other-00.log', rising)];
    const next = Promise.withResolvers();
    replies.push(next.promise);
    await poll();
    expect(badge()).toBeNull();
    renders = [];
    await act(async () => next.resolve(history(files)));
    expect(renders).not.toContain('ImprovingAI');
    expect([status(), notes.length, requests]).toEqual(['Diverging', 1, [path, 'a/other-00.log']]);
    await wait(100);
    expect(badge().title).toContain('note 2');
});

it('retries a failed badge read at the next check with the chart closed', async () => {
    replies.push(500);
    await show();
    expect(badge()).toBeNull();
    await poll();
    await poll();
    expect([status(), requests]).toEqual(['Improving', [path, path]]);
});

it.each(['watchdog', 'chart'])('ignores a log failure once the %s stops reading it', async (reader) => {
    files = [log('a', 'box-00.log', falling), fit, box];
    replies.push(500);
    fitReplies = [400, 400, 400];
    if (reader === 'chart') await enable(false);
    await show();
    if (reader === 'chart') {
        await openChart();
        await openChart(); // Collapse it again after the failure.
    } else await enable(false);
    expect([...requests].sort()).toEqual([path, fit.path]);
    requests = [];
    for (let i = 0; i < 4; i += 1) await poll();
    expect(requests).toEqual([]);
});

it.each(['chart', 'Copilot', 'both'])('keeps retrying with %s open after switching the watchdog off', async (reader) => {
    await show({ wantAssistantData: reader !== 'chart' });
    if (reader !== 'Copilot') await openChart();
    requests = [];
    replies.push(500, 500);
    files = logs('a', [...falling, 30], 2);
    await poll();
    expect(requests).toEqual([path]);
    await enable(false);
    const counts = [];
    for (let i = 0; i < 4; i += 1) {
        await poll();
        counts.push(requests.length);
    }
    expect(counts).toEqual([2, 2, 3, 3]);
    expect(problems()).toEqual([]);
});

it('asks immediately when enabled again and retries the next failure', async () => {
    replies.push(500, 500);
    await show();
    await enable(false);
    await poll();
    await enable(true);
    expect(requests).toEqual([path, path]);
    await poll();
    expect([requests, status()]).toEqual([[path, path, path], 'Improving']);
});

it('still retries a fit that failed independently when the watchdog is off', async () => {
    files = [log('a', 'box-00.log', falling), fit, box];
    replies.push(500);
    await show();
    await enable(false);
    requests = [];
    await poll();
    expect(requests).toEqual([fit.path]);
});

it.each([500, 400])('keeps the verdict after a save returns %i until the next good answer', async (failure) => {
    await show();
    expect(status()).toBe('Improving');
    files = logs('a', [...falling, ...rising], 2);
    replies.push(failure);
    await poll();
    expect(status()).toBe('Improving');
    if (failure === 400) {
        await poll();
        expect([status(), requests]).toEqual(['Improving', [path, path]]);
        files = logs('a', [...falling, ...rising], 3);
    }
    await poll();
    expect([status(), requests]).toEqual(['Diverging', [path, path, path]]);
});

it('shares the failure, its Problems row and the retry with the chart and Copilot', async () => {
    await show({ wantAssistantData: true });
    await openChart();
    replies.push(500);
    files = logs('a', [...falling, ...rising], 2);
    await poll();
    expect(problems()).toEqual(['busy']);
    await poll();
    expect(problems()).toEqual([]);
    expect(requests).toEqual([path, path, path]);
    expect(status()).toBe('Diverging');
});

it('waits for a changed log after a 400 even when another plot retries', async () => {
    replies.push(400);
    await show();
    const fit = 'a/box_FQ1.csv';
    files = [...files, { name: 'box_FQ1.csv', path: fit, plotKind: 'xray_sq', modified: 2 }];
    await poll();
    await poll();
    const before = status();
    files = logs('a', falling, 2);
    await poll();
    expect([before, status(), requests]).toEqual([undefined, 'Improving', [path, fit, fit, path]]);
});

it('asks for one note on opening and none for a save alone', async () => {
    withNotes();
    await show();
    const first = badge()?.title;
    files = logs('a', [...falling, 30], 2);
    await poll();
    await poll();
    expect(notes).toEqual([{ url: 'http://box.test/v1/chat/completions', steps: 40 }]);
    expect(requests).toEqual([path, path]);
    expect(first).toContain('note 1');
    expect(badge().title).toBe(first);
});

it.each(['refused', 'pending'])('drops the previous history even when the next run is %s', async (read) => {
    withNotes();
    const model = { ...can, name: 'box.rmc6f', path: 'a/box.rmc6f' };
    files = [log('a', 'box-00.log', falling), twoRuns[1], model];
    await show();
    expect(status()).toBe('ImprovingAI');
    await act(async () => container.querySelector('.loaded-files-card button[aria-expanded]').click());
    replies.push(read === 'refused' ? 400 : new Promise(() => {}));
    await act(async () => container.querySelector('[aria-label="Hide box-00.log chart"]').click());
    expect(badge()).toBeNull();
    files = [rewritten, twoRuns[1], model];
    await poll();
    const next = Promise.withResolvers();
    replies.push(next.promise);
    renders = [];
    await act(async () => container.querySelector('[aria-label="Show box-00.log chart"]').click());
    await wait(100);
    const visible = renders.filter(Boolean);
    await act(async () => next.resolve(history(files)));
    await wait(100);
    expect(requests).toEqual([path, 'a/can-00.log', path]);
    expect({ visible, status: status(), steps: notes.map((note) => note.steps) }).toEqual({
        visible: [], status: 'DivergingAI', steps: [20, 25],
    });
});

it.each(['before', 'while off'])('waits for a missed save with a model set %s', async (when) => {
    if (when === 'before') withNotes();
    files = [log('a', 'box-00.log', falling)];
    await show();
    await enable(false);
    if (when === 'while off') await act(async () => withNotes());
    files = [rewritten];
    await poll();
    expect(requests).toEqual([path]);
    const next = Promise.withResolvers();
    replies.push(next.promise);
    renders = [];
    await enable(true);
    await wait(100);
    const visible = renders.filter(Boolean);
    await act(async () => next.resolve(history(files)));
    await wait(100);
    expect(requests).toEqual([path, path]);
    expect(renders.join()).not.toContain('Improving');
    expect({ visible, status: status(), steps: notes.map((note) => note.steps) }).toEqual({
        visible: [], status: 'DivergingAI', steps: when === 'before' ? [20, 25] : [25],
    });
});

it('keeps the note record across a pause and reuses an unchanged log', async () => {
    withNotes();
    await show();
    await enable(false);
    await enable(true);
    expect([status(), requests, notes.length]).toEqual(['ImprovingAI', [path], 1]);
    await enable(false);
    files = logs('a', [...falling, 30], 2);
    await poll();
    await enable(true);
    expect([status(), requests, notes.length]).toEqual(['ImprovingAI', [path, path], 1]);
});

it.each(['box', 'can'])('never commits the previous badge when picking another folder with %s', async (stem) => {
    withNotes();
    await show({ localRun: pickedRun([log('a', 'box-00.log', falling)]) });
    expect(status()).toBe('ImprovingAI');
    renders = [];
    await show({ localRun: pickedRun([log('a', `${stem}-00.log`, rising)], 2) });
    await wait(100);
    expect(renders.join()).not.toContain('Improving');
    expect(status()).toBe('DivergingAI');
    expect(badge().title).toContain('note 2');
});

it('clears the verdict before drawing another parsed run in the same picked folder', async () => {
    vi.stubGlobal('Worker', class {
        postMessage() {}
        terminate() {}
    });
    withNotes();
    const entries = [log('a', 'aa-00.log', falling), log('a', 'bb-00.log', rising)];
    await show({ localRun: pickedRun(entries, 1, 'aa') });
    expect(status()).toBe('ImprovingAI');
    renders = [];
    await show({ localRun: pickedRun(entries, 1, 'bb') });
    expect(renders.join()).not.toContain('Improving');
    expect([status(), notes.length]).toEqual(['Diverging', 1]);
    await wait(100);
    expect(badge().title).toContain('note 2');
});

it.each(['server', 'picked'])('judges a rewritten %s log when only the first term changes', async (source) => {
    const read = async (values, modified) => {
        files = [log('a', 'box-00.log', values, modified)];
        if (source === 'picked') await show({ localRun: pickedRun(files) });
        else if (modified === 1) await show();
        else await poll();
    };
    await read(falling, 1);
    expect(status()).toBe('Improving');
    await read(rising, 2);
    expect(status()).toBe('Diverging');
});

it.each(['server', 'picked'])('drops a late %s note when the verdict changes', async (source) => {
    withNotes();
    const pending = Promise.withResolvers();
    noteReplies.push(pending.promise);
    files = [log('a', 'box-00.log', drop)];
    await show(source === 'picked' ? { localRun: pickedRun(files) } : {});
    expect(status()).toBe('Improving');
    files = [log('a', 'box-00.log', climb, 2)];
    if (source === 'picked') await show({ localRun: pickedRun(files) });
    else await poll();
    expect([status(), notes.length]).toEqual(['Diverging', 1]);
    await act(async () => pending.resolve());
    expect(titles.join()).not.toContain('note 1');
    expect([status(), badge().title.split(' — ')[0], notes.map((note) => note.steps)]).toEqual(['DivergingAI', 'note 2', [30, 40]]);
});

it('never draws the old verdict on resuming after a picked log changed', async () => {
    withNotes();
    await show({ localRun: pickedRun([log('a', 'box-00.log', drop)]) });
    expect(status()).toBe('ImprovingAI');
    await enable(false);
    await show({ localRun: pickedRun([log('a', 'box-00.log', climb, 2)]) });
    renders = [];
    await enable(true);
    expect(renders.join()).not.toContain('Improving');
    expect(status()).toBe('DivergingAI');
});

it.each(['server', 'picked'])('judges a %s rewrite that changes only inner rows', async (source) => {
    withNotes();
    files = [log('a', 'box-00.log', drop)];
    await show(source === 'picked' ? { localRun: pickedRun(files) } : {});
    expect(status()).toBe('ImprovingAI');
    files = [log('a', 'box-00.log', [...drop.slice(0, 20), ...Array(10).fill(31)], 2)];
    if (source === 'picked') await show({ localRun: pickedRun(files) });
    else await poll();
    expect([status(), notes.length]).toEqual(['ConvergedAI', 2]);
});
