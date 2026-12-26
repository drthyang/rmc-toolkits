// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang
/* @vitest-environment jsdom */

// Whose note the watchdog badge shows, when it asks for one, and with which
// key: the hook on the app's own settings store, beside a server that counts
// its requests. Nothing leaves the test: fetch is a stub.

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import React, { act } from 'react';
import { createRoot } from 'react-dom/client';
import AssistantConnectionBar from '../components/AssistantConnectionBar';
import ConnectionSettings from '../components/ConnectionSettings';
import { forgetServers } from '../provider/contextGuard';
import { DEFAULT_SETTINGS, loadSettings, saveSettings, useLlmSettings } from '../settings';
import { useWatchdog } from '../watchdog/useWatchdog';

const BOX = 'http://box.test/v1';
const OTHER = 'http://other.test/v1';
const MINUTE = 60000;

// A χ² history that falls at every step: "improving" at any length.
const falling = (points) => Array.from({ length: points }, (_, index) => 5 - index * 0.001);
const logFile = (path, y) => ({ path, plotData: { chiColumn: null, series: [{ label: 'chi', x: y.map((_, index) => index), y }] } });
// Several logs of one run, as the Dashboard joins them.
const joined = (paths, y) => logFile(`r-value:${paths.join('|')}`, y);

const RUN_A = logFile('picked/aa-00.log', falling(40));
const RUN_B = logFile('picked/bb-00.log', falling(40));

let container;
let root;
let sent;
let answer;

const Badge = ({ file }) => {
    const { status, source, note } = useWatchdog({ rValueFile: file, settings: useLlmSettings() });
    return `${status}|${source}|${note ?? ''}`;
};
const wait = (ms) => act(async () => { await vi.advanceTimersByTimeAsync(ms); });
const show = async (file) => {
    await act(async () => { root.render(<Badge file={file} />); });
    await wait(0);
};
const save = async (patch) => {
    await act(async () => { saveSettings(patch); });
    await wait(0);
};
// As the key field saves it: at every character.
const type = async (key, ms) => {
    for (let end = 1; end <= key.length; end += 1) {
        await save({ apiKey: key.slice(0, end) });
        if (end < key.length) await wait(ms);
    }
};
const shown = () => container.textContent;
const keys = () => sent.map(({ key }) => key);

const noteReply = (text) => Response.json({ choices: [{ message: { content: `STATUS: improving — ${text}` }, finish_reason: 'stop' }] });
const pending = (signal) => new Promise((resolve, reject) => { signal?.addEventListener('abort', () => reject(signal.reason)); });

beforeEach(async () => {
    globalThis.IS_REACT_ACT_ENVIRONMENT = true;
    forgetServers();
    vi.useFakeTimers();
    sent = [];
    answer = () => noteReply(`note ${sent.length}`);
    vi.stubGlobal('fetch', vi.fn(async (url, { headers = {}, signal, body } = {}) => {
        if (!String(url).endsWith('/chat/completions')) return Response.json({});
        const { model, messages } = JSON.parse(body);
        sent.push({ host: new URL(url).host, model, key: headers.Authorization ?? null, signal, prompt: messages.at(-1).content });
        return answer(signal);
    }));
    saveSettings({ ...DEFAULT_SETTINGS, baseUrl: BOX, model: 'm', watchdogEnabled: true });
    // Saved long before the badge appears.
    vi.advanceTimersByTime(MINUTE);
    container = document.createElement('div');
    document.body.appendChild(container);
    root = createRoot(container);
});

afterEach(() => {
    act(() => root.unmount());
    container.remove();
    vi.useRealTimers();
    vi.unstubAllGlobals();
    saveSettings({ ...DEFAULT_SETTINGS });
});

describe('a note belongs to the run, the address and the model it was written for', () => {
    it('another run with the same verdict: the note goes, and the run is asked about at once', async () => {
        await show(RUN_A);
        expect(shown()).toBe('improving|llm|note 1');
        answer = pending;
        await show(RUN_B);
        await wait(100);
        expect(shown()).toBe('improving|heuristic|');
        expect(sent).toHaveLength(2);
        // The verdict on the run before is no "previous assessment" of this one.
        expect(sent[1].prompt).not.toContain('previous assessment');
    });

    it('a request about the run before ends, and does not hold up the next', async () => {
        answer = pending;
        await show(RUN_A);
        answer = () => noteReply('of run B');
        await show(RUN_B);
        await wait(100);
        expect(sent.map(({ signal }) => signal.aborted)).toEqual([true, false]);
        expect(shown()).toBe('improving|llm|of run B');
    });

    it('a folder opened after one of the same name is another run', async () => {
        await show(RUN_A);
        answer = pending;
        // As the Dashboard hands over a run it opens: first the file, not read yet.
        await show({ path: RUN_A.path });
        await show(logFile(RUN_A.path, falling(40)));
        expect(shown()).toBe('improving|heuristic|');
        expect(sent).toHaveLength(2);
    });

    it('nor does a request about the folder before end up on it', async () => {
        let reply;
        answer = () => new Promise((resolve) => { reply = () => resolve(noteReply('of the folder before')); });
        await show(RUN_A);
        const before = reply;
        await show({ path: RUN_A.path });
        expect(sent[0].signal.aborted).toBe(true);
        answer = pending;
        await show(logFile(RUN_A.path, falling(40)));
        await act(async () => { before(); });
        await wait(0);
        expect(shown()).toBe('improving|heuristic|');
        expect(sent).toHaveLength(2);
    });

    it('a run that is only passed on the way to another one is not asked about', async () => {
        await show(RUN_A);
        const passed = logFile('picked/cc-00.log', falling(50));
        await show(passed);
        await show({ path: RUN_B.path });
        await show(RUN_B);
        await wait(MINUTE);
        expect(sent.map(({ prompt }) => /"n_steps":(\d+)/.exec(prompt)[1])).toEqual(['40', '40']);
    });

    it.each([['address', { baseUrl: OTHER }], ['model', { model: 'm2' }]])('another %s: the note goes, and the new one is asked once', async (_, patch) => {
        await show(RUN_A);
        answer = pending;
        await save(patch);
        await wait(3000);
        expect(shown()).toBe('improving|heuristic|');
        expect(sent).toHaveLength(2);
        expect(sent[1]).toMatchObject({ host: 'box.test', model: 'm', ...(patch.model ? { model: 'm2' } : { host: 'other.test' }) });
        await show(logFile(RUN_A.path, falling(41)));
        expect(sent).toHaveLength(2);
    });

    it('another address where the connection test then picks a model: one request, with that model', async () => {
        await show(RUN_A);
        await save({ baseUrl: OTHER });
        await wait(300);
        await save({ model: 'theirs' });
        await wait(MINUTE);
        expect(sent.map(({ host, model }) => [host, model])).toEqual([['box.test', 'm'], ['other.test', 'theirs']]);
    });

    it('back at the first model before the second has answered: it is asked again', async () => {
        await show(RUN_A);
        answer = pending;
        await save({ model: 'm2' });
        await wait(3000);
        answer = () => noteReply('again');
        await save({ model: 'm' });
        await wait(3000);
        expect(sent.map(({ model }) => model)).toEqual(['m', 'm2', 'm']);
        expect(shown()).toBe('improving|llm|again');
    });

    it('a log that is hidden or cannot be read for a moment leaves the run the same', async () => {
        await show(RUN_A);
        for (const gone of [null, { path: RUN_A.path, parseError: 'does not contain chi values' }]) {
            await show(gone);
            await show(RUN_A);
            expect(shown()).toBe('improving|llm|note 1');
        }
        expect(sent).toHaveLength(1);
    });
});

describe('one run with Live Data on', () => {
    it('keeps a late note through a save with the same verdict', async () => {
        const slow = Promise.withResolvers();
        answer = () => slow.promise;
        await show(logFile(RUN_A.path, falling(30)));
        await show(RUN_A);
        await act(async () => slow.resolve(noteReply('still falling')));
        expect(shown()).toBe('improving|llm|still falling');
        expect(sent).toHaveLength(1);
    });

    it('does not bring a note back when the verdict flips back during a request', async () => {
        await show(RUN_A);
        const slow = Promise.withResolvers();
        answer = () => slow.promise;
        await show(logFile(RUN_A.path, falling(40).reverse()));
        await show(RUN_A);
        expect(shown()).toBe('improving|heuristic|');
        expect(sent).toHaveLength(2);
        answer = pending;
        await act(async () => slow.resolve(noteReply('rising')));
        expect(shown()).toBe('improving|heuristic|');
        expect(sent).toHaveLength(3);
    });

    it('is asked about as often as before: first, then each interval that brought enough new steps', async () => {
        const counts = [];
        const see = async (file, ms) => {
            await wait(ms);
            await show(file);
            counts.push([sent.length, shown().split('|')[2]]);
        };
        const [log0, log1] = ['picked/aa-00.log', 'picked/aa-01.log'];
        await see(logFile(log0, falling(40)), 0);
        await see(logFile(log0, falling(40)), 3000);
        await see(logFile(log0, falling(60)), 3000);
        // Enough steps, too early; a restart adds a log to the run.
        await see(joined([log0, log1], falling(300)), 3000);
        await see(joined([log0, log1], falling(301)), 5 * MINUTE);
        await see(joined([log0, log1], falling(310)), 5 * MINUTE);
        await see(joined([log0, log1], falling(600)), 5 * MINUTE);
        answer = () => new Response('{}', { status: 500 });
        await see(joined([log0, log1], falling(900)), 5 * MINUTE);
        expect(counts).toEqual([
            [1, 'note 1'], [1, 'note 1'], [1, 'note 1'], [1, 'note 1'],
            [2, 'note 2'], [2, 'note 2'], [3, 'note 3'], [4, 'note 3']
        ]);
        expect(sent[1].prompt).toContain('the previous assessment was "improving"');
    });
});

describe('a key that is being typed', () => {
    it('is not sent when it passes the saved key on the way', async () => {
        await save({ apiKey: 'abc' });
        await wait(MINUTE);
        answer = pending;
        await show(RUN_A);
        expect(keys()).toEqual(['Bearer abc']);
        await type('abcd', 30);
        await wait(1990);
        expect(keys()).toEqual(['Bearer abc']);
        await wait(20);
        expect(keys()).toEqual(['Bearer abc', 'Bearer abcd']);
        await wait(MINUTE);
        expect(sent).toHaveLength(2);
    });

    it('is not sent when it is cleared on the way to a new one', async () => {
        answer = pending;
        await show(RUN_A);
        await type('a', 30);
        await save({ apiKey: '' });
        await wait(30);
        await type('xy', 30);
        await wait(3000);
        expect(keys()).toEqual([null, 'Bearer xy']);
    });

    it('is not sent by a badge that first appears in the middle of the typing', async () => {
        answer = pending;
        await type('sec', 150);
        await show(RUN_A);
        await wait(150);
        await save({ apiKey: 'secret' });
        await wait(1990);
        expect(sent).toEqual([]);
        await wait(20);
        expect(keys()).toEqual(['Bearer secret']);
    });

    it.each([['forward', 3600000], ['back', -3600000]])('is not sent when the computer\'s clock is set %s in the middle of the typing', async (_, jump) => {
        answer = pending;
        await type('sec', 150);
        vi.setSystemTime(Date.now() + jump);
        await show(RUN_A);
        await wait(150);
        expect(sent).toEqual([]);
        await save({ apiKey: 'secret' });
        await wait(3000);
        expect(keys()).toEqual(['Bearer secret']);
    });

    it('is not asked with again after the server refused a request without one, until the run has new data', async () => {
        answer = () => new Response('{}', { status: 401 });
        await show(RUN_A);
        answer = () => noteReply('with the key');
        await type('key', 150);
        await wait(10 * MINUTE);
        expect(keys()).toEqual([null]);
        await show(logFile(RUN_A.path, falling(300)));
        expect(keys()).toEqual([null, 'Bearer key']);
        expect(shown()).toBe('improving|llm|with the key');
    });
});

// The fields themselves, on the app's store: which of them save while they are
// typed, and how many requests that makes.
describe('a field that is being typed', () => {
    const noModels = { status: 'idle', models: [] };
    const Fields = ({ file }) => {
        const settings = useLlmSettings();
        return (
            <>
                <AssistantConnectionBar connection={noModels} settings={settings} onSave={saveSettings} />
                <ConnectionSettings settings={settings} connection={noModels} onSave={saveSettings} onTest={async () => null} />
                <Badge file={file} />
            </>
        );
    };
    const showFields = async (file) => {
        await act(async () => { root.render(<Fields file={file} />); });
        await wait(0);
    };
    const setText = async (field, text, ms) => {
        await act(async () => {
            Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set.call(field, text);
            field.dispatchEvent(new Event('input', { bubbles: true }));
        });
        await wait(ms);
    };
    const typeIn = async (selector, text, ms = 150) => {
        const field = container.querySelector(selector);
        await act(async () => { field.focus(); });
        for (let end = 0; end <= text.length; end += 1) await setText(field, text.slice(0, end), ms);
        return field;
    };
    const models = () => sent.map(({ model }) => model);

    it('the model: one request, with the whole name, two seconds after the last character', async () => {
        await showFields(RUN_A);
        expect(models()).toEqual(['m']);
        await typeIn('.llm-model-input', 'llama');
        await wait(1800);
        expect(models()).toEqual(['m']);
        await wait(100);
        expect(models()).toEqual(['m', 'llama']);
        // Past the name in use on the way.
        await typeIn('.llm-model-input', 'llama-2');
        await wait(MINUTE);
        expect(models()).toEqual(['m', 'llama', 'llama-2']);
    });

    const interval = 'input[aria-label="Watchdog interval in minutes"]';

    it.each(['blur', 'close'])('saves a retyped interval on %s', async (end) => {
        await showFields(RUN_A);
        const field = await typeIn(interval, '');
        expect(field.value).toBe('');
        for (const digit of '15') await setText(field, field.value + digit, 0);
        expect(field.value).toBe('15');
        if (end === 'blur') await act(async () => { field.blur(); });
        else await show(RUN_A); // Remove the settings panel without a blur.
        expect(loadSettings().watchdogIntervalMin).toBe(15);
    });

    it('saves the retyped interval on Enter', async () => {
        await save({ watchdogIntervalMin: 15 });
        await showFields(RUN_A);
        const field = await typeIn(interval, '30');
        expect(document.activeElement).toBe(field);
        expect(loadSettings().watchdogIntervalMin).toBe(15);
        await act(async () => {
            field.dispatchEvent(new KeyboardEvent('keydown', { key: 'Enter', bubbles: true }));
        });
        expect(loadSettings().watchdogIntervalMin).toBe(30);
    });

    const eraseInterval = async () => {
        await save({ watchdogIntervalMin: 15 });
        await wait(MINUTE);
        await showFields(RUN_A);
        const field = container.querySelector(interval);
        await act(async () => { field.focus(); });
        expect(field.value).toBe('15');
        for (let i = 0; i < 2; i += 1) await setText(field, field.value.slice(0, -1), 100);
        expect(field.value).toBe('');
        return field;
    };

    it('restores 15 after two backspaces and blur', async () => {
        const field = await eraseInterval();
        await act(async () => { field.blur(); });
        expect([field.value, loadSettings().watchdogIntervalMin]).toEqual(['15', 15]);
    });

    it('keeps the running interval through two backspaces and a pause', async () => {
        await eraseInterval();
        await wait(10000);
        expect.soft(loadSettings().watchdogIntervalMin).toBe(15);
        await wait(4 * MINUTE);
        await showFields(logFile(RUN_A.path, falling(300)));
        expect(sent).toHaveLength(1);
        await wait(11 * MINUTE);
        await showFields(logFile(RUN_A.path, falling(301)));
        expect(sent).toHaveLength(2);
    });

    it.each([['0', 15], ['-1', 15], ['2.5', 15], ['240', 240], ['1', 1]])('finishes typing %s minutes', async (value, expected) => {
        await save({ watchdogIntervalMin: 15 });
        await showFields(RUN_A);
        const field = await typeIn(interval, value);
        await act(async () => { field.blur(); });
        expect([field.value, loadSettings().watchdogIntervalMin]).toEqual([String(expected), expected]);
    });

    it('does not use a prefix while the field still has focus', async () => {
        await showFields(RUN_A);
        const field = await typeIn(interval, '1');
        await wait(10000);
        expect(loadSettings().watchdogIntervalMin).toBe(DEFAULT_SETTINGS.watchdogIntervalMin);
        await setText(field, '15', 0);
        await act(async () => { field.blur(); });
        expect(loadSettings().watchdogIntervalMin).toBe(15);
    });

    it('the interval: a part of the number does not make a note due', async () => {
        await showFields(RUN_A);
        await wait(4 * MINUTE);
        await showFields(logFile(RUN_A.path, falling(300)));
        const field = await typeIn(interval, '15');
        await act(async () => { field.blur(); });
        await wait(MINUTE);
        expect(sent).toHaveLength(1);
        await wait(12 * MINUTE);
        await showFields(logFile(RUN_A.path, falling(301)));
        expect(sent).toHaveLength(2);
    });

    // Slowly, but never two seconds without an edit.
    it.each([
        ['interval', interval, '15', []],
        ['model', '.llm-model-input', 'llama', [{ model: 'llama', key: null }]],
        ['key', '#llm-api-key', 'secret', [{ model: 'm', key: 'Bearer secret' }]],
        ['address', '#llm-base-url', OTHER, []]
    ])('the %s, 1.5 s between the characters: nothing is sent for a part of it', async (name, selector, text, then) => {
        // A new key makes a note due only while the first one is still awaited.
        if (name === 'key') answer = pending;
        await showFields(RUN_A);
        await wait(4 * MINUTE);
        await showFields(logFile(RUN_A.path, falling(300)));
        await typeIn(selector, text, 1500);
        expect(sent).toHaveLength(1);
        await wait(10000);
        expect(sent.slice(1)).toMatchObject(then);
        expect(sent).toHaveLength(1 + then.length);
    });

    it('the address: one request, once the field is left', async () => {
        await showFields(RUN_A);
        const field = await typeIn('#llm-base-url', OTHER);
        await wait(MINUTE);
        expect(sent).toHaveLength(1);
        await act(async () => { field.blur(); });
        await wait(MINUTE);
        expect(sent.map(({ host }) => host)).toEqual(['box.test', 'other.test']);
    });
});
