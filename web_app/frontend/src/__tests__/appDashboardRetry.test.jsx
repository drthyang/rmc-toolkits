// @vitest-environment jsdom
// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { afterEach, beforeEach, expect, it, vi } from 'vitest';
import { act } from 'react';
import { createRoot } from 'react-dom/client';
import App from '../App';
import { WATCH_INTERVAL_MS } from '../browserData';
import { DOCK_STORAGE_KEY } from '../llm/components/dockLayout';
import { saveSettings } from '../llm/settings';

const box = vi.hoisted(() => ({}));
vi.mock('../browserData', async (original) => ({ ...await original(), isStaticMode: () => false }));
vi.mock('../useRunVolumes', () => ({ default: () => ({}) }));
vi.mock('../components/ModelSummary', () => ({ default: () => null }));
vi.mock('../llm', async (original) => ({
    ...await original(),
    WatchdogBadge: ({ rValueFile }) => {
        if (rValueFile.modified === box.badLog) throw new Error('Cannot draw log');
        return null;
    }
}));
vi.mock('axios', () => ({ default: { get: async (url) => {
    if (url.endsWith('/files')) {
        box.listings++;
        if (box.listings === box.saveAt) box.save++;
        if (box.listings === box.missAt) throw new Error('busy');
        if (box.cutOff) return { data: '{"files": [{' };
        const files = [
            { type: 'file', name: 'a.rmc6f', path: 'a.rmc6f', modified: box.save, size: 12 },
            { type: 'file', name: 'a-00.log', path: 'a-00.log', modified: box.log, size: 8, plotKind: 'r_value' }
        ];
        if (box.listings === box.saveAfter) box.save++;
        await box.slowListings?.[box.listings];
        return { data: { files } };
    }
    if (url.endsWith('/structure')) {
        const { save } = box;
        await box.slowStructure;
        if (box.refuse) throw Object.assign(new Error('No structure'), { response: { status: 500 } });
        return { data: { source: 'a.rmc6f', totalAtoms: 4 * save, supercell: [1, 1, 1],
            latticeVectors: [[4, 0, 0], [0, 4, 0], [0, 0, 4]] } };
    }
    return { data: { series: [] } };
} } }));

let host, root, logged, requests;
const button = (text) => [...host.querySelectorAll('button')].find((b) => b.textContent === text);
const click = (node) => act(async () => { node.click(); });
const ask = async (text) => {
    const input = host.querySelector('.llm-composer-input');
    await act(async () => {
        Object.getOwnPropertyDescriptor(HTMLTextAreaElement.prototype, 'value').set.call(input, text);
        input.dispatchEvent(new Event('input', { bubbles: true }));
    });
    await click(host.querySelector('.llm-send'));
};

beforeEach(async () => {
    globalThis.IS_REACT_ACT_ENVIRONMENT = true;
    vi.useFakeTimers();
    logged = vi.spyOn(console, 'error').mockImplementation(() => {});
    Object.assign(box, { save: 1, log: 1, badLog: 2, listings: 0, refuse: false, saveAt: null, saveAfter: null, missAt: null, cutOff: false, slowListings: null, slowStructure: null });
    requests = [];
    localStorage.removeItem(DOCK_STORAGE_KEY);
    saveSettings({ baseUrl: 'http://localhost:11434/v1', model: 'box', apiKey: '' });
    vi.stubGlobal('fetch', async (url, options) => {
        if (url.endsWith('/v1/models')) return Response.json({ data: [{ id: 'box' }] });
        if (!url.endsWith('/chat/completions')) return new Response(null, { status: 404 });
        requests.push(JSON.parse(options.body).messages);
        const delta = { content: 'First answer.\n\nOutcome: achieved — done.' };
        return new Response(`data: ${JSON.stringify({ choices: [{ delta, finish_reason: 'stop' }] })}\n\ndata: [DONE]\n\n`);
    });
    host = document.body.appendChild(document.createElement('div'));
    root = createRoot(host);
    await act(async () => { root.render(<App />); });
    await click(host.querySelector('.llm-chat-launcher'));
});
afterEach(() => {
    act(() => root.unmount());
    host.remove();
    logged.mockRestore();
    vi.unstubAllGlobals();
    vi.useRealTimers();
});

it('keeps the next Live Data check on time when retrying the default folder', async () => {
    const advance = (ms) => act(async () => { await vi.advanceTimersByTimeAsync(ms); });
    await click(host.querySelector('[type=checkbox]'));
    await ask('First question?');
    box.log++;
    await advance(WATCH_INTERVAL_MS);
    expect(logged).toHaveBeenCalled();
    // Choosing a folder would restart the clock halfway to the next check.
    await advance(WATCH_INTERVAL_MS / 2);
    box.badLog = null;
    await click(button('Try again'));
    expect(host.querySelector('.llm-config-divider')).toBeNull();
    box.save++;
    await advance(WATCH_INTERVAL_MS / 2);
    expect(host.querySelector('.llm-config-divider')).not.toBeNull();
});

it.each([
    ['a new save', 2, false, false],
    ['a new save without a structure answer', 2, true, false],
    ['a new save before the next Live Data check', 2, false, true],
    ['the same save', 1, false, false]
])('Dashboard retry checks the folder before the next question on %s', async (_, save, refuse, live) => {
    if (live) await click(host.querySelector('[type=checkbox]'));
    await ask('First question?');
    expect(host.textContent).toContain('First answer.');
    box.log++;
    await click(button('Load'));
    expect(logged).toHaveBeenCalled();
    Object.assign(box, { save, refuse, badLog: null, listings: 0 });
    await click(button('Try again'));
    await ask('Second question?');
    expect(requests).toHaveLength(2);
    const sent = JSON.stringify(requests[1]);
    expect(sent).toContain('Second question?');
    const context = JSON.parse(requests[1][1].content.match(/```json\n([\s\S]*)\n```/)[1]);
    expect(context.structure?.total_atoms).toBe(refuse ? undefined : 4 * save);
    expect.soft(sent.includes('First question?')).toBe(save === 1);
    expect.soft(sent.includes('First answer.')).toBe(save === 1);
    expect.soft(Boolean(host.querySelector('.llm-config-divider'))).toBe(save === 2);
    expect(box.listings).toBe(1);
});

const context = (index) => JSON.parse(requests[index][1].content.match(/```json\n([\s\S]*)\n```/)[1]).structure?.total_atoms;
const dividers = () => host.querySelectorAll('.llm-config-divider').length;

it.each([
    ['nothing else changed', false], ['a log grew', true]
])('a save during a Load leaves the earlier answers right until the next Load: %s', async (_, hasLog) => {
    box.badLog = null;
    await ask('First question?');
    Object.assign(box, { listings: 0, saveAfter: 1 });
    if (hasLog) box.log++;
    await click(button('Load'));
    await ask('Second question?');
    expect(JSON.stringify(requests[1])).toContain('First answer.');
    expect([context(1), dividers(), box.listings]).toEqual([4, 0, 1]);
    await click(button('Load'));
    await ask('Third question?');
    expect(JSON.stringify(requests[2])).not.toContain('First answer.');
    expect([context(2), dividers(), box.listings]).toEqual([8, 1, 2]);
});

// With Live Data off no later check would see it.
it.each([false, true])('a save that App could not list on a Load ends the earlier answers (structure refused: %s)', async (refuse) => {
    await ask('First question?');
    Object.assign(box, { saveAt: 1, missAt: 1, refuse, listings: 0 });
    await click(button('Load'));
    await ask('Second question?');
    expect(requests).toHaveLength(2);
    const sent = JSON.stringify(requests[1]);
    expect(sent).toContain('Second question?');
    expect.soft(sent).not.toContain('First answer.');
    expect.soft(dividers()).toBe(1);
    // App's, then the Dashboard's own.
    expect(box.listings).toBe(2);
});

it.each(['Load', 'Live Data'])('a listing that was cut off keeps the earlier answers, and the next one counts nothing: %s', async (mode) => {
    if (mode === 'Live Data') await click(host.querySelector('[type=checkbox]'));
    await ask('First question?');
    for (const cutOff of [true, false]) {
        box.cutOff = cutOff;
        if (mode === 'Load') await click(button('Load'));
        else await act(async () => { await vi.advanceTimersByTimeAsync(WATCH_INTERVAL_MS); });
        await ask('Another question?');
        expect(JSON.stringify(requests.at(-1))).toContain('First answer.');
        expect(dividers()).toBe(0);
    }
});

it.each([false, true])('a Load after one that App could not list counts the save once, whatever comes first (structure refused: %s)', async (refuse) => {
    await ask('First question?');
    const [first, second] = [Promise.withResolvers(), Promise.withResolvers()];
    // App's, the Dashboard's own, then the next Load's.
    Object.assign(box, { listings: 0, missAt: 1, slowListings: { 2: first.promise, 3: second.promise }, save: 2, refuse });
    await click(button('Load'));
    box.save = 3;
    await click(button('Load'));
    await act(async () => { first.resolve(); });
    expect(dividers()).toBe(0);
    await act(async () => { second.resolve(); });
    await ask('Second question?');
    expect(JSON.stringify(requests[1])).not.toContain('First answer.');
    expect([dividers(), context(1), box.listings]).toEqual([1, refuse ? undefined : 12, 3]);
});

it('a save that only the Dashboard listed counts once its structure is there, not before', async () => {
    await ask('First question?');
    const structure = Promise.withResolvers();
    Object.assign(box, { listings: 0, missAt: 1, save: 2, slowStructure: structure.promise });
    await click(button('Load'));
    await ask('Second question?');
    expect(JSON.stringify(requests[1])).toContain('First answer.');
    expect([dividers(), context(1)]).toEqual([0, 4]);
    await act(async () => { structure.resolve(); });
    await ask('Third question?');
    expect(JSON.stringify(requests[2])).not.toContain('First answer.');
    expect([dividers(), context(2)]).toEqual([1, 8]);
});
