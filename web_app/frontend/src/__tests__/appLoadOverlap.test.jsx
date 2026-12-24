// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang
/* @vitest-environment jsdom */

// App.jsx when a Load, a Live Data check, a structure answer, a folder pick and
// a save overlap (local server), in every order they can come in: one save is
// one new configuration, and the status line names what goes on, or the error
// that came last.

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { act } from 'react';
import { createRoot } from 'react-dom/client';
import { inventedRun } from './fixtures/twoRunFolders';

const state = vi.hoisted(() => ({ gets: [], posts: [], dashboard: null, demo: null, demoFails: null }));

// Every request waits until the test answers it.
vi.mock('axios', () => {
    const waitIn = (list) => new Promise((resolve, reject) => { list.push({ resolve, reject }); });
    return { default: { get: () => waitIn(state.gets), post: () => waitIn(state.posts), isCancel: () => false } };
});
vi.mock('../browserData', async (importOriginal) => ({
    ...(await importOriginal()),
    isStaticMode: () => false,
    supportsFileSystemAccess: () => false,
    loadDemoRun: () => new Promise((resolve, reject) => { state.demo = resolve; state.demoFails = reject; }),
}));
vi.mock('../components/Dashboard', () => ({ default: (props) => { state.dashboard = props; return null; } }));
vi.mock('../components/StructurePage', () => ({ default: () => null }));
vi.mock('../components/BondGeometryPage', () => ({ default: () => null }));
vi.mock('../components/PcaKdePage', () => ({ default: () => null }));
vi.mock('../components/OrientationPage', () => ({ default: () => null }));
vi.mock('../components/AutoStogPage', () => ({ default: () => null }));
vi.mock('../llm', () => ({ CopilotChat: () => null }));
vi.mock('../useCopilotRun', () => ({
    default: () => ({ props: { plotFiles: [], rValueFile: null, symmetry: null }, tools: [] }),
}));

const { default: App } = await import('../App');
const { makeRunFromEntries, WATCH_INTERVAL_MS } = await import('../browserData');

/** Every order of the steps that keeps each chain's own order. */
const ordersOf = (...chains) => {
    const open = chains.filter((chain) => chain.length);
    if (!open.length) return [[]];
    return open.flatMap((chain) => ordersOf(...open.map((other) => (other === chain ? chain.slice(1) : other)))
        .map((rest) => [chain[0], ...rest]));
};

describe('App: what overlaps with a Load', () => {
    let container;
    let root;
    let save;
    let folder;
    let second;

    beforeEach(async () => {
        globalThis.IS_REACT_ACT_ENVIRONMENT = true;
        vi.useFakeTimers();
        Object.assign(state, { gets: [], posts: [], dashboard: null });
        save = 1;
        folder = '/runs/data';
        second = false;
        container = document.createElement('div');
        document.body.appendChild(container);
        root = createRoot(container);
        // The default folder, then a Load of it: the polling restarts at the first one.
        await step(() => root.render(<App />));
        await answerAll();
        await step(() => button('Load').click());
        await answerAll();
    });

    afterEach(() => {
        act(() => root.unmount());
        container.remove();
        vi.useRealTimers();
    });

    const step = (action, ms = 0) => act(async () => { action?.(); await vi.advanceTimersByTimeAsync(ms); });
    const button = (label) => [...container.querySelectorAll('button')].find((element) => element.textContent.trim() === label);
    const status = () => container.querySelector('.ui-status span')?.textContent ?? null;
    // The folder now: one model in its last save and, with `second`, another one that its log opens.
    const listing = () => [['box.rmc6f', save], ...(second ? [['other.rmc6f', 1], ['other-00.log', 1]] : [])]
        .map(([name, modified]) => ({ name, path: `${folder}/${name}`, type: 'file', plotKind: null, modified, size: 9 }));
    const answer = (request, files = listing()) => step(() => request?.resolve({ data: { files } }));
    const answerAll = async () => { for (const request of state.gets.splice(0)) await answer(request); };
    const settle = async () => {
        for (let checks = 0; checks < 2; checks += 1) {
            await step(null, WATCH_INTERVAL_MS);
            await answerAll();
        }
    };

    const live = async () => { await step(() => container.querySelector('label.ui-switch-outline input').click()); await answerAll(); };
    const load = async () => { await step(() => button('Load').click()); return state.gets.pop(); };
    const loadFails = async () => { const request = await load(); await step(() => request.reject(new Error('busy'))); };
    const check = async () => { await step(null, WATCH_INTERVAL_MS); return state.gets.pop(); };
    const epoch = () => state.dashboard.dataEpoch;

    const word = (files, name) => step(() => state.dashboard.onServerRead('data', files, `/runs/data/${name}`));

    // "x sent" asks, "x listed" is when the server looks at the folder, "x answered" when App hears.
    const LOAD = ['load sent', 'load listed', 'load answered'];
    const CHECK = ['check sent', 'check listed', 'check answered'];
    // The Dashboard's structure answer, with the listing that it was asked for.
    const WORD = ['word listed', 'word answered'];

    it.each([
        ['a Load and a check', false, 140, [LOAD, CHECK]],
        ['a check and a structure answer after a Load that failed', true, 60, [CHECK, WORD]],
        ['a Load and a structure answer after a Load that failed', true, 60, [LOAD, WORD]],
    ])('counts one save once in every order: %s', async (_, failedBefore, count, chains) => {
        await step(() => container.querySelector('label.ui-switch-outline input').click());
        await answerAll();
        const orders = ordersOf(...chains, ['save']);
        expect(orders).toHaveLength(count);
        const wrong = [];
        for (const order of orders) {
            await settle();
            if (failedBefore) await loadFails();
            const before = state.dashboard.dataEpoch;
            const [requests, listed] = [{}, {}];
            for (const event of order) {
                const [who, what] = event.split(' ');
                if (event === 'save') save += 1;
                else if (what === 'listed') listed[who] = listing();
                else if (event === 'word answered') await step(() => state.dashboard.onServerRead('data', listed.word, '/runs/data/box.rmc6f'));
                else if (what === 'answered') await answer(requests[who], listed[who]);
                else {
                    await (who === 'load' ? step(() => button('Load').click()) : step(null, WATCH_INTERVAL_MS));
                    requests[who] = state.gets.pop();
                }
            }
            await settle();
            const counted = state.dashboard.dataEpoch - before;
            if (counted !== 1) wrong.push(`${counted}: ${order.join(', ')}`);
        }
        expect(wrong).toEqual([]);
    });

    it('a Load counts its listing although a structure answer about the listing before counted meanwhile', async () => {
        const before = listing();
        await step(() => button('Load').click());
        // The server passed over the model that the listing names.
        await word(before, 'other.rmc6f');
        expect(state.dashboard.dataEpoch).toBe(1);
        save += 1;
        await answerAll();
        // With Live Data off, no check would see it.
        expect(state.dashboard.dataEpoch).toBe(2);
    });

    it('follows the saves while the listing of a Load hangs', async () => {
        await live();
        await load();
        for (const count of [1, 2]) {
            save += 1;
            await answer(await check());
            expect(epoch()).toBe(count);
        }
    });

    it('a Load counts at once the save after the one that a check counted while it waited', async () => {
        await live();
        const request = await load();
        save += 1;
        await answer(await check());
        save += 1;
        await answer(request);
        expect(epoch()).toBe(2);
    });

    it('with Live Data off, a Load counts a save after the one that a structure answer counted while it waited', async () => {
        await loadFails();
        const request = await load();
        save += 1;
        await word(listing(), 'box.rmc6f');
        expect(epoch()).toBe(1);
        save += 1;
        await answer(request);
        expect(epoch()).toBe(2);
    });

    it('with Live Data off, a Load counts a folder that is again as it was when it was sent', async () => {
        await loadFails();
        const request = await load();
        second = true;
        await word(listing(), 'other.rmc6f');
        expect(epoch()).toBe(1);
        // The second model goes again: a listing cannot tell this from an older answer.
        second = false;
        await answer(request);
        expect(epoch()).toBe(2);
    });

    describe('a listing passed over as the older one', () => {
        // A Load listed before a save, answered after a check counted the save; another check is on its way.
        const passOver = async () => {
            await live();
            const request = await load();
            const older = listing();
            save += 1;
            await answer(await check());
            const onItsWay = await check();
            await answer(request, older);
            expect(epoch()).toBe(1);
            return onItsWay;
        };

        it('is settled by the next check', async () => {
            await answer(await passOver());
            await settle();
            await live();
            expect(epoch()).toBe(1);
        });

        it('counts once when Live Data is switched off before that, also after a Load that failed', async () => {
            await passOver();
            await loadFails();
            const toggle = () => step(() => container.querySelector('label.ui-switch-outline input').click());
            await toggle();
            expect(epoch()).toBe(2);
            await toggle();
            await toggle();
            expect(epoch()).toBe(2);
        });

        it('is settled neither by a check that was on its way nor by a structure answer', async () => {
            const onItsWay = await passOver();
            await answer(onItsWay);
            await word(listing(), 'box.rmc6f');
            await live();
            expect(epoch()).toBe(2);
        });
    });

    it('another folder is compared with its own listing, whatever counted in the one before while it was listed', async () => {
        await step(() => container.querySelector('label.ui-switch-outline input').click());
        await answerAll();
        await loadFails();
        const input = container.querySelector('#data-path');
        await step(() => {
            Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set.call(input, '/runs/two');
            input.dispatchEvent(new Event('input', { bubbles: true }));
        });
        await step(() => button('Load').click());
        save += 1;
        await word(listing(), 'box.rmc6f');
        expect(state.dashboard.dataEpoch).toBe(1);
        folder = '/runs/two';
        await answerAll();
        await settle();
        expect([state.dashboard.directory, state.dashboard.dataEpoch]).toEqual(['/runs/two', 1]);
    });

    const [PICKER, OPENING, FAILED] = ['Opening folder picker…', 'Opening the folder…', 'No picker here'];
    const endPick = {
        fails: (request) => request.reject({ response: { data: { error: FAILED } } }),
        'is cancelled': (request) => request.reject({ response: { data: { error: 'Folder selection cancelled' } } }),
        'gives a folder': (request) => request.resolve({ data: { path: '/runs/picked' } }),
    };

    // What the line says after `past`: an error until the next action begins,
    // else the newest action going on (a Load only once it is slow).
    const lineAfter = (past, end) => {
        const at = (event) => past.indexOf(event);
        const picked = end === 'gives a folder' && at('pick ends') > at('load');
        if (end === 'fails' && at('pick ends') > at('load')) return FAILED;
        const lines = [
            [at('pick ends') < 0 ? at('pick') : -1, PICKER],
            [picked ? at('pick ends') : -1, OPENING],
            [at('slow') >= 0 && at('load answered') < 0 && !picked ? at('load') : -1, OPENING],
        ];
        return lines.filter(([began]) => began >= 0).sort(([a], [b]) => b - a)[0]?.[1] ?? null;
    };

    it.each(Object.keys(endPick))('the line in every order of a Load and a pick that %s', async (end) => {
        const orders = [
            ...ordersOf(['load', 'slow', 'load answered'], ['pick', 'pick ends']),
            ...ordersOf(['load', 'load answered'], ['pick', 'pick ends']),
        ];
        expect(orders).toHaveLength(16);
        const wrong = [];
        for (const order of orders) {
            const requests = {};
            for (const [index, event] of order.entries()) {
                if (event === 'load') { await step(() => button('Load').click()); requests.load = state.gets.pop(); }
                if (event === 'slow') await step(null, 300);
                if (event === 'load answered') await answer(requests.load);
                if (event === 'pick') { await step(() => button('Select Folder').click()); requests.pick = state.posts.pop(); }
                if (event === 'pick ends') await step(() => endPick[end](requests.pick));
                const past = order.slice(0, index + 1);
                const expected = lineAfter(past, end);
                if (status() !== expected) wrong.push(`${past.join(', ')}: ${status()}, not ${expected}`);
            }
            // The picked folder's listing, and no line left over from this order.
            await answerAll();
            if (status()) await step(() => container.querySelector('.ui-status button').click());
            expect(status()).toBeNull();
        }
        expect(wrong).toEqual([]);
    });

    it('keeps the error of a pick when the slow Load has answered', async () => {
        await step(() => button('Load').click());
        await step(() => button('Select Folder').click());
        await step(() => endPick.fails(state.posts.pop()));
        await step(null, 400);
        expect(status()).toBe(FAILED);
        await answerAll();
        expect(status()).toBe(FAILED);
        await step(null, 15000);
        expect(status()).toBeNull();
    });

    it('a Load that answers leaves the line of a Demo still loading, and a Load pressed after it takes the line', async () => {
        const run = await makeRunFromEntries(inventedRun('Demo', 'demo', 1.9));
        await step(() => button('Load').click());
        await step(() => button('Demo').click());
        await answerAll();
        expect(status()).toBe('Loading demo dataset…');
        await step(() => button('Load').click());
        await step(null, 300);
        expect(status()).toBe(OPENING);
        // The Demo arrives too late to open: the folder still does.
        await step(() => state.demo(run));
        expect(status()).toBe(OPENING);
        await answerAll();
        expect([status(), state.dashboard.localRun]).toEqual([null, null]);
    });

    it('a Demo that opens ends the line of the Load it replaces, and keeps the error of a pick', async () => {
        const run = await makeRunFromEntries(inventedRun('Demo', 'demo', 1.9));
        await step(() => button('Load').click());
        await step(null, 300);
        await step(() => button('Demo').click());
        await step(() => button('Select Folder').click());
        await step(() => endPick.fails(state.posts.pop()));
        await step(() => state.demo(run));
        expect([status(), state.dashboard.localRun?.name]).toEqual([FAILED, 'Demo']);
        await step(() => container.querySelector('.ui-status button').click());
        expect(status()).toBeNull();
    });

    it('closes the line that says what goes on, and shows it no more', async () => {
        await step(() => button('Load').click());
        await step(null, 300);
        expect(status()).toBe(OPENING);
        await step(() => container.querySelector('.ui-status button').click());
        expect(status()).toBeNull();
        await step(null, 1000);
        expect(status()).toBeNull();
    });

    it('a Demo that cannot be loaded ends its line, behind its error too', async () => {
        await step(() => button('Demo').click());
        await step(() => state.demoFails(new Error('No Demo here')));
        expect(status()).toBe('No Demo here');
        await step(() => container.querySelector('.ui-status button').click());
        expect(status()).toBeNull();
    });
});
