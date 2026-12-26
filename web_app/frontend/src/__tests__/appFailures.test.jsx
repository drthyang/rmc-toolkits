// @vitest-environment jsdom
// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { afterEach, beforeEach, expect, it, vi } from 'vitest';
import { act, useEffect, useState } from 'react';
import { createRoot } from 'react-dom/client';
import App from '../App';
import { WATCH_INTERVAL_MS } from '../browserData';

const state = vi.hoisted(() => ({ model: 1, log: 1, requests: vi.fn(), draws: vi.fn() }));
vi.mock('axios', () => ({ default: { get: async () => state.listing?.promise ?? ({ data: { files: [
    { type: 'file', path: 'a.rmc6f', name: 'a.rmc6f', size: 12, modified: state.model },
    { type: 'file', path: 'a.log', name: 'a.log', size: 2, modified: state.log }
] } }) } }));
vi.mock('../browserData', async (original) => ({ ...await original(), isStaticMode: () => state.local,
    supportsFileSystemAccess: () => true,
    buildLocalRunFromHandle: async () => ({
        name: 'picked', files: [{ type: 'file', path: 'a.log', name: 'a.log', modified: state.log }]
    }) }));
vi.mock('../useRunVolumes', () => ({ default: () => ({ key: 'a', volumes: {} }) }));
vi.mock('../components/FirstScreen', () => ({ default: () => <Page name="Start" /> }));
vi.mock('../components/Dashboard', () => ({ default: ({ onRunChange }) => <Page name="Dashboard" publish={onRunChange} /> }));
vi.mock('../components/StructurePage', () => ({ default: () => <Page name="Atomic Density" /> }));
vi.mock('../components/BondGeometryPage', () => ({ default: () => <Page name="Bond Geometry" /> }));
vi.mock('../components/PcaKdePage', () => ({ default: ({ onSitesChange }) => <Page name="PCA Ellipsoid" publish={onSitesChange} /> }));
vi.mock('../components/OrientationPage', () => ({ default: () => <Page name="Displacement Directions" /> }));
vi.mock('../components/VolumeFitPage', () => ({ default: () => <Page name="Volume Fit" /> }));
vi.mock('../llm', () => ({ CopilotChat: function CopilotChat(props) {
    state.chat = props;
    const { onLayoutChange } = props;
    useEffect(() => { if (state.layout) onLayoutChange(state.layout); }, [onLayoutChange]);
    return <Page name="Copilot" open={props.onOpenChange} />;
} }));

// The request succeeds. Drawing its answer fails, also after a remount.
function Page({ name, open, publish }) {
    const [loaded, setLoaded] = useState(false);
    const [count, setCount] = useState(0);
    useEffect(() => {
        Promise.resolve(state.requests(name)).then(() => setLoaded(true));
    }, [name]);
    useEffect(() => {
        if (state.author !== name) return;
        state.publish = publish;
        publish(state.data);
        return () => publish(state.late);
    }, [name, publish]);
    if (loaded && state.failed === name) {
        state.draws(name);
        throw state.error;
    }
    return <button data-page={name} onClick={() => { setCount(count + 1); open?.(true); }}>{count}</button>;
}

let root, host, logged;
const button = (label) => [...host.querySelectorAll('button')].find((node) => node.textContent === label);
const page = (name) => host.querySelector(`[data-page="${name}"]`);
const click = (node) => act(async () => { node.click(); });
const visit = async (name) => {
    await click(button(name));
    if (name === 'Volume Fit') await act(async () => { await vi.dynamicImportSettled(); });
};
const poll = () => act(async () => { await vi.advanceTimersByTimeAsync(WATCH_INTERVAL_MS); });
const fail = async (name, error = new Error('bad drawing')) => {
    logged.mockClear();
    Object.assign(state, { failed: name, error });
    await click(page(name));
    expect(logged).toHaveBeenCalled();
    expect(button('Try again')).toBeTruthy();
};

const start = () => act(async () => { root.render(<App />); });

beforeEach(() => {
    globalThis.IS_REACT_ACT_ENVIRONMENT = true;
    vi.useFakeTimers();
    logged = vi.spyOn(console, 'error').mockImplementation(() => {});
    state.failed = null;
    state.author = state.listing = state.layout = null;
    state.draws.mockClear();
    state.requests.mockClear();
    host = document.body.appendChild(document.createElement('div'));
    root = createRoot(host);
    state.local = false;
});
afterEach(() => {
    act(() => root.unmount());
    host.remove();
    vi.useRealTimers();
    logged.mockRestore();
    delete window.showDirectoryPicker;
});

const pages = ['Dashboard', 'Atomic Density', 'Bond Geometry', 'PCA Ellipsoid', 'Displacement Directions', 'Volume Fit'];
it.each(pages)(
    'isolates %s and retries only that page', async (name) => {
        await start();
        const others = ['Dashboard', 'Atomic Density', 'Bond Geometry'].filter((other) => other !== name);
        for (const other of others) {
            await visit(other);
            await click(page(other));
        }
        await click(page('Copilot'));
        await visit(name);
        await fail(name);
        expect(host.querySelector('.workspace-page.is-active').textContent).toContain('This page could not be displayed.');
        expect(host.querySelector('.workspace-page.is-active > .ui-page.ui-page--mobile > .ui-banner')).toBeTruthy();
        expect(host.textContent).not.toContain('bad drawing');
        await visit(others[0]);
        state.failed = null;
        await visit(name);
        await click(button('Try again'));
        expect(page(name)).toBeTruthy();
        for (const kept of [...others, 'Copilot']) expect(page(kept).textContent).toBe('1');
    }
);

it.each(['Dashboard', 'Atomic Density'])('retries %s when Load gets the same listing after a 500', async (name) => {
    await start();
    await visit(name);
    state.listing = Promise.withResolvers();
    await click(button('Load'));
    await act(async () => { state.listing.reject({ response: { status: 500 } }); });
    await fail(name);
    state.listing = state.failed = null;
    await click(button('Load'));
    expect(page(name)).toBeTruthy();
});

it.each(pages)('retries %s once per Load with an unchanged listing', async (name) => {
    await start();
    await visit(name);
    await fail(name);
    state.requests.mockClear();
    logged.mockClear();
    await click(button('Load'));
    expect(state.requests.mock.calls).toEqual([[name]]);
    expect(logged).toHaveBeenCalled();
    expect(button('Try again')).toBeTruthy();
    await click(host.querySelector('[type=checkbox]'));
    await poll();
    expect(state.requests.mock.calls).toEqual([[name]]);
    state.failed = null;
    await click(button('Load'));
    expect(state.requests.mock.calls).toEqual([[name], [name]]);
    expect(page(name)).toBeTruthy();
});

it.each(['sheet', 'docked'])('keeps the pages and restores their height after a %s panel fails', async (mode) => {
    const height = () => host.querySelector('.app-container').style.getPropertyValue('--copilot-sheet-h');
    state.layout = { mode, open: true, sheetHeight: '50dvh', overlay: false };
    await start();
    await click(page('Dashboard'));
    expect(height()).toBe(mode === 'sheet' ? '50dvh' : '0px');
    await fail('Copilot', null);
    expect(host.textContent).toContain('The Copilot could not be displayed.');
    expect(height()).toBe('2.75rem');
    state.failed = null;
    state.layout = { ...state.layout, sheetHeight: '45dvh' };
    await click(button('Try again'));
    expect(page('Copilot')).toBeTruthy();
    expect(height()).toBe(mode === 'sheet' ? '45dvh' : '0px');
    expect(page('Dashboard').textContent).toBe('1');
});

it.each(['PCA Ellipsoid', 'Atomic Density'])('%s waits for a new save between attempts, even while hidden', async (name) => {
    await start();
    await visit(name);
    await fail(name, 'bad drawing');
    const draws = state.draws.mock.calls.length;
    await visit('Dashboard');
    await click(page('Copilot'));
    await click(host.querySelector('[type=checkbox]'));
    state.log++;
    await poll();
    expect(state.draws).toHaveBeenCalledTimes(draws);
    state.model++;
    await poll();
    const attempts = () => state.requests.mock.calls.filter(([label]) => label === name).length;
    expect(attempts()).toBe(2);
    const afterSave = state.draws.mock.calls.length;
    await poll();
    await visit(name);
    expect(attempts()).toBe(2);
    expect(state.draws).toHaveBeenCalledTimes(afterSave);
    state.failed = null;
    state.model++;
    await click(button('Load'));
    expect(attempts()).toBe(3);
    expect(page(name)).toBeTruthy();
});

it('tries a failed Dashboard on a new Live Data log', async () => {
    await start();
    await click(host.querySelector('[type=checkbox]'));
    await fail('Dashboard', {});
    state.failed = null;
    await poll();
    expect(page('Dashboard')).toBeNull();
    state.log++;
    await poll();
    expect(page('Dashboard')).toBeTruthy();
});

it('tries again on another folder with the same model signature', async () => {
    await start();
    await fail('Dashboard');
    state.failed = null;
    const input = host.querySelector('#data-path');
    await act(async () => {
        Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set.call(input, 'other');
        input.dispatchEvent(new Event('input', { bubbles: true }));
    });
    await click(button('Load'));
    expect(page('Dashboard')).toBeTruthy();
});

it('keeps the header when the first screen fails', async () => {
    state.local = true;
    await start();
    await fail('Start');
    expect(button('Select Folder')).toBeTruthy();
    state.failed = null;
    await click(button('Try again'));
    expect(page('Start')).toBeTruthy();
});

it('picked folders retry on a new run of the same name and on new Live Data', async () => {
    state.local = true;
    await start();
    window.showDirectoryPicker = async () => ({});
    await click(button('Select Folder'));
    await fail('Dashboard');
    state.failed = null;
    await click(button('Select Folder'));
    expect(page('Dashboard')).toBeTruthy();
    await fail('Dashboard');
    await click(host.querySelector('[type=checkbox]'));
    state.failed = null;
    await poll();
    expect(page('Dashboard')).toBeNull();
    state.log++;
    await poll();
    expect(page('Dashboard')).toBeTruthy();
});

it.each(['Bond Geometry', 'Displacement Directions', 'Volume Fit'])('%s retries on a new save', async (name) => {
    await start();
    await visit(name);
    await fail(name);
    state.failed = null;
    state.model++;
    await click(button('Load'));
    expect(page(name)).toBeTruthy();
});

it('tries the first screen again when the folder check ends', async () => {
    state.listing = Promise.withResolvers();
    await start();
    await fail('Start');
    state.failed = null;
    await act(async () => { state.listing.reject({ response: { data: { error: 'Directory not found' } } }); });
    expect(page('Start')).toBeTruthy();
});

it.each(['Dashboard', 'PCA Ellipsoid'])('%s drops its publication on failure and ignores its old callback', async (name) => {
    const dashboard = name === 'Dashboard';
    const data = (n) => dashboard
        ? { structure: { atomCount: n }, files: [{ name: 'box.csv', path: 'box.csv', plotKind: 'xpdf', modified: n }] }
        : { sites: [{ referenceNumber: n }] };
    const read = () => dashboard ? [state.chat.structure, state.chat.plotFiles] : state.chat.pcaSites;
    const empty = dashboard ? [null, []] : null;
    const first = data(1);
    const shown = dashboard ? [first.structure, first.files] : first;
    Object.assign(state, { author: name, data: first, late: data(3) });
    await start();
    await click(page('Copilot'));
    await visit(name);
    expect(read()).toEqual(shown);
    const old = state.publish;
    const key = state.chat.configKey;
    await click(host.querySelector('[type=checkbox]'));
    Object.assign(state, { failed: name, error: new Error('bad save') });
    state.model++;
    await poll();
    expect(logged).toHaveBeenCalled();
    expect(state.chat.configKey).not.toBe(key);
    expect(read()).toEqual(empty);
    // Failing on the same draw as the key change must not start a second request.
    expect(state.requests.mock.calls.filter(([label]) => label === name)).toHaveLength(1);
    await act(async () => { old(first); });
    expect(read()).toEqual(empty);
    state.failed = null;
    await click(button('Try again'));
    expect(read()).toEqual(shown);
    await act(async () => { old(state.late); old(null); });
    expect(read()).toEqual(shown);
});
