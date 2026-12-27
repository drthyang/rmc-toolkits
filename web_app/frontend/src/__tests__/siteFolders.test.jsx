// @vitest-environment jsdom
// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { afterEach, beforeEach, expect, it, vi } from 'vitest';
import { act, useEffect } from 'react';
import { createRoot } from 'react-dom/client';
import App from '../App';
import { WATCH_INTERVAL_MS } from '../browserData';
import useSiteCloud from '../useSiteCloud';

const requests = vi.hoisted(() => []);
vi.mock('axios', () => ({ default: {
    get: (url) => {
        if (!url.endsWith('/sites')) return Promise.resolve({ data: { files: [] } });
        const pending = Promise.withResolvers();
        requests.push(pending);
        return pending.promise;
    }
} }));
const picked = vi.hoisted(() => ({ file: null }));
vi.mock('../browserData', async (original) => ({
    ...await original(),
    isStaticMode: () => Boolean(picked.file),
    supportsFileSystemAccess: () => true,
    buildLocalRunFromHandle: async () => ({ name: 'A', structureFile: picked.file, files: [picked.file] })
}));
vi.mock('../useRunVolumes', () => ({ default: () => ({}) }));
vi.mock('../components/Dashboard', () => ({ default: () => null }));
vi.mock('../components/PcaKdePage', () => ({ default: (props) => <Probe {...props} /> }));
vi.mock('../llm', () => ({
    CopilotChat: ({ runName, pcaSites }) => {
        published.push([runName, pcaSites]);
        return null;
    }
}));

// Record even a render that the next effect would correct.
const frames = [];
const published = [];
function Probe(props) {
    const cloud = useSiteCloud(props);
    frames.push(cloud);
    const { onSitesChange } = props;
    useEffect(() => { onSitesChange?.(cloud.sites); }, [cloud.sites, onSitesChange]);
    return null;
}

let host, root;
const draw = (directory, options) => act(async () => { root.render(<Probe directory={directory} {...options} />); });
const table = (referenceNumber) => ({
    elements: ['Xx'], sites: [{ referenceNumber, element: 'Xx' }],
    supercell: [1, 1, 1], latticeVectors: [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
});
const answer = (request, data) => act(async () => { request.resolve({ data }); });
const empty = { sites: null, sitesError: null, selectedRef: null, selectedEllipsoid: null, unitCell: null, loadingSites: true };

beforeEach(() => {
    globalThis.IS_REACT_ACT_ENVIRONMENT = true;
    requests.length = frames.length = published.length = 0;
    host = document.body.appendChild(document.createElement('div'));
    root = createRoot(host);
});
afterEach(() => {
    act(() => root.unmount());
    host.remove();
    vi.unstubAllGlobals();
    vi.useRealTimers();
    picked.file = null;
});

it('shows no sites, selection or lattice from the first folder in the second', async () => {
    await draw('A');
    await answer(requests[0], table(4));
    expect(frames.at(-1).selectedRef).toBe(4);
    expect(frames.at(-1).unitCell).toBeTruthy();
    frames.length = 0;
    await draw('B');
    for (const frame of frames) expect(frame).toMatchObject(empty);
    await answer(requests[1], table(9));
    expect(frames.at(-1).selectedRef).toBe(9);
});

it('leaves a failed read behind on the first render of the next folder', async () => {
    await draw('A');
    await act(async () => { requests[0].reject(new Error('A failed')); });
    expect(frames.at(-1).sitesError).toBe('A failed');
    frames.length = 0;
    await draw('B');
    expect(frames[0]).toMatchObject(empty);
});

it('does not revive the first table or late answers on A to B to A', async () => {
    await draw('A');
    await answer(requests[0], table(4));
    await draw('A', { dataEpoch: 1 });
    await draw('B');
    frames.length = 0;
    await draw('A');
    await answer(requests[2], table(8));
    await answer(requests[1], table(7));
    for (const frame of frames) expect(frame).toMatchObject(empty);
    await answer(requests[3], table(5));
    expect(frames.at(-1).selectedRef).toBe(5);
});

it('keeps the server table during a save and changes of probability or cluster distance', async () => {
    await draw('A');
    const first = table(4);
    await answer(requests[0], first);
    frames.length = 0;
    await draw('A', { dataEpoch: 1 });
    await draw('A', { dataEpoch: 1, probability: 0.8 });
    await draw('A', { dataEpoch: 1, probability: 0.8, clusterThreshold: 2 });
    expect(requests).toHaveLength(4);
    for (const frame of frames) expect(frame.sites).toBe(first);
    await answer(requests[3], table(5));
    expect(frames.at(-1).selectedRef).toBe(5);
});

it('uses a shared reference number only after the next table confirms it', async () => {
    const both = { ...table(1), sites: [...table(1).sites, ...table(4).sites] };
    await draw('A');
    await answer(requests[0], both);
    await act(async () => { frames.at(-1).setSelectedRef(4); });
    frames.length = 0;
    await draw('B');
    for (const frame of frames) expect(frame.selectedRef).toBeNull();
    await answer(requests[1], both);
    expect(frames.at(-1).selectedRef).toBe(4);
});

it('clears the picked table for the page and Copilot while reading a save', async () => {
    vi.useFakeTimers();
    vi.stubGlobal('showDirectoryPicker', async () => ({}));
    let finishTable;
    vi.stubGlobal('Worker', class extends EventTarget {
        postMessage({ id, text }) {
            const reply = () => this.dispatchEvent(new MessageEvent('message', { data: { id, result: table(Number(text)) } }));
            if (text === '5') finishTable = reply;
            else reply();
        }
    });
    const file = (modified, text) => ({ name: 'a.rmc6f', type: 'file', path: 'a.rmc6f', modified, sourceFile: { text } });
    picked.file = file(1, async () => '4');
    await act(async () => { root.render(<App />); });
    const click = (name) => act(async () => { [...host.querySelectorAll('button')].find((b) => b.textContent === name).click(); });
    await click('Select Folder');
    await click('PCA Ellipsoid');
    await act(async () => { host.querySelector('[type=checkbox]').click(); });
    expect(published.at(-1)).toEqual(['A', table(4)]);
    const save = Promise.withResolvers();
    picked.file = file(2, () => save.promise);
    await act(async () => { await vi.advanceTimersByTimeAsync(WATCH_INTERVAL_MS); });
    expect(frames.at(-1).sites).toBeNull();
    expect(published.at(-1)).toEqual(['A', null]);
    await act(async () => { save.resolve('5'); });
    expect(frames.at(-1).rmc6fText).toBe('5');
    expect(frames.at(-1).sites).toBeNull();
    expect(published.at(-1)).toEqual(['A', null]);
    await act(async () => { finishTable(); });
    expect(frames.at(-1).sites).toEqual(table(5));
    expect(published.at(-1)).toEqual(['A', table(5)]);
    frames.length = 0;
    picked.file = file(3, () => new Promise(() => {}));
    await click('Select Folder');
    expect(frames.at(-1).datasetKey).toBe(2);
    for (const frame of frames) if (frame.datasetKey === 2) expect(frame).toMatchObject(empty);
});

it('never gives the Copilot the previous folder’s sites, even before the PCA effect runs', async () => {
    await act(async () => { root.render(<App />); });
    await act(async () => { [...host.querySelectorAll('button')].find((b) => b.textContent === 'PCA Ellipsoid').click(); });
    const first = table(1);
    await answer(requests[0], first);
    expect(published.at(-1)).toEqual(['data', first]);
    const input = host.querySelector('#data-path');
    await act(async () => {
        Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set.call(input, 'B');
        input.dispatchEvent(new Event('input', { bubbles: true }));
    });
    await act(async () => { host.querySelector('button[type=submit]').click(); });
    expect(published.at(-1)[0]).toBe('B');
    for (const [name, sites] of published) if (name === 'B') expect(sites).toBeNull();
    const next = table(2);
    await answer(requests[1], next);
    expect(published.at(-1)).toEqual(['B', next]);
});
