// @vitest-environment jsdom
// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// The Volume Fit tab: there only for a run with a 3D volume, asked for once per
// run by name alone, and gone with the run; the other pages never notice.

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { act } from 'react';
import { createRoot } from 'react-dom/client';

const pages = vi.hoisted(() => ({ volume: [] }));
vi.mock('axios', () => ({ default: { get: vi.fn(async () => ({ data: { files: [] } })), post: vi.fn(async () => ({ data: {} })), isCancel: () => false } }));
vi.mock('../components/Dashboard', () => ({ default: () => <p>the dashboard</p> }));
vi.mock('../components/StructurePage', () => ({ default: () => null }));
vi.mock('../components/BondGeometryPage', () => ({ default: () => null }));
vi.mock('../components/PcaKdePage', () => ({ default: () => null }));
vi.mock('../components/OrientationPage', () => ({ default: () => null }));
vi.mock('../components/VolumeFitPage', async () => {
    const { useEffect } = await import('react');
    function PageStub({ run, active }) {
        useEffect(() => { pages.volume.push('open'); return () => pages.volume.push('gone'); }, []);
        return <p>{`volumes ${run.volumes.map(({ name }) => name).join()} ${active ? 'shown' : 'hidden'}`}</p>;
    }
    return { default: PageStub };
});
vi.mock('../browserData', async (original) => ({ ...await original(), isStaticMode: () => mode.fixed, supportsFileSystemAccess: () => false }));
const mode = vi.hoisted(() => ({ fixed: true }));

import App from '../App';

globalThis.IS_REACT_ACT_ENVIRONMENT = true;

let host;
let root;
const start = async () => {
    host = document.body.appendChild(document.createElement('div'));
    root = createRoot(host);
    await act(async () => { root.render(<App />); });
};
beforeEach(() => { pages.volume.length = 0; });
afterEach(async () => {
    await act(async () => { root.unmount(); });
    host.remove();
    vi.unstubAllGlobals();
});
const settle = () => act(async () => { await new Promise((resolve) => setTimeout(resolve, 20)); });
const tab = (name = 'Volume Fit') => [...host.querySelectorAll('.page-tabs button')].find((each) => each.textContent.trim() === name);
const press = async (element) => { await act(async () => { element.click(); }); await settle(); };
const visible = () => host.querySelector('.workspace-page.is-active')?.textContent;

describe('a picked folder', () => {
    beforeEach(async () => { mode.fixed = true; await start(); });
    const pick = async (files) => {
        const input = host.querySelector('#local-run-files');
        const list = Object.entries(files).map(([path, text]) => {
            const file = new File([text], path.split('/').pop());
            Object.defineProperty(file, 'webkitRelativePath', { value: `run/${path}` });
            return file;
        });
        Object.defineProperty(input, 'files', { value: list, configurable: true });
        await act(async () => { input.dispatchEvent(new Event('change', { bubbles: true })); });
        await settle();
    };
    const model = { 'a.rmc6f': 'x\nAtoms:\n1 Ga [1] 0.25 0.25 0.25 1 0 0 0\n' };
    const block = 'DIFFUSE_SCATTERING3D ::\n > FILENAME :: in/v.h5\n';

    it('has the tab with a volume, also before its first result, and with text volumes; else not', async () => {
        expect(tab()).toBeUndefined();
        await pick({ ...model, 'a.dat': block, 'in/v.h5': '', 'in/v_calc.h5': '' });
        expect(tab()).toBeDefined();
        expect(pages.volume).toEqual([]);
        await pick(model);
        expect(tab()).toBeUndefined();
        await pick({ ...model, 'a.dat': block, 'in/v.h5': '' });
        expect(tab()).toBeDefined();
        await pick({ ...model, 'v.dat': '', 'v_calc.dat': '' });
        expect(tab()).toBeDefined();
        await pick({ ...model, 'v.h5': '' });
        expect(tab()).toBeUndefined();
    });

    it('opens the page on the tab, hides it on another, and drops it with the run', async () => {
        await pick({ ...model, 'v.h5': '', 'v_calc.h5': '' });
        await press(tab());
        expect(visible()).toBe('volumes v.h5 shown');
        await press(tab('Dashboard'));
        expect(host.textContent).toContain('volumes v.h5 hidden');
        await pick({ ...model, 'w.h5': '', 'w_calc.h5': '' });
        expect(host.textContent).toContain('volumes w.h5 hidden');
        expect(pages.volume.at(-1)).toBe('open');
        expect(pages.volume).toContain('gone');
        expect(host.textContent).not.toContain('volumes v.h5');
    });
});

describe('a folder on the server', () => {
    const answer = (body) => new Response(JSON.stringify(body));

    it('asks once per run, and again when it is loaded again; the page falls back when the volume is gone', async () => {
        mode.fixed = false;
        const listing = { control: null, files: ['v.h5', 'v_calc.h5'] };
        const fetch = vi.fn(async () => answer(listing));
        vi.stubGlobal('fetch', fetch);
        await start();
        await settle();
        const asked = () => fetch.mock.calls.map(([url]) => String(url)).filter((url) => url.includes('/api/volume'));
        expect(asked()).toEqual([expect.stringMatching(/\/api\/volume\?dir=data$/)]);
        await press(tab());
        await press(tab('Dashboard'));
        await press(tab());
        expect(asked()).toHaveLength(1);
        expect(visible()).toBe('volumes v.h5 shown');
        listing.files = [];
        await act(async () => { host.querySelector('form').dispatchEvent(new Event('submit', { bubbles: true, cancelable: true })); });
        await settle();
        expect(asked()).toHaveLength(2);
        expect(tab()).toBeUndefined();
        expect(visible()).toBe('the dashboard');
    });

    it('leaves the other pages alone when the server cannot answer', async () => {
        mode.fixed = false;
        vi.stubGlobal('fetch', vi.fn(async (url) => { if (String(url).includes('/api/volume')) throw new TypeError('Failed to fetch'); return answer({}); }));
        await start();
        await settle();
        expect(tab()).toBeUndefined();
        expect(visible()).toBe('the dashboard');
        expect(host.querySelector('.ui-issues')).toBeNull();
        expect(host.querySelector('.ui-status')).toBeNull();
    });
});
