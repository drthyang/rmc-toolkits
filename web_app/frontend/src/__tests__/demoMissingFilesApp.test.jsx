// @vitest-environment jsdom
// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// The header's line about Demo files that could not be loaded: it stays while
// the Demo is open, on every page, since the open run looks complete without
// it; other messages stand in front of it for their time.

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { act } from 'react';
import { createRoot } from 'react-dom/client';

const NOTICE = 'The Demo opened without box.dat (403): the run settings are missing.';
const state = vi.hoisted(() => ({ load: null }));

vi.mock('../browserData', async (importOriginal) => ({
    ...(await importOriginal()),
    isStaticMode: () => true,
    supportsFileSystemAccess: () => false,
    loadDemoRun: () => state.load(),
    buildLocalRun: async () => ({ name: 'picked', files: [], structureFile: null }),
}));
const page = vi.hoisted(() => () => ({ default: () => null }));
vi.mock('../components/Dashboard', page);
vi.mock('../components/StructurePage', page);
vi.mock('../components/BondGeometryPage', page);
vi.mock('../components/PcaKdePage', page);
vi.mock('../components/OrientationPage', page);
vi.mock('../llm', () => ({ CopilotChat: () => null }));

const { default: App } = await import('../App');

globalThis.IS_REACT_ACT_ENVIRONMENT = true;

let host;
let root;
const run = { name: 'Demo', files: [], structureFile: null };
const click = async (element) => { await act(async () => { element.click(); }); };
const button = (label) => [...host.querySelectorAll('button')].find((b) => b.textContent.trim() === label);
const line = () => host.querySelector('.ui-status')?.querySelector('span').textContent ?? null;
const wait = async (ms) => { await act(async () => { await vi.advanceTimersByTimeAsync(ms); }); };

beforeEach(async () => {
    vi.useFakeTimers();
    state.load = async () => ({ ...run, demoNotice: NOTICE });
    host = document.body.appendChild(document.createElement('div'));
    root = createRoot(host);
    await act(async () => { root.render(<App />); });
});
afterEach(async () => {
    await act(async () => { root.unmount(); });
    host.remove();
    vi.useRealTimers();
});

describe('the line about Demo files that could not be loaded', () => {
    it('stays while the Demo is open, on every page, and is no error', async () => {
        await click(button('Demo'));
        for (const tab of ['Atomic Density', 'Bond Geometry', 'PCA Ellipsoid', 'Displacement Directions', 'Dashboard']) {
            await click(button(tab));
            await wait(60_000);
            expect(line()).toBe(NOTICE);
        }
        expect(host.querySelector('.ui-status.is-error')).toBeNull();
    });

    it('goes with its close button, and with the Demo', async () => {
        await click(button('Demo'));
        await click(host.querySelector('.ui-status button'));
        expect(line()).toBeNull();
        await click(button('Demo'));
        await click(button('Demo'));
        expect(line()).toBe(NOTICE);
        await click(button('Demo'));
        expect(line()).toBeNull();
    });

    it('is not said of a folder picked after the Demo', async () => {
        await click(button('Demo'));
        const input = host.querySelector('#local-run-files');
        Object.defineProperty(input, 'files', { value: [new File(['x'], 'box.rmc6f')] });
        await act(async () => { input.dispatchEvent(new Event('change', { bubbles: true })); });
        expect(host.textContent).toContain('picked');
        expect(line()).toBeNull();
    });

    it('comes back after another message', async () => {
        await click(button('Demo'));
        await click(button('Live Data'));
        expect(line()).toContain('Live Data needs');
        await wait(15_000);
        expect(line()).toBe(NOTICE);
    });

    it('is not there when every file loaded', async () => {
        state.load = async () => run;
        await click(button('Demo'));
        expect(host.querySelector('.demo-button.is-active')).not.toBeNull();
        expect(line()).toBeNull();
    });

    it('a Demo that cannot open is still an error', async () => {
        state.load = async () => { throw new Error('Could not load demo file box.rmc6f (403)'); };
        await click(button('Demo'));
        expect(host.querySelector('.ui-status.is-error').textContent).toContain('box.rmc6f (403)');
        expect(host.querySelector('.demo-button.is-active')).toBeNull();
    });
});
