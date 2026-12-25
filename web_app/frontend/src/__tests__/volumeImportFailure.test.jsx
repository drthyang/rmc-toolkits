// @vitest-environment jsdom
// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { expect, it, vi } from 'vitest';
import { act } from 'react';
import { createRoot } from 'react-dom/client';
import App from '../App';

const load = vi.hoisted(() => vi.fn());
vi.mock('../useRunVolumes', () => ({ default: () => ({ key: 'a', volumes: {} }) }));
vi.mock('../components/VolumeFitPage', () => { load(); throw new Error('missing file'); });
vi.mock('../browserData', async (original) => ({ ...await original(), isStaticMode: () => false }));
vi.mock('axios', () => ({ default: { get: async () => ({ data: { files: [] } }) } }));
vi.mock('../components/Dashboard', () => ({ default: () => <p>Run open</p> }));
vi.mock('../llm', () => ({ CopilotChat: () => <p>Chat open</p> }));

it('loads Volume Fit on demand and suggests a reload if its file is missing', async () => {
    globalThis.IS_REACT_ACT_ENVIRONMENT = true;
    const host = document.createElement('div');
    const root = createRoot(host);
    try {
        await act(async () => { root.render(<App />); });
        expect(load).not.toHaveBeenCalled();
        await act(async () => { [...host.querySelectorAll('button')].find((b) => b.textContent === 'Volume Fit').click(); });
        await act(async () => { await vi.dynamicImportSettled(); });
        expect(load).toHaveBeenCalledOnce();
        expect(host.querySelector('.workspace-page.is-active').textContent).toMatch(/could not be loaded.*reload/i);
        expect(host.textContent).toContain('Run open');
        expect(host.textContent).toContain('Chat open');
    } finally {
        act(() => root.unmount());
    }
});
