// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang
/* @vitest-environment jsdom */

// The watchdog's badge on the Dashboard stays on the page from run to run: its
// note goes with the run it was written for, also when two folders and their
// files have the same names, and stays through a Live Data save. Nothing
// leaves the test: fetch is a stub.

import { afterEach, beforeEach, expect, it, vi } from 'vitest';
import { act } from 'react';
import { createRoot } from 'react-dom/client';
import { makeRunFromEntries } from '../../browserData';
import { DEFAULT_SETTINGS, saveSettings } from '../../llm/settings';

vi.mock('../InteractivePlot', () => ({ default: () => null }));
vi.mock('../ModelSummary', () => ({ default: () => null }));

const { default: Dashboard } = await import('../Dashboard');
const { IssueScope, IssueStoreProvider } = await import('../../ui');

let container;
let root;
let asked;

beforeEach(() => {
    globalThis.IS_REACT_ACT_ENVIRONMENT = true;
    asked = 0;
    vi.stubGlobal('fetch', vi.fn(async (url) => {
        if (!String(url).endsWith('/chat/completions')) return Response.json({});
        asked += 1;
        return Response.json({ choices: [{ message: { content: `STATUS: improving — note ${asked}` }, finish_reason: 'stop' }] });
    }));
    // Saved a minute before the badge appears.
    vi.useFakeTimers({ toFake: ['Date'] });
    vi.setSystemTime(Date.now() - 60000);
    saveSettings({ ...DEFAULT_SETTINGS, baseUrl: 'http://box.test/v1', model: 'm', watchdogEnabled: true });
    vi.useRealTimers();
    container = document.createElement('div');
    document.body.appendChild(container);
    root = createRoot(container);
});

afterEach(() => {
    act(() => root.unmount());
    container.remove();
    vi.unstubAllGlobals();
    saveSettings({ ...DEFAULT_SETTINGS });
});

const log = (rows) => 'Time       moves_acc moves_gen     F(Q)_1\nh/m/s/.th    WEIGHT PARAMETERS   0.100E+01\n'
    + `${Array.from({ length: rows }, (_, index) => `${index + 1}.0 1 2 ${(9 - index * 0.1).toFixed(3)}`).join('\n')}\n`;
const open = async (runId, rows, modified = 1) => {
    const file = new File([log(rows)], 'box-00.log', { lastModified: modified });
    const run = { ...(await makeRunFromEntries([{ path: 'run/box-00.log', file }])), runId };
    await act(async () => {
        root.render(
            <IssueStoreProvider>
                <IssueScope page="dashboard"><Dashboard directory="." localRun={run} /></IssueScope>
            </IssueStoreProvider>
        );
    });
    await act(async () => { await new Promise((resolve) => { setTimeout(resolve, 20); }); });
};
const title = () => container.querySelector('.llm-watchdog-badge')?.title;

it('a save keeps the note; another folder of the same name gets its own', async () => {
    await open('local-1', 20);
    expect(title()).toContain('note 1');
    await open('local-1', 22, 2);
    expect(title()).toContain('note 1');
    expect(asked).toBe(1);
    await open('local-2', 22, 3);
    expect(title()).toContain('note 2');
    expect(asked).toBe(2);
});
