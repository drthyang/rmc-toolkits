// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang
/* @vitest-environment jsdom */

// The Dashboard charts every run folder of a picked folder beside one model:
// a row of its Problems section says so when the other folder has no χ² log
// too, and nothing is said when every chart is the model's.

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { act } from 'react';
import { createRoot } from 'react-dom/client';
import { makeRunFromEntries } from '../../browserData';
import { inventedRun, twoRunFolders } from '../../__tests__/fixtures/twoRunFolders';

vi.mock('../InteractivePlot', () => ({ default: () => <div className="interactive-plot" /> }));
vi.mock('../ModelSummary', () => ({ default: () => null }));
vi.mock('../../llm', () => ({ WatchdogBadge: () => null }));

const { default: Dashboard } = await import('../Dashboard');
const { IssueScope, IssueStoreProvider } = await import('../../ui');

describe('Dashboard with more than one run folder', () => {
    let container;
    let root;

    beforeEach(() => {
        globalThis.IS_REACT_ACT_ENVIRONMENT = true;
        globalThis.Worker = class {
            postMessage() {}
            terminate() {}
        };
        container = document.createElement('div');
        document.body.appendChild(container);
        root = createRoot(container);
    });

    afterEach(() => {
        act(() => root.unmount());
        container.remove();
        delete globalThis.Worker;
    });

    // The Problems rows with the run open, their text on one line.
    const problemsFor = async (entries) => {
        const run = { ...(await makeRunFromEntries(entries)), runId: 'local-1' };
        await act(async () => {
            root.render(
                <IssueStoreProvider>
                    <IssueScope page="dashboard"><Dashboard directory="." localRun={run} /></IssueScope>
                </IssueStoreProvider>
            );
        });
        await act(async () => { await new Promise((resolve) => { setTimeout(resolve, 20); }); });
        return [...container.querySelectorAll('.ui-issues .ui-issue')].map((row) => ({
            warning: row.classList.contains('ui-issue--warning'),
            source: row.querySelector('.ui-issue__source')?.textContent.replace(/:\s*$/, ''),
            text: row.querySelector('.ui-issue__text').textContent
        }));
    };

    it('says that two run folders are open and which one the model is from', async () => {
        const [row, ...rest] = await problemsFor(twoRunFolders());
        expect(rest).toEqual([]);
        expect(row.warning).toBe(true);
        expect(row.source).toBe('2 run folders');
        expect(row.text).toBe('Model from “newer”, charts mixed.');
    });

    it('names the picked folder itself when the model is at its top', async () => {
        const [row] = await problemsFor([
            ...inventedRun('picked', 'box', 1.77), ...inventedRun('picked/a', 'box', 1.9), ...inventedRun('picked/b', 'box', 1.9)
        ]);
        expect(row.source).toBe('3 run folders');
        expect(row.text).toBe('Model from “picked”, charts mixed.');
    });

    it('says so when every chart is of the other folder', async () => {
        const [model] = inventedRun('picked/newer', 'box', 1.77);
        const charts = inventedRun('picked/older', 'old', 1.97, { withModel: false });
        const [row] = await problemsFor([model, ...charts]);
        expect(row.source).toBe('2 run folders');
        expect(row.text).toBe('Model from “newer”, charts mixed.');
    });

    it('leaves a folder with only a χ² log to the χ² card, which charts the model\'s', async () => {
        const [log] = inventedRun('picked/third', 'other', 1.9).filter(({ path }) => path.endsWith('.log'));
        expect(await problemsFor([...inventedRun('picked', 'box', 1.77), log])).toEqual([]);
        expect(container.querySelector('.r-value-card .ui-chip').textContent).toBe('+1 run');
    });

    it('says nothing for one run folder, a data subfolder beside it included', async () => {
        const data = { path: 'picked/data/measured.gr', file: new File(['h\nh\n0 1\n0.1 2\n'], 'measured.gr') };
        expect(await problemsFor([...inventedRun('picked', 'box', 1.77), data])).toEqual([]);
    });
});
