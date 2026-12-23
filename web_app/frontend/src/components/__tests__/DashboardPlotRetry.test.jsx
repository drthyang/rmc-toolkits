// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang
/* @vitest-environment jsdom */

// A server folder's plot whose data request failed is asked for again at the
// next check of the folder, a Live Data poll or a Load, though no file
// changed: its chart, its xPDF ribbon and the data the Copilot is handed. One
// request per attempt, none for the charts that are there, and none for a
// file the server read and refused until it changes.

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { act } from 'react';
import { createRoot } from 'react-dom/client';

const state = vi.hoisted(() => ({ files: [], data: {}, asked: [] }));

vi.mock('axios', () => ({
    default: {
        get: vi.fn(async (url, { params }) => {
            if (url.endsWith('/api/files')) return { data: { files: state.files } };
            if (url.endsWith('/api/plot/metadata')) return { data: { title: params.path, metrics: {} } };
            if (url.endsWith('/api/structure')) return { data: { source: 'a/box.rmc6f' } };
            state.asked.push(params.path);
            const answer = state.data[params.path];
            if (typeof answer === 'number') throw Object.assign(new Error('x'), { response: { status: answer, data: { error: 'busy' } } });
            return { data: answer };
        }),
    },
}));
vi.mock('../../browserData', async (importOriginal) => ({ ...(await importOriginal()), isStaticMode: () => false }));
vi.mock('../ModelSummary', () => ({ default: () => null }));
vi.mock('../../llm', async (importOriginal) => ({ ...(await importOriginal()), WatchdogBadge: () => null }));

const { default: Dashboard } = await import('../Dashboard');
const { IssueScope, IssueStoreProvider } = await import('../../ui');
const { WATCH_INTERVAL_MS } = await import('../../browserData');
const { clearPlotDataCache, hasRetryablePlot } = await import('../../plotDataCache');

const FIT = 'a/box_FQ1.csv';
const PDF = 'a/box_FT_XFQ1.csv';
const files = (modified = 1) => [
    { name: 'box.rmc6f', path: 'a/box.rmc6f', type: 'file', plotKind: null, modified: 1, size: 9 },
    { name: 'box_FQ1.csv', path: FIT, type: 'file', plotKind: 'xray_sq', modified, size: 9 },
    { name: 'box_FT_XFQ1.csv', path: PDF, type: 'file', plotKind: 'xpdf', modified: 1, size: 9 },
];
const plot = (label) => ({ title: label, xLabel: 'x', yLabel: 'y', metrics: {}, series: [{ label, x: [1, 2, 3], y: [1, 2, 1] }] });

describe('Dashboard: a plot request that failed', () => {
    let container;
    let root;
    let published;
    let loads;

    beforeEach(() => {
        globalThis.IS_REACT_ACT_ENVIRONMENT = true;
        vi.useFakeTimers();
        clearPlotDataCache();
        Object.assign(state, { files: files(), data: { [FIT]: plot('first fit'), [PDF]: plot('first pdf') }, asked: [] });
        published = null;
        loads = 0;
        container = document.createElement('div');
        document.body.appendChild(container);
        root = createRoot(container);
    });
    afterEach(() => {
        act(() => root.unmount());
        container.remove();
        vi.useRealTimers();
    });

    const show = async (watchFiles) => {
        act(() => root.render(
            <IssueStoreProvider><IssueScope page="dashboard">
                <Dashboard
                    directory="a" localRun={null} watchFiles={watchFiles} loadRequest={loads} wantAssistantData
                    onRunChange={(run) => { published = run; }}
                />
            </IssueScope></IssueStoreProvider>
        ));
        await act(async () => { await vi.advanceTimersByTimeAsync(1); });
    };
    const polls = { 'a poll': () => act(async () => { await vi.advanceTimersByTimeAsync(WATCH_INTERVAL_MS); }), 'a Load': () => { loads += 1; return show(false); } };
    const problems = () => [...container.querySelectorAll('.ui-issue__text')].map((row) => row.textContent);
    const handed = (path) => published.files.find((file) => file.path === path);

    it.each(Object.keys(polls))('is asked for again at %s', async (name) => {
        await show(name === 'a poll');
        expect(container.textContent).toContain('first fit');
        state.asked = [];
        state.files = files(2);
        state.data[FIT] = 500;
        await polls[name]();
        // The transform is drawn with the F(Q) beside it: both are asked for once.
        expect(state.asked.sort()).toEqual([FIT, PDF]);
        expect(problems()).toEqual(['busy']);
        expect(handed(FIT).parseError).toBe('busy');

        await polls[name]();
        expect(state.asked).toEqual([FIT, PDF, FIT]);
        expect(hasRetryablePlot(state.files)).toBe(true);
        expect(problems()).toEqual(['busy']);

        state.data[FIT] = plot('second fit');
        await polls[name]();
        expect(state.asked).toEqual([FIT, PDF, FIT, FIT]);
        expect(hasRetryablePlot(state.files)).toBe(false);
        expect(container.textContent).toContain('second fit');
        expect(container.textContent).not.toContain('first fit');
        expect(problems()).toEqual([]);
        expect(handed(FIT)).toMatchObject({ plotData: { title: 'second fit' } });
        expect(handed(FIT).parseError).toBeUndefined();

        await polls[name]();
        expect(state.asked).toHaveLength(4);
    });

    it('brings the xPDF ribbon with its chart', async () => {
        state.data[PDF] = 500;
        await show(true);
        expect(container.textContent).not.toContain('No input file');
        state.data[PDF] = { ...plot('pdf'), uncertainty: { status: 'failed', reason: 'no input file' } };
        await polls['a poll']();
        expect(container.textContent).toContain('No input file');
    });

    it('is not asked for again when the server refused the file, until it changes', async () => {
        state.data[FIT] = 400;
        await show(true);
        await polls['a poll']();
        expect(state.asked.filter((path) => path === FIT)).toHaveLength(1);
        state.files = files(2);
        state.data[FIT] = plot('good fit');
        await polls['a poll']();
        expect(container.textContent).toContain('good fit');
    });
});
