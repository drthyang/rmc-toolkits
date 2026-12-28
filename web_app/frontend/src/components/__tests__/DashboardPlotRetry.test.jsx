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

const state = vi.hoisted(() => ({ files: [], data: {}, asked: [], wait: null }));

vi.mock('axios', () => ({
    default: {
        get: vi.fn(async (url, { params }) => {
            if (url.endsWith('/api/files')) return { data: { files: params.dir === 'a' ? state.files : [] } };
            if (url.endsWith('/api/plot/metadata')) return { data: { title: params.path, metrics: {} } };
            if (url.endsWith('/api/structure')) return { data: { source: 'a/box.rmc6f' } };
            state.asked.push(params.path);
            if (state.wait) await state.wait();
            const answer = state.data[params.path];
            if (typeof answer === 'number') throw Object.assign(new Error('x'), { response: { status: answer, data: { error: 'busy' } } });
            return { data: answer };
        }),
    },
}));
vi.mock('../../browserData', async (importOriginal) => ({ ...(await importOriginal()), isStaticMode: () => false }));
vi.mock('../ModelSummary', () => ({ default: () => null }));
const saveSvgFigure = vi.hoisted(() => vi.fn());
vi.mock('../../figureExport', async (importOriginal) => ({ ...(await importOriginal()), saveSvgFigure }));
vi.mock('../../llm', async (importOriginal) => ({ ...(await importOriginal()), WatchdogBadge: () => null }));

const { default: Dashboard } = await import('../Dashboard');
const { IssueScope, IssueStoreProvider } = await import('../../ui');
const { plotDataVersion, WATCH_INTERVAL_MS } = await import('../../browserData');
const { clearPlotDataCache, fetchPlotData, hasRetryablePlot } = await import('../../plotDataCache');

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
        Object.assign(state, { files: files(), data: { [FIT]: plot('first fit'), [PDF]: plot('first pdf') }, asked: [], wait: null });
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

    const show = async (watchFiles, directory = 'a', copilot = true) => {
        act(() => root.render(
            <IssueStoreProvider><IssueScope page="dashboard">
                <Dashboard
                    directory={directory} localRun={null} watchFiles={watchFiles} loadRequest={loads} wantAssistantData={copilot}
                    onRunChange={(run) => { published = run; }}
                />
            </IssueScope></IssueStoreProvider>
        ));
        await act(async () => { await vi.advanceTimersByTimeAsync(1); });
    };
    const polls = { 'a poll': () => act(async () => { await vi.advanceTimersByTimeAsync(WATCH_INTERVAL_MS); }), 'a Load': () => { loads += 1; return show(false); } };
    const problems = () => [...container.querySelectorAll('.ui-issue__text')].map((row) => row.textContent);
    const handed = (path) => published.files.find((file) => file.path === path);

    it('retries the first failure when more plots open together than the cache holds', async () => {
        const paths = Array.from({ length: 70 }, (_, i) => `a/box_${String(i).padStart(2, '0')}_FQ1.csv`);
        const first = paths[0];
        state.data = Object.fromEntries(paths.map((path) => [path, plot('fit')]));
        state.data[first] = 500;
        const answers = await Promise.allSettled(paths.map((path) => fetchPlotData(path, 1)));
        expect(answers[0].reason.message).toBe('busy');
        expect(hasRetryablePlot([{ path: first }])).toBe(true);
        state.data[first] = plot('saved fit');
        expect((await fetchPlotData(first, 1)).title).toBe('saved fit');
        expect(hasRetryablePlot([{ path: first }])).toBe(false);
    });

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
        // Live Data lets a check pass before the second attempt; a Load does not.
        if (name === 'a poll') await polls[name]();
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

    it.each([['broken JSON', '{"series": [NaN'], ['no series', { title: 'x' }]])('is asked for again after an answer with %s', async (_, answer) => {
        state.data[FIT] = answer;
        await show(true);
        expect(problems()).toHaveLength(1);
        await polls['a poll']();
        expect(state.asked.filter((path) => path === FIT)).toHaveLength(2);
        state.data[FIT] = plot('whole fit');
        await polls['a poll']();
        await polls['a poll']();
        expect(container.textContent).toContain('whole fit');
        expect(problems()).toEqual([]);
    });

    it('keeps the message and invalidPayload flag for a plot without series', async () => {
        state.data[FIT] = { title: 'incomplete' };
        await expect(fetchPlotData(FIT, '1:9')).rejects.toMatchObject({
            message: 'The plot payload has no series', invalidPayload: true,
        });
    });

    it('asks once while an answer is on its way, and keeps to the intervals', async () => {
        state.data[FIT] = 500;
        await show(true);
        state.asked = [];
        const release = [];
        state.wait = () => new Promise((resolve) => { release.push(resolve); });
        for (let check = 0; check < 6; check += 1) await polls['a poll']();
        expect(state.asked).toEqual([FIT]);
        state.wait = null;
        await act(async () => { release[0](); await vi.advanceTimersByTimeAsync(1); });
        // The seventh check is the third attempt's.
        await polls['a poll']();
        expect(state.asked).toEqual([FIT, FIT]);
    });

    it('is asked for less and less often while it fails, and not at all once the server refused it', async () => {
        state.data[FIT] = 500;
        await show(true);
        const asked = [];
        for (let check = 1; check <= 16; check += 1) {
            state.asked = [];
            if (check === 15) state.data[FIT] = 400;
            await polls['a poll']();
            if (state.asked.length) asked.push(check);
        }
        expect(asked).toEqual([1, 3, 7, 15]);
        expect(hasRetryablePlot(state.files)).toBe(false);
    });

    it('hands the Copilot the plots of a folder that is opened a second time', async () => {
        await show(false);
        expect(handed(FIT).plotData.title).toBe('first fit');
        await show(false, 'b');
        await show(false);
        expect(handed(FIT).plotData?.title).toBe('first fit');
    });

    it('brings the xPDF ribbon with its chart', async () => {
        state.data[PDF] = 500;
        await show(true);
        expect(container.textContent).not.toContain('No input file');
        state.data[PDF] = { ...plot('pdf'), uncertainty: { status: 'failed', reason: 'no input file' } };
        await polls['a poll']();
        expect(container.textContent).toContain('No input file');
    });

    it('brings the xPDF ribbon with a chart the Copilot\'s read recovered', async () => {
        state.data[PDF] = 500;
        await show(false, 'a', false);
        expect(problems()).toContain('busy');
        state.asked = [];
        state.data[PDF] = { ...plot('late pdf'), uncertainty: { status: 'failed', reason: 'no input file' } };
        await show(false, 'a', true);
        expect(container.textContent).toContain('late pdf');
        expect(problems()).not.toContain('busy');
        expect(container.textContent).toContain('No input file');
        expect(state.asked.filter((path) => path === PDF)).toHaveLength(1);
    });

    it.each([['a fit', FIT], ['a transform', PDF]])('hands the Copilot the data of %s its chart recovered', async (_, path) => {
        state.data[path] = 500;
        await show(false);
        expect(handed(path).parseError).toBe('busy');
        state.asked = [];
        state.data[path] = plot('late plot');
        // Another reader of the same version, as a chart that is hidden and shown again.
        await act(async () => { await fetchPlotData(path, plotDataVersion(state.files.find((file) => file.path === path), state.files)); });
        expect(container.textContent).toContain('late plot');
        expect(handed(path).plotData?.title).toBe('late plot');
        expect(handed(path).parseError).toBeUndefined();
        expect(problems()).toEqual([]);
        expect(state.asked).toEqual([path]);
    });

    it('takes the ribbon\'s caption away with a chart whose new answer is no plot', async () => {
        state.data[PDF] = { ...plot('pdf'), uncertainty: { status: 'failed', reason: 'no input file' } };
        await show(true);
        expect(container.textContent).toContain('No input file');
        state.files = files(2);
        state.data[PDF] = { title: 'incomplete' };
        await polls['a poll']();
        expect(problems()).toEqual(['The plot payload has no series']);
        expect(container.textContent).not.toContain('No input file');
    });

    it('keeps the ribbon\'s caption with the older chart when the server does not answer', async () => {
        state.data[PDF] = { ...plot('pdf'), uncertainty: { status: 'failed', reason: 'no input file' } };
        await show(true);
        state.files = files(2);
        state.data[PDF] = 500;
        await polls['a poll']();
        expect(problems()).toContain('busy');
        expect(container.textContent).toContain('No input file');
    });

    const press = (label) => act(async () => {
        [...container.querySelectorAll('button')].find((button) => (button.getAttribute('aria-label') ?? button.textContent) === label).click();
        await vi.advanceTimersByTimeAsync(1);
    });

    it.each([['before its answer', null], ['when its request fails', 500]])('never draws one run\'s history under another run\'s name: %s', async (_, answer) => {
        state.files = ['box-00.log', 'can-00.log'].map((name) => ({ name, path: `a/${name}`, type: 'file', plotKind: 'r_value', modified: 1, size: 9 }));
        state.data = { 'a/box-00.log': plot('box history'), 'a/can-00.log': answer ?? plot('can history') };
        await show(false, 'a', false);
        await press('Show'); // the list of files
        await press('Show'); // the history
        const card = () => container.querySelector('.r-value-card').textContent;
        expect(card()).toContain('box history');
        let release;
        if (!answer) state.wait = () => new Promise((resolve) => { release = resolve; });
        await press('Hide box-00.log chart');
        expect(card()).toContain('can-00.log');
        expect(card()).not.toContain('box history');
        if (!answer) {
            await act(async () => { release(); await vi.advanceTimersByTimeAsync(1); });
            expect(card()).toContain('can history');
        }
    });

    const twoRuns = async () => {
        state.files = ['box-00.log', 'can-00.log'].map((name) => ({ name, path: `a/${name}`, type: 'file', plotKind: 'r_value', modified: 1, size: 9 }));
        const far = plot('can history');
        far.series[0].y = [10, 11, 10];
        state.data = { 'a/box-00.log': plot('box history'), 'a/can-00.log': far };
        await show(false, 'a', false);
        await press('Show'); // the list of files
        await press('Show'); // the history
        return container.querySelector('.r-value-card');
    };

    it.each(['a curve', 'a failure'])('never shows %s of one run under another run\'s name right after a retry', async (kind) => {
        state.files = [...files(), ...['box-00.log', 'can-00.log'].map((name) => ({ name, path: `a/${name}`, type: 'file', plotKind: 'r_value', modified: 1, size: 9 }))];
        state.data = { ...state.data, [FIT]: 500, 'a/box-00.log': kind === 'a curve' ? plot('box history') : 500, 'a/can-00.log': plot('can history') };
        await show(true, 'a', false);
        await press('Show'); // the list of files
        await press('Show'); // the history
        const card = container.querySelector('.r-value-card');
        const shown = kind === 'a curve' ? 'box history' : 'busy';
        expect(card.textContent).toContain(shown);
        await polls['a poll']();
        state.wait = () => new Promise(() => {});
        await press('Hide box-00.log chart');
        expect(card.textContent).toContain('can-00.log');
        expect(card.textContent).not.toContain(shown);
    });

    it('clears a failed save of the history with the next save that works, also for another run', async () => {
        const card = await twoRuns();
        const save = async () => {
            await act(async () => { card.querySelector('.ui-save__trigger').click(); });
            await act(async () => { card.querySelector('.ui-menu__item').click(); await vi.advanceTimersByTimeAsync(1); });
        };
        saveSvgFigure.mockRejectedValueOnce(new Error('PNG failed'));
        await save();
        expect(problems()).toEqual(['PNG failed']);
        await press('Hide box-00.log chart');
        expect(card.textContent).toContain('can history');
        await save();
        expect(saveSvgFigure).toHaveBeenCalledTimes(2);
        expect(problems()).toEqual([]);
    });

    it('shows the whole history of another run after a zoom into the first', async () => {
        const card = await twoRuns();
        // jsdom has no SVG geometry: client pixels are user units here.
        vi.stubGlobal('DOMPoint', class {
            constructor(x, y) { this.x = x; this.y = y; }
            matrixTransform() { return { x: this.x, y: this.y }; }
        });
        const svg = card.querySelector('svg');
        svg.getScreenCTM = () => ({ inverse: () => ({}) });
        for (const [type, clientX, clientY] of [['pointerdown', 200, 60], ['pointermove', 600, 220], ['pointerup', 600, 220]]) {
            await act(async () => { svg.dispatchEvent(new PointerEvent(type, { bubbles: true, cancelable: true, pointerId: 1, pointerType: 'mouse', clientX, clientY })); });
        }
        expect(card.textContent).toContain('Reset zoom');
        await press('Hide box-00.log chart');
        expect(card.textContent).toContain('can history');
        expect(card.textContent).not.toContain('Reset zoom');
        vi.unstubAllGlobals();
    });

    it('keeps the history when the first log of the same run is hidden, also when the next request fails', async () => {
        state.files = ['box-00.log', 'box-01.log'].map((name) => ({ name, path: `a/${name}`, type: 'file', plotKind: 'r_value', modified: 1, size: 9 }));
        state.data = { 'a/box-00.log': plot('box history'), 'a/box-01.log': 500 };
        await show(false, 'a', false);
        await press('Show'); // the list of files
        await press('Show'); // the history
        await press('Hide box-00.log chart');
        expect(problems()).toContain('busy');
        expect(container.querySelector('.r-value-card').textContent).toContain('box history');
    });

    it('reads the history once for the Copilot and its chart beside 64 other plots', async () => {
        const log = 'a/box-00.log';
        const paths = Array.from({ length: 64 }, (_, i) => `a/box_${String(i).padStart(2, '0')}_FQ1.csv`);
        state.files = [...paths, log].map((path) => ({
            name: path.slice(2), path, type: 'file', plotKind: path === log ? 'r_value' : 'xray_sq', modified: 1, size: 9
        }));
        state.data = Object.fromEntries([...paths, log].map((path) => [path, plot(path === log ? 'history' : 'fit')]));
        let release;
        state.wait = () => (state.asked.at(-1) === log ? new Promise((resolve) => { release = resolve; }) : null);
        await show(false);
        await act(async () => { release(); await vi.advanceTimersByTimeAsync(1); });
        state.wait = null;
        state.data[log] = 500;
        await press('Show'); // the list of files
        await press('Show'); // the history
        expect(container.querySelector('.r-value-card').textContent).toContain('history');
        expect(state.asked.filter((path) => path === log)).toHaveLength(1);
    });

    it('drops a late answer for the save before, for the chart\'s ribbon too', async () => {
        const withCaption = (reason) => ({ ...plot(reason), uncertainty: { status: 'failed', reason } });
        const release = [];
        state.wait = () => (state.asked.at(-1) === PDF ? new Promise((resolve) => { release.push(resolve); }) : null);
        state.data[PDF] = withCaption('old reason');
        await show(true, 'a', false);
        state.files = state.files.map((file) => (file.path === PDF ? { ...file, modified: 2 } : file));
        await polls['a poll']();
        expect(release).toHaveLength(2);
        const land = (index, reason) => act(async () => {
            state.data[PDF] = withCaption(reason);
            release[index]();
            await vi.advanceTimersByTimeAsync(1);
        });
        await land(1, 'new reason');
        expect(container.textContent).toContain('New reason');
        await land(0, 'old reason');
        expect(container.textContent).toContain('New reason');
        expect(container.textContent).not.toContain('Old reason');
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
