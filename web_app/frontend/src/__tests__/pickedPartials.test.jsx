// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang
/* @vitest-environment jsdom */

// One cubic cell, A at the corner and B at the centre. The height of
// the A-B peak tells which save reached the chart.
import { afterEach, beforeEach, expect, it, vi } from 'vitest';
import { act } from 'react';
import { createRoot } from 'react-dom/client';
import { withReadModel } from '../modelFile';

const charts = vi.hoisted(() => []);
vi.mock('../useSiteCloud', () => ({
    default: ({ localRun }) => ({
        sites: { elements: ['A', 'B'], sites: [] }, ready: true, localFile: localRun.structureFile.sourceFile, datasetKey: localRun.runId, rmc6fText: 'x',
    }),
}));
vi.mock('../components/ModelSummary', () => ({ default: () => null }));
vi.mock('../components/FoldedCellPanel', () => ({ default: () => null }));
vi.mock('../components/InteractivePlot', () => ({
    default: ({ file, plotData }) => {
        if (!file.path.startsWith('geometry:partial')) return null;
        charts.push(plotData);
        return <output>{plotData.series[0].y[1]}</output>;
    },
}));
const { default: BondGeometryPage } = await import('../components/BondGeometryPage');

let root;
let page;
let run;
let reads;

beforeEach(() => {
    globalThis.IS_REACT_ACT_ENVIRONMENT = true;
    page = document.body.appendChild(document.createElement('div'));
    root = createRoot(page);
    charts.length = 0;
    run = null;
    reads = [];
});
afterEach(() => {
    act(() => root.unmount());
    page.remove();
});

// As in App, each walk has new File objects, even for the same save.
const walk = async ({ peak = 1, log = 1, folder = 'picked', runId = folder, model = 'box', wait, modified = peak } = {}) => {
    const entry = (name, time) => ({ name, path: `${folder}/${name}`, type: 'file', modified: time, size: 90, sourceFile: {} });
    const structureFile = entry(`${model}.rmc6f`, 1);
    const files = [structureFile, entry(`${model}-00.log`, log)];
    if (peak) {
        const text = async () => {
            reads.push(peak);
            await wait;
            return `r (Ang), A-A, A-B\n1,0,0\n2,0,${peak}\n3,0,0\n`;
        };
        files.push({ ...entry('box_PDFpartials.csv', modified), plotKind: 'pdf_partials', sourceFile: { text } });
    }
    const next = { files, structureFile, structure: {}, runId };
    run = run?.runId === runId ? withReadModel(next, run) : next;
    await act(async () => { root.render(<BondGeometryPage directory="." localRun={run} />); });
    const tab = page.querySelector('#geom-tab-gr');
    if (tab.getAttribute('aria-selected') !== 'true') await act(async () => { tab.click(); });
};
const chart = () => page.querySelector('output');

it('keeps the chart and its zoom through three log lines', async () => {
    await walk();
    const first = chart();
    expect(first.textContent).toBe('1');
    for (let log = 2; log <= 4; log += 1) await walk({ log });
    expect.soft(reads).toEqual([1]);
    expect.soft(chart() === first).toBe(true);
    expect(new Set(charts).size).toBe(1);
});

it('finishes a slow read while the log grows, then reads a changed file', async () => {
    const { promise, resolve } = Promise.withResolvers();
    await walk({ wait: promise });
    await walk({ log: 2, wait: promise });
    await act(async () => { resolve(); });
    expect(chart().textContent).toBe('1');
    await walk({ log: 3, peak: 2 });
    expect(chart().textContent).toBe('2');
    expect(reads).toEqual([1, 2]);
});

it('keeps the newer picked curve when the older save finishes last', async () => {
    await walk();
    const slow = Promise.withResolvers();
    await walk({ peak: 2, wait: slow.promise });
    await walk({ peak: 3 });
    expect(reads).toEqual([1, 2, 3]);
    expect(chart().textContent).toBe('3');
    await act(async () => { slow.resolve(); });
    expect(chart()?.textContent).toBe('3');
});

it('drops a file that disappears and reads its return with the same size and time', async () => {
    await walk();
    await walk({ peak: null });
    expect(page.textContent).toContain('No PDFpartials.csv in this run.');
    await walk({ peak: 2, modified: 1 });
    expect(chart().textContent).toBe('2');
});

it.each([{ runId: 2 }, { model: 'renamed' }])('never renders the previous curve on switching to %o', async (change) => {
    await walk();
    charts.length = 0;
    const { promise, resolve } = Promise.withResolvers();
    await walk({ ...change, peak: 2, modified: 1, wait: promise });
    expect(charts).toHaveLength(0);
    await act(async () => { resolve(); });
    expect(chart().textContent).toBe('2');
});

it('keeps the curve picked while hidden when a rewrite makes the File unreadable', async () => {
    await walk({ folder: 'one' });
    expect(chart().textContent).toBe('1');
    page.className = 'workspace-page is-hidden';
    await walk({ folder: 'two', peak: 2 });
    expect.soft(reads).toEqual([1, 2]);

    // The plain folder input gives no new File after a rewrite.
    const file = run.files.find((entry) => entry.plotKind === 'pdf_partials').sourceFile;
    file.text = vi.fn().mockRejectedValue(new Error('replaced'));
    await act(async () => { page.classList.remove('is-hidden'); });
    expect.soft(file.text).not.toHaveBeenCalled();
    expect.soft(page.textContent).not.toContain('No PDFpartials.csv in this run.');
    expect(chart()?.textContent).toBe('2');
});

it('reads each save at once while hidden and skips a growing log', async () => {
    await walk();
    page.className = 'workspace-page is-hidden';
    const slow = Promise.withResolvers();
    await walk({ peak: 2, wait: slow.promise });
    expect(reads).toEqual([1, 2]);
    await walk({ peak: 2, log: 2 });
    expect(reads).toEqual([1, 2]);
    await walk({ peak: 3, log: 2 });
    expect(reads).toEqual([1, 2, 3]);
    await act(async () => { slow.resolve(); });
    await act(async () => { page.classList.remove('is-hidden'); });
    expect(reads).toEqual([1, 2, 3]);
    expect(chart().textContent).toBe('3');
});

it('tries an unreadable file again on the next walk', async () => {
    const read = Promise.withResolvers();
    await walk({ wait: read.promise });
    await act(async () => { read.reject(new Error('replaced')); });
    const retry = Promise.withResolvers();
    await walk({ log: 2, wait: retry.promise });
    await walk({ log: 3, wait: retry.promise });
    await act(async () => { retry.resolve(); });
    expect(reads).toEqual([1, 1]);
    expect(chart().textContent).toBe('1');
});
