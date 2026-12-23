// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang
/* @vitest-environment jsdom */

// A picked folder that holds two run folders: the g(r) tab draws the partials
// of the run whose model the page shows, or none, never the other run's.

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { act } from 'react';
import { createRoot } from 'react-dom/client';
import { makeRunFromEntries } from '../../browserData';
import { firstPeakAt, inventedRun, twoRunFolders } from '../../__tests__/fixtures/twoRunFolders';

const state = vi.hoisted(() => ({ plots: [] }));

vi.mock('../FoldedCellPanel', () => ({ default: () => null }));
vi.mock('../ModelSummary', () => ({ default: () => null }));
vi.mock('../InteractivePlot', () => ({
    default: ({ plotData }) => {
        state.plots.push(plotData);
        return <div className="interactive-plot" />;
    },
}));
// The page's element list; the engine behind it is not under test.
vi.mock('../../useSiteCloud', async (importOriginal) => ({
    ...(await importOriginal()),
    default: ({ localRun }) => ({
        sites: SITES,
        sitesError: null,
        loadingSites: false,
        requestPca: vi.fn(),
        localFile: localRun?.structureFile?.sourceFile ?? null,
        rmc6fText: 'model',
        ready: true,
        datasetKey: localRun?.runId ?? null,
    }),
}));

const SITES = {
    elements: ['Kr', 'Ne'],
    sites: [
        { referenceNumber: 1, element: 'Kr', count: 8, copiesPerCell: 1 },
        { referenceNumber: 2, element: 'Ne', count: 8, copiesPerCell: 1 },
    ],
};

const { default: BondGeometryPage } = await import('../BondGeometryPage');

describe('Bond Geometry with two run folders', () => {
    let container;
    let root;

    beforeEach(() => {
        globalThis.IS_REACT_ACT_ENVIRONMENT = true;
        globalThis.Worker = class {
            addEventListener() {}
            removeEventListener() {}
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

    // Opens the run and its g(r) tab; the text of the page, and the Kr–Ne curve drawn.
    const openGr = async (entries) => {
        state.plots = [];
        const run = { ...(await makeRunFromEntries(entries)), runId: 'local-1' };
        await act(async () => { root.render(<BondGeometryPage directory="." localRun={run} />); });
        await act(async () => { await new Promise((resolve) => { setTimeout(resolve, 20); }); });
        const tab = [...container.querySelectorAll('button')].find((button) => /g\(r\)/.test(button.textContent));
        await act(async () => { tab.click(); });
        const curve = state.plots.flatMap((plot) => plot?.series ?? []).find((series) => /Kr|Ne/.test(series.label));
        return { model: run.structureFile.path, text: container.textContent.replace(/\s+/g, ' '), curve };
    };

    it.each([['listed last', (entries) => entries], ['listed first', (entries) => [...entries].reverse()]])(
        'draws the g(r) of the model\'s own folder, its files %s', async (_, order) => {
            const { model, curve } = await openGr(order(twoRunFolders()));
            expect(model).toBe('picked/newer/box.rmc6f');
            expect(firstPeakAt(curve)).toBeCloseTo(1.77, 1);
            expect(Math.abs(firstPeakAt(curve) - 1.77)).toBeLessThan(0.02);
        }
    );

    it('draws no g(r) when only the other folder has partials, and says so', async () => {
        const { model, text, curve } = await openGr(twoRunFolders({ withPartials: false }));
        expect(model).toBe('picked/newer/box.rmc6f');
        expect(curve).toBeUndefined();
        expect(text).toContain('No PDFpartials.csv in this run.');
    });

    it('draws no g(r) of another run of the same folder', async () => {
        const { model, text, curve } = await openGr([
            ...inventedRun('picked', 'box_a', 1.97, { withLog: false }),
            ...inventedRun('picked', 'box_b', 1.77, { withPartials: false })
        ]);
        expect(model).toBe('picked/box_b.rmc6f');
        expect(curve).toBeUndefined();
        expect(text).toContain('No PDFpartials.csv in this run.');
    });

    it('drops a read of the run before that lands after the new run\'s', async () => {
        const [older, newer] = await Promise.all([1.97, 1.77].map((d) => makeRunFromEntries(inventedRun('picked', 'box', d))));
        // The older run's partials arrive only when released.
        const file = older.files.find((entry) => entry.plotKind === 'pdf_partials');
        const body = await file.sourceFile.text();
        let release;
        file.sourceFile = { text: () => new Promise((resolve) => { release = () => resolve(body); }) };
        state.plots = [];
        await act(async () => { root.render(<BondGeometryPage directory="." localRun={{ ...older, runId: 'local-1' }} />); });
        await act(async () => { root.render(<BondGeometryPage directory="." localRun={{ ...newer, runId: 'local-2' }} />); });
        await act(async () => { await new Promise((resolve) => { setTimeout(resolve, 20); }); });
        await act(async () => { release(); await new Promise((resolve) => { setTimeout(resolve, 5); }); });
        const tab = [...container.querySelectorAll('button')].find((button) => /g\(r\)/.test(button.textContent));
        await act(async () => { tab.click(); });
        const curves = state.plots.flatMap((plot) => plot?.series ?? []).filter((series) => /Kr|Ne/.test(series.label));
        expect(curves.length).toBeGreaterThan(0);
        curves.forEach((curve) => expect(Math.abs(firstPeakAt(curve) - 1.77)).toBeLessThan(0.02));
    });

    it('still draws the only run\'s partials', async () => {
        const { curve } = await openGr(inventedRun('picked', 'box', 1.97));
        expect(Math.abs(firstPeakAt(curve) - 1.97)).toBeLessThan(0.02);
    });
});
