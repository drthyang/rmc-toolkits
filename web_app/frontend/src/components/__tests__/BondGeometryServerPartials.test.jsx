// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang
/* @vitest-environment jsdom */

// Flask mode: a server folder that holds the outputs of two runs. The g(r) tab
// asks for the partials of the model the server opened, however late it says
// which one that is, and asks for no other file; with no model, for none of two.

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { act } from 'react';
import { createRoot } from 'react-dom/client';

const state = vi.hoisted(() => ({ files: [], answerStructure: null, answerPlot: null, plots: [] }));

const partialsFile = (name) => ({ name, path: `/data/run/${name}`, type: 'file', plotKind: 'pdf_partials' });

// The server's answer about the model of the folder, as far as the page draws it.
const modelAnswer = (source) => ({ data: { source, elements: [], points: [] } });

vi.mock('axios', () => ({
    default: {
        get: vi.fn((url, config) => {
            if (url.endsWith('/api/pca/sites')) return Promise.resolve({ data: { elements: [], sites: [] } });
            if (url.endsWith('/api/files')) return Promise.resolve({ data: { files: state.files } });
            if (url.endsWith('/api/structure')) {
                return new Promise((resolve, reject) => { state.answerStructure = { resolve, reject }; });
            }
            if (url.endsWith('/api/plot/data')) {
                state.plots.push(config.params.path);
                if (state.deferPlot) return new Promise((resolve) => { state.answerPlot = resolve; });
                return Promise.resolve({ data: { series: [] } });
            }
            return Promise.reject(new Error(`unexpected ${url}`));
        }),
    },
}));
vi.mock('../../browserData', async (importOriginal) => ({ ...(await importOriginal()), isStaticMode: () => false }));
vi.mock('../FoldedCellPanel', () => ({ default: () => null }));
vi.mock('../InteractivePlot', () => ({ default: () => null }));
vi.mock('../ModelSummary', () => ({ default: () => null }));

const { default: BondGeometryPage } = await import('../BondGeometryPage');

describe('Bond Geometry on a server folder with two runs', () => {
    let container;
    let root;

    beforeEach(() => {
        globalThis.IS_REACT_ACT_ENVIRONMENT = true;
        state.plots = [];
        container = document.createElement('div');
        document.body.appendChild(container);
        root = createRoot(container);
    });

    afterEach(() => {
        act(() => root.unmount());
        container.remove();
    });

    // The folder's partials files and its other files; `when` 'later' holds
    // the plot data back until state.answerPlot.
    const open = async (names, others = [], when = 'now') => {
        state.deferPlot = when === 'later';
        state.files = [
            ...names.map(partialsFile),
            ...others.map((name) => ({ name, path: `/data/run/${name}`, type: 'file', plotKind: null }))
        ];
        await act(async () => { root.render(<BondGeometryPage directory="run" localRun={null} />); });
    };

    // The g(r) tab's text.
    const grText = async () => {
        const tab = [...container.querySelectorAll('button')].find((button) => /g\(r\)/.test(button.textContent));
        await act(async () => { tab.click(); });
        return container.textContent;
    };

    it('waits for the model, then asks for its partials only', async () => {
        await open(['box_a_PDFpartials.csv', 'box_b_PDFpartials.csv']);
        expect(state.plots).toEqual([]);
        await act(async () => { state.answerStructure.resolve(modelAnswer('/data/run/box_b.rmc6f')); });
        expect(state.plots).toEqual(['/data/run/box_b_PDFpartials.csv']);
    });

    it('draws none of two runs when the server has no model', async () => {
        await open(['box_a_PDFpartials.csv', 'box_b_PDFpartials.csv']);
        await act(async () => { state.answerStructure.reject(new Error('404')); });
        expect(state.plots).toEqual([]);
        expect(await grText()).toContain('No PDFpartials.csv in this run.');
    });

    it('draws the only partials file of a folder without a model, as before', async () => {
        await open(['box_a_PDFpartials.csv']);
        await act(async () => { state.answerStructure.reject(new Error('404')); });
        expect(state.plots).toEqual(['/data/run/box_a_PDFpartials.csv']);
    });

    it('draws nothing when the folder has a model and the request for it fails', async () => {
        await open(['box_a_PDFpartials.csv'], ['box_b.rmc6f']);
        await act(async () => { state.answerStructure.reject(new Error('Network Error')); });
        expect(state.plots).toEqual([]);
        // The folder has the file: only which model it belongs to is unknown.
        const text = await grText();
        expect(text).toContain('The partial g(r) could not be loaded.');
        expect(text).not.toContain('No PDFpartials.csv');
    });

    it('asks for no other run\'s partials when the model has none', async () => {
        await open(['box_a_PDFpartials.csv'], ['box_a.rmc6f', 'box_b.rmc6f', 'box_b-00.log']);
        await act(async () => { state.answerStructure.resolve(modelAnswer('/data/run/box_b.rmc6f')); });
        expect(state.plots).toEqual([]);
    });

    it('asks for nothing for a folder left before its model was known', async () => {
        await open(['box_a_PDFpartials.csv']);
        const { resolve } = state.answerStructure;
        state.files = [];
        await act(async () => { root.render(<BondGeometryPage directory="next" localRun={null} />); });
        await act(async () => { resolve(modelAnswer('/data/run/box_a.rmc6f')); });
        expect(state.plots).toEqual([]);
    });

    it('drops the partials of a folder left while they were read', async () => {
        await open(['box_a_PDFpartials.csv'], [], 'later');
        await act(async () => { state.answerStructure.resolve(modelAnswer('/data/run/box_a.rmc6f')); });
        expect(state.plots).toHaveLength(1);
        state.files = [];
        await act(async () => { root.render(<BondGeometryPage directory="next" localRun={null} />); });
        await act(async () => { state.answerStructure.reject(new Error('404')); });
        await act(async () => { state.answerPlot({ data: { series: [{ label: 'Kr-Ne', x: [1, 2], y: [0, 1] }] } }); });
        expect(await grText()).toContain('No PDFpartials.csv in this run.');
    });
});
