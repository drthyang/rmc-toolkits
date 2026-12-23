// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang
/* @vitest-environment jsdom */

// Flask mode: a server folder that holds the outputs of two runs. The g(r) tab
// asks for the partials of the model the server opened, however late it says
// which one that is, and asks for no other file.

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { act } from 'react';
import { createRoot } from 'react-dom/client';

const state = vi.hoisted(() => ({ files: [], answerStructure: null, plots: [] }));

const partialsFile = (name) => ({ name, path: `/data/run/${name}`, type: 'file', plotKind: 'pdf_partials' });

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

    const open = async (names) => {
        state.files = names.map(partialsFile);
        await act(async () => { root.render(<BondGeometryPage directory="run" localRun={null} />); });
    };

    it('waits for the model, then asks for its partials only', async () => {
        await open(['box_a_PDFpartials.csv', 'box_b_PDFpartials.csv']);
        expect(state.plots).toEqual([]);
        await act(async () => { state.answerStructure.resolve({ data: { source: '/data/run/box_b.rmc6f' } }); });
        expect(state.plots).toEqual(['/data/run/box_b_PDFpartials.csv']);
    });

    it('takes the first file when the server has no model, as before', async () => {
        await open(['box_a_PDFpartials.csv', 'box_b_PDFpartials.csv']);
        await act(async () => { state.answerStructure.reject(new Error('404')); });
        expect(state.plots).toEqual(['/data/run/box_a_PDFpartials.csv']);
    });

    it('does not wait for the model with one partials file', async () => {
        await open(['box_a_PDFpartials.csv']);
        expect(state.plots).toEqual(['/data/run/box_a_PDFpartials.csv']);
    });
});
