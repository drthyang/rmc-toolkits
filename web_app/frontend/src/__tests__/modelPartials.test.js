// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// Which partial g(r) belongs to the open model, when a picked folder holds
// more than one run: the model's own folder, its own stem first. The Copilot's
// g(r) readings follow the same rule; a folder with one run is handed over as
// it always was.

import { describe, expect, it } from 'vitest';
import { dashboardPlotFiles, modelPartials } from '../browserData';
import { runPlotFiles } from '../copilotRun';
import { shellCatalogue } from '../llm/context/shells';
import { buildRunContext } from '../llm/context/runContext';
import { openRunFolder, readRunFolder } from '../openRunFolder';
import { inventedRun, twoRunFolders } from './fixtures/twoRunFolders';

const partialsFile = (path) => ({ name: path.split(/[\\/]/).pop(), path, plotKind: 'pdf_partials' });
const pathsOf = (files) => files.map((file) => file.path);

describe('modelPartials', () => {
    const files = ['top/a/x_PDFpartials.csv', 'top/b/w_PDFpartials.csv', 'top/b/x_PDFpartials.csv', 'top/x_PDFpartials.csv'].map(partialsFile);

    it('keeps the model\'s own folder, the file with the model\'s stem first', () => {
        expect(pathsOf(modelPartials(files, 'top/b/x.rmc6f'))).toEqual(['top/b/x_PDFpartials.csv', 'top/b/w_PDFpartials.csv']);
        expect(pathsOf(modelPartials(files, 'top/b/other.rmc6f'))).toEqual(['top/b/w_PDFpartials.csv', 'top/b/x_PDFpartials.csv']);
        expect(pathsOf(modelPartials(files, 'top/x.rmc6f'))).toEqual(['top/x_PDFpartials.csv']);
        expect(modelPartials(files, 'top/c/x.rmc6f')).toEqual([]);
    });

    it('reads a Windows server\'s paths, and keeps every file when no model is open', () => {
        const server = ['D:\\runs\\a\\w_PDFpartials.csv', 'D:\\runs\\a\\x_PDFpartials.csv'].map(partialsFile);
        expect(pathsOf(modelPartials(server, 'D:\\runs\\a\\x.rmc6f'))[0]).toBe('D:\\runs\\a\\x_PDFpartials.csv');
        expect(modelPartials(files, null)).toEqual(files);
    });
});

describe('the Copilot with two run folders', () => {
    const krNe = (run) => shellCatalogue(run.props)?.shell('Kr', 'Ne') ?? null;

    it.each([['as listed', (entries) => entries], ['in reverse', (entries) => [...entries].reverse()]])(
        'reads the shells of the model\'s own folder, the files %s', async (_, order) => {
            const run = await openRunFolder(order(twoRunFolders()));
            expect(krNe(run).meanR).toBeCloseTo(1.77, 1);
            const pair = buildRunContext(run.props).pair_correlations.find((entry) => entry.pair === 'Kr-Ne');
            expect(pair.avg_structure_d_A).toBe(1.77);
            expect(Math.abs(pair.gr_peaks_A[0].r - 1.77)).toBeLessThan(0.02);
        }
    );

    it('reads no shells when only the other folder has partials', async () => {
        const run = await openRunFolder(twoRunFolders({ withPartials: false }));
        expect(krNe(run)).toBeNull();
        // Its other plots stay listed, as on the Dashboard.
        expect(run.props.plotFiles.map((file) => file.plotKind)).toEqual(['r_value', 'xray_sq', 'xray_sq']);
    });

    it('is handed a one-run folder\'s plot files exactly as before', async () => {
        const { files, structurePath } = await readRunFolder(inventedRun('picked', 'box', 1.97));
        const handed = runPlotFiles(files, structurePath);
        const listed = dashboardPlotFiles(files);
        expect(handed).toHaveLength(3);
        handed.forEach((file, index) => expect(file).toBe(listed[index]));
        expect(handed).toHaveLength(listed.length);
    });
});
