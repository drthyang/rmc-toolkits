// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// Which partial g(r) belongs to the open model, when a picked folder holds
// more than one run: the model's own folder and its own stem, or partials no
// other run of that folder claims (a renamed model). The Copilot's g(r) readings
// follow the same rule; a folder with one run is handed over as it always was.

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
    const other = (path) => ({ name: path.split('/').pop(), path, plotKind: null });

    it('takes the file with the model\'s stem in the model\'s folder', () => {
        expect(pathsOf(modelPartials(files, 'top/b/x.rmc6f'))).toEqual(['top/b/x_PDFpartials.csv']);
        expect(pathsOf(modelPartials(files, 'top/x.rmc6f'))).toEqual(['top/x_PDFpartials.csv']);
        expect(modelPartials(files, 'top/c/x.rmc6f')).toEqual([]);
    });

    it('takes another stem\'s file for a renamed model, when no other run of the folder claims it', () => {
        const old = partialsFile('top/box_PDFpartials.csv');
        const renamed = [other('top/box_new.rmc6f'), old];
        expect(modelPartials(renamed, 'top/box_new.rmc6f')).toEqual([old]);
        // The model's own outputs, and the same stem in another folder, do not claim it.
        expect(modelPartials([...renamed, other('top/box_new_FQ1.csv'), other('top/sub/box.rmc6f')], 'top/box_new.rmc6f')).toEqual([old]);
        for (const claim of [
            'box', 'box.rmc6f', 'box.dat', 'box-00.log', 'box_FQ1.csv', 'box_XFQ1.csv', 'box_FQ1partials.csv', 'box_bragg.csv',
            'BOX-01.log', 'Frac_coord_box.txt'
        ]) {
            expect(modelPartials([...renamed, other(`top/${claim}`)], 'top/box_new.rmc6f')).toEqual([]);
        }
        // Two such files: nothing says which is the model's.
        expect(modelPartials([...renamed, partialsFile('top/w_PDFpartials.csv')], 'top/box_new.rmc6f')).toEqual([]);
    });

    it('leaves a longer name to its own stem, whichever of the two is the model\'s', () => {
        const long = partialsFile('top/box_5K_PDFpartials.csv');
        const run = [other('top/box.rmc6f'), long];
        expect(modelPartials(run, 'top/box.rmc6f')).toEqual([long]);
        expect(modelPartials([...run, other('top/box_5K-00.log')], 'top/box.rmc6f')).toEqual([]);
        // Another stem that only starts alike, and a subfolder a server lists, claim nothing.
        const old = partialsFile('top/box_PDFpartials.csv');
        const beside = [other('top/new.rmc6f'), other('top/boxes-00.log'), { ...other('top/box_saved'), type: 'directory' }, old];
        expect(modelPartials(beside, 'top/new.rmc6f')).toEqual([old]);
    });

    it('takes the stem from the end of the file name', () => {
        const backup = partialsFile('top/old_PDFpartials_backup_PDFpartials.csv');
        const model = other('top/current.rmc6f');
        expect(modelPartials([model, backup, other('top/old_PDFpartials_backup.rmc6f')], 'top/current.rmc6f')).toEqual([]);
        // detectPlotKind calls this fit of the same run partials too.
        expect(modelPartials([model, backup, partialsFile('top/old_PDFpartials_backup_FQ1.csv')], 'top/current.rmc6f')).toEqual([]);
        expect(modelPartials([backup], 'top/old_PDFpartials_backup.rmc6f')).toEqual([backup]);
        // Not a name RMCProfile writes: no stem says whose it is.
        expect(modelPartials([model, partialsFile('top/old_PDFpartials_backup.csv')], 'top/current.rmc6f')).toEqual([]);
    });

    it('compares stems without regard to case, unless two runs differ in case alone', () => {
        const lower = partialsFile('top/box_PDFpartials.csv');
        const run = [other('top/Box.rmc6f'), other('top/Box.dat'), other('top/Frac_coord_Box.txt'), other('top/box-00.log'), other('top/box_FQ1.csv'), lower];
        expect(modelPartials(run, 'top/Box.rmc6f')).toEqual([lower]);
        for (const second of [other('top/box.rmc6f'), other('top/Box-00.log'), partialsFile('top/Box_PDFpartials.csv')]) {
            expect(modelPartials([...run, second], 'top/Box.rmc6f')).toEqual([]);
        }
    });

    it('reads a Windows server\'s paths', () => {
        const server = ['D:\\runs\\a\\w_PDFpartials.csv', 'D:\\runs\\a\\x_PDFpartials.csv'].map(partialsFile);
        expect(pathsOf(modelPartials(server, 'D:\\runs\\a\\x.rmc6f'))).toEqual(['D:\\runs\\a\\x_PDFpartials.csv']);
    });

    it('with no model, takes the only partials file and never picks among several', () => {
        expect(modelPartials(files.slice(0, 1), null)).toEqual(files.slice(0, 1));
        expect(modelPartials(files, null)).toEqual([]);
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

    it.each([['no partials', () => []], ['an empty partials file', (path) => [{ path, file: new File([''], 'box_b_PDFpartials.csv', { lastModified: 1 }) }]]])(
        'reads no shells of another run of the same folder when the model has %s', async (_, own) => {
            const run = await openRunFolder([
                ...inventedRun('picked', 'box_a', 1.97, { withLog: false }),
                ...inventedRun('picked', 'box_b', 1.77, { withPartials: false }),
                ...own('picked/box_b_PDFpartials.csv')
            ]);
            expect(run.props.structure.source).toBe('picked/box_b.rmc6f');
            expect(krNe(run)).toBeNull();
            expect(run.tools.map((tool) => tool.name)).toContain('compute_bond_angles');
        }
    );

    it('is handed a one-run folder\'s plot files exactly as before', async () => {
        const { files, structurePath } = await readRunFolder(inventedRun('picked', 'box', 1.97));
        const handed = runPlotFiles(files, structurePath);
        const listed = dashboardPlotFiles(files);
        expect(handed).toHaveLength(3);
        handed.forEach((file, index) => expect(file).toBe(listed[index]));
        expect(handed).toHaveLength(listed.length);
    });
});
