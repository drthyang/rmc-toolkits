// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { readFileSync } from 'node:fs';
import { describe, expect, it } from 'vitest';
import {
    buildLocalRun,
    configurationSignature,
    detectPlotKind,
    fitTypeByFilename,
    parseRunSettings,
    plotDataFromText,
    plotMetadataFromFile,
    structureFromRmc6f,
} from '../browserData';

const plotKinds = JSON.parse(readFileSync(new URL('./fixtures/plot_kinds.json', import.meta.url), 'utf8'));

// Minimal .rmc6f fixture: 2×1×1 supercell of a 10 Å cubic cell, one Ga
// reference site whose two supercell copies sit at within-cell fraction
// 0.5 ± delta on x (exact 0.25 / 0.75 on y / z). Box coords are
// (withinFrac + cellIndex) / supercell.
const rmc6fText = (delta) => [
    '(Version 6f format configuration file)',
    'Number of atoms: 2',
    'Number of moves generated:           2689753',
    'Number of moves tried:               2685185',
    'Number of moves accepted:            586675',
    'Accumulated time (s) in running loop: 24958824.16',
    'Supercell dimensions: 2 1 1',
    'Lattice vectors (Ang):',
    ' 20.0 0.0 0.0',
    ' 0.0 10.0 0.0',
    ' 0.0 0.0 10.0',
    'Atoms:',
    ` 1 Ga [1] ${(0.5 + delta) / 2} 0.25 0.75 1 0 0 0`,
    ` 2 Ga [1] ${(0.5 - delta + 1) / 2} 0.25 0.75 1 1 0 0`
].join('\n');

describe('structureFromRmc6f site displacement (dispA)', () => {
    it('recovers the mean site and the rms displacement about it', () => {
        const structure = structureFromRmc6f({ path: 'test.rmc6f', text: rmc6fText(0.02) });
        expect(structure.basis).toHaveLength(1);
        const site = structure.basis[0];
        expect(site.el).toBe('Ga');
        expect(site.frac[0]).toBeCloseTo(0.5, 6);
        expect(site.frac[1]).toBeCloseTo(0.25, 6);
        expect(site.frac[2]).toBeCloseTo(0.75, 6);
        // Two points at ±0.02 in cell fraction on a 10 Å edge: offsets ±0.2 Å
        // about the mean, so the rms displacement is 0.2 Å (y and z add zero).
        // (The former circular-std estimate gave √(−2 ln cos 2πδ)/2π · 10 ≈ 0.2003.)
        expect(site.dispA).toBeCloseTo(0.2, 12);
    });

    it('reports zero displacement for coincident copies', () => {
        const structure = structureFromRmc6f({ path: 'test.rmc6f', text: rmc6fText(0) });
        expect(structure.basis[0].dispA).toBe(0);
    });

    it('handles a boundary-wrapping site (mean at 0 ≡ 1)', () => {
        const text = [
            'Supercell dimensions: 2 1 1',
            'Lattice vectors (Ang):',
            ' 20.0 0.0 0.0',
            ' 0.0 10.0 0.0',
            ' 0.0 0.0 10.0',
            'Atoms:',
            ' 1 Ga [1] 0.495 0.25 0.75 1 0 0 0',   // within-cell 0.99
            ' 2 Ga [1] 0.505 0.25 0.75 1 1 0 0'    // within-cell 0.01
        ].join('\n');
        const site = structureFromRmc6f({ path: 'test.rmc6f', text }).basis[0];
        const wrapped = Math.min(site.frac[0], 1 - site.frac[0]);
        expect(wrapped).toBeLessThan(1e-6);
        expect(site.dispA).toBeCloseTo(0.1, 3);   // ±0.01 frac on a 10 Å edge
    });
});

describe('rmc6f moves metadata', () => {
    it('parses the header move counters', () => {
        const structure = structureFromRmc6f({ path: 'test.rmc6f', text: rmc6fText(0.02) });
        expect(structure.moves).toEqual({
            generated: 2689753,
            tried: 2685185,
            accepted: 586675,
            accumulatedTimeS: 24958824.16
        });
    });

    it('returns null moves when the header has no counters', () => {
        const text = rmc6fText(0).split('\n').filter((line) => !line.includes('moves') && !line.includes('Accumulated')).join('\n');
        expect(structureFromRmc6f({ path: 'test.rmc6f', text }).moves).toBeNull();
    });
});

describe('parseRunSettings (<stem>.dat run-control file)', () => {
    const datText = [
        'TITLE :: GaNb4Se8 5K',
        'MATERIAL :: GaNb4Se8',
        'PHASE :: cubic',
        'TEMPERATURE :: 5K',
        'INVESTIGATOR :: Tsung-Han',
        '',
        'NUMBER_DENSITY :: 0.046293 Angstrom^(-3)',
        'MINIMUM_DISTANCES :: 2.2 2.2 2.2 2.2 2.2 2.2 Angstrom',
        'MAXIMUM_MOVES :: 0.05 0.05 0.05 Angstrom',
        'TIME_LIMIT :: 10000000.00 MINUTES',
        'SAVE_PERIOD :: 10.00 MINUTES',
        'WEIGHT_OPTIMIZATION ::',
        '',
        'CURVATURE :: 1 2.0 2.3 1',
        '',
        'ATOMS :: Ga Nb Se',
        '',
        'FLAGS ::',
        '  > NO_MOVEOUT',
        '  > NO_SAVE_CONFIGURATIONS',
        '',
        'XRAY_RECIPROCAL_SPACE_DATA ::',
        '  > FILENAME :: scale_ft_rmc.fq',
        '  > DATA_TYPE :: F(Q)',
        '  > FIT_TYPE ::  F(Q)',
        '  > FITTED_SCALE',
        '',
        'END ::'
    ].join('\n');

    it('extracts the settings the assistant needs', () => {
        const settings = parseRunSettings(datText);
        expect(settings.title).toBe('GaNb4Se8 5K');
        expect(settings.temperature).toBe('5K');
        expect(settings.atoms).toEqual(['Ga', 'Nb', 'Se']);
        expect(settings.minimumDistancesA).toEqual([2.2, 2.2, 2.2, 2.2, 2.2, 2.2]);
        expect(settings.maximumMovesA).toEqual([0.05, 0.05, 0.05]);
        expect(settings.timeLimit).toBe('10000000.00 MINUTES');
        expect(settings.weightOptimization).toBe(true);
        expect(settings.flags).toEqual(['NO_MOVEOUT', 'NO_SAVE_CONFIGURATIONS']);
        expect(settings.datasets).toEqual([
            { block: 'XRAY_RECIPROCAL_SPACE_DATA', file: 'scale_ft_rmc.fq', fit_type: 'F(Q)' }
        ]);
    });

    it('returns null for non-control .dat files (e.g. numeric chi2.dat)', () => {
        expect(parseRunSettings('0.1 2.3 4.5\n0.2 2.1 4.4\n')).toBeNull();
        expect(parseRunSettings('')).toBeNull();
    });
});

// The structure chooser skips empty / marker-less .rmc6f candidates, so a
// placeholder configuration needs at least the Atoms marker.
const RMC6F_STUB = 'Supercell dimensions: 1 1 1\nAtoms:\n';

describe('settings file selection (buildLocalRun)', () => {
    const makeFile = (name) => new File([name.endsWith('.rmc6f') ? RMC6F_STUB : 'x'], name, { lastModified: 1 });
    const withPath = (name) => {
        const file = makeFile(name);
        Object.defineProperty(file, 'webkitRelativePath', { value: `run/${name}` });
        return file;
    };

    it('picks the .dat matching the structure stem, ignoring auxiliary .dat files', async () => {
        const run = await buildLocalRun([
            withPath('GaNb4Se8_5K.rmc6f'),
            withPath('GaNb4Se8_5K_FQ1.csv'),
            withPath('GaNb4Se8_5K.dat'),
            withPath('chi2.dat'),
            withPath('optimization.dat'),
            withPath('weights_update.dat')
        ]);
        expect(run.structureFile.name).toBe('GaNb4Se8_5K.rmc6f');
        expect(run.settingsFile.name).toBe('GaNb4Se8_5K.dat');
        expect(run.settingsFile.path).toBe('run/GaNb4Se8_5K.dat');
    });

    it('has no settings file when no stem-matched .dat exists', async () => {
        const run = await buildLocalRun([
            withPath('GaNb4Se8_5K.rmc6f'),
            withPath('GaNb4Se8_5K_FQ1.csv'),
            withPath('chi2.dat')
        ]);
        expect(run.settingsFile).toBeNull();
    });
});

describe('the kind of a plot file', () => {
    it('follows the ending of its name, not the name of the run', () => {
        // The table tests/test_plots.py reads too: the engines agree on every name in it.
        const names = {
            ...Object.fromEntries(plotKinds.runs.flatMap((run) => (
                Object.entries(plotKinds.endings).map(([ending, kind]) => [run + ending, kind])
            ))),
            ...plotKinds.names
        };
        const detected = Object.fromEntries(Object.keys(names).map((name) => [name, detectPlotKind(name)]));
        expect(detected).toEqual(names);
    });
});

describe('run-control fit-function labels on Dashboard plots', () => {
    it('detects any .gr / .sq / .fq file as a STOG plot, not just scale_ft.*', () => {
        expect(detectPlotKind('PMN_300k_rmc_v2.gr')).toBe('stog');
        expect(detectPlotKind('PMN_300k.sq')).toBe('stog');
        expect(detectPlotKind('data.fq')).toBe('stog');
        expect(detectPlotKind('scale_ft.gr')).toBe('stog');
        expect(detectPlotKind('something.csv')).not.toBe('stog');
    });

    it('parses FIT_TYPE per dataset and maps it by filename (fit type wins over data type)', () => {
        const dat = [
            'TITLE :: PMN',
            'NEUTRON_REAL_SPACE_DATA :: 3',
            '  > FILENAME :: PMN_300k_rmc_30_100_lOWTfurn_v2.gr',
            '  > DATA_TYPE :: G(r)',
            '  > FIT_TYPE :: D(r)',
            'XRAY_RECIPROCAL_SPACE_DATA ::',
            '  > FILENAME :: PMN_XFQ.fq',
            '  > DATA_TYPE :: F(Q)',
            '  > FIT_TYPE ::  F(Q)',
            'END ::',
        ].join('\n');
        const map = fitTypeByFilename(parseRunSettings(dat));
        expect(map.get('pmn_300k_rmc_30_100_lowtfurn_v2.gr')).toBe('D(r)');
        expect(map.get('pmn_xfq.fq')).toBe('F(Q)');
    });

    it('labels a STOG plot by its fit type when paired, else by extension', () => {
        const stogText = 'STOG header\n2\n0.00 1.0 1.1\n0.10 2.0 2.1\n';
        const withFit = { plotKind: 'stog', name: 'PMN_v2.gr', fitType: 'D(r)', text: stogText };
        const noFit = { plotKind: 'stog', name: 'PMN_v2.gr', text: stogText };
        expect(plotMetadataFromFile(withFit).title).toBe('D(r)');
        expect(plotDataFromText(withFit).yLabel).toBe('D(r)');
        expect(plotDataFromText(withFit).xLabel).toBe('r (Å)');
        expect(plotMetadataFromFile(noFit).title).toBe('G(r)');
        expect(plotDataFromText(noFit).yLabel).toBe('G(r)');
    });

    it('reads STOG rows by the read_stog rule (tests/test_parsers.py STOG_EDGE_BODY)', () => {
        // Same body as the Python test: E and D exponents, a NaN row, a stray
        // scalar line and a torn final row with fewer columns.
        const body = '0.01 1.0E+00 2.0\n0.02 1.5D+00 3.0\n0.03 NaN 4.0\n7\n0.04 2.5 5.0\n0.05 3.0';
        const text = `3\nFe\uFFFD g(r) title\n${body}`;
        const data = plotDataFromText({ plotKind: 'stog', name: 'scale_ft.gr', text });
        expect(data.series[0].x).toEqual([0.01, 0.02, 0.04]);
        expect(data.series[0].y).toEqual([1.0, 1.5, 2.5]);
        expect(() => plotDataFromText({ plotKind: 'stog', name: 'scale_ft.sq', text: 'title\n0\n' }))
            .toThrow('scale_ft.sq does not contain STOG numeric rows');
    });

    it('labels classic stog scale.gr / *_ft.gr as g(r), *_rmc.gr as G(r) (plots.stog_function_label parity)', () => {
        const stogText = 'STOG header\n2\n0.00 1.0 1.1\n0.10 2.0 2.1\n';
        const label = (name) => plotDataFromText({ plotKind: 'stog', name, text: stogText }).yLabel;
        expect(label('scale_ft.gr')).toBe('g(r)');
        expect(label('scale.gr')).toBe('g(r)');
        expect(label('FeCoSn_ft.gr')).toBe('g(r)');
        expect(label('scale_ft_rmc.gr')).toBe('G(r)');
        expect(plotMetadataFromFile({ plotKind: 'stog', name: 'scale_ft.gr', text: stogText }).title).toBe('g(r)');
    });

    it('pairs the fit type from the stem-matched .dat onto the loaded .gr plot file (buildLocalRun)', async () => {
        const dat = [
            'TITLE :: PMN',
            'NEUTRON_REAL_SPACE_DATA :: 3',
            '  > FILENAME :: PMN_v2.gr',
            '  > FIT_TYPE :: D(r)',
            'END ::',
        ].join('\n');
        const withPath = (name, content) => {
            const file = new File([content], name, { lastModified: 1 });
            Object.defineProperty(file, 'webkitRelativePath', { value: `run/${name}` });
            return file;
        };
        const run = await buildLocalRun([
            withPath('PMN.rmc6f', RMC6F_STUB),
            withPath('PMN.dat', dat),
            withPath('chi2.dat', '0.1 0.2\n0.3 0.4\n'),
            withPath('PMN_v2.gr', 'h1\nh2\n0 1\n0.1 2\n'),
        ]);
        const gr = run.files.find((file) => file.name === 'PMN_v2.gr');
        expect(gr).toBeTruthy();
        expect(gr.fitType).toBe('D(r)');
        expect(plotMetadataFromFile(gr).title).toBe('D(r)');
    });
});

// Rwp of an S(Q) CSV whose header names the roles: `observed` is the
// experiment (the denominator), `fitted` the calculation (rwpColumns). A column
// can hold non-numeric text ("nan" in a masked region), which the CSV reader
// carries through as NaN.
const rwpFromRows = (rows) => plotDataFromText({
    plotKind: 'neutron_sq',
    name: 'PMN_SQ1.csv',
    text: ['Q,observed,fitted', ...rows].join('\n')
}).metrics.rwp;

describe('Rwp metric', () => {
    it('normalizes the residual by the observed column', () => {
        // observed [2, 4, 4] vs fitted [1, 5, 6]: residual 1 + 1 + 4, denom 36.
        // Same case as test_rwp_uses_observed_series_as_denominator in Python.
        expect(rwpFromRows(['0,2,1', '1,4,5', '2,4,6'])).toBeCloseTo(Math.sqrt(6 / 36), 12);
    });

    it('is null, not 0, when the observed column is entirely NaN', () => {
        // The regression: NaN denominator through a falsy guard reported 0.000,
        // which the dashboard chip showed as a perfect fit over absent data.
        expect(rwpFromRows(['0,nan,1', '1,nan,2', '2,nan,3'])).toBeNull();
    });

    it('is null when the observed column is entirely zero', () => {
        // A zero denominator is a genuinely undefined Rwp, not a perfect one.
        expect(rwpFromRows(['0,0,1', '1,0,2', '2,0,3'])).toBeNull();
    });

    it('uses only the points where both observed and fitted are finite', () => {
        // Finite pairs: (3, 4) and (4, 4) — denom 9 + 16, residual 1 + 0.
        // The NaN rows drop out from either side.
        expect(rwpFromRows(['0,3,4', '1,nan,5', '2,4,nan', '3,4,4'])).toBeCloseTo(0.2, 12);
    });

    it('is null when every row has NaN on one side or the other', () => {
        expect(rwpFromRows(['0,nan,1', '1,2,nan'])).toBeNull();
    });
});

describe('structure file choice (buildLocalRun)', () => {
    const withPath = (name, content) => {
        const file = new File([content], name, { lastModified: 1 });
        Object.defineProperty(file, 'webkitRelativePath', { value: `run/${name}` });
        return file;
    };

    it('skips a 0-byte stem match left by an aborted run and takes the next usable one', async () => {
        // Mirrors data/250K_try1/supercell: Frac_coord_new_x.txt stem-matches new_x.rmc6f,
        // which is empty, while new_y.rmc6f beside it is a valid configuration.
        const run = await buildLocalRun([
            withPath('Frac_coord_new_x.txt', 'h\n'),
            withPath('Frac_coord_new_y.txt', 'h\n'),
            withPath('new_x.rmc6f', ''),
            withPath('new_y.rmc6f', RMC6F_STUB),
        ]);
        expect(run.structureFile.name).toBe('new_y.rmc6f');
    });

    it('skips a candidate with no Atoms section', async () => {
        const run = await buildLocalRun([
            withPath('a-00.log', 'h\nh\n1 2 3\n'),
            withPath('a.rmc6f', '(Version 6f format configuration file)\nNumber of atoms: 4\n'),
            withPath('b.rmc6f', RMC6F_STUB),
        ]);
        expect(run.structureFile.name).toBe('b.rmc6f');
    });

    it('breaks ties in code-point order, as parsers.find_run_configuration does', async () => {
        // Two equal-priority logs whose names differ only by '-' vs '_':
        // localeCompare ranks '_' first, Python's sorted() (code points) '-'.
        const tie = await buildLocalRun([
            withPath('run_a-00.log', 'h\nh\n1 2 3\n'),
            withPath('run-a-00.log', 'h\nh\n1 2 3\n'),
            withPath('run_a.rmc6f', RMC6F_STUB),
            withPath('run-a.rmc6f', RMC6F_STUB),
        ]);
        expect(tie.structureFile.name).toBe('run-a.rmc6f');
        // No stem match: the first by path, not the picked folder's file order.
        const fallback = await buildLocalRun([
            withPath('zeta.rmc6f', RMC6F_STUB),
            withPath('Beta.rmc6f', RMC6F_STUB),
            withPath('alpha.rmc6f', RMC6F_STUB),
        ]);
        expect(fallback.structureFile.name).toBe('Beta.rmc6f');
    });

    it('reports no structure error when a usable .rmc6f is found', async () => {
        // The file is parsed on demand by each page, and every page reads
        // structureError only when there is no structureFile — a status line
        // here (it once read "Structure data loads when needed") never showed.
        const run = await buildLocalRun([withPath('a-00.log', 'h\nh\n1 2 3\n'), withPath('a.rmc6f', RMC6F_STUB)]);
        expect(run.structureFile.name).toBe('a.rmc6f');
        expect(run.structureError).toBeNull();
    });

    it('says so when the folder has no .rmc6f at all', async () => {
        const run = await buildLocalRun([withPath('a-00.log', 'h\nh\n1 2 3\n')]);
        expect(run.structureFile).toBeNull();
        expect(run.structureError).toBe('No model structure detected');
    });

    it('says why when no candidate is usable', async () => {
        const run = await buildLocalRun([withPath('a-00.log', 'h\nh\n1 2 3\n'), withPath('a.rmc6f', '')]);
        expect(run.structureFile).toBeNull();
        expect(run.structureError).toBe('No usable .rmc6f file: a.rmc6f (empty (0 bytes))');
    });
});

describe('configurationSignature', () => {
    const file = (name, modified, size, type = 'file') => ({ name, path: `run/${name}`, type, modified, size, plotKind: null });

    it('follows the .rmc6f entries only: a plot or .log that changes leaves it as it was', () => {
        const before = configurationSignature([file('run.rmc6f', 1, 10), file('run-01.log', 1, 5)]);
        expect(configurationSignature([file('run.rmc6f', 1, 10), file('run-01.log', 2, 9), file('run_FQ1.csv', 2, 3)]))
            .toBe(before);
        expect(configurationSignature([file('run.rmc6f', 2, 11), file('run-01.log', 1, 5)])).not.toBe(before);
        // Order-free, any case of the extension, folders ignored, nothing for no listing.
        expect(configurationSignature([file('run-01.log', 1, 5), file('RUN.RMC6F', 1, 10)]))
            .toBe(configurationSignature([file('RUN.RMC6F', 1, 10)]));
        expect(configurationSignature([file('old.rmc6f', 1, 1, 'directory')])).toBe('');
        expect(configurationSignature(undefined)).toBe('');
    });
});
