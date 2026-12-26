// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// The check of the atom labels in the browser (siteLabels.js) against the golden
// of rmc_toolkits/site_labels.py (tests/generate_site_labels_fixture.py), and
// where its sentences go: the payloads, the Copilot's tools and the run context.
// The words themselves are pinned once, in tests/test_site_labels.py.

import { readFileSync } from 'node:fs';
import { describe, expect, it } from 'vitest';
import { structureFromRmc6f } from '../browserData';
import { buildCopilotTools } from '../copilotTools';
import { buildRunContext } from '../llm/context/runContext';
import { toolMessage } from '../llm/copilot/tools';
import { parseRmc6fAtoms, readRmc6fCellVectors } from '../rmc6f';
import { labelReport, labelWarnings, reportSentences } from '../siteLabels';
import { describeSymmetry } from '../symmetryModel';
import { handlePcaMessage } from '../workers/pcaKdeWorker';
import fixture from './fixtures/site_labels_fixture.json';

const textOf = (name) => (name === 'demo'
    ? readFileSync(new URL('../../public/demo/GTS_250K.rmc6f', import.meta.url), 'utf8')
    : fixture.files[name]);
const sentencesOf = (name) => fixture.cases.find((entry) => entry.name === name).sentences;
const structureOf = (name) => structureFromRmc6f({ text: textOf(name), path: 'run.rmc6f' }, 1000);
const engine = (name) => (kind, params) => handlePcaMessage({ kind, ...params }, async () => textOf(name));

describe('the label check, held to the Python engine', () => {
    it.each(fixture.cases)('$name', ({ name, report, sentences }) => {
        const { latticeVectors, supercell } = readRmc6fCellVectors(textOf(name), name);
        const { atoms } = parseRmc6fAtoms(textOf(name));
        const found = labelReport(atoms, latticeVectors, supercell);
        if (!report) {
            expect(found).toBeNull();
        } else {
            expect(found.limit).toBeCloseTo(report.limit, 12);
            expect(found.same).toEqual(report.same);
            expect(found.far).toEqual(report.far && { ...report.far, distance: expect.closeTo(report.far.distance, 12) });
        }
        expect(labelWarnings(atoms, latticeVectors, supercell)).toEqual(sentences);
    });

    it('rounds a tie and the step at 10 Å as Python does', () => {
        const shown = (distance) => /site 4, (.*?)\)/.exec(reportSentences({
            limit: 2, same: null, far: { count: 1, element: 'Ga', site: 4, distance }
        })[0])[1];
        expect([2.004, 9.994, 9.996, 10.64, 2.125].map(shown)).toEqual(['2.00 Å', '9.99 Å', '10.0 Å', '10.6 Å', '2.13 Å']);
    });
});

describe('the payloads warn about the labels their numbers use', () => {
    const payloads = async (name) => {
        const request = engine(name);
        const results = await Promise.all([
            request('sites'), request('orientation', { element: 'Ga' }),
            request('distortion', { centre: 'Se', ligand: 'Ga', rMin: 3.5, rMax: 5 })
        ]);
        return [structureOf(name), ...results].map((payload) => payload.labelWarnings);
    };

    it('none for clean labels, the same sentences everywhere for wrong ones', async () => {
        const grids = (name) => Promise.all([
            engine(name)('clusters', { element: 'Se', rMin: 3.5, rMax: 5 }), engine(name)('modulations')
        ]).then((results) => results.map((payload) => payload.labelWarnings));
        expect(await payloads('honest')).toEqual([[], [], [], []]);
        expect(await grids('honest')).toEqual([[], []]);
        const said = sentencesOf('wrong cell on one atom');
        expect(said).toHaveLength(2);
        expect(await payloads('wrong cell on one atom')).toEqual([said, said, said, said]);
        expect(await grids('wrong cell on one atom')).toEqual([said, said]);
    });

    it('a file with half its atoms or fewer labelled: only the average structure and the distortion read the labels', async () => {
        // The site table is then rebuilt from the positions, without any label.
        expect((await engine('a third labelled')('sites')).reconstructed).toBe(true);
        const said = sentencesOf('a third labelled');
        expect(await payloads('a third labelled')).toEqual([said, [], [], said]);
    });
});

describe('the Copilot', () => {
    const SITE_TOOLS = ['list_sites', 'analyze_displacement_directions'];
    const callsOf = (name, structure = structureOf(name)) => {
        const tools = buildCopilotTools({ request: engine(name), structure, elements: ['Ga', 'Se'] });
        const run = (tool, args) => tools.find((entry) => entry.name === tool).run(args, {});
        return {
            list_sites: () => run('list_sites', {}),
            analyze_displacement_directions: () => run('analyze_displacement_directions', { site_ref: 1 }),
            compute_bond_angles: () => run('compute_bond_angles', {
                end1: 'Ga', apex: 'Se', end2: 'Ga', r12_min: 3.5, r12_max: 5, window_confirmed: true
            }),
            polyhedral_distortion: () => run('polyhedral_distortion', { centre: 'Se', ligand: 'Ga', r_min: 3.5, r_max: 5, window_confirmed: true }),
            analyze_clusters: () => run('analyze_clusters', { element: 'Se', r_min: 3.5, r_max: 5 }),
            analyze_modulations: () => run('analyze_modulations', {}),
            detect_symmetry: () => run('detect_symmetry', { tolerance_A: 0.2 }),
            measure_symmetry_lowering: () => run('measure_symmetry_lowering', {})
        };
    };
    const saidBy = async (call, sentences) => (await call()).checks
        .filter(({ level, text }) => level === 'warn' && sentences.includes(text)).map(({ text }) => text);

    it('says the sentences with every result that rests on the labels, once each', async () => {
        const name = 'wrong cell on one atom';
        const calls = callsOf(name);
        for (const [tool, call] of Object.entries(calls)) {
            expect(await saidBy(call, sentencesOf(name)), tool)
                .toEqual(tool === 'compute_bond_angles' ? [] : sentencesOf(name));
        }
    });

    it('an engine\'s result has the warnings of the file it read, not of the loaded structure', async () => {
        // Live Data: the loaded structure can be an older read of the file.
        const wrong = 'wrong cell on one atom';
        const said = sentencesOf(wrong);
        for (const [read, loaded, expected] of [[wrong, 'honest', said], ['honest', wrong, []]]) {
            const calls = callsOf(read, structureOf(loaded));
            for (const tool of [...SITE_TOOLS, 'polyhedral_distortion', 'analyze_clusters', 'analyze_modulations']) {
                expect(await saidBy(calls[tool], said), `${tool}, ${read}`).toEqual(expected);
            }
            // The space group is found in the loaded structure itself.
            const ofStructure = expected.length ? [] : said;
            for (const tool of ['detect_symmetry', 'measure_symmetry_lowering']) {
                expect(await saidBy(calls[tool], said), `${tool}, ${loaded}`).toEqual(ofStructure);
            }
        }
    });

    it('takes no room from the data of a full result, whose rows are the same without the sentences', async () => {
        const said = sentencesOf('wrong cell on one atom');
        for (const [tool, call] of Object.entries(callsOf('wrong cell on one atom'))) {
            const { data, checks } = await call();
            const plain = checks.filter(({ text }) => !said.includes(text));
            const whole = toolMessage({ data, checks: plain }, { budget: 1e6 }).content.length;
            for (const budget of [whole, Math.round(0.8 * whole)]) {
                const sent = toolMessage({ data, checks }, { budget });
                expect(sent.data, tool).toEqual(toolMessage({ data, checks: plain }, { budget }).data);
                expect(JSON.parse(sent.content).checks, tool).toEqual(checks.map(({ level, text }) => ({ level, text })));
            }
        }
    });

    it('says none for a site table rebuilt from the positions, and still warns for the space group', async () => {
        const name = 'a third labelled';
        const calls = callsOf(name);
        for (const tool of SITE_TOOLS) expect(await saidBy(calls[tool], sentencesOf(name)), tool).toEqual([]);
        expect(await saidBy(calls.detect_symmetry, sentencesOf(name))).toEqual(sentencesOf(name));
    });

    it('says none with a space group that was not analysed', async () => {
        const name = 'wrong cell on one atom';
        const calls = callsOf(name, { ...structureOf(name), basis: [], basisOmitted: { sites: 5000, cap: 1000 } });
        const { checks } = await calls.detect_symmetry();
        expect(checks[0].text).toMatch(/^Not analysed: /);
        expect(await saidBy(calls.detect_symmetry, sentencesOf(name))).toEqual([]);
    });

    it('the run context has one more key, and only with a warning', async () => {
        const contextOf = async (name, { sites = true, symmetry = true } = {}) => {
            const structure = structureOf(name);
            return buildRunContext({
                structure,
                symmetry: symmetry ? describeSymmetry(structure, 0.2) : null,
                pcaSites: sites ? await engine(name)('sites') : null
            });
        };
        expect(await contextOf('honest')).not.toHaveProperty('label_warnings');
        const name = 'wrong cell on one atom';
        expect((await contextOf(name)).label_warnings).toEqual(sentencesOf(name));
        expect((await contextOf(name, { symmetry: false })).label_warnings).toEqual(sentencesOf(name));
        expect(await contextOf(name, { sites: false, symmetry: false })).not.toHaveProperty('label_warnings');
        // Half the atoms or fewer labelled: the site table uses no label, the symmetry block does.
        expect(await contextOf('a third labelled', { symmetry: false })).not.toHaveProperty('label_warnings');
        expect((await contextOf('a third labelled')).label_warnings).toEqual(sentencesOf('a third labelled'));
    });
});
