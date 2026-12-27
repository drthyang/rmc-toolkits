// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// The check of the atom labels in the browser (siteLabels.js) against the golden
// of rmc_toolkits/site_labels.py (tests/generate_site_labels_fixture.py), and
// where its sentences go: the payloads, the Copilot's tools and the run context.
// The words themselves are pinned once, in tests/test_site_labels.py.

import { readFileSync } from 'node:fs';
import { describe, expect, it } from 'vitest';
import { structureFromRmc6f } from '../browserData';
import { buildCopilotTools, summarizeOrientation, summarizePolyhedra } from '../copilotTools';
import { buildRunContext } from '../llm/context/runContext';
import { runCopilotTurn } from '../llm/copilot/agentLoop';
import { toolAsSent } from '../llm/copilot/method';
import { buildRunTools } from '../llm/copilot/runTools';
import { executeToolCall, toolMessage } from '../llm/copilot/tools';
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
// One Ga-Se partial g(r), its peak at the cell's Ga-Se distance.
const partials = () => {
    const x = Array.from({ length: 200 }, (_, index) => 0.05 * index);
    return [{
        plotKind: 'pdf_partials',
        plotData: { series: [{ label: 'Ga-Se', x, y: x.map((r) => Math.exp(-((r - 4.2) ** 2) / 0.02)) }] }
    }];
};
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
            request('distortion', { centre: 'Se', ligand: 'Ga', rMin: 3.5, rMax: 5 }),
            request('kde', { element: 'Ga', grid: 16 })
        ]);
        return [structureOf(name), ...results].map((payload) => payload.labelWarnings);
    };

    it('none for clean labels, the same sentences everywhere for wrong ones', async () => {
        const grids = (name) => Promise.all([
            engine(name)('clusters', { element: 'Se', rMin: 3.5, rMax: 5 }), engine(name)('modulations')
        ]).then((results) => results.map((payload) => payload.labelWarnings));
        expect(await payloads('honest')).toEqual([[], [], [], [], []]);
        expect(await grids('honest')).toEqual([[], []]);
        const said = sentencesOf('wrong cell on one atom');
        expect(said).toHaveLength(2);
        expect(await payloads('wrong cell on one atom')).toEqual([said, said, said, said, said]);
        expect(await grids('wrong cell on one atom')).toEqual([said, said]);
    });

    it('a file with half its atoms or fewer labelled: only the average structure and the distortion read the labels', async () => {
        // The site table is then rebuilt from the positions, without any label.
        expect((await engine('a third labelled')('sites')).reconstructed).toBe(true);
        const said = sentencesOf('a third labelled');
        expect(await payloads('a third labelled')).toEqual([said, [], [], said, []]);
    });
});

describe('the Copilot', () => {
    const SITE_TOOLS = ['list_sites', 'analyze_displacement_directions'];
    const callsOf = (name, structure = structureOf(name), request = engine(name)) => {
        const tools = [
            ...buildCopilotTools({ request, structure, elements: ['Ga', 'Se'] }),
            ...buildRunTools({ structure, plotFiles: partials() })
        ];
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
            measure_symmetry_lowering: () => run('measure_symmetry_lowering', {}),
            find_gr_peaks: () => run('find_gr_peaks', { pair: 'Ga-Se' })
        };
    };
    // The same calls on the same file, as if its labels had not been checked.
    const uncheckedCallsOf = (name) => callsOf(name, { ...structureOf(name), labelWarnings: [] }, async (...args) => {
        const payload = await engine(name)(...args);
        return { ...payload, labelWarnings: [] };
    });
    const asTool = (name, run) => ({ name, description: name, parameters: { type: 'object', properties: {} }, run });
    // A message as it would read without these sentences.
    const without = (said, content) => {
        const message = JSON.parse(content);
        const checks = message.checks?.filter(({ text }) => !said.includes(text));
        if (checks?.length) message.checks = checks;
        else delete message.checks;
        return JSON.stringify(message);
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

    it.each([
        'wrong cell on one atom', 'two sites swapped in one cell', 'two cells swapped, oblique', 'every cell 0 0 0', 'a third labelled'
    ])('every result is the one without the sentences, plus the sentences: %s', async (name) => {
        const said = sentencesOf(name);
        const unchecked = uncheckedCallsOf(name);
        let warned = 0;
        for (const [tool, call] of Object.entries(callsOf(name))) {
            for (const method of ['full', 'off']) {
                const [result, plain] = await Promise.all([call, unchecked[tool]]
                    .map((run) => executeToolCall(toolAsSent(asTool(tool, run), method), '{}', {})));
                const whole = toolMessage(plain, { budget: 1e6 }).content.length;
                for (const budget of [1e6, whole, Math.round(0.8 * whole)]) {
                    const [sent, bare] = [result, plain].map((each) => toolMessage(each, { budget, ref: 'r1' }));
                    expect(without(said, sent.content), `${tool}, ${method}, ${budget}`).toBe(bare.content);
                    expect(sent.content.length - (sent.unbudgeted ?? 0)).toBe(bare.content.length);
                }
                warned += result.checks.some(({ text }) => said.includes(text));
            }
        }
        expect(warned).toBeGreaterThan(5);
    });

    it('the mark of a check outside the budget never reaches the model, whatever its value', async () => {
        for (const unbudgeted of [true, false]) {
            const run = async () => ({ data: 1, checks: [{ level: 'warn', text: 'A.', unbudgeted }] });
            const checks = [{ level: 'warn', text: 'A.', unbudgeted }];
            const result = await executeToolCall({ name: 't', parameters: { type: 'object', properties: {} }, run }, '{}', {});
            for (const sent of [result, { data: 1, checks }]) {
                expect(JSON.parse(toolMessage(sent, { budget: 500 }).content).checks).toEqual([{ level: 'warn', text: 'A.' }]);
                // What the check adds to the message, for the turn's own budget.
                const { content, unbudgeted: added = 0 } = toolMessage(sent, { budget: 500 });
                expect(added).toBe(unbudgeted ? content.length - toolMessage({ data: 1 }, { budget: 500 }).content.length : 0);
            }
        }
    });

    it('a turn shortens the same earlier results with the sentences as without them', async () => {
        const name = 'wrong cell on one atom';
        const said = sentencesOf(name);
        const names = Object.keys(callsOf(name));
        const toolsOf = (withSentences) => Object.entries((withSentences ? callsOf : uncheckedCallsOf)(name))
            .map(([tool, run]) => asTool(tool, run));
        // One call a round, then the answer: every request's tool messages, and the shortenings told.
        const turn = async (withSentences, turnCharBudget) => {
            const requests = [];
            let round = 0;
            const model = (request) => {
                requests.push(request.messages.filter(({ role }) => role === 'tool').map(({ content }) => content));
                expect(JSON.stringify(request)).not.toContain('unbudgeted');
                const tool = names[round];
                round += 1;
                return (async function* reply() {
                    if (tool) yield { toolCall: { index: 0, id: `c${round}`, name: tool, arguments: '{}' } };
                    else yield { content: 'Done.' };
                    yield { finishReason: tool ? 'tool_calls' : 'stop' };
                }());
            };
            const told = [];
            for await (const event of runCopilotTurn({
                model, messages: [{ role: 'system', content: 'S' }, { role: 'user', content: 'Q' }],
                tools: toolsOf(withSentences), limits: { maxRounds: 20, turnCharBudget }
            })) if (event.type === 'compacted') told.push(event.count);
            return { requests, told };
        };
        const whole = (await turn(false, 1e6)).requests.at(-1).join('').length;
        const shortened = [];
        for (const budget of [whole, whole - 1, Math.round(0.8 * whole), Math.round(0.6 * whole), 1000]) {
            const [plain, warned] = [await turn(false, budget), await turn(true, budget)];
            expect(plain.requests).toHaveLength(names.length + 1);
            expect(warned.told, budget).toEqual(plain.told);
            expect(warned.requests.map((list) => list.map((content) => without(said, content)))).toEqual(plain.requests);
            // A shortened result keeps its sentences.
            expect(warned.requests.at(-1).filter((content) => said.every((text) => content.includes(JSON.stringify(text)))))
                .toHaveLength(names.length - 1);
            shortened.push(plain.requests.at(-1).filter((content) => JSON.parse(content).compacted).length);
        }
        expect(shortened[0]).toBe(0);
        expect(new Set(shortened).size).toBeGreaterThan(3);
    });

    it('a result made of two reads has the warnings of both, each once', async () => {
        const [clean, wrong, swapped] = await Promise.all(['honest', 'wrong cell on one atom', 'two sites swapped in one cell']
            .map((name) => engine(name)('orientation', { element: 'Ga' })));
        const said = (payload, neighbour) => summarizeOrientation(payload, null, { neighbour }).checks
            .map(({ text }) => text).filter((text) => [...wrong.labelWarnings, ...swapped.labelWarnings].includes(text));
        expect(said(clean, wrong)).toEqual(wrong.labelWarnings);
        expect(said(wrong, wrong)).toEqual(wrong.labelWarnings);
        expect(said(wrong, swapped)).toEqual([...wrong.labelWarnings, ...swapped.labelWarnings]);
        expect(said(clean, clean)).toEqual([]);
    });

    it('a refused window, whose result holds counts of the positions alone, has none', async () => {
        const name = 'wrong cell on one atom';
        const payload = await engine(name)('distortion', { centre: 'Se', ligand: 'Ga', rMin: 3.5, rMax: 5 });
        const shell = { cn: 2, cnMargin: { cut: true }, shell: { cn: 8, window: [3.5, 5.5] } };
        const said = (windowConfirmed) => {
            const { data, checks } = summarizePolyhedra(payload, { windowConfirmed, shell });
            return [Boolean(data.refused), checks.map(({ text }) => text).filter((text) => sentencesOf(name).includes(text))];
        };
        expect(said(false)).toEqual([true, []]);
        expect(said(true)).toEqual([false, sentencesOf(name)]);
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

    it('the run context lists the warnings of every block in it, each once', async () => {
        const wrong = 'wrong cell on one atom';
        const swapped = 'two sites swapped in one cell';
        const contextOf = async (loaded, read, { symmetry = true, plotFiles = [] } = {}) => {
            const structure = structureOf(loaded);
            return buildRunContext({
                structure, plotFiles,
                symmetry: symmetry ? describeSymmetry(structure, 0.2) : null,
                pcaSites: read && await engine(read)('sites')
            });
        };
        // The loaded structure and the site table can be two reads of the file.
        expect((await contextOf('honest', wrong)).label_warnings).toEqual(sentencesOf(wrong));
        expect((await contextOf(wrong, 'honest')).label_warnings).toEqual(sentencesOf(wrong));
        expect((await contextOf(wrong, wrong)).label_warnings).toEqual(sentencesOf(wrong));
        expect((await contextOf(wrong, swapped)).label_warnings)
            .toEqual([...new Set([...sentencesOf(wrong), ...sentencesOf(swapped)])]);
        // avg_structure_d_A is a distance between the average sites.
        const pairsOnly = await contextOf(wrong, null, { symmetry: false, plotFiles: partials() });
        expect(pairsOnly.pair_correlations[0]).toHaveProperty('avg_structure_d_A');
        expect(pairsOnly.label_warnings).toEqual(sentencesOf(wrong));
        const measured = buildRunContext({ structure: { ...structureOf(wrong), basis: [] }, plotFiles: partials() });
        expect(measured.pair_correlations[0]).not.toHaveProperty('avg_structure_d_A');
        expect(measured).not.toHaveProperty('label_warnings');
    });

    it('the run context warns beside the noise floor of a space group that was not analysed', () => {
        // 27 copper sites on a 3x3x3 grid, and one atom more that carries site 1's label.
        const place = (index) => [Math.floor(index / 9), Math.floor(index / 3) % 3, index % 3].map((step) => step / 3);
        const atoms = [...Array.from({ length: 27 }, (_, index) => [place(index), index + 1]), [[0.01, 0, 0], 1]];
        const structure = structureFromRmc6f({
            path: 'run.rmc6f',
            text: ['(Version 6f format configuration file)', `Number of atoms: ${atoms.length}`, 'Supercell dimensions: 1 1 1',
                'Lattice vectors (Ang):', '12 0 0', '0 12 0', '0 0 12', 'Atoms:',
                ...atoms.map(([xyz, site], row) => `${row + 1} Cu [1] ${xyz.map((value) => value.toFixed(9)).join(' ')} ${site} 0 0 0`), ''].join('\n')
        }, 100);
        const symmetry = describeSymmetry(structure, 0.2);
        expect(symmetry.skipped).toBe(true);
        expect(structure.labelWarnings).toHaveLength(1);
        const context = buildRunContext({ structure, symmetry });
        expect(context.symmetry).toHaveProperty('noise_floor_A');
        expect(context.label_warnings).toEqual(structure.labelWarnings);
        // Without the average sites the block has no number that rests on them.
        const bare = buildRunContext({ structure: { ...structure, basis: [] }, symmetry });
        expect(bare.symmetry).not.toHaveProperty('noise_floor_A');
        expect(bare).not.toHaveProperty('label_warnings');
    });
});
