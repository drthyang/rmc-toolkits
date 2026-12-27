// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// The AI Copilot's analysis tools on the COMMITTED demo run (public/demo,
// GaTa4Se8 250 K), through the real engines: the PCA worker's message handler
// (sites / orientation / triplets) and the symmetry finder. What is pinned is
// what the model is told — the summary fields and the deterministic checks.

import { readFileSync } from 'node:fs';
import { beforeAll, describe, expect, it } from 'vitest';
import { plotDataFromText, structureFromRmc6f } from '../browserData';
import { handlePcaMessage, inProcessEngine } from '../workers/pcaKdeWorker';
import { displacementModulations } from '../workers/modulations';
import { siteDisplacementsFromRmc6f } from '../workers/pcaKde';
import modulationsFixture from './fixtures/modulations_fixture.json';
import clustersFixture from './fixtures/clusters_fixture.json';
import distortionFixture from './fixtures/distortion_fixture.json';
import { CLUSTER_BECAUSE, clusterDistortion } from '../workers/clusters';
import { MODULATION_BECAUSE, SIGMA_MAX } from '../workers/modulations';
import { coordinationSummaryOf } from '../workers/triplets';
import { detectMethod, detectDescription } from '../siteFillingText';
import { checkText, toolDescription } from '../llm/copilot/method';
import { buildClarifier } from '../llm/copilot/clarify';
import { executeToolCall, toolMessage, toolResult } from '../llm/copilot/tools';
import { createVerification } from '../llm/copilot/verification';
import { MODAL_COORDINATION_SHARE, shellCatalogue } from '../llm/context/shells';
import { buildCase, buildConfiguration, DEV_CASES } from '../../validation/cases';
import { loadRun } from '../../validation/runFolder';
import { naturalTriplets } from '../../validation/shellCuts';
import { loadDemoAssistantRun } from './modelVisible/helpers';
import {
    CLUSTER_RESULT_BUDGET,
    CLUSTER_SENTENCES,
    MODULATION_RESULT_BUDGET,
    MODULATION_SENTENCES,
    buildCopilotTools,
    cartesianToUvw,
    clusterMethod,
    isCorrelatedMotion,
    isDiffuseOrder,
    summarizeBondAngles,
    summarizePolyhedra,
    tenDegreeBins,
    summarizeClusters,
    summarizeModulations,
    summarizeSymmetryLowering,
    summarizeOrientation,
    summarizeSites,
    summarizeSymmetry
} from '../copilotTools';

const demoFile = (name) => readFileSync(new URL(`../../public/demo/${name}`, import.meta.url), 'utf8');
const RMC6F = demoFile('GTS_250K.rmc6f');
const structure = structureFromRmc6f({ path: 'Demo/GTS_250K.rmc6f', text: RMC6F });
const request = inProcessEngine(RMC6F);
const elements = Object.keys(structure.elementCounts).sort();
// The demo's partials, as the Dashboard reads them: with the structure, the
// run's shell catalogue, which compute_bond_angles judges its windows against.
const PARTIALS = 'GTS_250K_PDFpartials.csv';
const plotFiles = [{ name: PARTIALS, plotKind: 'pdf_partials', plotData: plotDataFromText({ name: PARTIALS, plotKind: 'pdf_partials', text: demoFile(PARTIALS) }) }];
const tools = Object.fromEntries(
    buildCopilotTools({ request, structure, elements, plotFiles }).map((tool) => [tool.name, tool])
);
// Without the partials there is no shell to compare a window with: the
// counts decide, as they did for every window before 2026-10-19.
const toolsWithoutPartials = Object.fromEntries(
    buildCopilotTools({ request, structure, elements }).map((tool) => [tool.name, tool])
);


// facts.modulation without the long-wave check's two keys, which are checked
// here: the engine's bound and long waves only (every |q_i| within it); and
// without the diffuse verdicts (the local-order interview, 2026-10-24),
// checked to be passing ones with their phase, and pinned where they matter.
const withoutLongWaves = (modulation) => {
    const { long_wave_q: bound, long_waves: waves, diffuse, ...rest } = modulation;
    expect(bound).toBe(0.25);
    waves.forEach(({ q }) => expect(q.every((value) => Math.abs(value) <= bound)).toBe(true));
    diffuse.forEach((item) => {
        expect(['antiphase', 'in_phase']).toContain(item.phase);
        expect(item.sigma).toBeGreaterThanOrEqual(3);
        expect(Math.abs(item.correlation)).toBeGreaterThanOrEqual(0.1);
    });
    return rest;
};
describe('Copilot tools on the demo run', () => {
    it('offers the engine tools with the run\'s elements', () => {
        expect(Object.keys(tools)).toEqual([
            'list_sites', 'analyze_displacement_directions', 'compute_bond_angles', 'polyhedral_distortion', 'analyze_clusters',
            'analyze_modulations', 'detect_symmetry', 'measure_symmetry_lowering'
        ]);
        expect(tools.compute_bond_angles.parameters.properties.apex.enum).toEqual(['Ga', 'Se', 'Ta']);
        expect(tools.analyze_displacement_directions.parameters.properties.element.enum).toEqual(['Ga', 'Se', 'Ta', 'all']);
    });

    it('offers no engine tools without a reachable engine, and no symmetry tool without a basis', () => {
        expect(buildCopilotTools({ request: null, structure: { latticeVectors: structure.latticeVectors } })).toEqual([]);
        expect(buildCopilotTools({ request: null, structure }).map((tool) => tool.name)).toEqual(['detect_symmetry', 'measure_symmetry_lowering']);
    });

    it('list_sites: every site, ranked by |kurtosis|, and an ok check', async () => {
        const { data, checks } = await tools.list_sites.run({});
        const sites = await request('sites', {});
        expect(data.n_sites).toBe(sites.sites.length);
        expect(data.total_atoms).toBe(structure.totalAtoms);
        const first = sites.sites[0];
        expect(data.sites.find((row) => row.ref === first.referenceNumber)).toEqual(expect.objectContaining({
            site: first.element,
            count: first.count
        }));
        // Most remarkable first, so trimming to the budget drops the dullest
        // sites: split sites first (the demo has none), then by |kurtosis|.
        expect(data.sites.filter((row) => row.delta_A != null)).toEqual([]);
        const magnitudes = data.sites.map((row) => Math.abs(row.kurtosis));
        expect(magnitudes).toEqual([...magnitudes].sort((a, b) => b - a));
        expect(data.largest_abs_kurtosis_refs[0]).toBe(data.sites[0].ref);
        expect(checks).toEqual([{ level: 'ok', text: `${data.n_sites} sites, ${structure.totalAtoms} atoms.` }]);
    });

    it('list_sites: filters by element, and fails clearly for an absent one', async () => {
        const { data } = await tools.list_sites.run({ element: 'Ga' });
        expect(data.element).toBe('Ga');
        expect(data.sites.length).toBeGreaterThan(0);
        expect(data.sites.every((row) => row.site === 'Ga')).toBe(true);
        const none = summarizeSites({ sites: [{ referenceNumber: 1, element: 'Se', count: 4 }] }, { element: 'Nb' });
        expect(none.checks).toEqual([{ level: 'fail', text: 'No site holds Nb.' }]);
    });

    it('analyze_displacement_directions: one site, with crystal directions and calibrated checks', async () => {
        const { data, checks } = await tools.analyze_displacement_directions.run({ site_ref: 1 });
        expect(data.site).toBe(1);
        expect(data.used_points).toBeGreaterThan(0);
        expect(data.peak.direction_uvw).toHaveLength(3);
        expect(Math.max(...data.peak.direction_uvw.map(Math.abs))).toBe(1);
        expect(data.peak.angles_to_abc_deg).toHaveLength(3);
        expect(data.orientation_tensor.principal_axis_uvw).toHaveLength(3);
        // Exactly one verdict on the peak, calibrated against 3σ.
        const peakChecks = checks.filter((check) => /peak/i.test(check.text));
        expect(peakChecks).toHaveLength(1);
        expect(peakChecks[0].level).toBe(data.peak.significance_sigma >= 3 ? 'ok' : 'note');
    });

    it('analyze_displacement_directions: pools an element, and needs a site or an element', async () => {
        const { data } = await tools.analyze_displacement_directions.run({ element: 'Ta', frequency: 4 });
        expect(data).toMatchObject({ site: null, element: 'Ta', frequency: 4, cells: 162 });
        expect(data.used_points).toBe(structure.elementCounts.Ta);
        await expect(tools.analyze_displacement_directions.run({})).rejects.toThrow('give site_ref');
    });

    it('analyze_displacement_directions: a pooled map says its sites\' frames may cancel; one site does not', async () => {
        const pooled = await tools.analyze_displacement_directions.run({ element: 'Ta', frequency: 4 });
        const note = pooled.checks.find((check) => /^Pooled over/.test(check.text));
        expect(note.text).toMatch(/^Pooled over 16 sites\./);
        expect(note.text).toMatch(/analyze_clusters/);
        const single = await tools.analyze_displacement_directions.run({ site_ref: 1, frequency: 4 });
        expect(single.checks.some((check) => /^Pooled over/.test(check.text))).toBe(false);
    });

    it('compute_bond_angles: the Ta4 cluster gives 60° Ta–Ta–Ta angles', async () => {
        const { data, checks } = await tools.compute_bond_angles.run({
            end1: 'Ta', apex: 'Ta', end2: 'Ta', r12_min: 2.7, r12_max: 3.3
        });
        expect(data.triplet).toBe('Ta–Ta–Ta (Ta central)');
        expect(data.angle_count).toBeGreaterThan(0);
        // Most Ta atoms have their three cluster neighbours in the window (a
        // few lose one to thermal spread at 250 K): angles of ~60°.
        const counts = data.coordination.counts;
        expect(counts.indexOf(Math.max(...counts))).toBe(3);
        expect(data.coordination.mean).toBeGreaterThan(2.5);
        expect(data.modes[0].angle_deg).toBeGreaterThan(55);
        expect(data.modes[0].angle_deg).toBeLessThan(65);
        expect(data.histogram_10deg.reduce((sum, value) => sum + value, 0)).toBeCloseTo(1, 1);
        expect(checks.at(-1).level).toBe('ok');
        // The bond spread is measured, from the engine's length histogram.
        expect(data.bond_ab.sd_A).toBeGreaterThan(0.05);
        expect(data.bond_ab.sd_A).toBeLessThan(0.2);
    });

    it('analyze_clusters: the demo\'s Ta4 tetrahedra against independent atoms', async () => {
        const { data, checks } = await tools.analyze_clusters.run({ element: 'Ta', r_min: 2.65, r_max: 3.33 });
        expect(data.clusters).toMatchObject({ members: 4, edges: 6, count: 4000, templates: 4 });
        expect(data.local.ladder_A.obs).toHaveLength(6);
        expect(data.local.tetrahedral_modes.t2_trigonality.obs).toBeGreaterThan(1 / 3);
        // The RMC clusters are more rigid than independent atoms make them.
        expect(data.local.ladder_width_A.change).toBeLessThan(-0.1);
        expect(checks.find((check) => /LESS distorted/.test(check.text)).level).toBe('ok');
        expect(checks.some((check) => /compressed along <111>/.test(check.text))).toBe(true);
        // Fits, with its checks and ref, the result budget the tool asks for:
        // cut to text, its numbers could not be quoted by reference (THY-18).
        expect(JSON.stringify(data).length).toBeLessThan(3000);
        expect(JSON.stringify({ ref: 'r1', checks, data }).length).toBeLessThan(tools.analyze_clusters.resultBudget);
        expect(tools.analyze_clusters.label({ element: 'Ta', r_min: 2.65, r_max: 3.33 })).toBe('Clusters Ta · 2.65–3.33 Å');
        await expect(tools.analyze_clusters.run({ element: 'Ta', r_min: 3.3, r_max: 2.6 })).rejects.toThrow('r_min must be below r_max');
    }, 120000);

    it('compute_bond_angles: a window that cuts the TaSe6 shell is refused; the whole shell is read against an octahedron', async () => {
        // gemma4:26b on Ollama picked 2.3–2.7 Å, read coordination 3.75 as
        // "incomplete octahedra", and called the answer achieved. The shell
        // has two Ta–Se peaks (2.52 and 2.74 Å): the window cuts the second.
        const cut = await tools.compute_bond_angles.run({ end1: 'Se', apex: 'Ta', end2: 'Se', r12_min: 2.3, r12_max: 2.7 });
        expect(cut.data.coordination.mean).toBeLessThan(4);
        expect(cut.checks).toHaveLength(1);
        expect(cut.checks[0].level).toBe('fail');
        // The CN shortfall against the whole shell, by path (the one cut rule).
        expect(cut.checks[0].text).toMatch(/^Refused: The window cuts the first Ta–Se shell: it holds 3\.75 Se per Ta \(shell_ab\.cn_in_window\) of the shell's 6 \(shell_ab\.cn, in shell_ab\.window_A\), fewer by at least max\(0\.5, 15 % of the shell's CN\)\. Use the whole shell/);
        expect(cut.data.shell_ab).toEqual({
            note: 'the first Ta–Se shell (find_gr_peaks); cn, cn_in_window: Se per Ta',
            window_A: [2.21, 3.23], cn: 6, cn_in_window: 3.75, holds: 'part'
        });
        // The counts stay as information: 47 % share the modal 3.
        expect(cut.data.coordination).toMatchObject({ modal: 3, modal_share: 0.47, unbonded_share: 0 });
        // The cut is shown; its angles are not given to quote.
        expect(cut.data.refused).toMatch(/cuts the coordination shell/);
        for (const key of ['modes', 'mean_deg', 'sd_deg', 'histogram_10deg', 'histogram_10deg_sin_corrected', 'polyhedron']) {
            expect(cut.data).not.toHaveProperty(key);
        }
        // The user may still want that window: confirmed, it is kept with a warning.
        const chosen = await tools.compute_bond_angles.run({ end1: 'Se', apex: 'Ta', end2: 'Se', r12_min: 2.3, r12_max: 2.7, window_confirmed: true });
        expect(chosen.checks[0].level).toBe('warn');
        expect(chosen.checks[0].text).toMatch(/Kept: the user chose this window/);
        expect(chosen.data.modes.length).toBeGreaterThan(0);

        const whole = await tools.compute_bond_angles.run({ end1: 'Se', apex: 'Ta', end2: 'Se', r12_min: 2.33, r12_max: 2.97 });
        expect(whole.data.coordination.counts.indexOf(Math.max(...whole.data.coordination.counts))).toBe(6);
        expect(whole.checks.map((check) => check.level)).toEqual(['ok', 'note']);
        // Read against an ideal octahedron: about a fifth of the angles are trans.
        const { cis_below_135_deg: cis, trans_above_135_deg: trans } = whole.data.polyhedron;
        expect(whole.data.polyhedron.ideal).toMatch(/octahedron/);
        expect(trans.share).toBeGreaterThan(0.15);
        expect(trans.share).toBeLessThan(0.25);
        expect(trans.mean_deg).toBeGreaterThan(150);
        expect(cis.mean_deg).toBeGreaterThan(85);
        expect(cis.mean_deg).toBeLessThan(100);
        expect(whole.checks[1].text).toMatch(/^Raw counts deplete angles near 180° \(as sin θ\)/);
        // Corrected for geometry the trans region stands out: the raw counts hide it.
        const corrected = whole.data.histogram_10deg_sin_corrected;
        expect(corrected).toHaveLength(18);
        expect(Math.max(...corrected.slice(15))).toBeGreaterThan(Math.max(...whole.data.histogram_10deg.slice(15)) * 3);
    });

    it('compute_bond_angles without the run\'s partials: no shell to compare, so the counts decide, as before (the fallback)', async () => {
        const cut = await toolsWithoutPartials.compute_bond_angles.run({ end1: 'Se', apex: 'Ta', end2: 'Se', r12_min: 2.3, r12_max: 2.7 });
        expect(cut.checks.map((check) => check.level)).toEqual(['fail']);
        expect(cut.checks[0].text).toMatch(/^Refused: Only 47 % of the Ta atoms have the most common count \(3 Se–Ta bonds\); the counts spread from 1 to 6\. The window cuts through a coordination shell\. Use the whole shell/);
        expect(cut.data).not.toHaveProperty('shell_ab');
        expect(cut.facts.coordination.whole_shell).toBe(false);
        // A window whose counts agree runs, and its count stands for the whole shell.
        const whole = await toolsWithoutPartials.compute_bond_angles.run({ end1: 'Se', apex: 'Ta', end2: 'Se', r12_min: 2.21, r12_max: 3.23 });
        expect(whole.checks[0].level).toBe('ok');
        expect(whole.facts.coordination.whole_shell).toBe(true);
    });

    it('compute_bond_angles: an empty window fails with advice, and bad windows are refused', async () => {
        const { data, checks } = await tools.compute_bond_angles.run({
            end1: 'Ta', apex: 'Ta', end2: 'Ta', r12_min: 0.1, r12_max: 0.5
        });
        expect(data.angle_count).toBe(0);
        expect(checks).toHaveLength(1);
        expect(checks[0].level).toBe('fail');
        expect(checks[0].text).toMatch(/Widen the window/);
        await expect(tools.compute_bond_angles.run({ end1: 'Ta', apex: 'Ta', end2: 'Ta', r12_min: 3, r12_max: 2 }))
            .rejects.toThrow('r12_min must be below r12_max');
        await expect(tools.compute_bond_angles.run({ end1: 'Ta', apex: 'Ta', end2: 'Ta', r12_min: 2, r12_max: 3, r23_min: 2 }))
            .rejects.toThrow('together');
    });

    it('analyze_modulations: no cell doubling in the demo, and its box-scale waves noted', async () => {
        const { data, checks } = await tools.analyze_modulations.run({});
        expect(data.supercell).toEqual([10, 10, 10]);
        expect(data.elements.map((entry) => entry.element)).toEqual(['Ga', 'Se', 'Ta']);
        expect(data.elements[0].zone_boundary).toHaveLength(7);
        expect(checks[0].level).toBe('ok');
        expect(checks[0].text).toMatch(/^No order that doubles the cell/);
        expect(checks.some((check) => /long-wavelength wave/.test(check.text))).toBe(true);
        expect(JSON.stringify(data).length).toBeLessThan(3000);
        const one = await tools.analyze_modulations.run({ element: 'Ta' });
        expect(one.data.elements.map((entry) => entry.element)).toEqual(['Ta']);
    });

    it('tells the Bond Geometry and Displacement Directions pages what to load', () => {
        expect(tools.compute_bond_angles.pageParams({ end1: 'Se', apex: 'Ta', end2: 'Se', r12_min: 2.4, r12_max: 2.9 })).toEqual({
            end1: 'Se', apex: 'Ta', end2: 'Se', r12Min: 2.4, r12Max: 2.9, r23Min: null, r23Max: null, binWidth: 1
        });
        expect(tools.analyze_displacement_directions.pageParams({ site_ref: 23 })).toEqual({ referenceNumber: 23, frequency: 'auto' });
        expect(tools.analyze_displacement_directions.pageParams({ site_ref: 2, frequency: 8 })).toEqual({ referenceNumber: 2, frequency: 8 });
        // The page cannot pool an element: it is only opened.
        expect(tools.analyze_displacement_directions.pageParams({ element: 'Ta' })).toBeNull();
        expect(tools.list_sites.pageParams).toBeUndefined();
    });

    it('detect_symmetry: F-43m at the card default, as the Detected SG card reports', async () => {
        const { data, checks } = await tools.detect_symmetry.run({ tolerance_A: 0.2 });
        expect(data).toMatchObject({ tolerance_A: 0.2, space_group: 'F-43m', number: 216 });
        expect(data.orbits.map((orbit) => orbit.wyckoff)).toContain('4c');
        expect(checks).toEqual([
            { level: 'ok', text: 'F-43m (No. 216) holds at 0.2 Å.' },
            {
                level: 'note',
                text: 'Point group -43m: cubic; no inversion centre; achiral (not a Sohncke group); non-polar. '
                    + 'Take inversion, chirality and polarity from this, not from memory.',
                // The advice arm C's method 'off' leaves out (llm copilot/method.js).
                method: [' Take inversion, chirality and polarity from this, not from memory.']
            }
        ]);
        expect(data.point_group_facts).toBe('-43m: cubic; no inversion centre; achiral (not a Sohncke group); non-polar');
    });

    it('detect_symmetry: below the noise floor, P-42₁m — achiral and without inversion, like F-43m', async () => {
        const result = await tools.detect_symmetry.run({ tolerance_A: 0.02 });
        expect(result.data).toMatchObject({ space_group: 'P-42_1m', point_group: '-42m' });
        // With its operations in the cell and its tolerance, for the group–subgroup check (2026-10-24).
        expect(result.facts).toEqual({
            groups: [{
                symbol: 'P-42_1m', point_group: '-42m', centrosymmetric: false, sohncke: false, polar: false, crystal_system: 'tetragonal', n_ops: 8, tolerance_A: 0.02
            }]
        });
    });
});

describe('compute_bond_angles: one cut rule with the Workbench, the CN margin (approved by the user, 2026-10-19)', () => {
    // The tools as the run module builds them (copilotRun.js: the run's plot
    // files and run settings beside the structure, so the tool reads the shell
    // catalogue the Workbench reads), on the Demo and two dev cases
    // (validation/runFolder.js, as the harness builds a run).
    const runs = {};
    const bondAngles = (id) => runs[id].tools.find((tool) => tool.name === 'compute_bond_angles');
    const catalogueOf = (id) => shellCatalogue(runs[id].props);
    const refused = (result) => typeof result.data.refused === 'string' && !('mean_deg' in result.data);
    const triplet = (apex, end, [lo, hi], extra = {}) => ({ end1: end, apex, end2: end, r12_min: lo, r12_max: hi, ...extra });
    const angles = (id, apex, end, window, extra) => bondAngles(id).run(triplet(apex, end, window, extra));

    beforeAll(async () => {
        runs.demo = (await loadDemoAssistantRun()).copilot;
        for (const id of ['dev-offcentre', 'dev-jahn-teller']) {
            runs[id] = await loadRun(buildCase(DEV_CASES.find((item) => item.id === id)), { ladder: false });
        }
    }, 120000);

    it('a whole shell is never refused: dev-offcentre\'s Nb–Nb (CN 5.46), though only 52 % of the Nb share its modal count', async () => {
        const shell = catalogueOf('dev-offcentre').shell('Nb', 'Nb');
        // It runs into the next shell, so the counts spread: the old rule refused it.
        expect(shell.separated).toBe(false);
        const result = await angles('dev-offcentre', 'Nb', 'Nb', shell.window);
        expect(refused(result)).toBe(false);
        expect(result.checks.map((check) => check.level)).toEqual(['ok']);
        expect(result.data.coordination).toMatchObject({ modal: 5, modal_share: 0.52 });
        expect(result.data.coordination.modal_share).toBeLessThan(MODAL_COORDINATION_SHARE);
        expect(result.data.shell_ab).toMatchObject({ window_A: shell.window, cn: 5.46, cn_in_window: 5.46, holds: 'whole' });
        expect(result.facts.coordination).toMatchObject({ whole_shell: true, confirmed: false });
    });

    it('a sub-shell first peak is refused unless the user chose it: dev-jahn-teller\'s four short Cu–F (4 of 6), 92 % of the Cu with exactly four', async () => {
        const shell = catalogueOf('dev-jahn-teller').shell('Cu', 'F');
        expect(shell.joined).toBe(true);
        const cut = await angles('dev-jahn-teller', 'Cu', 'F', shell.firstPeak.window);
        expect(refused(cut)).toBe(true);
        expect(cut.checks.map((check) => check.level)).toEqual(['fail']);
        expect(cut.checks[0].text).toMatch(/^Refused: The window cuts the first Cu–F shell: it holds 3\.98 F per Cu \(shell_ab\.cn_in_window\) of the shell's 6 \(shell_ab\.cn, in shell_ab\.window_A\)/);
        // Uniform counts: the old rule ran it.
        expect(cut.data.coordination).toMatchObject({ modal: 4, modal_share: 0.92, unbonded_share: 0 });
        expect(cut.data.shell_ab).toMatchObject({ cn: 6, cn_in_window: 3.98, holds: 'part' });
        expect(cut.facts.coordination.whole_shell).toBe(false);
        const chosen = await angles('dev-jahn-teller', 'Cu', 'F', shell.firstPeak.window, { window_confirmed: true });
        expect(refused(chosen)).toBe(false);
        expect(chosen.checks[0]).toMatchObject({ level: 'warn' });
        expect(chosen.checks[0].text).toMatch(/fewer by at least max\(0\.5, 15 % of the shell's CN\)\. Kept: the user chose this window/);
        expect(chosen.data.modes.length).toBeGreaterThan(0);
        expect(chosen.data).not.toHaveProperty('polyhedron');
        expect(chosen.facts.coordination).toMatchObject({ whole_shell: false, confirmed: true });
    });

    it('the Demo\'s Ta–Se first peak (3.25 of 6) is refused unless confirmed, the shortfall named by path', async () => {
        const shell = catalogueOf('demo').shell('Ta', 'Se');
        expect(shell.firstPeak.window).toEqual([2.21, 2.65]);
        const cut = await angles('demo', 'Ta', 'Se', shell.firstPeak.window);
        expect(refused(cut)).toBe(true);
        expect(cut.checks[0].text).toMatch(/^Refused: The window cuts the first Ta–Se shell: it holds 3\.25 Se per Ta \(shell_ab\.cn_in_window\) of the shell's 6 \(shell_ab\.cn, in shell_ab\.window_A\)/);
        expect(cut.data.coordination).toMatchObject({ modal: 3, modal_share: 0.72 });
        const chosen = await angles('demo', 'Ta', 'Se', shell.firstPeak.window, { window_confirmed: true });
        expect(refused(chosen)).toBe(false);
        expect(chosen.checks[0].level).toBe('warn');
    });

    it('a window inside the margin runs: the top 0.2 Å early, its CN within 15 % of the shell\'s, however its counts spread', async () => {
        for (const [id, apex, end, cn, shellCn, modalShare] of [['demo', 'Ga', 'Ga', 11.2, 11.9, 0.52], ['dev-jahn-teller', 'K', 'Cu', 6.87, 8, 0.38]]) {
            const shell = catalogueOf(id).shell(apex, end);
            expect(shell.cut.earlier.changesCn, `${id} ${apex}–${end}`).toBe(false);
            const result = await angles(id, apex, end, shell.cut.earlier.window);
            expect(refused(result), `${id} ${apex}–${end}`).toBe(false);
            expect(result.checks.map((check) => check.level)).toEqual(['ok']);
            expect(result.data.shell_ab).toMatchObject({ cn: shellCn, cn_in_window: cn, holds: 'part' });
            expect(result.data.coordination.modal_share).toBe(modalShare);
            expect(result.facts.coordination.whole_shell).toBe(true);
        }
    });

    it('a window apart from the shell is refused on its counts, as before: the module reads first shells only', async () => {
        // A later Ta–Se shell: its counts spread (43 % with the modal 4).
        const later = await angles('demo', 'Ta', 'Se', [3.5, 4.5]);
        expect(refused(later)).toBe(true);
        expect(later.data.shell_ab).toMatchObject({ window_A: [2.21, 3.23], holds: 'apart' });
        expect(later.checks[0].text).toMatch(/^Refused: Only 43 % of the Ta atoms have the most common count \(4 Se–Ta bonds\)/);
        expect(later.facts.coordination.whole_shell).toBe(false);
        // The gap after the GaSe4 shell: 99 % of the Ga have no Se there.
        const gap = await angles('demo', 'Ga', 'Se', [2.9, 3.6]);
        expect(refused(gap)).toBe(true);
        expect(gap.data.shell_ab.holds).toBe('apart');
        expect(gap.checks[0].text).toMatch(/^Refused: 99 % of the Ga atoms have no Se–Ga bond in the window: it misses most of the shell\./);
        // Confirmed by the user, it runs, never counted as the first shell.
        const chosen = await angles('demo', 'Ta', 'Se', [3.5, 4.5], { window_confirmed: true });
        expect(refused(chosen)).toBe(false);
        expect(chosen.facts.coordination.whole_shell).toBe(false);
    });

    it('the Workbench asks exactly where the tool refuses: every natural window of the Demo, and its historical Ta–Se windows', async () => {
        const run = runs.demo;
        const tool = bondAngles('demo');
        const clarifier = buildClarifier(run.props);
        const catalogue = catalogueOf('demo');
        const windows = naturalTriplets(catalogue, run.props.structure.elementCounts).flatMap(({ apex, end, shell }) => [
            shell.window, ...(shell.firstPeak ? [shell.firstPeak.window] : []), shell.cut.earlier.window, shell.cut.later.window
        ].filter(([lo, hi]) => hi > lo).map((window) => [apex, end, window]));
        windows.push(['Ta', 'Se', [2.3, 2.7]], ['Ta', 'Se', [2.33, 2.71]], ['Ta', 'Se', [2.33, 2.96]]);
        const verdicts = [];
        for (const [apex, end, window] of windows) {
            const args = triplet(apex, end, window);
            const asks = clarifier.beforeCall(tool, args, { questionText: '' })?.kind === 'cut';
            verdicts.push({ window: `${end}–${apex}–${end} ${window.join('–')}`, asks, refuses: refused(await tool.run(args)) });
        }
        expect(verdicts.filter((verdict) => verdict.asks !== verdict.refuses)).toEqual([]);
        // Cut: the Ta–Se and Se–Se first peaks, the spot check's and the old first-peak window.
        expect(verdicts.filter((verdict) => verdict.refuses).map((verdict) => verdict.window)).toEqual([
            'Se–Ta–Se 2.21–2.65', 'Se–Se–Se 3.02–3.5', 'Se–Ta–Se 2.3–2.7', 'Se–Ta–Se 2.33–2.71'
        ]);
    }, 120000);
});

describe('polyhedral_distortion (approved by the manager on the user\'s delegation, 2026-10-24)', () => {
    // The tools as the run module builds them, on the Demo and dev-jahn-teller
    // (validation/runFolder.js, as the harness builds a run).
    const runs = {};
    const toolOf = (id, name) => runs[id].tools.find((tool) => tool.name === name);
    const polyhedra = (id, centre, ligand, [lo, hi], extra = {}) => toolOf(id, 'polyhedral_distortion').run({
        centre, ligand, r_min: lo, r_max: hi, ...extra
    });
    const refused = (result) => typeof result.data.refused === 'string';
    const catalogueShell = (id, centre, ligand) => shellCatalogue(runs[id].props).shell(centre, ligand);

    beforeAll(async () => {
        runs.demo = (await loadDemoAssistantRun()).copilot;
        runs['dev-jahn-teller'] = await loadRun(buildCase(DEV_CASES.find((item) => item.id === 'dev-jahn-teller')), { ladder: false });
    }, 120000);

    it('the Demo\'s TaSe6 octahedra: a static 3 + 3 distortion the average octahedron carries, the configuration a little more', async () => {
        const { data, checks, facts } = await polyhedra('demo', 'Ta', 'Se', [2.21, 3.23]);
        expect(facts).toBeUndefined();
        expect(data.measured).toEqual({ coordination: 6, shape: 'octahedron', centres: 16000, polyhedra: 15932, skipped: 68 });
        expect(data.shell).toMatchObject({ window_A: [2.21, 3.23], cn: 6, cn_in_window: 6, holds: 'whole' });
        expect(data.configuration.distortion_index).toEqual({ mean: 0.0469, sd: 0.017, p10: 0.0261, median: 0.0459, p90: 0.0683 });
        expect(data.configuration.quadratic_elongation.mean).toBe(1.0405);
        expect(data.configuration.angle_variance_deg2.mean).toBe(127);
        expect(data.configuration.trans_angle_deg).toEqual({ mean: 158.8, sd: 3.7 });
        expect(data.average_structure).toMatchObject({
            polyhedra: 16,
            bond_ladder_A: [2.523, 2.525, 2.527, 2.74, 2.744, 2.747],
            distortion_index: { mean: 0.0415, sd: 0.0013 },
            quadratic_elongation: { mean: 1.0341, sd: 0.0011 },
            angle_variance_deg2: { mean: 111, sd: 3.1 }
        });
        expect(checks).toEqual([{
            level: 'ok',
            text: '15932 of 16000 Ta atoms have 6 Se within 2.21–3.23 Å (octahedron): measured; the 68 with another count are left out.'
        }]);
    });

    it('the Demo\'s GaSe4 tetrahedra: regular on average, distorted by thermal motion only', async () => {
        const { data } = await polyhedra('demo', 'Ga', 'Se', [2.0, 2.8]);
        expect(data.measured.shape).toBe('tetrahedron');
        expect(data.configuration).not.toHaveProperty('trans_angle_deg');
        expect(data.configuration.distortion_index.mean).toBe(0.0278);
        expect(data.configuration.angle_variance_deg2.mean).toBe(19.8);
        expect(data.average_structure.distortion_index.mean).toBe(0.00101);
        expect(data.average_structure.angle_variance_deg2.mean).toBe(0.0303);
        expect(data.average_structure.quadratic_elongation.mean).toBe(1);
    });

    it('dev-jahn-teller: every CuF6 is 4 + 2 while the average octahedron is regular (local, not static)', async () => {
        const { data } = await polyhedra('dev-jahn-teller', 'Cu', 'F', catalogueShell('dev-jahn-teller', 'Cu', 'F').window);
        expect(data.measured).toMatchObject({ coordination: 6, shape: 'octahedron', polyhedra: 216, skipped: 0 });
        // 0.0698 for 1.93 / 2.25 Å, raised a little by 0.05 Å of thermal motion.
        expect(data.configuration.distortion_index.mean).toBeGreaterThan(0.0698);
        expect(data.configuration.distortion_index.mean).toBeLessThan(0.085);
        // The long axis is drawn per cell, so each F site is long in about a
        // third of the 216 cells: its mean sits within ~0.01 Å of the regular
        // position, and the average octahedron's DI is a tenth of the configuration's.
        expect(data.average_structure.polyhedra).toBe(1);
        expect(data.average_structure.distortion_index.mean).toBeLessThan(0.1 * data.configuration.distortion_index.mean);
        // Six bonds at the mean distance to within a tenth of the 0.32 Å split.
        data.average_structure.bond_ladder_A.forEach((length) => expect(Math.abs(length - (2.25 + 2 * 1.93) / 3)).toBeLessThan(0.032));
    });

    it('a window that cuts the shell is refused unless the user chose it, by compute_bond_angles\' rule (the Workbench\'s)', async () => {
        const cut = await polyhedra('demo', 'Ta', 'Se', [2.3, 2.7]);
        expect(refused(cut)).toBe(true);
        expect(cut.data).not.toHaveProperty('measured');
        expect(cut.data).not.toHaveProperty('configuration');
        expect(cut.data.shell).toMatchObject({ cn: 6, cn_in_window: 3.75, holds: 'part' });
        expect(cut.checks.map((check) => check.level)).toEqual(['fail']);
        expect(checkText(cut.checks[0], 'off')).toBe('Refused: The window cuts the first Ta–Se shell: it holds 3.75 Se per Ta (shell.cn_in_window) of the shell\'s 6 '
            + '(shell.cn, in shell.window_A), fewer by at least max(0.5, 15 % of the shell\'s CN). If the user wants this window, ask them (ask_user) '
            + 'and call again with window_confirmed: true.');
        expect(cut.checks[0].text).toContain('Use the whole shell (find_gr_peaks\' first_shell.window_A).');
        const chosen = await polyhedra('demo', 'Ta', 'Se', [2.3, 2.7], { window_confirmed: true });
        expect(refused(chosen)).toBe(false);
        expect(chosen.checks[0]).toMatchObject({ level: 'warn' });
        expect(chosen.checks[0].text).toMatch(/Kept: the user chose this window; say that its polyhedra are of a partial shell\.$/);
        expect(chosen.data.measured.coordination).toBe(3);
        expect(chosen.checks.at(-1).text).toBe('3 Se per Ta: no ideal polyhedron, so DI alone (⟨λ⟩ and σ²θ are defined for octahedra and tetrahedra).');
        expect(chosen.data.configuration).not.toHaveProperty('quadratic_elongation');
    });

    it('refuses exactly where compute_bond_angles refuses and the Workbench asks: every natural window of the Demo', async () => {
        const catalogue = shellCatalogue(runs.demo.props);
        const clarifier = buildClarifier(runs.demo.props);
        const tool = toolOf('demo', 'polyhedral_distortion');
        const bondAngles = toolOf('demo', 'compute_bond_angles');
        const windows = naturalTriplets(catalogue, runs.demo.props.structure.elementCounts).flatMap(({ apex, end, shell }) => [
            shell.window, ...(shell.firstPeak ? [shell.firstPeak.window] : []), shell.cut.earlier.window, shell.cut.later.window
        ].filter(([lo, hi]) => hi > lo).map((window) => [apex, end, window]));
        windows.push(['Ta', 'Se', [2.3, 2.7]], ['Ta', 'Se', [3.5, 4.5]], ['Ga', 'Se', [2.9, 3.6]]);
        const verdicts = [];
        const engineRefusals = [];
        for (const [centre, ligand, [lo, hi]] of windows) {
            const args = { centre, ligand, r_min: lo, r_max: hi };
            const label = `${centre}–${ligand} ${lo}–${hi}`;
            const asks = clarifier.beforeCall(tool, args, { questionText: '' })?.kind === 'cut';
            const angles = await bondAngles.run({ end1: ligand, apex: centre, end2: ligand, r12_min: lo, r12_max: hi });
            let refuses;
            try {
                refuses = refused(await tool.run(args));
            } catch (error) {
                // The engine's own refusal: no polyhedra to measure.
                expect(error.message).toMatch(/^no polyhedra: /);
                engineRefusals.push(label);
                refuses = true;
            }
            verdicts.push({ window: label, asks, refuses, bondAnglesRefuse: typeof angles.data.refused === 'string' });
        }
        expect(verdicts.filter((verdict) => verdict.refuses !== verdict.bondAnglesRefuse)).toEqual([]);
        // The Workbench asks only where the run reads a shell; a window apart from it is the counts' (both tools).
        expect(verdicts.filter((verdict) => verdict.asks && !verdict.refuses)).toEqual([]);
        expect(verdicts.filter((verdict) => verdict.refuses).map((verdict) => verdict.window)).toEqual([
            'Ta–Se 2.21–2.65', 'Se–Se 3.02–3.5', 'Ta–Se 2.3–2.7', 'Ta–Se 3.5–4.5', 'Ga–Se 2.9–3.6'
        ]);
        // The gap after the GaSe4 shell holds one Se at most per Ga: the
        // engine finds no polyhedra before any window is judged.
        expect(engineRefusals).toEqual(['Ga–Se 2.9–3.6']);
    }, 120000);

    it('without the run\'s partials no shell is compared: the engine\'s counts decide, as for compute_bond_angles', async () => {
        const cut = await toolsWithoutPartials.polyhedral_distortion.run({ centre: 'Ta', ligand: 'Se', r_min: 2.3, r_max: 2.7 });
        expect(cut.data).not.toHaveProperty('shell');
        expect(cut.checks[0].text).toMatch(/^Refused: Only 47 % of the Ta atoms have the most common count \(3 Se\); the counts spread from 1 to 6\. The window cuts through a coordination shell\. Use the whole shell/);
        expect(cut.data.coordination.modal_share).toBeLessThan(MODAL_COORDINATION_SHARE);
        const whole = await toolsWithoutPartials.polyhedral_distortion.run({ centre: 'Ta', ligand: 'Se', r_min: 2.21, r_max: 3.23 });
        expect(whole.checks[0].level).toBe('ok');
    });

    it('the engine\'s refusals reach the model as errors, and a bad window is refused before any request', async () => {
        await expect(tools.polyhedral_distortion.run({ centre: 'Ta', ligand: 'Se', r_min: 0.5, r_max: 1 }))
            .rejects.toThrow('no polyhedra: no Ta atom has a Se neighbour within [0.5, 1] A');
        await expect(tools.polyhedral_distortion.run({ centre: 'Ta', ligand: 'Se', r_min: 3, r_max: 2 }))
            .rejects.toThrow('r_min must be below r_max');
    });
});

describe('polyhedral_distortion: the summary of every engine path (distortion_fixture.json)', () => {
    const payload = (name, index) => distortionFixture.cases.find((entry) => entry.name === name).expected[index];

    it('says why the average structure has no polyhedron of the measured count', () => {
        const noBasis = summarizePolyhedra(payload('coords-only', 0));
        expect(noBasis.data.average_structure).toEqual({
            polyhedra: 0, note: 'no average structure: the configuration has no reference sites (coordinates-only lines)'
        });
        const noSite = summarizePolyhedra(payload('mixed-site', 1));
        expect(noSite.data.average_structure.note).toBe('no average-structure site holds mostly Zr: there is no average Zr polyhedron');
        const differs = summarizePolyhedra(payload('jahn-teller', 1), { windowConfirmed: true });
        expect(differs.data.average_structure.note).toBe('the average structure\'s Cu sites have 6 F in this window, not 4: no average polyhedron of the measured count');
    });

    it('a flat polyhedron has no ⟨λ⟩, and the check says how many', () => {
        const square = payload('random-triclinic', 0);
        const flat = { ...square, configuration: { ...square.configuration, quadraticElongation: { ...square.configuration.quadraticElongation, count: 4 } } };
        const { checks } = summarizePolyhedra(flat, { windowConfirmed: true });
        expect(checks.map((check) => check.text)).toContain('2 of the 6 polyhedra are flat (zero volume): they have no ⟨λ⟩.');
    });

    it('fails loudly without the engine\'s coordinationSummary', () => {
        const { coordinationSummary, ...rest } = payload('perovskite-thermal', 0);
        expect(coordinationSummary).toBeTruthy();
        expect(() => summarizePolyhedra(rest)).toThrow(/no coordinationSummary/);
    });
});

describe('Copilot summarizers', () => {
    it('cartesianToUvw keeps the sign and scales the largest component to 1', () => {
        const hexagonal = [[3, 0, 0], [-1.5, 1.5 * Math.sqrt(3), 0], [0, 0, 5]];
        expect(cartesianToUvw([0, 0, -1], hexagonal)).toEqual([0, 0, -1]);
        // Along a + b in a 120° cell: Cartesian (0.75, 1.299, 0) direction.
        const ab = [1.5, 1.5 * Math.sqrt(3), 0];
        expect(cartesianToUvw(ab.map((value) => value / 3), hexagonal)).toEqual([1, 1, 0]);
        expect(cartesianToUvw([1, 0, 0], [[1, 0, 0], [2, 0, 0], [0, 0, 1]])).toBeNull();
    });

    it('orientation checks: low statistics, no significant peak, undefined map test, asymmetry', () => {
        const { checks } = summarizeOrientation({
            peakDirection: [1, 0, 0], peakSignificance: 1.2, peakEnhancement: 1.4, usedPoints: 40,
            mapSignificance: null, antipodalAsymmetrySignificant: true, antipodalAsymmetryZ: 3.4,
            parseWarning: '2 lines skipped'
        }, null);
        expect(checks.map((check) => check.level)).toEqual(['warn', 'warn', 'note', 'note', 'note']);
        // Below 2.5σ: nothing to report (the user's tiers, 2026-10-24).
        expect(checks[2].text).toBe('No preferred direction: the peak is 1.2σ, below 2.5σ: nothing to report.');
    });

    it('bond-angle checks with no shell to compare (the counts fallback): a window that misses most central atoms is refused', () => {
        const { checks } = summarizeBondAngles({
            triplet: ['Se', 'Ta', 'Se'], angleCount: 2, apexCount: 10, coordination: [8, 0, 2], coordinationSummary: coordinationSummaryOf([8, 0, 2]),
            binCenters: [89.5, 90.5], counts: [1, 1], meanAngle: 90, stdAngle: 0.5,
            lengths12: { meanLength: 2.6, uniqueBonds: 4 }, sharedEnds: true
        });
        expect(checks).toEqual([{
            level: 'fail',
            text: 'Refused: 80 % of the Ta atoms have no Se–Ta bond in the window: it misses most of the shell. '
                + 'Use the whole shell (find_gr_peaks\' first_shell.window_A). If the user wants this window, ask them (ask_user) '
                + 'and call again with window_confirmed: true.',
            // The advice arm C's method 'off' leaves out (llm copilot/method.js).
            method: [' Use the whole shell (find_gr_peaks\' first_shell.window_A).']
        }]);
    });

    it('bond-angle checks read the engine\'s coordinationSummary (the counts fallback, and information), and fail loudly without it', () => {
        const payload = {
            triplet: ['Se', 'Ta', 'Se'], angleCount: 20, apexCount: 10, coordination: [0, 0, 4, 3, 3],
            binCenters: [89.5, 90.5], counts: [10, 10], meanAngle: 90, stdAngle: 0.5,
            lengths12: { meanLength: 2.6, uniqueBonds: 14 }, sharedEnds: true
        };
        // 4 of 10 share the modal count (2): below 60 %, refused; the tie-free summary is the engine's.
        const refusedResult = summarizeBondAngles({ ...payload, coordinationSummary: coordinationSummaryOf(payload.coordination) });
        expect(refusedResult.data.refused).toMatch(/cuts the coordination shell/);
        expect(refusedResult.checks[0].text).toMatch(/^Refused: Only 40 % of the Ta atoms have the most common count \(2 Se–Ta bonds\); the counts spread from 2 to 4\./);
        expect(refusedResult.data.coordination).toEqual({
            note: 'counts[n] = central atoms with exactly n A–B bonds in the window',
            counts: [0, 0, 4, 3, 3], mean: 2.9, modal: 2, modal_share: 0.4, unbonded_share: 0
        });
        expect(() => summarizeBondAngles(payload)).toThrow(/coordinationSummary/);
    });

    it('bond-angle checks: where a window meets its shell the CN margin decides, A–B and a B–C window of its own (one rule with the Workbench)', () => {
        // A reading as the shell catalogue's window() gives it: a 6-atom shell at 2.2–3.2 Å.
        const reading = (cn, holds = 'part', cut = cn <= 5.1) => ({ cn, holds, cnMargin: { cut }, shell: { window: [2.2, 3.2], cn: 6 } });
        const payload = (coordination, extra = {}) => ({
            triplet: ['Se', 'Ta', 'Se'], bond12: [2.2, 3.2], bond23: [2.2, 3.2], sharedEnds: true, angleCount: 30, apexCount: coordination.reduce((sum, n) => sum + n, 0),
            coordination, coordinationSummary: coordinationSummaryOf(coordination), binCenters: [89.5, 90.5], counts: [15, 15], meanAngle: 90, stdAngle: 0.5,
            lengths12: { meanLength: 2.6, uniqueBonds: 6 }, ...extra
        });
        // Spread counts (40 % modal) in a window that holds the shell within the margin: it runs.
        const spread = summarizeBondAngles(payload([0, 0, 0, 0, 3, 3, 4]), { shells: [reading(5.6)] });
        expect(spread.checks.map((check) => check.level)).toEqual(['ok']);
        expect(spread.data.shell_ab).toEqual({
            note: 'the first Ta–Se shell (find_gr_peaks); cn, cn_in_window: Se per Ta',
            window_A: [2.2, 3.2], cn: 6, cn_in_window: 5.6, holds: 'part'
        });
        expect(spread.facts.coordination.whole_shell).toBe(true);
        // Uniform counts (every Ta with 4) in a window that holds 4 of 6: refused.
        const sub = summarizeBondAngles(payload([0, 0, 0, 0, 10]), { shells: [reading(4)] });
        expect(sub.data.refused).toMatch(/cuts the coordination shell/);
        expect(sub.checks[0].text).toBe('Refused: The window cuts the first Ta–Se shell: it holds 4 Se per Ta (shell_ab.cn_in_window) of the shell\'s 6 '
            + '(shell_ab.cn, in shell_ab.window_A), fewer by at least max(0.5, 15 % of the shell\'s CN). Use the whole shell (find_gr_peaks\' first_shell.window_A). '
            + 'If the user wants this window, ask them (ask_user) and call again with window_confirmed: true.');
        // A B–C window of its own is read against its shell too: the whole A–B shell with a cut B–C window is refused.
        const split = summarizeBondAngles(payload([0, 0, 0, 0, 0, 0, 10], { triplet: ['Se', 'Ta', 'Te'], sharedEnds: false, bond23: [2.4, 2.6] }), {
            shells: [reading(6, 'whole', false), { ...reading(2), shell: { window: [2.3, 3.0], cn: 6 } }]
        });
        expect(split.data.shell_bc).toMatchObject({ window_A: [2.3, 3], cn: 6, cn_in_window: 2, holds: 'part' });
        expect(split.checks[0].text).toMatch(/^Refused: The window cuts the first Ta–Te shell: it holds 2 Te per Ta \(shell_bc\.cn_in_window\) of the shell's 6 \(shell_bc\.cn, in shell_bc\.window_A\)/);
        // The A–B count is still the whole shell's.
        expect(split.facts.coordination.whole_shell).toBe(true);
    });

    it('bond-angle reference: only an A–B–A triplet in one window is read against a polyhedron (review 2026-10-12 #5)', () => {
        // Six Se per Ta, every angle near 90°: a whole octahedral shell's
        // numbers, but for a mixed or a split triplet the angles are a subset.
        const base = {
            angleCount: 15, apexCount: 1, coordination: [0, 0, 0, 0, 0, 0, 1], coordinationSummary: coordinationSummaryOf([0, 0, 0, 0, 0, 0, 1]),
            binCenters: [89.5, 90.5], counts: [8, 7], meanAngle: 90, stdAngle: 0.5,
            lengths12: { meanLength: 2.6, uniqueBonds: 6 }
        };
        const mixed = summarizeBondAngles({ ...base, triplet: ['Se', 'Ta', 'Te'], sharedEnds: false, bond23: [2.4, 2.9] });
        expect(mixed.data).not.toHaveProperty('polyhedron');
        expect(mixed.checks.map((check) => check.level)).toEqual(['ok']);
        const split = summarizeBondAngles({ ...base, triplet: ['Se', 'Ta', 'Se'], sharedEnds: false, bond12: [2.3, 2.6], bond23: [2.6, 2.9] });
        expect(split.data).not.toHaveProperty('polyhedron');
        // One shell: read against the octahedron; no trans angles is "none", never "null°".
        const shell = summarizeBondAngles({ ...base, triplet: ['Se', 'Ta', 'Se'], sharedEnds: true });
        expect(shell.data.polyhedron.trans_above_135_deg).toEqual({ share: 0, mean_deg: null });
        expect(shell.checks[1].text).toMatch(/0 % of these angles lie above 135° \(mean none\)/);
        expect(shell.checks[1].text).not.toMatch(/null/);
    });

    it('bond-angle histograms: wide engine bins are shared by overlap, not combed (review 2026-10-12 #5)', () => {
        // A flat distribution in 15° bins: each 10° bin gets two thirds of one.
        const centers = Array.from({ length: 12 }, (_, i) => 7.5 + 15 * i);
        const flat = tenDegreeBins(centers, centers.map(() => 150));
        flat.forEach((value) => expect(value).toBeCloseTo(100, 9));
        // 30° bins too, and 1° bins as before (whole bins).
        const wide = tenDegreeBins([15, 45, 75, 105, 135, 165], [300, 300, 300, 300, 300, 300]);
        wide.forEach((value) => expect(value).toBeCloseTo(100, 9));
        const fine = Array.from({ length: 180 }, (_, i) => i + 0.5);
        expect(tenDegreeBins(fine, fine.map((_, i) => i))).toEqual(
            Array.from({ length: 18 }, (_, j) => Array.from({ length: 10 }, (_, k) => 10 * j + k).reduce((sum, value) => sum + value, 0))
        );
        const summary = summarizeBondAngles({
            triplet: ['Se', 'Ta', 'Se'], sharedEnds: true, angleCount: 1800, apexCount: 100, coordination: [0, 0, 0, 0, 0, 0, 100],
            coordinationSummary: coordinationSummaryOf([0, 0, 0, 0, 0, 0, 100]),
            binCenters: centers, counts: centers.map(() => 150), meanAngle: 90, stdAngle: 50, lengths12: { meanLength: 2.6, uniqueBonds: 600 }
        });
        expect(summary.data.histogram_10deg.every((value) => value > 0.05)).toBe(true);
    });

    it('reports the judged clusters and counts the other kinds on shared sites', () => {
        const sample = clustersFixture.cases.find((entry) => entry.name === 'trigonal').expected[1];
        const pair = { members: 2, edges: 1, clusters: 100, neighbours: {} };
        const payload = { ...sample, element: 'Mo', kind: { ...pair, templates: 1 }, kinds: [pair], singleAtoms: 25,
            bondLengthsForeign: { Zr: { count: 25, mean: 2.45, sd: 0.04 } } };
        const result = summarizeClusters(payload);
        expect(result.checks[0].text).toBe('100 clusters of 2 Mo atoms were analysed; 25 single Mo atoms are only counted.');
        expect(result.data).toMatchObject({ single_atoms: 25, bond_lengths_foreign: payload.bondLengthsForeign,
            kinds: [{ members: 2, edges: 1, count: 100, neighbours: {} }] });
        const neighbouring = { ...pair, clusters: 194, neighbours: { Zr: 2 } };
        const counts = (kinds) => summarizeClusters({ ...payload, kind: kinds[0], kinds, singleAtoms: 0 }).checks[0].text;
        expect(counts([neighbouring])).toBe('194 clusters of 2 Mo atoms, each next to 2 Zr atoms, were analysed.');
        expect(counts([{ ...pair, neighbours: { Va: 1 } }])).toContain('each next to 1 empty place,');
        expect(counts([pair, { ...neighbouring, clusters: 1 }])).toContain('1 other cluster of 2 Mo atoms is only counted.');
        expect(counts([pair, ...[4, 3, 2, 1].map((n) => ({ ...neighbouring, members: 2 + n, clusters: n, neighbours: { Zr: n } }))]))
            .toContain('4 clusters of 6 Mo atoms, 3 clusters of 5 Mo atoms and 3 clusters of other sizes');
    });

    it('renders selection and counts only from the shared-site boxes', () => {
        const summary = (name) => summarizeClusters(clustersFixture.cases.find((entry) => entry.name === name).expected[0]);
        expect(summary('third-place').checks[0].text).toBe(
            '26 clusters of 3 Mo atoms were analysed; 190 clusters of 2 Mo atoms are only counted.');
        expect(summary('rare-pairs').checks.map((c) => c.text)).toEqual([
            'No kind of Mo cluster has 20 clusters that can be tested: counts only.',
            'Counted: 7 clusters of 2 Mo atoms and 118 single Mo atoms.'
        ]);
        expect(summary('rare-pairs').data.local).toBeUndefined();
        expect(summary('unique').checks[1].text).toBe('Counted: 28 clusters of 2 Mo atoms and 8 clusters of 7 Mo atoms.');
        expect(summary('unique').facts).toBeUndefined();
    });

    const sharedBox = (name) => clustersFixture.cases.find((box) => box.name === name).expected[0];

    it('calls a remainder that includes a lone pair other clusters', () => {
        const kind = { members: 2, edges: 1, clusters: 30, neighbours: {} };
        const kinds = [31, 10, 8, 6].map((clusters, i) => ({ ...kind, members: i + 2, edges: i + 1, clusters }));
        const result = summarizeClusters({ ...sharedBox('shared-pairs'), kind, kinds, singleAtoms: 0 });
        expect(result.checks[0].text).toBe('30 clusters of 2 Mo atoms were analysed; 10 clusters of 3 Mo atoms, '
            + '8 clusters of 4 Mo atoms and 7 other clusters are only counted.');
    });

    it('spans both regular pair lengths while identifying the group behind the numbers', () => {
        const { checks, data } = summarizeClusters(sharedBox('exchanged-ends'));
        expect(checks.map((c) => c.text)).toContain(
            'The average clusters are regular within their sampling error: 2 groups with average edges from 2.406 to 2.5 Å.');
        expect(data.average_structure).toMatchObject({ clusters: 75, edges_A: [2.5] });
        expect(summarizeClusters(sharedBox('shared-vertex')).checks.map((c) => c.text)).toContain(
            'The average clusters are regular within their sampling error: 4 groups with average edges from 2.395 to 2.407 Å.');
    });

    it('keeps the original average sentences when a single group covers the kind', () => {
        const regular = summarizeClusters(sharedBox('shared-pairs'));
        const distorted = summarizeClusters(sharedBox('long-edge'));
        for (const { data } of [regular, distorted]) expect(data.average_structure).not.toHaveProperty('clusters');
        expect(regular.checks.map((c) => c.text)).toContain(
            'The average cluster is regular within its sampling error: edges 2.403–2.403 Å (± 0.0043 Å each).');
        expect(distorted.checks.map((c) => c.text)).toContain(
            'The average cluster is itself distorted: its edges span 2.397–2.496 Å, 15× their sampling error (0.0065 Å) — a static distortion of the average structure.');
    });

    // Each group lacks a different corner of a tetrahedron. The full cell
    // at the end is a different kind. Push one Mo of each selected face.
    const faces = (counts, pushed) => {
        const parsed = siteDisplacementsFromRmc6f(clustersFixture.cases.find((box) => box.name === 'shared-vertex').text);
        const missing = [...counts.flatMap((count, s) => Array(count).fill(s)), -1];
        parsed.sites.forEach((site, s) => missing.forEach((corner, i) => {
            site.atomElements[i] = corner === s ? 'Zr' : 'Mo';
            if (pushed.includes(corner) && s === (corner + 1) % 4) site.displacements[i][0] += 0.2;
        }));
        return summarizeClusters(clusterDistortion(parsed, 'Mo', [2, 2.8]));
    };

    it('counts all distorted groups and leaves the distortion claim open', () => {
        const { checks, facts, data } = faces([60, 34, 24, 6], [1, 2]);
        expect(checks.map((c) => c.text)).toContain(
            'The average cluster is itself distorted in at least 58 of the 124 clusters. In the 34 where this is clearest, '
            + 'its edges span 2.265–2.423 Å, 22× their sampling error (0.0071 Å) — a static distortion of the average structure.');
        expect(data.average_structure.clusters).toBe(34);
        expect(facts.cluster.static).toBe(true);
        const verification = createVerification({ offered: [] });
        verification.record({ name: 'analyze_clusters', ...toolResult({ args: { element: 'Mo' }, facts }) }, () => ({ data: null }));
        expect(verification.judge('The Mo clusters are distorted.').done.audit).not.toContainEqual(expect.objectContaining({ rule: 'cluster' }));
    });

    it('identifies the strongest group when all groups are distorted', () => {
        const { checks, data } = faces([31, 31, 31, 31], [0, 1, 2, 3]);
        expect(checks.map((c) => c.text)).toContain(
            'The average cluster is itself distorted. In the 31 clusters where this is clearest, '
            + 'its edges span 2.394–2.547 Å, 22× their sampling error (0.0069 Å) — a static distortion of the average structure.');
        expect(data.average_structure.clusters).toBe(31);
    });

    it('reports partial coverage without a regular-average fact', () => {
        const { checks, data, facts } = faces([60, 52, 6, 6], []);
        expect(checks.map((c) => c.text)).toContain('Average shape: no distortion found in the 112 of 124 clusters that could be tested.');
        expect(data.average_structure.clusters).toBe(60);
        expect(facts.cluster.static).toBeNull();
    });

    it('names singles, network atoms and the third size, or totals further clusters by count', () => {
        const box = sharedBox('weak-pairs');
        const kinds = [5, 3, 8, 2, 4].map((members, i) => ({ members, edges: members - 1, clusters: i + 1, neighbours: {} }));
        const counted = (rows) => summarizeClusters({ ...box, kinds: rows, singleAtoms: 6, networkAtoms: 11 }).checks.at(-1).text;
        expect(counted(kinds.slice(0, 3))).toBe('Counted: 3 clusters of 8 Mo atoms, 2 clusters of 3 Mo atoms, '
            + '1 cluster of 5 Mo atoms, 6 single Mo atoms and 11 Mo atoms in an extended network.');
        expect(counted(kinds)).toBe('Counted: 5 clusters of 4 Mo atoms, 4 clusters of 2 Mo atoms, '
            + '6 clusters of other sizes, 6 single Mo atoms and 11 Mo atoms in an extended network.');
    });

    it('accounts for every atom in the shared boxes, including the sizes behind a combined count', () => {
        for (const { text, expected } of clustersFixture.cases) for (const box of expected) {
            if (box.singleAtoms == null) continue;
            const note = summarizeClusters(box).checks.find((c) => /were analysed|^Counted:/.test(c.text))?.text;
            expect(note).toBeDefined();
            const remaining = new Map();
            for (const k of box.kinds) remaining.set(k.members, (remaining.get(k.members) ?? 0) + k.clusters);
            let atoms = 0;
            for (const [, count, size] of note.matchAll(/(\d+) (?:other )?clusters? of (\d+)/g)) {
                atoms += count * size;
                remaining.set(+size, remaining.get(+size) - Number(count));
            }
            const other = Number(note.match(/(\d+) clusters of other sizes/)?.[1] ?? 0);
            expect([...remaining.values()].reduce((a, b) => a + b, 0)).toBe(other);
            for (const [size, count] of remaining) atoms += size * count;
            atoms += Number(note.match(/(\d+) single /)?.[1] ?? 0);
            atoms += Number(note.match(/(\d+) \w+ atoms? in an extended network/)?.[1] ?? 0);
            expect(atoms).toBe(text.split('\n').filter((line) => line.trim().split(/\s+/)[1] === box.element).length);
        }
    });

    it('combines counted sizes in the note and preserves every kind in the data', () => {
        const kind = { members: 3, edges: 3, clusters: 25, neighbours: { Ni: 1, Zr: 1 } };
        const kinds = [kind, ...[24, 20, 19].map((clusters, i) => ({ ...kind, clusters, neighbours: { Zr: i + 1 } })),
            { members: 2, edges: 1, clusters: 12, neighbours: {} }];
        const result = summarizeClusters({ ...sharedBox('third-place'), kind, kinds, singleAtoms: 4 });
        expect(result.checks[0]).toEqual({ level: 'note', text: '25 clusters of 3 Mo atoms, each next to 1 Ni atom and 1 Zr atom, '
            + 'were analysed; 63 other clusters of 3 Mo atoms, 12 clusters of 2 Mo atoms and 4 single Mo atoms are only counted.' });
        expect(result.data.kinds).toHaveLength(5);
    });

    it('counts a minority network last', () => {
        const result = summarizeClusters(sharedBox('partial-network'));
        expect(result.checks[0].text).toBe('160 clusters of 2 Mo atoms, each next to 2 Zr atoms, were analysed; '
            + '270 Mo atoms in an extended network are only counted.');
        expect(result.data.network_atoms).toBe(270);
        expect(summarizeClusters(sharedBox('third-place')).data).not.toHaveProperty('network_atoms');
    });

    it('only counts 21 pairs with seven joint cells', () => {
        expect(summarizeClusters(sharedBox('weak-pairs')).checks.map((c) => c.text)).toEqual([
            'No kind of Mo cluster has 20 clusters that can be tested: counts only.',
            'Counted: 21 clusters of 2 Mo atoms and 60 single Mo atoms.'
        ]);
    });

    it('reports an untested average when all groups have fewer than eight clusters', () => {
        const result = summarizeClusters(sharedBox('small-groups'));
        expect(result.data.average_structure).toBeUndefined();
        expect(result.data.local).toBeDefined();
        expect(result.facts.cluster.static).toBeNull();
        expect(result.checks.map((c) => c.text)).toContain('Average shape: not tested.');
    });

    it('rounds foreign lengths in the tool only', () => {
        const box = sharedBox('third-place');
        const { mean, sd } = box.bondLengthsForeign.Zr;
        expect(summarizeClusters(box).data.bond_lengths_foreign.Zr).toEqual({
            count: 190, mean: Number(mean.toFixed(4)), sd: Number(sd.toFixed(3))
        });
        expect(box.bondLengthsForeign.Zr).toEqual({ count: 190, mean, sd });
    });

    it('gives facts for at least half of all finite clusters, excluding singles', () => {
        const box = sharedBox('third-place');
        expect(summarizeClusters(box).facts).toBeUndefined();
        const kinds = [{ ...box.kinds[0], clusters: 26 }, box.kinds[1]];
        expect(summarizeClusters({ ...box, kinds, singleAtoms: 100 }).facts.cluster).toBeDefined();
        expect(summarizeClusters({ ...box, kinds: [...kinds, { ...kinds[0], clusters: 1, neighbours: { Ni: 1 } }] }).facts).toBeUndefined();
    });

    it('counts lone pairs outside the analysed number and the half rule', () => {
        const parsed = siteDisplacementsFromRmc6f(clustersFixture.cases.find((box) => box.name === 'twenty').text);
        // Add two matching pairs and 17 triples to the 20 matching pairs, eight lone pairs and eight full cells.
        parsed.supercell[0] = 5;
        parsed.latticeVectors[0][0] = 50;
        parsed.sites.forEach((site, s) => {
            for (let i = 0; i < 19; i++) {
                site.cells.push([3 + Math.floor(i / 12), Math.floor(i / 4) % 3, i % 4]);
                site.displacements.push(site.displacements[i]);
                site.atomElements.push(i < 2 ? site.atomElements[i] : s < 3 ? 'Mo' : 'Zr');
            }
        });
        const summary = summarizeClusters(clusterDistortion(parsed, 'Mo', [2, 2.8]));
        expect(summary.checks[0].text).toMatch(/^22 clusters .*were analysed; 17 clusters of 3 Mo atoms, 8 other clusters of 2 Mo atoms and 8 clusters of 7 Mo atoms are only counted\.$/);
        expect(summary.facts).toBeUndefined();
    });

    it('explains the absence of joint occupations in V–Ti pairs', () => {
        const parsed = siteDisplacementsFromRmc6f(`(Version 6f format configuration file)
Number of atoms: 4
Supercell dimensions: 2 1 1
Lattice vectors (Ang):
20 0 0
0 10 0
0 0 10
Atoms:
1 V [1] 0.15 0.5 0.5 1 0 0 0
2 Ti [1] 0.27 0.5 0.5 2 0 0 0
3 Ti [1] 0.65 0.5 0.5 1 1 0 0
4 V [1] 0.77 0.5 0.5 2 1 0 0`);
        const payload = clusterDistortion(parsed, 'V', [2.2, 2.8]);
        expect(payload.verdict.distorted.because).toBe('no_clusters');
        const empty = summarizeClusters(payload);
        expect(empty.checks[0].text).toBe('No two V places that both hold V in some cell lie 2.2–2.8 Å apart on average: '
            + 'no clusters. If you expected clusters, check the window.');
        expect(empty.checks[1].text).toBe('Counted: 2 single V atoms.');
        expect(empty.data.local).toBeUndefined();
        expect(empty.facts).toBeUndefined();
    });

    it('lists ten kinds including a rarer analysed kind and counts everything omitted', () => {
        const payload = clustersFixture.cases.find((box) => box.name === 'third-place').expected[0];
        const common = Array.from({ length: 12 }, (_, i) => ({
            members: 3, edges: 2, neighbours: { Zr: i + 1 }, clusters: 50 - i
        }));
        const kinds = [...common, payload.kinds[1]];
        const result = summarizeClusters({ ...payload, kinds });
        const { data } = toolMessage(result, { budget: CLUSTER_RESULT_BUDGET });
        expect(data).toEqual(result.data);
        expect(data.kinds).toHaveLength(10);
        expect(data.kinds.map((k) => k.count)).toEqual([50, 49, 48, 47, 46, 45, 44, 43, 42, 26]);
        expect(data.more_kinds).toEqual({ kinds: 3, clusters: 41 + 40 + 39 });
        expect(kinds).toHaveLength(13);
        const unjudged = clustersFixture.cases.find((box) => box.name === 'strays').expected[0];
        expect(unjudged.kinds).toHaveLength(11);
        expect(summarizeClusters(unjudged).data.more_kinds).toEqual({ kinds: 1, clusters: 1 });
        expect(summarizeClusters(payload).data).not.toHaveProperty('more_kinds');
    });

    it('cluster checks: an extended network and an empty window fail with advice, and give no facts', () => {
        const parsed = siteDisplacementsFromRmc6f(clustersFixture.cases.find((entry) => entry.name === 'trigonal').text);
        const extended = summarizeClusters(clusterDistortion(parsed, 'Se', [7.5, 8]));
        expect(extended.checks).toHaveLength(1);
        expect(extended.checks[0].level).toBe('fail');
        expect(extended.checks[0].text).toMatch(/extended network/);
        expect(extended.facts).toBeUndefined();
        const empty = summarizeClusters(clusterDistortion(parsed, 'Nb', [0.5, 1]));
        expect(empty.data.sites_without_bond).toBe(4);
        expect(empty.checks[0].text).toMatch(/^No two Nb sites/);
        expect(empty.facts).toBeUndefined();
    });

    it('the sentence tables: every because the engines can give has an entry (a check, or null when another finding says it)', () => {
        Object.entries(CLUSTER_BECAUSE).forEach(([name, codes]) => {
            expect(Object.keys(CLUSTER_SENTENCES[name] || {}).sort(), name).toEqual([...codes].sort());
        });
        expect(Object.keys(CLUSTER_SENTENCES).sort()).toEqual(Object.keys(CLUSTER_BECAUSE).sort());
        // A point is said as a row, not a sentence.
        Object.entries(MODULATION_BECAUSE).filter(([name]) => name !== 'point').forEach(([name, codes]) => {
            expect(Object.keys(MODULATION_SENTENCES[name] || {}).sort(), name).toEqual([...codes].sort());
        });
        expect(Object.keys(MODULATION_SENTENCES).sort()).toEqual(['cellDoubling', 'diffuseOrder', 'generalOrder', 'longWave']);
        // A because the table does not know is a broken contract with the engine: it throws, never goes unsaid.
        const payload = clusterDistortion(siteDisplacementsFromRmc6f(clustersFixture.cases.find((entry) => entry.name === 'trigonal').text), 'Nb', [2.5, 3.5]);
        const broken = { ...payload, verdict: { ...payload.verdict, breathing: { ...payload.verdict.breathing, because: 'invented_code' } } };
        expect(() => summarizeClusters(broken)).toThrow(/breathing finding gave 'invented_code', which has no sentence/);
    });

    it('cluster facts are the engine\'s answers', () => {
        const payload = clusterDistortion(siteDisplacementsFromRmc6f(RMC6F), 'Ta', [2.65, 3.33]);
        const { facts } = summarizeClusters(payload);
        const { verdict } = payload;
        expect(facts.cluster).toEqual({
            element: 'Ta',
            members: 4,
            window: [2.65, 3.33],
            distorted: verdict.distorted.answer,
            static: verdict.staticDistortion.answer,
            breathing: verdict.breathing.answer,
            rigid: verdict.rigid.answer,
            split: verdict.splitMemberSites.answer,
            families: ['elongated <111>', 'compressed <111>']
        });
        expect(facts.cluster).toMatchObject({ distorted: true, static: true, breathing: true, rigid: false, split: false });
    }, 120000);

    it('modulation sentences: a zone-boundary point the engine calls ordered (σ = +∞ reads > 8σ)', () => {
        const bar = { ratio: 3, sigma: 3 };
        const point = (q, ratio, percentile, sigma, ordered, because, kind = 'zone_boundary') => ({ q, ratio, percentile, rank: 1, kind, sigma, ordered, because, bar });
        const ordered = point([0, 0, 0.5], 204, 99.53, SIGMA_MAX, true, 'ordered');
        const finding = (answer, because, decidedBy = [], nearest = null) => ({ answer, because, decidedBy, nearest });
        const { data, checks, facts } = summarizeModulations({
            supercell: [6, 6, 6],
            wavevectors: 215,
            untestable: [],
            family: { zoneBoundaryPoints: 2, comparedModes: 98 },
            rules: { ratio: 3, sigma: 3, longWaveRatio: 5, longWaveQ: 0.25, sigmaMax: SIGMA_MAX },
            elements: [{
                element: 'Nb',
                sites: 4,
                medianPower: 0.85,
                comparedModes: 98,
                zoneBoundary: [ordered, point([0.5, 0, 0], 0.9, 40, -2.4, false, 'below_ratio')],
                strongest: [{ ...ordered, sigma: null, ordered: null, because: 'zone_boundary', bar: null }, point([0.1, 0, 0], 2, 90, null, null, 'long_wave', 'long_wave')],
                verdict: {
                    cellDoubling: finding(true, 'ordered_point', [[0, 0, 0.5]]),
                    generalOrder: finding(null, 'no_general_mode'),
                    longWave: finding(false, 'strongest_not_long_wave')
                }
            }]
        });
        expect(checks).toHaveLength(1);
        expect(checks[0]).toEqual({
            level: 'ok',
            text: 'Ordered Nb displacements at q = (0, 0, ½): 204× the median power, > 8σ against independent cells '
                + '(corrected over 2 zone-boundary points) — a superstructure doubling the cell along c.'
        });
        // Ratios to two significant digits (204 reads 200), σ past SIGMA_MAX as '>8'.
        expect(data.elements[0].zone_boundary).toEqual([['(0, 0, ½)', 200, 99.5, '>8'], ['(½, 0, 0)', 0.9, 40, -2.4]]);
        expect(data.elements[0].strongest.map((row) => row[3])).toEqual([null, null]);
        // The long-wave check's facts (the user's rule, 2026-10-24): the bound and the strongest modes that are long waves.
        expect(facts.modulation).toEqual({
            elements: ['Nb'], ordered: [{ element: 'Nb', q: [0, 0, 0.5] }], general: [], long_wave_q: 0.25, long_waves: [{ element: 'Nb', q: [0.1, 0, 0] }],
            diffuse: []
        });
        const odd = summarizeModulations({
            supercell: [3, 4, 4], wavevectors: 47, untestable: [[1, 0, 0]], family: { zoneBoundaryPoints: 0, comparedModes: 0 },
            rules: { ratio: 3, sigma: 3, longWaveRatio: 5, longWaveQ: 0.25, sigmaMax: SIGMA_MAX },
            elements: [{ element: 'Nb', sites: 0, verdict: { cellDoubling: finding(null, 'no_displacements'), generalOrder: finding(null, 'no_displacements'), longWave: finding(null, 'no_displacements') } }]
        });
        expect(odd.checks[0].level).toBe('fail');
    });

    it('modulation checks: order under a stronger long wave is still found (review 2026-10-12 #6)', () => {
        // Ti order at (0, 0, ½), 55× the median, under a long wave at (⅙, 0, 0)
        // and its −q partner: percentile 98.6 of all q, so it was missed.
        const { text } = modulationsFixture.cases.find((entry) => entry.name.startsWith('long-wave'));
        const payload = displacementModulations(siteDisplacementsFromRmc6f(text), 'Ti');
        const { checks } = summarizeModulations(payload);
        expect(checks[0].level).toBe('ok');
        expect(checks[0].text).toMatch(/^Ordered Ti displacements at q = \(0, 0, ½\): \d+(\.\d+)?× the median power, (> 8|\d+(\.\d+)?)σ against independent cells/);
        expect(checks.some((check) => /long-wavelength wave/.test(check.text))).toBe(true);
    });

    it('modulation sentences: the planted order said, and only it; the decoy said as a long wave (dev-zone-boundary); none where there is none', () => {
        const planted = buildCase(DEV_CASES.find((item) => item.id === 'dev-zone-boundary'), { partials: false });
        const { checks, facts } = summarizeModulations(displacementModulations(siteDisplacementsFromRmc6f(planted.rmc6f)));
        expect(facts.modulation.ordered).toEqual([{ element: 'Ti', q: [0, 0, 0.5] }]);
        expect(checks[0].text).toMatch(/^Ordered Ti displacements at q = \(0, 0, ½\)/);
        expect(checks.filter((check) => /^Ordered/.test(check.text))).toHaveLength(1);
        expect(checks.some((check) => /Sr's strongest mode is a long-wavelength wave/.test(check.text))).toBe(true);
        const thermal = buildCase(DEV_CASES.find((item) => item.id === 'dev-thermal-null'), { partials: false });
        const none = summarizeModulations(displacementModulations(siteDisplacementsFromRmc6f(thermal.rmc6f)));
        expect(none.checks.find((check) => check.level === 'ok').text).toMatch(/^No order that doubles the cell: no zone-boundary point stands out of the diffuse background \(the strongest, /);
        expect(none.facts.modulation).toMatchObject({ ordered: [], general: [] });
    });

    it('displacement directions: a thermal ellipsoid is anisotropic, not a preferred direction (review L3)', async () => {
        // An O flattened across its bond, thermal motion only: the map test
        // passes (7.2σ), the peak test does not (2.3σ). The direction fact
        // used to count the map test, so "preferred direction" went unflagged.
        const built = buildCase(DEV_CASES.find((item) => item.id === 'dev-thermal-null'), { partials: false });
        const payload = await handlePcaMessage({ kind: 'orientation', referenceNumber: 3, geometry: false }, async () => built.rmc6f);
        const { checks, facts } = summarizeOrientation(payload, null);
        expect(payload.peakSignificance).toBeLessThan(3);
        expect(payload.mapSignificance).toBeGreaterThan(3);
        expect(facts.direction).toMatchObject({ subject: 'site 3', significant: false, anisotropic: true });
        expect(checks.find((check) => /anisotropic/.test(check.text)).text)
            .toMatch(/^The displacements are anisotropic: the map departs from isotropy at 7\.\d+σ\. Thermal ellipsoids pass this test too: it is not a preferred direction/);
        // The answer check on it (the verification: the step recorded with its facts, then the answer judged).
        const verification = createVerification({ offered: [] });
        verification.record({ name: 'analyze_displacement_directions', ...toolResult({ args: { site_ref: 3 }, facts }) }, () => ({ data: null }));
        const [finding] = verification.judge('Site 3 has a preferred displacement direction along [1 0 0].').done.audit;
        expect(finding.rule).toBe('direction');
        expect(finding.text).toMatch(/found one \(a finding: ≥ 3σ, ≥ 1\.2× isotropic, and held at the neighbouring resolution; site 3: peak 2\.\d+σ at [\d.]+× isotropic, map 7\.\d+σ — nothing to report\)\. A significant map test is anisotropy/);
        // A significant peak still counts, with or without the map: its tier is then the neighbouring resolution's call.
        expect(summarizeOrientation({ ...payload, peakSignificance: 4.1 }, null).facts.direction).toMatchObject({ significant: true, tier: 'hint', because: 'unchecked' });
    });

    it('cluster summary: "LESS distorted" does not deny a distortion the axis families show (Jahn–Teller octahedra)', () => {
        const built = buildCase(DEV_CASES.find((item) => item.id === 'dev-jahn-teller'), { partials: false });
        const { checks } = summarizeClusters(clusterDistortion(siteDisplacementsFromRmc6f(built.rmc6f), 'F', [2.5, 3.25]));
        const less = checks.find((check) => /LESS distorted/.test(check.text));
        expect(less.text).toMatch(/yet more clusters than by chance are (elongated|compressed) along <100>/);
        expect(less.text).not.toMatch(/no correlated shape distortion/);
        expect(checks.some((check) => /^More clusters are (elongated|compressed) along <100>/.test(check.text))).toBe(true);
    });

    it('cluster summary: breathing is size, not shape; split sites are named (review L2)', async () => {
        // Mo3 triangles whose size fluctuates collectively (sd 4 %), shape
        // regular: the engine reads the shape at each cluster's own size
        // (its tests pin the decision), and the tool says so.
        const breathing = buildCase(DEV_CASES.find((item) => item.id === 'dev-breathing'), { partials: false });
        const ask = (built) => inProcessEngine(built.rmc6f);
        const triangles = buildCopilotTools({ request: ask(breathing), structure: null, elements: ['Mo', 'O'] })
            .find((tool) => tool.name === 'analyze_clusters');
        const { data, checks, facts } = await triangles.run({ element: 'Mo', r_min: 2.4, r_max: 3.21 });
        expect(Math.abs(data.local.ladder_width_A.z)).toBeLessThan(3);
        expect(checks.find((check) => check.level === 'ok').text).toMatch(/^No cluster shape distortion beyond independent atoms \(at each cluster's own size\)/);
        expect(checks.some((check) => /^The clusters breathe: their size \(mean edge\) fluctuates \d+ % more/.test(check.text))).toBe(true);
        expect(checks.some((check) => /LESS distorted|More clusters are/.test(check.text))).toBe(false);
        expect(facts.cluster).toMatchObject({ element: 'Mo', distorted: false, breathing: true, rigid: false, split: false });

        // Jahn–Teller F6 octahedra: the F sites have two positions each (the
        // engine finds them from its own clouds, with no second request), so
        // the null holds the distortion's amplitude; the pattern shows it.
        const jt = buildCase(DEV_CASES.find((item) => item.id === 'dev-jahn-teller'), { partials: false });
        const requests = [];
        const counting = (kind, params) => {
            requests.push(kind);
            return ask(jt)(kind, params);
        };
        const octahedra = buildCopilotTools({ request: counting, structure: null, elements: ['Cu', 'F', 'K'] })
            .find((tool) => tool.name === 'analyze_clusters');
        const split = await octahedra.run({ element: 'F', r_min: 2.5, r_max: 3.25 });
        expect(requests).toEqual(['clusters']);
        expect(split.data.split_member_sites.length).toBeGreaterThanOrEqual(3);
        expect(split.checks.find((check) => /^Split sites:/.test(check.text)).text).toMatch(/already holds the distortion's amplitude/);
        expect(split.checks.some((check) => /the split sites' positions combine in a pattern that keeps the size/.test(check.text))).toBe(true);
        expect(split.facts.cluster).toMatchObject({ distorted: true, split: true, rigid: false });
    });

    it('measure_symmetry_lowering: the coherent shift the 0.2 Å card hides, and none where there is none (review L4)', async () => {
        const tool = (id) => {
            const built = buildCase(DEV_CASES.find((item) => item.id === id), { partials: false });
            const parsed = structureFromRmc6f({ path: `${id}.rmc6f`, text: built.rmc6f });
            return buildCopilotTools({ request: null, structure: parsed, elements: [] }).find((entry) => entry.name === 'measure_symmetry_lowering');
        };
        // Every Ta shifted 0.07 Å along [001] (P4mm): at 0.2 Å the card says Pm-3m.
        const lowering = await tool('dev-symmetry-lowering').run({});
        expect(lowering.data.parent).toMatchObject({ tolerance_A: 0.2, space_group: 'Pm-3m' });
        expect(lowering.data.lower.space_group).toBe('P4mm');
        expect(lowering.data.sites[0]).toMatchObject({ element: 'Ta', above_noise_floor: true, nearest_low_index: { uvw: [0, 0, 1] } });
        expect(Math.abs(lowering.data.sites[0].shift_A - 0.07)).toBeLessThan(0.01);
        expect(lowering.data.sites.slice(1).every((site) => !site.above_noise_floor)).toBe(true);
        expect(lowering.checks[0].text).toMatch(/^Ta shifted 0\.0\d+ Å along \[0 0 1\] \([\d.]+° off\) from the Pm-3m positions .* \(the lower group P4mm at 0\.0\d+ Å\)/);
        expect(lowering.checks[1].text).toBe('Pm-3m → P4mm loses the inversion centre and becomes polar.');
        expect(lowering.facts.lowering).toMatchObject({ parent: 'Pm-3m', lower: 'P4mm', shifted: [{ element: 'Ta', direction_uvw: [0, 0, 1] }] });
        // Thermal motion only: nothing above the noise floor.
        const none = await tool('dev-thermal-null').run({});
        expect(none.facts.lowering.shifted).toEqual([]);
        expect(none.checks[0].text).toMatch(/^No site is shifted from the Pm-3m positions above the 0\.0\d+ Å noise floor/);
        expect(summarizeSymmetryLowering(null, null).checks[0].level).toBe('fail');
    });

    it('modulation sentences: correlation between cells at a general wavevector (review L4)', () => {
        // q = (3/8, 0, 0) on an 8-cell axis: neither a zone-boundary point nor a long wave.
        const config = buildConfiguration({
            cell: [4, 4, 4], supercell: [8, 8, 8], seed: 11,
            sites: [{ el: 'Ti', frac: [0.5, 0.5, 0.5] }, { el: 'O', frac: [0.5, 0.5, 0] }],
            shift: (index, _, rng, n) => {
                const thermal = [0, 1, 2].map(() => 0.06 * Math.sqrt(-2 * Math.log(rng() || 1e-12)) * Math.cos(2 * Math.PI * rng()));
                return index === 0 ? [thermal[0], thermal[1], thermal[2] + 0.08 * Math.cos(2 * Math.PI * 0.375 * n[0])] : thermal;
            }
        });
        const parsed = siteDisplacementsFromRmc6f(config.text);
        const unitCell = parsed.latticeVectors.map((row, axis) => row.map((value) => value / parsed.supercell[axis]));
        const { checks, facts, data } = summarizeModulations(displacementModulations(parsed), { unitCell });
        expect(facts.modulation.ordered).toEqual([]);
        expect(facts.modulation.general).toEqual([{ element: 'Ti', q: [expect.closeTo(0.375, 6), 0, 0] }]);
        // The mode's polarisation (plan item 4.3): the planted z, named as its low-index direction.
        expect(checks.find((check) => /^Correlated Ti displacements between cells at q = \(0\.375, 0, 0\)/.test(check.text)).text)
            .toMatch(/against independent cells \(corrected over \d+ compared modes\) — order at a general wavevector .* not a cell doubling, polarised along \[0 0 1\] \([\d.]+° off; \d+ % of the power at q\)\.$/);
        const ti = data.elements.find((entry) => entry.element === 'Ti');
        expect(ti.strongest[0][3]).not.toBeNull();
        expect(ti.polarisation).toEqual([{ q: '(0.375, 0, 0)', uvw: [expect.any(Number), expect.any(Number), 1], share: expect.any(Number), nearest_low_index: { uvw: [0, 0, 1], off_deg: expect.any(Number) } }]);
        expect(ti.polarisation[0].nearest_low_index.off_deg).toBeLessThan(10);
        expect(data.note).toMatch(/ polarisation: each ordered point's displacement direction/);
        // No ordered point, no polarisation rows and no word of them.
        expect(data.elements.find((entry) => entry.element === 'O').polarisation).toBeUndefined();
    });

    // A dev case's engine tools (the run's own engine, in-thread).
    const devTools = (id) => {
        const built = buildCase(DEV_CASES.find((item) => item.id === id), { partials: false });
        const parsed = structureFromRmc6f({ path: `${id}.rmc6f`, text: built.rmc6f });
        const runElements = Object.keys(parsed.elementCounts).sort();
        return Object.fromEntries(buildCopilotTools({ request: inProcessEngine(built.rmc6f), structure: parsed, elements: runElements })
            .map((tool) => [tool.name, tool]));
    };

    it('analyze_modulations: an ordered point\'s polarisation, as a [u v w] and its nearest low-index direction (plan item 4.3)', async () => {
        // dev-zone-boundary: Ti ±0.1 Å along [0 0 1] at (0, 0, ½); one site
        // over 512 cells, so 1.5° of sampling error per component (this seed:
        // 5.5° off, the PC1 A+ read before: 6.0°).
        const { data, checks, facts } = await devTools('dev-zone-boundary').analyze_modulations.run({});
        const ti = data.elements.find((entry) => entry.element === 'Ti');
        expect(ti.polarisation).toEqual([{
            q: '(0, 0, ½)', uvw: [-0.05, 0.09, 1], share: 1, nearest_low_index: { uvw: [0, 0, 1], off_deg: 5.5 }
        }]);
        expect(checks[0].text).toBe('Ordered Ti displacements at q = (0, 0, ½): 498× the median power, > 8σ against independent '
            + 'cells (corrected over 21 zone-boundary points) — a superstructure doubling the cell along c, polarised along '
            + '[0 0 1] (5.5° off; 100 % of the power at q).');
        // The decoy long wave and the other elements carry no polarisation row: none is ordered.
        expect(data.elements.filter((entry) => entry.polarisation).map((entry) => entry.element)).toEqual(['Ti']);
        // facts.modulation keeps its shape.
        expect(withoutLongWaves(facts.modulation)).toEqual({ elements: ['O', 'Sr', 'Ti'], ordered: [{ element: 'Ti', q: [0, 0, 0.5] }], general: [] });
        // Its own result budget holds it whole, with room for a fourth element.
        expect(devTools('dev-zone-boundary').analyze_modulations.resultBudget).toBe(MODULATION_RESULT_BUDGET);
        expect(JSON.stringify({ ref: 'r1', checks, data }).length).toBeLessThan(MODULATION_RESULT_BUDGET - 1000);
    });

    it('F2: a σ just below the 3σ bar is never printed as 3σ beside a "no order" verdict (the fixture\'s weak doubling)', () => {
        // The modulations fixture's weak doubling: Nb at (0, 0, ½), 2.99σ over
        // the 21 zone-boundary points against the independent-cell null (F1).
        // Its usual rounding (3.0 in the row, "3σ" in the sentence) would read
        // the bar. (Until F1 the known answer was dev-weak-order-b at 2.96σ,
        // which the calibrated null read at 5.6σ until the pair was re-set at
        // protocol 2026-10-19.19.)
        const weak = modulationsFixture.cases.find((entry) => entry.name.startsWith('weak doubling'));
        const synthetic = summarizeModulations(displacementModulations(siteDisplacementsFromRmc6f(weak.text)));
        expect(synthetic.checks[0].text).toBe('No order that doubles the cell: no zone-boundary point stands out of the diffuse background '
            + '(the strongest, Nb at (0, 0, ½), is 4.4× the median, 2.99σ after the correction: below the 3σ bar).');
        expect(synthetic.data.elements.find((entry) => entry.element === 'Nb').zone_boundary[0]).toEqual(['(0, 0, ½)', 4.4, 95.5, 2.99]);
        expect(synthetic.data.elements.every((entry) => !entry.polarisation)).toBe(true);
        // A ratio just below its bar reads below it too: dev-thermal-null's Ti
        // at (½, 0, 0) is 2.9976× the median (it read 3).
        return devTools('dev-thermal-null').analyze_modulations.run({}).then((thermal) => {
            const ti = thermal.data.elements.find((entry) => entry.element === 'Ti').zone_boundary.find((cells) => cells[0] === '(½, 0, 0)');
            expect(ti[1]).toBe(2.998);
        });
    });

    it('diffuse order (plan item 4.4): antiphase is short-range order, said per element; in phase is one note; a row per element', () => {
        const run = (prefix) => summarizeModulations(displacementModulations(siteDisplacementsFromRmc6f(
            modulationsFixture.cases.find((entry) => entry.name.startsWith(prefix)).text
        )));
        const anti = run('diffuse order in antiphase');
        const said = anti.checks.filter((check) => /^Short-range order between cells/.test(check.text));
        expect(said).toHaveLength(1);
        expect(said[0]).toEqual({
            level: 'ok',
            text: 'Short-range order between cells: Nb displacements in neighbouring cells [1 0 0] apart move in antiphase (correlation −0.29; '
                + 'the neighbour-cell pattern 3.7σ against independent cells, corrected over 2 elements), the power spread over many q toward '
                + 'the zone boundary with no single mode standing out — order that alternates between cells over a short range, not a '
                + 'long-range superstructure.'
        });
        expect(anti.data.elements.find((entry) => entry.element === 'Nb').diffuse).toEqual(['[1 0 0]', -0.29, 3.7]);
        expect(anti.data.note).toMatch(/ diffuse is \[lag, correlation, sigma\]: /);
        // No single mode is ordered: the per-mode tests say no order, the facts hold none.
        expect(withoutLongWaves(anti.facts.modulation)).toEqual({ elements: ['Ag', 'Nb'], ordered: [], general: [] });
        // The diffuse verdict in the facts (the local-order interview, 2026-10-24): antiphase, order between cells.
        expect(anti.facts.modulation.diffuse).toEqual([{ element: 'Nb', phase: 'antiphase', lag: [1, 0, 0], correlation: -0.29, sigma: 3.67 }]);
        const inPhase = run('diffuse order in phase');
        const together = inPhase.checks.find((check) => /correlated in phase/.test(check.text));
        expect(together.level).toBe('note');
        // Correlated motion, not order (the local-order interview, 2026-10-24).
        expect(together.text).toBe('Nb displacements are correlated in phase between neighbouring cells (+0.47 between cells [0 0 1] apart, 4.6σ against '
            + 'independent cells): the power beyond the long waves leans toward the zone centre — neighbouring cells moving together '
            + '(correlated motion; as RMC\'s long waves and acoustic-like thermal motion give), not order.');
        expect(inPhase.facts.modulation.diffuse).toEqual([{ element: 'Nb', phase: 'in_phase', lag: [0, 0, 1], correlation: 0.47, sigma: 4.6 }]);
        // The one reading of the verdict: antiphase is order, in phase correlated motion.
        const verdictOf = (result, element) => result.facts.modulation.diffuse.find((item) => item.element === element);
        expect(verdictOf(anti, 'Nb').phase).toBe('antiphase');
        expect([isDiffuseOrder({ because: 'correlated_antiphase' }), isDiffuseOrder({ because: 'correlated_in_phase' }), isDiffuseOrder(null)]).toEqual([true, false, false]);
        expect([isCorrelatedMotion({ because: 'correlated_in_phase' }), isCorrelatedMotion({ because: 'correlated_antiphase' })]).toEqual([true, false]);
        // Too few compared modes (a 4 × 4 × 4 grid): no row, no word.
        const small = run('doubled (4, 4, 4)');
        expect(small.data.elements.every((entry) => entry.diffuse === undefined)).toBe(true);
        expect(small.data.note).not.toMatch(/diffuse is/);
    });

    it('diffuse order: a correlation just below its 0.1 bar is never printed onto it (F2\'s rule), in either sign', () => {
        const rules = { ratio: 3, sigma: 3, longWaveRatio: 5, longWaveQ: 0.25, sigmaMax: SIGMA_MAX, diffuseSigma: 3, diffuseCorrelation: 0.1 };
        const finding = (answer, because, decidedBy = [], nearest = null) => ({ answer, because, decidedBy, nearest });
        const entry = (element, correlation) => ({
            element, sites: 1, medianPower: 1, comparedModes: 90, zoneBoundary: [], strongest: [],
            diffuse: { modes: 90, df: 13, chiSquare: 40, sigma: 3.5, correlations: [], lag: [1, 0, 0], correlation, phase: correlation > 0 ? 'in_phase' : 'antiphase' },
            verdict: {
                cellDoubling: finding(null, 'untestable'), generalOrder: finding(null, 'no_general_mode'), longWave: finding(null, 'undefined_statistic'),
                diffuseOrder: { answer: false, because: 'below_correlation', evidence: [] }
            }
        });
        const { data, checks } = summarizeModulations({
            supercell: [6, 6, 6], wavevectors: 215, untestable: [], rules,
            family: { zoneBoundaryPoints: 0, comparedModes: 180, diffuse: 3, elements: ['A', 'B', 'C'] },
            elements: [entry('A', 0.0996), entry('B', -0.09999999), entry('C', -0.0996)]
        });
        expect(data.elements.map((item) => item.diffuse)).toEqual([['[1 0 0]', 0.0996, 3.5], ['[1 0 0]', '>-0.1', 3.5], ['[1 0 0]', -0.0996, 3.5]]);
        // Below the correlation bar: nothing said.
        expect(checks.some((check) => /neighbouring cells/.test(check.text))).toBe(false);
    });

    it('F2: nearer the bar than six significant digits reads "<3"; at or above the bar, the usual rounding', () => {
        const bar = { ratio: 3, sigma: 3 };
        const rules = { ratio: 3, sigma: 3, longWaveRatio: 5, longWaveQ: 0.25, sigmaMax: SIGMA_MAX };
        const point = (q, ratio, sigma, ordered, because) => ({ q, ratio, percentile: 99, rank: 1, kind: 'zone_boundary', sigma, ordered, because, bar, polarisation: null });
        const finding = (answer, because, decidedBy = [], nearest = null) => ({ answer, because, decidedBy, nearest });
        const near = point([0.5, 0, 0], 2.9999999, 2.99999999, false, 'below_ratio');
        const payload = {
            supercell: [4, 4, 4], wavevectors: 63, untestable: [], rules,
            family: { zoneBoundaryPoints: 7, comparedModes: 22, elements: ['Nb'] },
            elements: [{
                element: 'Nb', sites: 1, medianPower: 1, comparedModes: 22,
                zoneBoundary: [near, point([0, 0, 0.5], 3.04, 3.04, true, 'ordered'), point([0, 0.5, 0], 2.95, -1, false, 'below_ratio')],
                strongest: [],
                verdict: {
                    cellDoubling: finding(false, 'no_ordered_point', [], { q: near.q, ratio: near.ratio, sigma: near.sigma, because: near.because }),
                    generalOrder: finding(null, 'no_general_mode'),
                    longWave: finding(null, 'undefined_statistic')
                }
            }]
        };
        const { data, checks } = summarizeModulations(payload);
        expect(data.elements[0].zone_boundary).toEqual([['(½, 0, 0)', '<3', 99, '<3'], ['(0, 0, ½)', 3, 99, 3], ['(0, ½, 0)', 2.95, 99, -1]]);
        expect(checks[0].text).toBe('No order that doubles the cell: no zone-boundary point stands out of the diffuse background '
            + '(the strongest, Nb at (½, 0, 0), is < 3× the median, < 3σ after the correction: below the 3× and 3σ bars).');
    });

    it('F3: naming one element corrects over every element\'s points, so 2.99σ stays "no order" (the fixture\'s weak doubling)', async () => {
        // Corrected over Nb's own 7 points the same point reads 3.31σ, "ordered".
        const weak = modulationsFixture.cases.find((entry) => entry.name.startsWith('weak doubling'));
        const parsed = siteDisplacementsFromRmc6f(weak.text);
        const every = summarizeModulations(displacementModulations(parsed));
        const named = summarizeModulations(displacementModulations(parsed, 'Nb'));
        expect(named.checks[0].text).toBe(every.checks[0].text);
        expect(named.data.elements.map((entry) => entry.element)).toEqual(['Nb']);
        expect(named.data.elements[0]).toEqual(every.data.elements.find((entry) => entry.element === 'Nb'));
        expect(named.data.note).toContain('corrected over all 21 zone-boundary points of the configuration\'s 3 elements, whichever the call names');
        expect(withoutLongWaves(named.facts.modulation)).toEqual({ elements: ['Nb'], ordered: [], general: [] });
        // dev-weak-order-b (F3's case until F1; below the bar again since its
        // re-set, protocol 2026-10-19.19): the same Nb data and the same "no
        // order" whether or not the call names it.
        const tools = devTools('dev-weak-order-b');
        const all = await tools.analyze_modulations.run({});
        const nb = await tools.analyze_modulations.run({ element: 'Nb' });
        expect(nb.data.elements[0]).toEqual(all.data.elements.find((entry) => entry.element === 'Nb'));
        expect(nb.checks[0].text).toBe(all.checks[0].text);
        expect(nb.checks[0].text).toMatch(/^No order that doubles the cell: .* \(the strongest, Nb at \(½, ½, 0\), is 7\.7× the median, 2\.6σ after the correction\)\.$/);
        expect(withoutLongWaves(nb.facts.modulation)).toEqual({ elements: ['Nb'], ordered: [], general: [] });
    });

    it('cluster summary: other_sizes never lists the analysed kind, on a tie too (review 2026-10-12 #17)', () => {
        const { text } = clustersFixture.cases.find((entry) => entry.name === 'tie');
        const payload = clusterDistortion(siteDisplacementsFromRmc6f(text), 'Mo', [1.8, 2.2]);
        expect(payload.kinds[0]).toMatchObject({ members: 2, clusters: 64 });
        const { data } = summarizeClusters(payload);
        expect(data.clusters).toMatchObject({ members: 2, count: 64 });
        expect(data.clusters.other_sizes).toEqual([{ members: 3, count: 64 }]);
    });

    it('symmetry checks: not analysed, undetermined, lower bound', () => {
        expect(summarizeSymmetry({ skipped: true, reason: 'too many', spaceGroup: 'not analysed', orbits: [] }, 0.2).checks[0])
            .toEqual({ level: 'warn', text: 'Not analysed: too many' });
        expect(summarizeSymmetry({ spaceGroup: 'undetermined', orbits: [] }, 0.2).checks[0].level).toBe('note');
        expect(summarizeSymmetry({ spaceGroup: '≥ -43m', orbits: [] }, 0.2).checks[0].text).toMatch(/lower bound/);
        expect(summarizeSymmetry(null, 0.2).checks[0].level).toBe('fail');
    });
});

// The method advice in the engine tools (llm copilot/method.js, plan item
// 1.8): the validation's arm C (method 'off') reads each description without
// it and each check without it — a refusal still refuses, a fact stays. With
// method 'full' (the dock, arm B) every text is as before; the model-visible
// snapshots pin that, and arm C's tools (harness/tools.arm-C.json).
describe('the engine tools\' method advice: what arm C reads without it', () => {
    // Every tool the Copilot offers a model, by name.
    const TOOL_NAME = /\b(?:read_run_data|assess_convergence|find_gr_peaks|compare_fit|list_sites|analyze_[a-z_]+|compute_bond_angles|detect_symmetry|measure_symmetry_lowering|ask_user|read_skill)\b/g;
    const toolNames = (text) => text.match(TOOL_NAME) || [];

    it('each description keeps what the tool does and returns: no other tool named but site_ref\'s source', () => {
        const advised = Object.values(tools).filter((tool) => tool.method != null).map((tool) => tool.name);
        expect(advised).toEqual([
            'list_sites', 'compute_bond_angles', 'polyhedral_distortion', 'analyze_clusters', 'analyze_modulations', 'detect_symmetry',
            'measure_symmetry_lowering'
        ]);
        for (const tool of Object.values(tools)) {
            const off = toolDescription(tool, 'off');
            expect(off).toBe(tool.description);
            // site_ref's values are list_sites' refs: the parameter's meaning, not advice.
            expect(toolNames(off)).toEqual(tool.name === 'analyze_displacement_directions' ? ['list_sites'] : []);
        }
        expect(toolDescription(tools.compute_bond_angles, 'full')).toMatch(/tetrahedron\. Use the whole first coordination shell \(find_gr_peaks' first_shell\.window_A\): /);
        expect(toolDescription(tools.analyze_clusters, 'full'))
            .toContain('in the average structure (take the window from find_gr_peaks: first_shell.window_A of that element pair). Every cluster');
        const [{ after, text }] = detectMethod;
        expect(toolDescription(tools.detect_symmetry, 'full')).toBe(detectDescription.replace(after, after + text));
        // The refusal stays stated in arm C: on window_confirmed.
        expect(tools.compute_bond_angles.parameters.properties.window_confirmed.description).toMatch(/A window that cuts the coordination shell is refused unless it is set\./);
        // polyhedral_distortion: what it computes alone in arm C; where the
        // window comes from, which questions need it and how to read it, in B.
        expect(tools.polyhedral_distortion.parameters.properties.window_confirmed)
            .toEqual(tools.compute_bond_angles.parameters.properties.window_confirmed);
        const full = toolDescription(tools.polyhedral_distortion, 'full');
        expect(full).toContain('within [r_min, r_max] Å (the whole first shell: find_gr_peaks\' first_shell.window_A), for the centres');
        expect(full).toMatch(/\(the site means\)\. Use it for octahedra or tetrahedra, isolated or sharing corners, edges or faces /);
        expect(full).toMatch(/one only the configuration's polyhedra show is local \(thermal motion alone raises DI, ⟨λ⟩ and σ²θ\)\.$/);
        expect(toolDescription(tools.polyhedral_distortion, 'off')).not.toMatch(/Use it|find_gr_peaks|static|local|thermal/);
    });

    it('analyze_clusters: finite clusters only; an extended network goes to polyhedral_distortion only where the run offers it (the coordination-shells interview, 2026-10-24)', () => {
        // The tools as built: polyhedral_distortion is offered, so the advice names it.
        expect(Object.keys(tools)).toContain('polyhedral_distortion');
        expect(tools.analyze_clusters.method).toEqual(clusterMethod({ polyhedra: true }));
        expect(toolDescription(tools.analyze_clusters, 'full')).toMatch(/have no finite clusters for its null: use polyhedral_distortion\.$/);
        // Not offered, the advice names no tool the model lacks.
        const without = toolDescription({ ...tools.analyze_clusters, method: clusterMethod({ polyhedra: false }) }, 'full');
        expect(without).toMatch(/ Use it for finite clusters \(dimers, trimers, M4 tetrahedra, isolated polyhedra\): their distortion, Jahn–Teller, dimerization or trimerization; single-site displacement directions cannot show these\. Corner-sharing polyhedra or another extended network have no finite clusters for its null\.$/);
        expect(without).not.toMatch(/polyhedral_distortion/);
        // Arm C reads neither.
        expect(toolDescription({ ...tools.analyze_clusters, method: clusterMethod({ polyhedra: true }) }, 'off')).toBe(tools.analyze_clusters.description);
    });

    it('compute_bond_angles: the cut-window refusal still refuses; only which window to use goes', async () => {
        const cut = await tools.compute_bond_angles.run({ end1: 'Se', apex: 'Ta', end2: 'Se', r12_min: 2.3, r12_max: 2.7 });
        const [check] = cut.checks;
        expect(checkText(check, 'full')).toBe(check.text);
        expect(checkText(check, 'off')).toBe('Refused: The window cuts the first Ta–Se shell: it holds 3.75 Se per Ta (shell_ab.cn_in_window) of the shell\'s 6 '
            + '(shell_ab.cn, in shell_ab.window_A), fewer by at least max(0.5, 15 % of the shell\'s CN). If the user wants this window, ask them (ask_user) '
            + 'and call again with window_confirmed: true.');
        expect(cut.data.refused).toMatch(/cuts the coordination shell/);
    });

    it('compute_bond_angles: no angles — the failure and the plain remedy, not where the window comes from', async () => {
        const { checks } = await tools.compute_bond_angles.run({ end1: 'Ta', apex: 'Ta', end2: 'Ta', r12_min: 0.1, r12_max: 0.5 });
        expect(checks[0].text).toBe('No angles: no central atom has two neighbours in the window(s). Widen the window '
            + '(find_gr_peaks gives the whole first shell, first_shell.window_A) or check the elements.');
        expect(checkText(checks[0], 'off')).toBe('No angles: no central atom has two neighbours in the window(s). Widen the window or check the elements.');
    });

    it('analyze_displacement_directions: a pooled map keeps its caveat; which analysis to run instead goes', async () => {
        const pooled = await tools.analyze_displacement_directions.run({ element: 'Ta', frequency: 4 });
        const note = pooled.checks.find((check) => /^Pooled over/.test(check.text));
        expect(note.text).toMatch(/cluster distortion\. Test single sites \(site_ref\), or analyze_clusters for a cluster's shape\.$/);
        expect(checkText(note, 'off')).toBe('Pooled over 16 sites. Where their local axes differ (the four vertices of a tetrahedral cluster), a direction '
            + 'each site prefers in its own frame cancels here, so an isotropic pooled map is not evidence against a per-site or cluster distortion.');
    });

    it('the reading hints that name no tool are method too: arm C reads the point group\'s facts and the octahedron counts alone', async () => {
        const symmetry = await tools.detect_symmetry.run({ tolerance_A: 0.2 });
        const pointGroup = symmetry.checks.find((check) => /^Point group/.test(check.text));
        expect(checkText(pointGroup, 'full')).toBe('Point group -43m: cubic; no inversion centre; achiral (not a Sohncke group); non-polar. '
            + 'Take inversion, chirality and polarity from this, not from memory.');
        expect(checkText(pointGroup, 'off')).toBe('Point group -43m: cubic; no inversion centre; achiral (not a Sohncke group); non-polar.');
        const whole = await tools.compute_bond_angles.run({ end1: 'Se', apex: 'Ta', end2: 'Se', r12_min: 2.33, r12_max: 2.97 });
        const octahedron = whole.checks.find((check) => /^Raw counts deplete/.test(check.text));
        expect(octahedron.text).toMatch(/at 90°\. Read the shape from histogram_10deg_sin_corrected \(1 = random directions\), not from the raw modes\.$/);
        expect(checkText(octahedron, 'off')).toMatch(/^Raw counts deplete angles near 180° \(as sin θ\): .* against an ideal octahedron's 20 % trans at 180° and 80 % cis at 90°\.$/);
    });

    it('analyze_clusters: the window\'s failures and the split sites\' caveat, without which window or analysis', () => {
        const extended = CLUSTER_SENTENCES['window.extendedNetwork'].extended_network({ element: 'O', lo: 2.4, hi: 3.13 });
        expect(extended.text).toBe('The 2.4–3.13 Å window links the O atoms into an extended network (chains or a 3-D net), not finite clusters: '
            + 'narrow it to the intra-cluster bond (find_gr_peaks: first_shell.window_A of O-O).');
        expect(checkText(extended, 'off')).toBe('The 2.4–3.13 Å window links the O atoms into an extended network (chains or a 3-D net), not finite clusters: narrow it.');
        const none = CLUSTER_SENTENCES['window.extendedNetwork'].no_clusters({ element: 'Ta', lo: 0.1, hi: 0.5 });
        expect(none.text).toBe('No two Ta sites of the average structure lie 0.1–0.5 Å apart: no clusters. Widen the window (find_gr_peaks gives the Ta-Ta first shell).');
        expect(checkText(none, 'off')).toBe('No two Ta sites of the average structure lie 0.1–0.5 Å apart: no clusters. Widen the window.');
        const split = CLUSTER_SENTENCES.splitMemberSites.half_or_more_split({ verdict: { splitMemberSites: { sites: [3, 5], memberSites: [3, 5, 7] } } });
        expect(split.text).toMatch(/does not make the clusters regular\. Read the pattern \(axis families, trigonality\), the partial g\(r\) shell \(find_gr_peaks\) and the bond angles\.$/);
        expect(checkText(split, 'off')).toMatch(/^Split sites: 2 of the 3 member sites \(3, 5\) have two positions .* does not make the clusters regular\.$/);
        for (const check of [extended, none, split]) expect(toolNames(checkText(check, 'off'))).toEqual([]);
    });

    it('analyze_modulations: the long-wave and in-phase notes keep their facts and limits; arm C reads them without what the pattern is evidence of', async () => {
        // A causal explanation is an inference (as in the domain rules): arm C
        // drops it, and keeps the definition and the limit. Arm B reads each
        // note byte for byte as before (the Demo's tool-result snapshots).
        const { checks } = await tools.analyze_modulations.run({});
        const longWaves = checks.filter((check) => /strongest mode is a long-wavelength wave/.test(check.text));
        expect(longWaves.map((check) => check.text)).toEqual([
            'Ga\'s strongest mode is a long-wavelength wave, q = (0.2, 0, 0) at 13× the median: box-scale displacement correlations '
                + '(common in RMC), not a crystallographic superstructure.',
            'Se\'s strongest mode is a long-wavelength wave, q = (0.1, 0.2, -0.1) at 33× the median: box-scale displacement correlations '
                + '(common in RMC), not a crystallographic superstructure.',
            'Ta\'s strongest mode is a long-wavelength wave, q = (0.1, 0.2, -0.1) at 13× the median: box-scale displacement correlations '
                + '(common in RMC), not a crystallographic superstructure.'
        ]);
        for (const check of longWaves) {
            expect(check.level).toBe('note');
            expect(checkText(check, 'full')).toBe(check.text);
            expect(checkText(check, 'off')).toBe(check.text.replace(' (common in RMC)', ''));
            expect(checkText(check, 'off')).toMatch(/× the median: box-scale displacement correlations, not a crystallographic superstructure\.$/);
        }
        const together = checks.find((check) => /correlated in phase/.test(check.text));
        expect(together.level).toBe('note');
        // Correlated motion, not order (the local-order interview, 2026-10-24): arm C reads the user's words alone.
        expect(checkText(together, 'full')).toBe('Ga, Se and Ta displacements are correlated in phase between neighbouring cells (the strongest, Se, '
            + '+0.22 between cells [0 0 1] apart, > 8σ against independent cells): the power beyond the long waves leans toward the zone '
            + 'centre — neighbouring cells moving together (correlated motion; as RMC\'s long waves and acoustic-like thermal motion give), not order.');
        expect(checkText(together, 'off')).toBe('Ga, Se and Ta displacements are correlated in phase between neighbouring cells (the strongest, Se, '
            + '+0.22 between cells [0 0 1] apart, > 8σ against independent cells): the power beyond the long waves leans toward the zone '
            + 'centre — neighbouring cells moving together (correlated motion), not order.');
        // The sentences themselves, as any engine payload reaches them: the
        // same advice, listed apart (methodCheck).
        expect(MODULATION_SENTENCES.longWave.long_wave_dominates({ element: 'Sr', mode: { q: [0.125, 0, 0], ratio: 100 } }).method)
            .toEqual([' (common in RMC)']);
        expect(MODULATION_SENTENCES.diffuseOrder.correlated_in_phase({
            elements: ['Nb'], strongest: 'Nb', diffuse: { correlation: 0.3, lag: [0, 0, 1], sigma: 5 }
        }).method).toEqual(['; as RMC\'s long waves and acoustic-like thermal motion give']);
        // Every other modulation check carries no advice: arm C reads it whole.
        checks.filter((check) => check !== together && !longWaves.includes(check))
            .forEach((check) => expect(checkText(check, 'off'), check.text).toBe(check.text));
    });
});

describe('waves on shared sites', () => {
    const a = [.5,0,0], b = [0,.5,0], c = [0,0,.5], ab = [.5,.5,0], ac = [.5,0,.5], long = [0,1/6,0];
    const wave = (q, ...others) => ({ wavevectors: [q, ...others], firstJudged: true, amplitudeA: null });
    const box = (name) => modulationsFixture.cases.find((item) => item.name === name).expected[0];
    const row = { ...box('minority').sharedSites[0], site: 3, waves: [{ ...wave(c), amplitudeA: { vector: [0,0,.201], error: .006 } }] };
    const summary = (patch = {}, supercell = [6,6,6]) =>
        summarizeModulations({ ...box('minority'), supercell, sharedSites: [{ ...row, ...patch }] });
    const text = (result) => result.checks.map((check) => check.text).join(' ');
    const say = (...args) => text(summary(...args));
    const pattern = 'The displacements of Cu on site 3 follow a wave pattern (p ≤ 0.0001 for a pattern of any wavevector)';
    const warning = 'Neighbouring atoms that move together can look the same. A few atoms that jump, or move far more than the rest, can give a wrong wavevector or a wave that is not there.';
    const neighbours = 'Order between neighbouring cells is not tested on shared sites.';
    it('says the pattern, signed doubling size and uncertainty, note and limits once', () => {
        expect(say()).toBe(`${pattern}, most like q = (0, 0, ½): 0.201 ± 0.006 Å. ${warning} ${neighbours}`);
        expect(summary().data.note).toContain("On a shared site, each element is tested on its own atoms, from their own mean position. The mean positions of the elements are not compared.");
        expect(summary().data.shared_sites[0].waves[0].amplitude_A.vector).toEqual([0,0,.201]);
        expect(tools.analyze_modulations.description).toContain("On a site shared by several elements, each element's own atoms are followed.");
        expect(text(summarizeModulations(box('opposite'))).split(warning)).toHaveLength(2);
    });
    it('explains directionless sizes once within the result budget', () => {
        const payload = box('circle');
        // One long and seven shorter waves fit before the size explanation.
        const [circle] = payload.sharedSites;
        const short = { ...circle, outcome: 'found', waves: [{ ...circle.waves[0], wavevectors: [[1/3,0,0]] }] };
        const sharedSites = Array.from({ length: 8 }, (_, i) => ({ ...(i ? short : circle), site: i+1 }));
        const result = summarizeModulations({ ...payload, sharedSites });
        const message = toolMessage(result, { budget: MODULATION_RESULT_BUDGET, ref: 'r1' });
        expect(message.content.match(/A size without a direction/g)).toHaveLength(1);
        expect(message.content).toContain('peak on a line or ≈1.4× a circle’s radius');
        expect(message.data.shared_sites).toHaveLength(8);
        expect(message.content.length).toBeLessThanOrEqual(MODULATION_RESULT_BUDGET);
    });
    it('keeps the Fourier rows when a shared size fills the remaining space', () => {
        const payload = box('second_site');
        const elements = ['Cu', 'O'].map((element, i) => ({ ...payload.elements[0], element, sites: 40,
            siteRefs: Array.from({ length: 40 }, (_, j) => 2 + 40*i + j) }));
        const result = summarizeModulations({ ...payload, elements, sharedSites: [box('circle').sharedSites[0]] });
        const message = toolMessage(result, { budget: MODULATION_RESULT_BUDGET, ref: 'r1' });
        expect(message.data.elements).toEqual(result.data.elements);
        expect(message.data.shared_sites).toEqual(result.data.shared_sites);
        expect(message.content.length).toBeLessThanOrEqual(MODULATION_RESULT_BUDGET);
    });
    it('names alternatives and marks an unjudged leader', () => {
        expect(say({ waves: [wave(a,ac,c)] })).toContain('most like q = (½, 0, 0); (½, 0, ½) and (0, 0, ½) cannot be ruled out. No amplitude is given, because the wavevector is not certain.');
        expect(say({ waves: [{ ...wave([.5,1/3,0],a), firstJudged: false }] })).toContain('most like q = (½, ⅓, 0) (this wavevector itself could not be judged); (½, 0, 0) cannot be ruled out.');
        expect(text(summarizeModulations(box('parity_pair')))).not.toContain('could not be judged');
    });
    it('says multiple sizes, uncertainty and the six-wave limit', () => {
        const first = { ...wave(a), amplitudeA: { vector: [.1,0,0], error: .007 } };
        const second = { ...wave(b), amplitudeA: { vector: [0,.06,0], error: .007 } };
        expect(say({ waves: [first,second] })).toContain('follow 2 wave patterns (p ≤ 0.0001 for a pattern of any wavevector). The first is most like q = (½, 0, 0): 0.100 ± 0.007 Å. The second is most like q = (0, ½, 0): 0.060 ± 0.007 Å.');
        expect(say({ waves: [wave(a),wave(b,[0,.5,.5])] })).toContain('The first is most like q = (½, 0, 0). The second is most like q = (0, ½, 0); (0, ½, ½) cannot be ruled out. No amplitudes are given, because one wavevector is not certain.');
        expect(say({ moreMayExist: true })).toContain('Six waves were fitted; more may exist.');
    });
    it('names a stronger wave and an untold pattern', () => {
        expect(say({ waves: [wave(b)], strongerNotJudged: { names: [a], than: b } })).toContain('(½, 0, 0) could not be judged, but explains more motion than q = (0, ½, 0). No amplitude is given.');
        expect(text(summarizeModulations(box('layers_one')))).toContain('There is also a wave pattern whose wavevector could not be told. No amplitude is given.');
        expect(text(summarizeModulations(box('parity_triple')))).toContain('explains more motion than q = (0, 0, ½).');
        expect(say({ waves: [wave([1/3,0,0])] })).toContain('No amplitude is given: Cu sits in too few different places to fix it.');
        expect(say({ outcome: 'not_named', pAnyWave: .0003, waves: [], wavevectorNotTold: true }))
            .toContain('(p ≤ 0.0003 for a pattern of any wavevector), but the test could not tell its wavevector.');
    });
    it('uses every name for long waves and periods reduced by axis', () => {
        expect(say({ waves: [wave(long)] })).toContain('most like the long wave q = (0, ⅙, 0); one period fills the box along b. The tool does not count waves this long as order that enlarges the cell.');
        expect(say({ waves: [wave(a,b,c,long)] })).toContain('and 1 more cannot be ruled out. The tool cannot tell whether this is a long wave or one that enlarges the cell.');
        expect(say({ waves: [wave([1/6,1/4,0])] }, [12,8,6])).toContain('every 6 cells along a and every 4 along b');
        expect(text(summarizeModulations(box('ninth')))).toContain('2 periods fill the box along a');
        expect(text(summarizeModulations(box('alias')))).toContain('cannot tell whether');
    });
    it('separates no wave, no test and no movement', () => {
        const quiet = { waves: [], pAnyWave: null };
        const reason = 'too few atoms, or badly placed ones, for this test.';
        expect(say({ ...quiet, outcome: 'not_found', notJudged: 70 })).toBe(`No wave was found for Cu on site 3. In the first test, 70 of 111 wavevectors could not be tested one by one for Cu on site 3: ${reason} A wave there can be missed. ${neighbours}`);
        expect(say({ ...quiet, outcome: 'not_testable', atoms: 12 })).toBe(`Cu on site 3 (12 atoms) could not be tested for a wave: ${reason} ${neighbours}`);
        expect(say({ ...quiet, outcome: 'below_limit' })).toBe(`The displacements of Cu on site 3 are below 0.0001 Å RMS: not tested. ${neighbours}`);
    });
    it.each(['first_site', 'second_site', 'both_sites'])('identifies each test on %s', (name) => {
        const output = summarizeModulations(box(name));
        expect(text(output)).toContain(name === 'first_site' ? 'Cu on site 2: No order' : 'Cu on site 2: Ordered Cu displacements');
        expect(text(output)).toContain(name === 'first_site' ? 'Cu on site 1 follow a wave' : 'No wave was found for Cu on site 1.');
        expect(text(output)).toContain('Shared sites and sites with one element are tested separately, by different tests. No wave found on one does not contradict a wave on another.');
        expect(JSON.stringify({ref: 'r1', checks: output.checks, data: output.data}).length).toBeLessThan(MODULATION_RESULT_BUDGET);
    });
    it('prefixes a combined miss and counts extra sites', () => {
        const payload = box('first_site'), [cu] = payload.elements;
        const se = { ...cu, element: 'Se', siteRefs: [3,4] };
        expect(text(summarizeModulations({ ...payload, elements: [cu,se] }))).toContain('Cu on site 2, Se on sites 3 and 4: No order');
        expect(text(summarizeModulations({ ...payload, elements: [{ ...cu, siteRefs: [2,5,7,9,10] }] }))).toContain('Cu on 5 sites (2, 5, 7 and 2 more)');
    });
    it('groups unfinished questions per element and suggests a narrower call only for all elements', async () => {
        const unfinished = (element, count) => Array.from({ length: count }, (_, i) =>
            ({ ...row, element, site: i+5, outcome: 'too_long', pAnyWave: null, waves: [] }));
        const cu = unfinished('Cu', 3);
        const request = async (_, { element }) => ({ ...box('minority'), sharedSites: element ? cu : cu.concat(unfinished('Ni', 12)) });
        const tool = buildCopilotTools({ request, elements: ['Cu', 'Ni'] }).find((t) => t.name === 'analyze_modulations');
        const line = 'Cu on sites 5, 6 and 7 was not tested for a wave: the calculation would take too long.';
        const other = 'Ni on 12 sites (5, 6, 7 and 9 more) was not tested for a wave: the calculation would take too long.';
        const all = await tool.run({});
        expect(text(all)).toBe(`${line} ${other} Ask for one element alone. ${neighbours}`);
        expect(text(await tool.run({ element: 'Cu' }))).toBe(`${line} ${neighbours}`);
        expect(all.facts.modulation.elements).toEqual([]);
    });
    it('uses the singular for one atom', () => {
        expect(say({ outcome: 'not_testable', atoms: 1, waves: [], pAnyWave: null })).toContain('Cu on site 3 (1 atom) could not be tested');
    });
    it('records every omitted name beside both shortened lists', () => {
        const names = Array(500).fill(a);
        const output = summary({ waves: [wave(...names)], strongerNotJudged: { names, than: c } });
        const { waves: [item], stronger_not_judged: stronger } = output.data.shared_sites[0];
        expect(item.wavevectors.length + item.wavevectors_omitted).toBe(500);
        expect(stronger.names.length + stronger.names_omitted).toBe(500);
        expect(output.facts.modulation.shared[0].lists[0]).toHaveLength(500);
    });
    it('shortens long name lists only in the model data', () => {
        const output = summary({ waves: [wave(ab,...Array(500).fill(a),long)] });
        expect(text(output)).toContain('and 499 more');
        expect(text(output)).toContain('cannot tell whether');
        expect(JSON.stringify({ ref: 'r1', checks:output.checks, data:output.data }).length).toBeLessThan(MODULATION_RESULT_BUDGET);
        expect(output.data.shared_sites[0].waves[0].wavevectors.length).toBeGreaterThan(2);
    });
});

describe('answer checks for shared sites', () => {
    const base = modulationsFixture.cases.find((item) => item.name === 'minority').expected[0];
    const rulesFor = (patch, sentence) => {
        const verification = createVerification({ context: null, offered: [] });
        const summary = summarizeModulations({ ...base, sharedSites: [{ ...base.sharedSites[0], ...patch }] });
        for (const [name, facts] of [['analyze_modulations', summary.facts],
            ['list_sites', { sites: [{ ref: 1, element: 'Cu', elements: ['Cu'], split: true, flat: false }] }]]) {
            verification.record({ name, ...toolResult({ facts }) }, () => ({ data: null }));
        }
        return verification.judge(sentence).done.audit.map((finding) => finding.rule);
    };
    const miss = { outcome: 'not_found', waves: [] };
    const names = (...wavevectors) => ({ waves: [{ wavevectors, firstJudged: true, amplitudeA: null }] });
    const boundary = [0,0,.5], general = [1/3,0,0], long = [0,1/6,0];
    it.each(['not_named', 'below_limit', 'not_testable', 'not_found', 'found', 'long_wave'])('counts tested elements for %s', (outcome) => {
        const result = rulesFor({ ...miss, outcome }, 'Site 1 is disordered.');
        expect(result).toEqual(['below_limit','not_testable'].includes(outcome) ? ['disorder'] : []);
    });
    const audit = (payloads, sentence, supercell = [6,6,6]) => {
        const context = { structure: { supercell, elements: { Cu: 1, Ni: 1, O: 1 } } };
        const check = createVerification({ context, offered: [] });
        const record = (name, facts) => check.record({ name, ...toolResult({ facts }) }, () => ({ data: null }));
        record('list_sites', { sites: [{ ref: 1, element: 'Cu', elements: ['Cu','Ni'], split: true, flat: false }] });
        for (const payload of payloads) record('analyze_modulations', summarizeModulations(payload).facts);
        return check.judge(sentence).done.audit;
    };
    const verify = (...args) => audit(...args).map((finding) => finding.rule);
    const skipped = (outcome) => ({ ...base.sharedSites[0], outcome, waves: [], pAnyWave: null });
    it.each(['not_testable','not_named','too_long'])('keeps the box check with %s', (outcome) => {
        const payload = { ...base, sharedSites: [skipped(outcome)] };
        const claim = 'Cu shows cell doubling along a.';
        expect(verify([payload], claim, [5,5,5])).toContain('cell-doubling');
        expect(verify([payload], claim)).toEqual([]);
    });
    it.each(['Cu displacements are uncorrelated.', 'There is no correlation between the Cu displacements.'])('checks %s', (sentence) => {
        expect(rulesFor({}, sentence)).toContain('no-correlation');
        expect(rulesFor(names(boundary, long), sentence)).toEqual([]);
        expect(rulesFor({}, 'There is no correlation between neighbouring cells.')).toEqual([]);
    });
    const ordinary = (element) => {
        const payload = modulationsFixture.cases.find((item) => item.name === 'first_site').expected[0];
        return { ...payload, elements: [{ ...payload.elements[0], element }], sharedSites: [] };
    };
    const firstSite = modulationsFixture.cases.find((item) => item.name === 'first_site').expected[0];
    it.each(['is not tested', 'was not assessed', 'has not been tested', 'cannot be tested', 'could not be determined', 'is unknown', 'is not known'])(
        'does not infer order from a neighbour test that %s', (phrase) => {
            expect(verify([firstSite], `Order between neighbouring cells ${phrase} on shared sites.`)).toEqual([]);
        });
    it.each(['Order between neighbouring cells is found; site 2 was not tested.', 'Neighbouring cells are ordered.'])(
        'checks an assertion of neighbour order: %s', (claim) => {
            expect(verify([firstSite], claim)).toContain('correlated-motion');
        });
    const alongA = names([.5,0,0]), alongB = names([0,.5,0]);
    const both = { waves: [...alongA.waves, ...alongB.waves] };
    it.each(['Cu on site 1 shows cell doubling at q = (1/2, 0, 0) and q = (0, 1/2, 0).',
        'Cu on site 1 shows doubling along a and along b.', 'The cell doubles along a and b.'])(
        'accepts separate waves supporting each doubling: %s', (claim) => {
            expect(rulesFor(both, claim)).toEqual([]);
            expect(rulesFor(alongA, claim)).toContain('superstructure');
        });
    it('keeps the stated axes and the box constraint when there are several directions', () => {
        expect(rulesFor(both, 'Cu shows cell doubling along b at q = (1/2, 0, 0).')).toContain('superstructure');
        expect(verify([base], 'Cu shows doubling along a and along b.', [6,5,6])).toContain('cell-doubling');
    });
    it('leaves just the untested point unchecked in a list', () => {
        const patch = { ...alongA, untested: [long], notJudged: 1 };
        expect(rulesFor(patch, 'Cu has order at q = (1/2, 0, 0) and q = (0, 1/6, 0).')).toEqual([]);
        expect(rulesFor(patch, 'Cu has order at q = (1/3, 0, 0) and q = (0, 1/6, 0).')).toEqual(['superstructure']);
    });
    it.each(['1/3', '1/2'])('checks both names when the first component is %s', (first) => {
        const payload = { ...base, sharedSites: [{ ...base.sharedSites[0], ...alongA }] };
        const claim = `Cu on site 1 has order at q = (${first}, 0, 0) and q = (0, 1/3, 0).`;
        const [finding] = audit([payload], claim);
        expect(finding?.rule).toBe('superstructure');
        expect(finding.text).toContain('(0, 0.333, 0)');
        if (first === '1/3') expect(finding.text).toContain('(0.333, 0, 0)');
        else expect(finding.text).not.toContain('(½, 0, 0)');
    });
    it.each(['too_long', 'not_testable'])('reports a completed call that returned %s', (outcome) => {
        const [finding] = audit([{ ...base, sharedSites: [skipped(outcome)] }], 'Site 1 is disordered.');
        expect(finding.text).toContain('analyze_modulations ran but could not test Cu on site 1');
    });
    // Facts of a shared site: [element, site, outcome, the names of each wave].
    const claims = (rows, sentence, single = []) => {
        const check = createVerification({ context: null, offered: [] });
        const shared = rows.map(([element, site, outcome, ...lists]) => ({ element, site, outcome, lists, untested: [], untold: outcome === 'not_named' }));
        const facts = { modulation: { elements: single.map((row) => row.element), single, ordered: [], general: [], diffuse: [],
            long_wave_q: .25, long_waves: [], shared } };
        check.record({ name: 'analyze_modulations', ...toolResult({ facts }) }, () => ({ data: null }));
        return check.judge(sentence).done.audit.map((finding) => finding.rule);
    };
    const found = (...points) => [['Cu', 1, 'found', ...points.map((q) => [q])]];
    const [x, y, z, third, slow] = [[.5,0,0], [0,.5,0], [0,0,.5], [0,0,1/3], [0,1/6,0]];
    it.each([
        [found(z, [0,1/3,0]), 'Cu on site 1 shows cell doubling at q = (0, 0, ½) and a wave at q = (0, ⅓, 0).'],
        [found(z, [0,1/3,0]), 'Cu on site 1 shows cell doubling at q = (0, 0, ½) and order at q = (0, ⅓, 0).'],
        [found(x, slow), 'Cu on site 1 follows 2 wave patterns: q = (1/2, 0, 0), which doubles the cell along a, and the long wave q = (0, 1/6, 0).'],
        [found(x, y, third), 'Cu shows doubling along a and b and a wave at q = (0, 0, 1/3).'],
        [found(x, slow), 'Cu shows doubling along a and a long wave at q = (0, 1/6, 0).'],
        [found(y, [.5,1/3,0]), 'Cu shows doubling along b and a wave at q = (1/2, 1/3, 0).'],
        [found(x), 'Cu on site 1 has order at q = (½, 0, 0), not at q = (0, ½, 0).'],
        [found(x, y), 'Cu shows a cell doubling along a and a wave at q = (0, 1/2, 0).'],
        [found(x, y, third), 'Cu shows doubling along a and waves at q = (0, 1/2, 0) and q = (0, 0, 1/3).'],
        [found(x, y, third), 'Cu shows a cell doubling along a and b, and order that triples the cell along c at q = (0, 0, 1/3).'],
        [found(x, y), 'Cu shows cell doubling along a and b, for instance at q = (1/2, 0, 0).'],
        [found(z, [0,1/3,0]), 'Cu shows cell doubling with q = (0, 1/3, 0) and q = (0, 0, 1/2).'],
        [found([0,1/3,0], slow), 'Cu shows a superstructure and a long wave.'],
        [found(x, y, z), 'Cu shows doubling along a, b, and c.']
    ])('accepts reported waves named together: %#', (rows, sentence) => expect(claims(rows, sentence)).toEqual([]));
    it.each([
        'A cell doubling was not found for Ni on site 1.', 'Order at q = (1/2, 0, 0) was not observed for Cu.',
        'Order at q = (1/2, 0, 0) remains untested for Cu.', 'Order at q = (1/2, 0, 0) is never tested on site 1.',
        'Order at q = (1/2, 0, 0) could not be judged for Ni.', 'Cu has order at q = (0, 0, 1/2) rather than q = (0, 1/2, 0).',
        'Cu has order at q = (0, 0, 1/2) instead of q = (0, 1/2, 0).', 'Cu has order at q = (0, 0, 1/2), and no order at q = (0, 1/2, 0).',
        'Cu shows cell doubling at q = (0, 0, 1/2), and no additional order.', 'Cu shows no order along a.', 'Cu shows no wave with a period of three cells.',
        'Cu on site 1 shows cell doubling, while on site 2 it shows no order.', 'On site 2 there is one element, but Cu shows no order.',
        'Ni on site 1 was tested; there is cell doubling along a.', 'There is cell doubling at q = (0, 0, 1/2) and no diffuse order.',
        'No wave was found for Ni on site 1.', 'Does Ni on site 1 follow a wave pattern?', 'Ni on site 1 follows 0 wave patterns.',
        'Cu shows order at q = (0, 0, 1/2) or q = (0, 1/2, 0).', 'Ni on site 1 shows no wave like Cu.', 'Ni on site 1 shows no wave in the cell of Cu.', 'No clear wave was found for Cu.', 'No second wave was found for Cu.',
        'The data rule out cell doubling for Ni on site 1.', 'Cell doubling is undetected for Ni on site 1.', 'Cu shows no order on the zone boundary.',
        'Cu shows cell doubling along c at q = (0, 0, 1/2).', 'Cu shows cell doubling at q = (0, 0, 1/2), as opposed to q = (0, 1/2, 0).',
        'Cu on site 1 doubles along c at q = (0, 0, 1/2), and Ni on site 2 doubles along a at q = (1/2, 0, 0).'
    ])('judges plain statements only: %s', (sentence) => {
        const rows = [...found(z), ['Ni', 1, 'not_found'], ['Cu', 2, 'not_found'], ['Ni', 2, 'found', [x]]];
        expect(claims(rows, sentence, [{ element: 'Fe', sites: [3] }])).toEqual([]);
    });
    it('does not take a long wave for order when no wave is denied', () => {
        for (const said of ['No order was found for Cu.', 'Cu shows no superstructure.', 'Cu shows no cell doubling.']) expect(claims(found(slow), said)).toEqual([]);
        expect(claims(found(third), 'Cu shows no cell doubling.')).toEqual([]);
        expect(claims([['Cu', 1, 'found', [x, third]]], 'Cu shows no cell doubling.')).toEqual([]);
    });
    it('checks only neighbour order against one-element sites when a sentence names no element', () => {
        const rows = [['Cu', 1, 'found', [x]]];
        expect(claims(rows, 'There is short-range order.', [{ element: 'Fe', sites: [2] }])).toEqual(['correlated-motion']);
    });
    it.each(['not_named', 'too_long', 'not_testable', 'below_limit'])('leaves a claim open that may mean an element with %s', (outcome) => {
        const rows = [['Cu', 1, outcome], ['Ni', 1, 'not_found']];
        expect(claims(rows, 'There is order that enlarges the cell on site 1.')).toEqual([]);
        expect(claims(rows, 'There is order between cells on site 1, though its wavevector could not be told.')).toEqual([]);
        expect(claims(rows, 'Ni on site 1 has order at q = (0, 0, 1/2).')).toEqual(['superstructure']);
        expect(claims([['Cu', 1, outcome]], 'There is a superstructure.', [{ element: 'Fe', sites: [2] }])).toEqual([]);
    });
    it.each(['Short-range order between neighbouring cells is not tested on shared sites.', 'Order between cells is not tested on shared sites.',
        'Order between neighbouring cells isn\'t tested on shared sites.', 'Order at q = (0, 0, ½) was not tested on site 2.',
        'Cell doubling was not tested on site 2.'])('reads no claim in: %s', (sentence) => {
        expect(claims([['Cu', 2, 'not_found']], sentence, [{ element: 'Fe', sites: [1] }])).toEqual([]);
    });
    it.each([
        [found(x, y), 'Cu is ordered at q = (1/2, 0, 0) and (0, 0, 1/2).', 'superstructure'],
        [found(x, y), 'Cu follows waves at q = (1/3, 0, 0).', 'superstructure'],
        [found(x, y), 'Cu shows doubling along a and c.', 'superstructure'],
        [found(x), 'Cu shows cell doubling at q = (1/2, 0, 0) and order at q = (0, 1/3, 0).', 'superstructure'],
        [found(z, [0,1/3,0]), 'Cu on site 1 shows cell doubling at q = (0, ⅓, 0).', 'superstructure'],
        [found(slow), 'Cu shows cell doubling at q = (0, 1/6, 0).', 'superstructure'],
        [found(slow), 'Cu shows order at q = (0, 1/6, 0).', 'long-wave'],
        [[['Cu', 1, 'not_found']], 'Site 2 was not tested, but Cu on site 1 shows cell doubling.', 'superstructure'],
        [found(x), 'Cu on site 1 shows no order.', 'no-order'],
        [found(x), 'No wave was found for Cu on site 1.', 'no-order'],
        [found(x), 'Cu shows no order that enlarges the cell.', 'no-order'],
        [[['Ni', 1, 'not_found']], 'The displacements of Ni on site 1 follow a wave pattern.', 'superstructure'],
        [found(z), 'Cu is ordered at q = (0, 0, 1/2), (1/2, 0, 0) and (0, 1/2, 0).', 'superstructure'],
        [found(x, y), 'Cu shows doubling along a, b, and c.', 'superstructure'],
        [found(x, slow), 'Cu shows a cell doubling along a and a long wave at q = (1/6, 0, 0).', 'superstructure'],
        [found(z), 'Cu has order at q = (0, 0, 1/2) and order at q = (0, 1/6, 0).', 'superstructure'],
        [found(y, [.5,1/3,0]), 'Cu shows doubling along a and a wave at q = (1/2, 1/3, 0).', 'superstructure'],
        [found([0,1/3,0]), 'Cu has a doubled cell at q = (0, 1/3, 0).', 'superstructure'],
        [found(x, y), 'Cu shows cell doubling along b at q = (1/2, 0, 0).', 'superstructure'],
        [found(x, y), 'Cu shows cell doubling along a and b at q = (1/2, 0, 0).', 'superstructure'],
        [found(z, [0,1/3,0]), 'Cu shows cell doubling at q = (0, 1/3, 0) and a wave at q = (0, 0, 1/2).', 'superstructure'],
        [found(x), 'Cu shows cell doubling at (0, 1/2, 0).', 'superstructure'],
        [found(x), 'Cu has order at q = (1/2, 0, 0) and at (0, 1/2, 0).', 'superstructure'],
        [found(x), 'Cu shows doubling along a and doubling along b.', 'superstructure'],
        [found(z), 'Cu shows cell doubling along a on site 1.', 'superstructure'],
        [found(slow), 'No wave was found for Cu on site 1.', 'no-order'],
        [found(slow), 'Cu follows no wave.', 'no-order'],
        [found(x), 'Cu shows no cell doubling.', 'no-order'],
        [found(x), 'No superstructure was found for Cu.', 'no-order'],
        [found(x), 'Cu shows no order between cells.', 'no-order'],
        [[['Ni', 1, 'not_found']], 'A wave was found for Ni on site 1.', 'superstructure'],
        [[['Ni', 1, 'not_found']], 'The displacements of Ni on site 1 follow a wave pattern (p ≤ 0.0001 for a pattern of any wavevector), most like q = (0, 0, ½): 0.199 ± 0.004 Å.', 'superstructure'],
        [[['Ni', 1, 'not_found']], 'Ni on site 1 shows cell doubling between neighbouring cells.', 'superstructure'],
        [[['Ni', 1, 'not_found']], 'Ni on site 1 shows cell doubling and short-range order.', 'superstructure'],
        [[['Ni', 1, 'too_long'], ['Ni', 1, 'not_found']], 'Ni on site 1 shows cell doubling.', 'superstructure']
    ])('still catches a false claim: %#', (rows, sentence, rule) => expect(claims(rows, sentence)).toEqual([rule]));
    it('keeps single-site references across calls', () => {
        expect(verify([ordinary('O'), base], 'O on site 2 shows cell doubling.')).toContain('superstructure');
        expect(verify([ordinary('O'), base], 'Cu on site 1 shows cell doubling.')).toEqual([]);
    });
    it.each([false,true])('checks the element and reference number for disorder, partner tested %s', (partner) => {
        const rows = [skipped('not_testable')];
        if (partner) rows.push({ ...base.sharedSites[0], element: 'Ni' });
        const payload = { ...ordinary('Cu'), sharedSites: rows };
        expect(verify([payload], 'Site 1 is disordered.')).toContain('disorder');
        expect(verify([payload, base], 'Site 1 is disordered.')).toEqual([]);
    });
    it('leaves a timed-out site untested', () => {
        expect(rulesFor(skipped('too_long'), 'Site 1 is disordered.')).toEqual(['disorder']);
    });
    it('distinguishes a superstructure from a doubling', () => {
        expect(rulesFor(names(general), 'Cu has a superstructure.')).toEqual([]);
        expect(rulesFor(names(general), 'Cu shows cell doubling.')).toContain('superstructure');
        expect(rulesFor(names(general,boundary), 'Cu shows cell doubling.')).toEqual([]);
        expect(rulesFor(names(long), 'Cu has a superstructure.')).toContain('superstructure');
        expect(rulesFor(names(long,general), 'Cu has a superstructure.')).toEqual([]);
        expect(rulesFor(miss, 'Cu has a superstructure.')).toContain('superstructure');
        expect(rulesFor(miss, 'There is no order.')).toEqual([]);
        expect(rulesFor(names(boundary), 'There is no order.')).toContain('no-order');
    });
    it('checks a particular q against all alternatives', () => {
        const result = names(general,boundary);
        expect(rulesFor(names(long), 'Cu follows a wave at q = (0, ⅙, 0).')).toEqual([]);
        expect(rulesFor(names(long), 'Cu follows a wave at q = (½, 0, 0).')).toContain('superstructure');
        expect(rulesFor(names(long), 'Cu is ordered at q = (0, ⅙, 0).')).toContain('long-wave');
        expect(rulesFor(result, 'Cu is ordered at q = (0, 0, ½).')).toEqual([]);
        expect(rulesFor(names(boundary), 'There is no order at q = (0, 0, ½).')).toContain('no-order');
        expect(rulesFor(names(boundary), 'There is no order at q = (½, 0, 0).')).toEqual([]);
        expect(rulesFor(result, 'There is no order at q = (0, 0, ½).')).toEqual([]);
        expect(rulesFor(result, 'Cu is ordered at q = (−⅓, 0, 0).')).toEqual([]);
        expect(rulesFor(result, 'Cu is ordered at q = (½, 0, 0).')).toContain('superstructure');
        expect(rulesFor({ ...miss, untested: [boundary], notJudged: 1 }, 'Cu is ordered at q = (0, 0, ½).')).toEqual([]);
        expect(rulesFor({ ...miss, untested: [boundary], notJudged: 1 }, 'Cu is ordered at q = (0, ½, 0).')).toContain('superstructure');
    });
    it.each(['not_named', 'not_testable', 'below_limit'])('draws no conclusion from %s', (outcome) => {
        for (const sentence of ['Cu shows cell doubling.', 'There is no order.', 'Cu is ordered at q = (0, ⅙, 0).']) {
            expect(rulesFor({ ...miss, outcome }, sentence)).toEqual([]);
        }
    });
    it('makes no neighbour claim either way', () => {
        for (const patch of [miss, names(boundary)]) {
            expect(rulesFor(patch, 'There is order between neighbouring cells.')).toEqual([]);
            expect(rulesFor(patch, 'There is no correlation between neighbouring cells.')).toEqual([]);
        }
    });
});

it('keeps both elements of four ordered sites in the result budget', () => {
    const payload = modulationsFixture.cases.find((item) => item.name === 'opposite').expected[0];
    const sharedSites = Array.from({length: 4}, (_, i) => payload.sharedSites.map((row) => ({ ...row, site: i+1 }))).flat();
    const { checks, data } = summarizeModulations({ ...payload, sharedSites });
    expect(data.shared_sites).toHaveLength(8);
    expect(JSON.stringify({ ref: 'r1', checks, data }).length).toBeLessThan(MODULATION_RESULT_BUDGET);
});

it('delivers every shared-site verdict and testing limit when the data are shortened', async () => {
    const elements = ['Cu', 'Ni', 'Fe', 'Co', 'Zn'];
    // One layer per element, so points along a alone are untestable.
    const cells = Array.from({ length: 180 }, (_, i) => [Math.floor(i/36), Math.floor(i/6)%6, i%6]);
    const elementCounts = Object.fromEntries(elements.map((el) => [el, 36]));
    const sites = Array.from({ length: 4 }, (_, i) => ({
        mixed: true, referenceNumber: i+1, cells, elementCounts, atomElements: cells.map(([x]) => elements[x]),
        displacements: cells.map((_, j) => [0, 1, 2].map((k) => .05*Math.sin((j+k+1)**2+i)))
    }));
    const payload = displacementModulations({ supercell: [5, 6, 6], latticeVectors: [[20,0,0], [0,24,0], [0,0,24]], sites });
    const request = async () => payload;
    const tool = buildCopilotTools({ request, elements }).find((entry) => entry.name === 'analyze_modulations');
    const result = await executeToolCall(tool, '{}', {});
    const { content, data } = toolMessage(result, { budget: tool.resultBudget, ref: 'r1' });
    const delivered = JSON.parse(content).checks;
    expect(delivered).toEqual(summarizeModulations(payload).checks);
    for (const { element, site } of payload.sharedSites) {
        expect(delivered.some(({ text }) => text.includes(`tested one by one for ${element} on site ${site}:`))).toBe(true);
    }
    expect(result.data.shared_sites).toHaveLength(20);
    expect(data.truncated).toBe(true);
});
