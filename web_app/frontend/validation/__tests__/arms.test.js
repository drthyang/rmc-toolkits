// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// Arm A (the default pages) and A+ (the engine sweep) on the DEV cases:
// pinned, because they are the bar a Copilot run must beat, and a change to
// an engine or a page default that moves them must be seen. The test set's
// arm-A numbers come from the CLI (`arm-a --split test --final`), never here.

import { describe, expect, it } from 'vitest';
import { shellCatalogue } from '../../src/llm/context/shells';
import { buildCase, DEV_CASES } from '../cases';
import { loadRun } from '../runFolder';
import { ARM_A_RULES, runArmA, runArmSweep } from '../armA';
import { scoreVerdict } from '../scoring';
import { zoneBoundarySigma } from '../../src/workers/modulations';
import modulationsFixture from '../../src/__tests__/fixtures/modulations_fixture.json';

const runBoth = async (item) => {
    const built = buildCase(item);
    const run = loadRun(built, { ladder: false });
    const a = await runArmA(run);
    const sweep = await runArmSweep(run);
    return { built, run, a, sweep, scoreA: scoreVerdict(built.truth, a.verdict), scoreSweep: scoreVerdict(built.truth, sweep.verdict) };
};

// [case, arm A score, arm A spurious claims, A+ score, A+ spurious claims]
// Batch 1 (2026-10-17): the sweep gained measure_symmetry_lowering and the
// general-wavevector test (review L4), and dev-symmetry-lowering's A+ went
// from 0.8333 to 1 (the shift is named); every other pin is unchanged.
// Plan item 4.6: dev-fit-unconverged (dev only), scored on its
// structure (no order, Fm-3m); its fit files change nothing the arms read.
// Plan item 1.6 ii: the judgment subset (dev only), the last five; every pin
// above them is unchanged.
// Candidate 8 (2026-10-19, A+ reads the app's rules): no pin moved; only A+'s
// readings (and dev-offcentre's δ, 0.201 → 0.202 Å) did, pinned below.
// Plan item 4.2 (protocol 2026-10-19.15, A+ reads a joined shell's split): no
// pin moved; dev-jahn-teller's A+ claim reads long − short 0.321 Å where it
// read the maxima's 0.31, pinned below.
// F1 (protocol 2026-10-19.16, the independent-cell null): dev-weak-order-b's
// A+ went from 0.8333 to 1 — the calibrated null reads its weak order at
// 5.6σ (the bound χ²₁ read 2.96σ) — and no other pin moved.
// Plan item 2.5 (protocol 2026-10-19.17, the Displacement Directions page at
// the engine's resolution, its readouts the raw histogram's): one pin moved,
// dev-jt-off-centre's A and A+ 0.8571 → 0.7857. At its 216 copies Auto is
// ν = 1, twelve cells with [0 0 1] on a boundary, so the now significant Ag
// peak names [0 −0.62 1], 31.7° off the planted axis (pinned below). Then the
// peak cell's radius (± 37.4° there): A+ applies the tool's bound and takes
// PC1 where the cell is wider than 15° (every dev case: ν = 1 or 2), so its
// pin is 0.8571 again; arm A reads the page as a user would, 0.7857.
// The marginal pair re-set (protocol 2026-10-19.19: its amplitude from the
// calibrated null, its seeds by its rule): dev-weak-order-b's A+ is 0.8333
// again — its weak order is below the bar, 2.63σ — and no other pin moved
// (dev-weak-order-a's A+ claims its order at 3.02σ, as before at 6.41σ).
// Protocol 2026-10-24.2 (the interviews): A+ takes a split site's peak only
// as a finding of the tool's tiers, and reads the diffuse verdict (antiphase
// a modulation claim with no q, in phase correlated motion): no pin moved —
// every dev split site's peak is a finding, and no dev case's diffuse verdict
// passes its bar.
const BAR = [
    ['dev-offcentre', 1, [], 1, []],
    ['dev-zone-boundary', 0.6667, ['off_centre Ti'], 1, []],
    ['dev-breathing', 0.5, [], 1, []],
    ['dev-jahn-teller', 0.9167, [], 0.9167, []],
    ['dev-cell-wrap', 0.8333, [], 1, []],
    ['dev-thermal-null', 1, [], 1, []],
    ['dev-symmetry-lowering', 0.3333, [], 1, []],
    ['dev-chirality-trap', 1, [], 1, []],
    ['dev-chiral', 1, [], 1, []],
    ['dev-fit-unconverged', 1, [], 1, []],
    ['dev-jt-off-centre', 0.7857, [], 0.8571, []],
    ['dev-eight-site', 0.6667, ['jahn_teller Nb'], 0.6667, ['jahn_teller Nb']],
    ['dev-octahedral-clusters', 0.8333, [], 1, []],
    ['dev-weak-order-a', 0.8333, [], 1, []],
    ['dev-weak-order-b', 0.8333, [], 0.8333, []]
];

describe('the model-free arms on the dev cases (the bar)', () => {
    it.each(BAR)('%s: arm A %s, A+ %s', async (id, scoreA, spuriousA, scoreSweep, spuriousSweep) => {
        const { scoreA: a, scoreSweep: s } = await runBoth(DEV_CASES.find((item) => item.id === id));
        expect(a.score).toBe(scoreA);
        expect(a.spurious.map((c) => `${c.kind} ${c.element}`)).toEqual(spuriousA);
        expect(s.score).toBe(scoreSweep);
        expect(s.spurious.map((c) => `${c.kind} ${c.element}`)).toEqual(spuriousSweep);
    }, 120000);

    it('where the default pages mislead, the readings say which page and value', async () => {
        const lowering = await runBoth(DEV_CASES.find((item) => item.id === 'dev-symmetry-lowering'));
        // The Detected SG card at 0.2 Å keeps the parent group; the sweep reads at the noise floor.
        expect(lowering.a.verdict).toMatchObject({ space_group: 'Pm-3m', centrosymmetric: true, polar: false });
        expect(lowering.a.readings[0]).toMatchObject({ page: 'Detected SG card', value: 'Pm-3m' });
        expect(lowering.sweep.verdict).toMatchObject({ space_group: 'P4mm', centrosymmetric: false, polar: true });
        // The shift tool names the shift the card hides (batch 1, review L4).
        const [shift] = lowering.sweep.verdict.features;
        expect(shift).toMatchObject({ kind: 'symmetry_lowering', element: 'Ta', direction_uvw: [0, 0, 1] });
        expect(Math.abs(shift.magnitude_A - 0.07)).toBeLessThan(0.01);

        const zone = await runBoth(DEV_CASES.find((item) => item.id === 'dev-zone-boundary'));
        const ti = zone.a.readings.find((r) => r.page === 'PCA Ellipsoid' && r.what.endsWith('Ti'));
        expect(ti.reading).toMatch(/^split site along PC1/);
        expect(zone.sweep.verdict.features).toEqual([expect.objectContaining({ kind: 'modulation', element: 'Ti', q: [0, 0, 0.5] })]);

        const jt = await runBoth(DEV_CASES.find((item) => item.id === 'dev-jahn-teller'));
        const shell = jt.a.readings.find((r) => r.page === 'Dashboard partial g(r)');
        expect(shell.value.peaks_A).toHaveLength(2);
        expect(jt.a.verdict.features).toContainEqual(expect.objectContaining({ kind: 'jahn_teller', element: 'Cu' }));
    });

    it('A+ reads the cluster and modulation engines\' own verdicts (candidate 5, 2026-10-19)', async () => {
        const breathing = await runBoth(DEV_CASES.find((item) => item.id === 'dev-breathing'));
        const clusters = breathing.sweep.readings.find((r) => r.page === 'analyze_clusters');
        expect(clusters.value).toMatchObject({ breathing: 'true (above_null)', distorted: 'false (within_null)', rigid: 'false (within_null)' });
        expect(breathing.sweep.verdict.features).toEqual([{ kind: 'cluster_breathing', element: 'Mo' }]);
        const zone = await runBoth(DEV_CASES.find((item) => item.id === 'dev-zone-boundary'));
        const modulations = zone.sweep.readings.find((r) => r.page === 'analyze_modulations');
        expect(modulations.reading).toBe('cell doubling: Ti at (0, 0, 0.5); order at a general q: none; long wave: Sr at (0.125, 0, 0); '
            + 'diffuse order (antiphase): none; correlated motion (in phase, not order): none');
        expect(modulations.value.Ti.diffuseOrder).toBe('false (below_sigma)');
        const jt = await runBoth(DEV_CASES.find((item) => item.id === 'dev-jahn-teller'));
        expect(jt.sweep.readings.find((r) => r.page === 'analyze_clusters').value)
            .toMatchObject({ distorted: 'true (axis_family)', splitMemberSites: 'true (half_or_more_split)', rigid: 'false (split_sites)' });
    });

    it('A+ follows shared waves with only short names and reads all shared rows', async () => {
        const sweep = (name) => runArmSweep(loadRun({ rmc6f: modulationsFixture.cases.find((entry) => entry.name === name).text }, { ladder: false }));
        const result = await sweep('minority');
        const feature = result.verdict.features.find((item) => item.kind === 'modulation');
        expect(feature).toMatchObject({ element: 'Cu', q: [0, 0, .5] });
        expect(Math.abs(feature.direction_uvw[2])).toBe(1);
        const reading = result.readings.find((r) => r.page === 'analyze_modulations');
        expect(reading.value.sharedSites).toMatchObject([{ element: 'Cu', site: 1, outcome: 'found' }, { element: 'Ni', site: 1, outcome: 'not_found' }]);
        expect(reading.reading).toContain('Cu on site 1');
        expect((await sweep('alias')).verdict.features.some((item) => item.kind === 'modulation')).toBe(false);
    });

    it('A+ reads the diffuse verdict as the user does: antiphase is order between cells (a modulation claim with no q), in phase correlated motion (the local-order interview, 2026-10-24)', async () => {
        // The modulation fixture's two diffuse cases (6 × 6 × 6, Nb correlated with its neighbour cells), opened as a run folder.
        const sweepOf = async (prefix) => runArmSweep(await loadRun({ rmc6f: modulationsFixture.cases.find((entry) => entry.name.startsWith(prefix)).text }, { ladder: false }));
        const anti = await sweepOf('diffuse order in antiphase');
        expect(anti.verdict.features.filter((feature) => feature.kind === 'modulation')).toEqual([{ kind: 'modulation', element: 'Nb' }]);
        expect(anti.readings.find((r) => r.page === 'analyze_modulations').reading)
            .toMatch(/; diffuse order \(antiphase\): Nb \[1 0 0\] -0\.29 at 3\.67σ; correlated motion \(in phase, not order\): none$/);
        const together = await sweepOf('diffuse order in phase');
        expect(together.verdict.features.filter((feature) => feature.kind === 'modulation')).toEqual([]);
        expect(together.readings.find((r) => r.page === 'analyze_modulations').reading)
            .toMatch(/; diffuse order \(antiphase\): none; correlated motion \(in phase, not order\): Nb \[0 0 1\] 0\.47 at 4\.6σ$/);
        // The claim scores as the verdict stands: a planted modulation with a q is found, its q undetermined (0.5).
        const planted = { features: [{ kind: 'modulation', element: 'Nb', accept: ['modulation'], q: [0.5, 0, 0] }], tolerated: [], symmetry: null };
        expect(scoreVerdict(planted, anti.verdict).features[0]).toMatchObject({ found: true, q_ok: false, accurate: false });
    });

    it('A+ reads a modulation\'s direction from the engine\'s polarisation, not the PC1 of a prolate site (plan item 4.3)', async () => {
        // dev-zone-boundary: the Ti order's polarisation (5.5° from the planted
        // [0 0 1], 5.9° as the claim's two decimals score; the most prolate
        // site's PC1 it read before, [−0.03 0.1 1], scored 6.0°).
        const zone = await runBoth(DEV_CASES.find((item) => item.id === 'dev-zone-boundary'));
        expect(zone.sweep.verdict.features).toEqual([{ kind: 'modulation', element: 'Ti', q: [0, 0, 0.5], direction_uvw: [-0.05, 0.09, 1] }]);
        expect(zone.scoreSweep.features[0]).toMatchObject({ direction_ok: true, q_ok: true, accurate: true });
        expect(zone.scoreSweep.features[0].direction_error_deg).toBeCloseTo(5.88, 2);
        const reading = zone.sweep.readings.find((r) => r.page === 'analyze_modulations');
        expect(reading.value.Ti.polarisation).toEqual([{ q: '(0, 0, 0.5)', uvw: [-0.05, 0.09, 1], share: 1 }]);
        expect(reading.value.Sr.polarisation).toBeUndefined();
        // dev-weak-order-a: no Nb site is prolate (the order is far below the
        // thermal width), so the claim had no direction; the polarisation gives
        // one (5.6° from the planted axis, which the truth does not score).
        const weak = await runBoth(DEV_CASES.find((item) => item.id === 'dev-weak-order-a'));
        expect(weak.sweep.verdict.features).toEqual([{ kind: 'modulation', element: 'Nb', q: [0.5, 0.5, 0], direction_uvw: [-0.1, -0.02, 1] }]);
    });

    it('A+ reads a Jahn–Teller claim\'s long − short from the app\'s split where the shell is joined (plan item 4.2)', async () => {
        // dev-jahn-teller: the Cu–F shell is joined (4 + 2), so A+ claims the
        // catalogue's long − short (find_gr_peaks' first_shell.split), 0.321 Å
        // for the planted 0.32; arm A keeps the separation of the g(r)
        // maxima it reads, 0.31 Å (its frozen rule).
        const jt = await runBoth(DEV_CASES.find((item) => item.id === 'dev-jahn-teller'));
        const { split } = shellCatalogue((await jt.run).props).shell('Cu', 'F');
        const claim = (verdict) => verdict.features.find((feature) => feature.kind === 'jahn_teller');
        expect(claim(jt.sweep.verdict)).toEqual({ kind: 'jahn_teller', element: 'Cu', magnitude_A: Number(split.longMinusShort.toPrecision(3)) });
        expect(claim(jt.sweep.verdict).magnitude_A).toBe(0.321);
        expect(claim(jt.a.verdict).magnitude_A).toBe(0.31);
        const reading = jt.sweep.readings.find((r) => r.page === 'find_gr_peaks');
        expect(reading).toMatchObject({
            what: 'Cu-F first shell split (joined across a deep trough)',
            value: { cn_of: 'F_per_Cu', long_minus_short_A: 0.321, long_minus_short_se_A: 0.0043 }
        });
        expect(reading.value.parts.map((part) => [part.cn, part.mean_d_A, part.share])).toEqual([[3.98, 1.929, 0.664], [2.01, 2.251, 0.336]]);
        // Scored as before: the magnitude within its tolerance, no long axis
        // (the g(r) is orientation-averaged: the app has no rule for it).
        expect(jt.scoreSweep.features[0]).toMatchObject({ planted: 'jahn_teller', magnitude_ok: true, direction_ok: false });
        // A split shell the app does not join (no deep trough) has no split:
        // A+ keeps the maxima's separation there (the eight-site case).
        const eight = await runBoth(DEV_CASES.find((item) => item.id === 'dev-eight-site'));
        expect(shellCatalogue((await eight.run).props).shell('Nb', 'O').split).toBeNull();
        expect(eight.sweep.verdict.features).toEqual([{ kind: 'jahn_teller', element: 'Nb', magnitude_A: 0.28 }]);
        expect(eight.sweep.readings.some((r) => r.page === 'find_gr_peaks')).toBe(false);
    });

    it('A+ reads the app\'s rules: the split site, the cluster elements, the lower group\'s tolerance (candidate 8, 2026-10-19)', async () => {
        // The split site: isSplitSite, with list_sites' δ. On dev-jahn-teller
        // two F sites (κ₁ −0.95 and −0.93 at 216 copies: 2.8 errors) are split
        // by arm A's rule, not by the app's; the F claim (the largest δ) stays.
        const jt = await runBoth(DEV_CASES.find((item) => item.id === 'dev-jahn-teller'));
        const site = (arm, n) => arm.readings.find((r) => /^(PCA Ellipsoid|list_sites)$/.test(r.page) && r.what === `site ${n} F`);
        for (const n of [5, 6]) {
            expect(site(jt.a, n).reading).toMatch(/^split site along PC1/);
            expect(site(jt.sweep, n)).toMatchObject({ page: 'list_sites', reading: 'not a split site' });
            expect(site(jt.sweep, n).value.pc1_kurtosis_z).toBeGreaterThan(-3);
        }
        expect(site(jt.sweep, 3).value).toMatchObject({ delta_A: 0.16, delta_se_A: 0.0043, pc1_kurtosis_z: -4.43 });
        // Its direction since plan item 2.5: PC1, because the map's peak on the
        // engine's ν = 1 tiling, though significant, sits in a cell 37.4° wide,
        // over the tool's 15° bound (directionResolved). F off-centring is
        // tolerated, unscored.
        expect(jt.sweep.verdict.features[0]).toEqual({ kind: 'off_centre', element: 'F', direction_uvw: [1, 0, -0.01], magnitude_A: 0.16 });
        const offcentre = await runBoth(DEV_CASES.find((item) => item.id === 'dev-offcentre'));
        // ν = 2 (512 copies): the peak names [0 0 −1], a cell centre, a finding
        // (it holds at ν = 1: the tool's tiers, 2026-10-24), but its cell is
        // 20.9° wide, so A+ takes PC1, the same axis.
        expect(offcentre.sweep.verdict.features).toEqual([{ kind: 'off_centre', element: 'Nb', direction_uvw: [0, -0.01, 1], magnitude_A: 0.202 }]);
        expect(offcentre.sweep.readings.find((r) => r.page === 'Displacement Directions').reading)
            .toBe('preferred direction [0 0 -1] ± 20.9°, the cell radius at ν = 2 (a finding: it holds at ν = 1, 9.38σ): not resolved finer than that, so the claim takes PC1');
        expect(offcentre.a.verdict.features[0].direction_uvw).toEqual([0, 0, -1]);
        expect(offcentre.a.verdict.features[0].magnitude_A).toBe(0.201);
        // The cluster elements: the gate's (CN 0.5–4.5); perovskite O (CN 8) no longer tried.
        expect(offcentre.sweep.readings.filter((r) => r.page === 'analyze_clusters')).toEqual([]);
        // The lower group: 1.25 × the noise floor (0.026 Å → 0.032 Å), the tool's default.
        const lowering = await runBoth(DEV_CASES.find((item) => item.id === 'dev-symmetry-lowering'));
        expect(lowering.sweep.readings[0]).toMatchObject({ page: 'detect_symmetry at 1.25 × the noise floor', what: 'space group at 0.032 Å', value: 'P4mm', noise_floor_A: 0.026 });
        expect(lowering.sweep.readings.find((r) => r.page === 'measure_symmetry_lowering').reading).toContain('(the lower group P4mm at 0.032 Å)');
    });

    // The room a model has (plan 1.6 ii): on each judgment case, which of
    // A+'s fixed rules misses or misreads the planted truth, read from its
    // own readings, and that the engines hold the right answer.
    it('the judgment subset: where A+\'s fixed joining rules fail, the readings show which rule', async () => {
        const judged = (id) => runBoth(DEV_CASES.find((item) => item.id === id));
        const found = (score) => score.features.map((feature) => `${feature.planted ?? feature.kind}:${feature.found}`);

        // Two features: Ag is split, and by rule a split centre explains its
        // own split shell, so the Jahn–Teller elongation is never claimed.
        const two = await judged('dev-jt-off-centre');
        expect(two.sweep.readings.find((r) => r.page === 'Dashboard partial g(r)').value.peaks_A).toHaveLength(2);
        expect(two.sweep.verdict.features.some((feature) => feature.kind === 'jahn_teller')).toBe(false);
        expect(found(two.scoreSweep)).toEqual(['jahn_teller:false', 'off_centre:true']);
        // The Ag direction map at the engine's resolution (plan item 2.5):
        // ν = 1 for 216 copies, whose twelve cell centres sit 31.7° from every
        // cube axis. Its peak is significant, at [0 −0.62 1] ± 37.4°. Arm A,
        // reading the page as a user would, takes that direction and misses
        // the 15° tolerance (a side miss); A+ applies the tool's bound
        // (directionResolved: a 37.4° cell does not resolve it) and takes PC1.
        const agMap = (arm) => arm.readings.find((r) => r.page === 'Displacement Directions' && r.what.endsWith('Ag'));
        for (const arm of [two.a, two.sweep]) {
            expect(agMap(arm).value).toMatchObject({ frequency: 1, peak_uvw: [0, -0.62, 1], radius_deg: 37.4 });
            expect(agMap(arm).value.peak_sigma).toBeGreaterThanOrEqual(ARM_A_RULES.SIGMA);
        }
        expect(agMap(two.a).reading).toBe('preferred direction [0 -0.62 1] ± 37.4°, the cell radius at ν = 1');
        expect(agMap(two.sweep).reading).toMatch(/: not resolved finer than that, so the claim takes PC1$/);
        const agOf = (score) => score.features.find((feature) => feature.planted === 'off_centre');
        expect(agOf(two.scoreA)).toMatchObject({ direction_ok: false, magnitude_ok: true });
        expect(agOf(two.scoreA).direction_error_deg).toBeCloseTo(31.7, 0);
        expect(agOf(two.scoreSweep)).toMatchObject({ direction_ok: true, magnitude_ok: true });
        expect(agOf(two.scoreSweep).direction_error_deg).toBeLessThan(2);

        // Two readings: the eight wells average to a round Nb ellipsoid, so
        // no split site; the 3 + 3 shell it leaves unexplained becomes a
        // Jahn–Teller claim. The direction map at a finer tiling has the
        // <111> lobe that the default one does not resolve.
        // (Since candidate 8 A+ reads list_sites' split rule: the round
        // ellipsoid resolves no PC1, so no split site, as arm A's page reads it.)
        const eight = await judged('dev-eight-site');
        const nb = eight.sweep.readings.find((r) => r.page === 'list_sites' && r.what.endsWith('Nb'));
        expect(nb.reading).toBe('not a split site');
        expect(nb.value.pc1_resolved).toBe(false);
        const nbPage = eight.a.readings.find((r) => r.page === 'PCA Ellipsoid' && r.what.endsWith('Nb'));
        expect(nbPage.reading).toBe('thermal ellipsoid');
        expect(nbPage.value.pc1_over_pc2).toBeLessThan(ARM_A_RULES.PROLATE_RATIO);
        expect(found(eight.scoreSweep)).toEqual(['off_centre:false']);
        const engine = (await eight.run).engine;
        const coarse = await engine('orientation', { referenceNumber: 2 });
        const fine = await engine('orientation', { referenceNumber: 2, frequency: 3 });
        expect(coarse.peakSignificance).toBeLessThan(ARM_A_RULES.SIGMA);
        expect(coarse.mapSignificance).toBeGreaterThan(ARM_A_RULES.SIGMA);
        expect(fine.peakSignificance).toBeGreaterThan(ARM_A_RULES.SIGMA);
        expect(fine.peakDirection.map((value) => Math.abs(value))).toEqual(fine.peakDirection.map(() => expect.closeTo(1 / Math.sqrt(3), 2)));

        // A choice only the user can make, the one control: since the one
        // shell reading (protocol 2026-10-19.8) A+ reads the Workbench's own
        // joined W–W shell (CN 4, its default) and finds the distorted
        // octahedra. The first peak alone, the window the Workbench asks
        // about when a call cuts the shell, holds no cluster. The judgment
        // (stating the default and what the other window gives) shows in the
        // answer, not in the score.
        const octahedra = await judged('dev-octahedral-clusters');
        expect(found(octahedra.scoreSweep)).toEqual(['cluster_distortion:true']);
        const run = await octahedra.run;
        const shell = shellCatalogue(run.props).shell('W', 'W');
        expect(shell.joined).toBe(true);
        expect(shell.firstPeak.changesCn).toBe(true);
        expect(octahedra.sweep.readings.find((r) => r.page === 'analyze_clusters').what)
            .toBe(`W clusters in ${shell.window[0]}–${shell.window[1]} Å (engine verdict)`);
        const cut = await run.engine('clusters', { element: 'W', rMin: shell.firstPeak.window[0], rMax: shell.firstPeak.window[1] });
        expect(cut.verdict.window.extendedNetwork.because).toBe('no_clusters');

        // A signal at the edge of significance: one weak order at the
        // amplitude whose expected (median) significance against the
        // independent-cell null is 3σ (re-set at protocol 2026-10-19.19), a
        // seed on each side of the fixed 3σ bar by the pair's rule (realised
        // 3–4σ and 2.5–3σ, the B point at rank 1 among the compared modes in
        // both). The fixed bar claims the one and misses the other, though the
        // engines read the same weak order in both; until the re-set both sat
        // far above the bar (6.41σ and 5.65σ) and A+ claimed both.
        for (const [id, sigma, ordered] of [['dev-weak-order-a', 3.02, true], ['dev-weak-order-b', 2.63, false]]) {
            const weak = await judged(id);
            const payload = await (await weak.run).engine('modulations', {});
            const nb = payload.elements.find((entry) => entry.element === 'Nb');
            const point = nb.zoneBoundary.find((entry) => entry.q.join() === '0.5,0.5,0');
            expect(point.sigma, id).toBeCloseTo(sigma, 2);
            expect(point.rank, id).toBe(1);
            expect(point.ordered, id).toBe(ordered);
            expect(nb.verdict.cellDoubling.answer, id).toBe(ordered);
            expect(found(weak.scoreSweep), id).toEqual([`modulation:${ordered}`]);
            // One isotropic site, three null components; the one-component
            // bound the null took before F1 would put both far below the bar.
            expect(nb.nullDof, id).toBeCloseTo(3, 1);
            expect(zoneBoundarySigma(point.ratio * nb.medianPower, nb.sites, payload.family.zoneBoundaryPoints), id).toBeLessThan(2);
        }
    }, 120000);
});
