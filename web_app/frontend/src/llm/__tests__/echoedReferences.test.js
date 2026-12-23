// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// A number the model typed before its own reference is shown once in the dock
// (copilot/echoedReferences.js): gemma4:26b wrote "2.64 Å {{r1.…}}", which
// read "2.64 Å 2.64" once filled. Display only.

import { describe, expect, it } from 'vitest';
import { createReferenceStore, fillReferences } from '../copilot/references';
import { collapseEchoes, collapseFilledEchoes } from '../copilot/echoedReferences';
import { applyTurnEvent, newAssistantTurn } from '../copilot/turnState';
import { displayReferences } from '../components/referenceDisplay';

const store = () => {
    const references = createReferenceStore();
    references.put('r1', { first_shell: { mean_d_A: 2.637, cn: { Se_per_Ta: 6 } }, peaks_A: [{ r: 2.52 }] });
    return references;
};

describe('a number typed before its own reference', () => {
    it('drops the typed number and keeps the reference with its unit', () => {
        const raw = 'Mean distance: 2.64 Å {{r1.first_shell.mean_d_A}}; CN 6 {{r1.first_shell.cn.Se_per_Ta}} per Ta.';
        expect(collapseEchoes(raw, store())).toBe('Mean distance: {{r1.first_shell.mean_d_A}} Å; CN {{r1.first_shell.cn.Se_per_Ta}} per Ta.');
        expect(fillReferences(collapseEchoes(raw, store()), store()).text).toBe('Mean distance: 2.637 Å; CN 6 per Ta.');
    });

    it('leaves a different number, an unknown reference and plain text alone', () => {
        const raw = 'Shell at 3.10 Å {{r1.first_shell.mean_d_A}}, peak {{r1.peaks_A.0.r}}, missing 4 {{r1.nope}}.';
        expect(collapseEchoes(raw, store())).toBe(raw);
        expect(collapseEchoes('No references here: 2.64 Å.', store())).toBe('No references here: 2.64 Å.');
        expect(collapseEchoes(raw, null)).toBe(raw);
    });

    it('shows the filled answer\'s echoed numbers once', () => {
        const raw = 'Mean 2.64 Å {{r1.first_shell.mean_d_A}} and CN 6 {{r1.first_shell.cn.Se_per_Ta}}.';
        const filled = fillReferences(raw, store()).text;
        expect(filled).toBe('Mean 2.64 Å 2.637 and CN 6 6.');
        expect(collapseFilledEchoes(filled, raw, store())).toBe('Mean 2.637 Å and CN 6.');
    });

    it('the streaming text shows it once too', () => {
        expect(displayReferences('CN 6 {{r1.first_shell.cn.Se_per_Ta}} per Ta', { store: store(), streaming: true })).toBe('CN 6 per Ta');
    });

    it('the dock\'s ended turn shows the answer with each number once, and keeps the text the model reads', () => {
        const raw = 'Mean 2.64 Å {{r1.first_shell.mean_d_A}}.\nOutcome: done.';
        const events = [
            { type: 'round', round: 0 },
            { type: 'tool_start', id: 't1', name: 'find_gr_peaks', label: 'g(r) peaks', args: {} },
            { type: 'tool_end', id: 't1', name: 'find_gr_peaks', status: 'ok', args: {}, data: { first_shell: { mean_d_A: 2.637, cn: { Se_per_Ta: 6 } } }, checks: [], error: null, ms: 1, ref: 'r1', analysis: true },
            { type: 'round', round: 1 },
            { type: 'text', delta: raw },
            {
                type: 'done', text: 'Mean 2.64 Å 2.637.\nOutcome: done.', rawText: raw,
                outcome: { status: 'achieved', note: '1 analysis ran.', body: 'Mean 2.64 Å 2.637.', claimed: null, computed: true },
                stoppedBy: 'answer', audit: [], references: { written: 1, filled: 1, unknown: [] }, gates: []
            }
        ];
        const turn = events.reduce((current, event) => applyTurnEvent(current, event, 0), newAssistantTurn(0));
        expect(turn.items.filter((item) => item.kind === 'text').at(-1).text).toBe('Mean 2.637 Å.');
        expect(turn.text).toBe('Mean 2.64 Å 2.637.\nOutcome: done.');
    });

    describe('with a short unit or label between the number and its reference', () => {
        const labelled = () => {
            const references = store();
            references.put('r2', { cn: { Se_per_Ta: 3.25 } });
            references.put('r5', { angle: { mean_deg2: 127 } });
            return references;
        };

        it('shows "3.25 Se per Ta" and "127 deg²" once, the label after the value', () => {
            const raw = 'CN 3.25 Se per Ta {{r2.cn.Se_per_Ta}}; spread 127 deg² {{r5.angle.mean_deg2}}.';
            expect(collapseEchoes(raw, labelled())).toBe('CN {{r2.cn.Se_per_Ta}} Se per Ta; spread {{r5.angle.mean_deg2}} deg².');
            const filled = fillReferences(raw, labelled()).text;
            expect(filled).toBe('CN 3.25 Se per Ta 3.25; spread 127 deg² 127.');
            expect(collapseFilledEchoes(filled, raw, labelled())).toBe('CN 3.25 Se per Ta; spread 127 deg².');
        });

        it('still collapses a plain unit', () => {
            expect(fillReferences(collapseEchoes('d = 2.64 Å {{r1.first_shell.mean_d_A}}', labelled()), labelled()).text).toBe('d = 2.637 Å');
        });

        it('keeps a mismatch visible', () => {
            const raw = 'CN 3.20 Se per Ta {{r2.cn.Se_per_Ta}}.';
            expect(collapseEchoes(raw, labelled())).toBe(raw);
            const filled = fillReferences(raw, labelled()).text;
            expect(collapseFilledEchoes(filled, raw, labelled())).toBe('CN 3.20 Se per Ta 3.25.');
        });

        it('leaves a clause, a long label, a line break and digits between them alone', () => {
            for (const raw of [
                '6 neighbours, of which {{r1.first_shell.cn.Se_per_Ta}} are Se.',
                '6 neighbours of which most {{r1.first_shell.cn.Se_per_Ta}}.',
                '6 extraordinarilylongwordlabel {{r1.first_shell.cn.Se_per_Ta}}.',
                '6 Se\n{{r1.first_shell.cn.Se_per_Ta}}.',
                '6 (Se) {{r1.first_shell.cn.Se_per_Ta}}.',
                '6 Se per Ta2 {{r1.first_shell.cn.Se_per_Ta}}.'
            ]) {
                expect(collapseEchoes(raw, labelled())).toBe(raw);
            }
        });

        it('leaves a number without its reference and a reference to another value alone', () => {
            expect(collapseEchoes('CN 3.25 Se per Ta.', labelled())).toBe('CN 3.25 Se per Ta.');
            const other = 'CN 3.25 Se per Ta {{r1.first_shell.mean_d_A}}.';
            expect(collapseEchoes(other, labelled())).toBe(other);
        });

        it('the dock\'s streaming text shows it once', () => {
            expect(displayReferences('CN 3.25 Se per Ta {{r2.cn.Se_per_Ta}}', { store: labelled(), streaming: true })).toBe('CN 3.25 Se per Ta');
        });
    });
    describe('with a thousands separator in the typed number', () => {
        const grouped = () => {
            const references = store();
            references.put('r3', { n_atoms: 215252, volume_A3: 1234.5, small: 2, tail: 234, pair: 34 });
            return references;
        };

        it('shows "215,252" and its reference 215252 once', () => {
            const raw = 'The box holds 215,252 {{r3.n_atoms}} atoms.';
            expect(collapseEchoes(raw, grouped())).toBe('The box holds {{r3.n_atoms}} atoms.');
            const filled = fillReferences(raw, grouped()).text;
            expect(filled).toBe('The box holds 215,252 215252 atoms.');
            expect(collapseFilledEchoes(filled, raw, grouped())).toBe('The box holds 215252 atoms.');
            expect(displayReferences('215,252 atoms {{r3.n_atoms}}', { store: grouped(), streaming: true })).toBe('215252 atoms');
        });

        it('reads a decimal with grouping, with its unit', () => {
            const raw = 'Volume 1,234.5 Å³ {{r3.volume_A3}}.';
            expect(collapseEchoes(raw, grouped())).toBe('Volume {{r3.volume_A3}} Å³.');
            expect(collapseFilledEchoes(fillReferences(raw, grouped()).text, raw, grouped())).toBe('Volume 1234.5 Å³.');
        });

        it('never merges a comma list into one number', () => {
            const references = grouped();
            references.put('r4', { a: 12, b: 1234, c: 12345678 });
            for (const raw of [
                'Shells 1,2 {{r4.a}}.',
                'Shells 12,34 {{r4.b}}.',
                'Counts 12345,678 {{r4.c}}.',
                'Counts 1,2345 {{r4.a}}.'
            ]) {
                expect(collapseEchoes(raw, references)).toBe(raw);
            }
            // The last item of a list stays too: "Shells 1,2 {{…}}" may be two shells and a count.
            for (const [raw, shown] of [
                ['Shells 1,2 {{r3.small}}.', 'Shells 1,2 2.'],
                ['Shells 12,34 {{r3.pair}}.', 'Shells 12,34 34.'],
                ['Shells 1,234 {{r3.tail}}.', 'Shells 1,234 234.']
            ]) {
                expect(collapseEchoes(raw, references)).toBe(raw);
                expect(collapseFilledEchoes(shown, raw, references)).toBe(shown);
            }
        });

        it('keeps a grouped number that differs from the engine\'s value visible', () => {
            const raw = 'The box holds 215,253 {{r3.n_atoms}} atoms.';
            expect(collapseEchoes(raw, grouped())).toBe(raw);
            expect(collapseFilledEchoes(fillReferences(raw, grouped()).text, raw, grouped())).toBe('The box holds 215,253 215252 atoms.');
        });
    });

    // An invented box: sites 1-6, distances in Å, counts per atom.
    describe('never deletes a number the user would miss', () => {
        const box = () => {
            const references = createReferenceStore();
            references.put('r1', {
                mean_d_A: 3.23, max_d_A: 3, sd_d_A: 0.0213, shift_A: -0.5, move_A: 0.5, tilt_deg: 12.5, angle_deg: 120,
                variance_deg2: 127.3, peak: { significance_sigma: 5.23 }, occupied_percent: 12.5, fraction: 0.125, blank: '',
                cn: { X_per_Y: 3, Y_per_X: 3.23 }, n_sites: 3, n_atoms: 4096, pair: { n_atoms: 3 }, volume_A3: 1234.5
            });
            return references;
        };
        const shown = (raw) => {
            const live = displayReferences(raw, { store: box() });
            // The ended turn's answer reads as the streamed one did.
            expect(collapseFilledEchoes(fillReferences(raw, box()).text, raw, box())).toBe(live);
            return live;
        };

        it.each([
            // Ranges and limits
            ['between 3 and {{r1.mean_d_A}} Å', 'between 3 and 3.23 Å'],
            ['from 3 to {{r1.mean_d_A}} Å', 'from 3 to 3.23 Å'],
            ['3 Å to {{r1.mean_d_A}} Å', '3 Å to 3.23 Å'],
            ['3 or {{r1.mean_d_A}} Å', '3 or 3.23 Å'],
            ['3.1–3.23 Å {{r1.mean_d_A}}', '3.1–3.23 Å 3.23'],
            ['3.1 - 3.23 Å {{r1.mean_d_A}}', '3.1 - 3.23 Å 3.23'],
            ['within 3.23 Å {{r1.mean_d_A}}', 'within 3.23 Å 3.23'],
            ['between 3.1 and 3.23 Å {{r1.mean_d_A}}', 'between 3.1 and 3.23 Å 3.23'],
            ['3.1 to **3.23 Å {{r1.mean_d_A}}**', '3.1 to **3.23 Å 3.23**'],
            ['With a cutoff of 3.23 Å {{r1.mean_d_A}} is the mean', 'With a cutoff of 3.23 Å 3.23 is the mean'],
            ['d ≤ 3.23 Å {{r1.mean_d_A}}', 'd ≤ 3.23 Å 3.23'],
            // Labels of sites, shells and atoms
            ['Site 3 has {{r1.mean_d_A}} Å', 'Site 3 has 3.23 Å'],
            ['Site 3 {{r1.mean_d_A}} Å', 'Site 3 3.23 Å'],
            ['Site 3 {{r1.cn.X_per_Y}} neighbours', 'Site 3 3 neighbours'],
            ['Site Y3 {{r1.cn.X_per_Y}} neighbours', 'Site Y3 3 neighbours'],
            ['Shell 3 atoms {{r1.pair.n_atoms}}', 'Shell 3 atoms 3'],
            ['Atom 4096 {{r1.n_atoms}} atoms', 'Atom 4096 4096 atoms'],
            ['Y4096 {{r1.n_atoms}} atoms', 'Y4096 4096 atoms'],
            ['CN 3 {{r1.n_sites}} sites', 'CN 3 3 sites'],
            ['Sites 1, 3 {{r1.n_sites}}', 'Sites 1, 3 3'],
            // Counts beside distances
            ['Within 3 Å {{r1.cn.X_per_Y}} X atoms', 'Within 3 Å 3 X atoms'],
            ['At 3.23 Å {{r1.cn.Y_per_X}} neighbours', 'At 3.23 Å 3.23 neighbours'],
            ['3 X at {{r1.mean_d_A}} Å', '3 X at 3.23 Å'],
            ['3 X per Y {{r1.cn.Y_per_X}}', '3 X per Y 3.23'],
            ['At 3.2 Å {{r1.mean_d_A}} is the mean', 'At 3.2 Å 3.23 is the mean'],
            ['At 3.23 Å {{r1.mean_d_A}} Å', 'At 3.23 Å 3.23 Å'],
            ['At 12.5 deg {{r1.tilt_deg}}°', 'At 12.5 deg 12.5°'],
            ['3 X per Y {{r1.cn.X_per_Y}} X', '3 X per Y 3 X'],
            // Signs
            ['shift −0.5 Å {{r1.move_A}}', 'shift −0.5 Å 0.5'],
            ['shift 0.5 Å {{r1.shift_A}}', 'shift 0.5 Å -0.5'],
            // Percentages, a blank value
            ['12.5 % {{r1.fraction}}', '12.5 % 0.125'],
            ['12.5 % {{r1.tilt_deg}}°', '12.5 % 12.5°'],
            ['0.0 {{r1.blank}}', '0.0 '],
            // Uncertainties
            ['3.23(4) Å {{r1.mean_d_A}}', '3.23(4) Å 3.23'],
            ['3.23 Å {{r1.mean_d_A}}(4)', '3.23 Å 3.23(4)'],
            ['3.23 ± 0.0213 Å {{r1.sd_d_A}}', '3.23 ± 0.0213 Å 0.0213'],
            // Tables, lists and code
            ['| 3 | {{r1.mean_d_A}} |', '| 3 | 3.23 |'],
            ['| 3 {{r1.mean_d_A}} |', '| 3 3.23 |'],
            ['3. {{r1.mean_d_A}} Å', '3. 3.23 Å'],
            ['Y  3.23  {{r1.mean_d_A}}', 'Y  3.23  3.23'],
            ['Y\t3.23\t{{r1.mean_d_A}}', 'Y\t3.23\t3.23'],
            ['1 3.23 {{r1.mean_d_A}}', '1 3.23 3.23'],
            ['```\nY 3.23 {{r1.mean_d_A}}\n```', '```\nY 3.23 3.23\n```']
        ])('%s', (raw, expected) => {
            expect(shown(raw)).toBe(expected);
        });

        it.each([
            ['d = 3.23 Å {{r1.mean_d_A}}.', 'd = 3.23 Å.'],
            ['3.23 {{r1.mean_d_A}} Å', '3.23 Å'],
            ['**3.23 Å {{r1.mean_d_A}}**', '**3.23 Å**'],
            ['- 3.23 Å {{r1.mean_d_A}}', '- 3.23 Å'],
            ['| Y | 3.23 Å {{r1.mean_d_A}} |', '| Y | 3.23 Å |'],
            ['3.23 Y per X {{r1.cn.Y_per_X}}', '3.23 Y per X'],
            ['3 X per Y {{r1.cn.X_per_Y}}', '3 X per Y'],
            ['the CN is 3 {{r1.cn.X_per_Y}}', 'the CN is 3'],
            ['coordination number = 3 {{r1.cn.X_per_Y}}', 'coordination number = 3'],
            ['shift −0.5 Å {{r1.shift_A}}', 'shift -0.5 Å'],
            ['CN 3 {{r1.cn.X_per_Y}} and 3.23 Å {{r1.mean_d_A}}', 'CN 3 and 3.23 Å'],
            ['4096 atoms {{r1.n_atoms}}', '4096 atoms'],
            ['120° {{r1.angle_deg}}', '120°'],
            ['127 deg² {{r1.variance_deg2}}', '127.3 deg²'],
            ['5.23σ {{r1.peak.significance_sigma}}', '5.23σ'],
            ['12.5 % {{r1.occupied_percent}}', '12.5 %']
        ])('still shows once: %s', (raw, expected) => {
            expect(shown(raw)).toBe(expected);
        });

        it('treats each reference of a sentence by itself, at its own place', () => {
            expect(shown('Site 3 {{r1.cn.X_per_Y}} neighbours, so CN 3 {{r1.cn.X_per_Y}}; d 3.23 Å {{r1.mean_d_A}}, between 3 and {{r1.mean_d_A}} Å.'))
                .toBe('Site 3 3 neighbours, so CN 3; d 3.23 Å, between 3 and 3.23 Å.');
            // The echo's text inside a longer number is not the echo.
            expect(shown('First 13.23 Å {{r1.mean_d_A}}, then 3.23 Å {{r1.mean_d_A}}.')).toBe('First 13.23 Å 3.23, then 3.23 Å.');
        });

        it('keeps every typed number at every moment of a stream', () => {
            const raw = 'Site 3 has {{r1.mean_d_A}} Å, between 3 and {{r1.mean_d_A}} Å.';
            for (let end = 1; end <= raw.length; end += 1) {
                const live = displayReferences(raw.slice(0, end), { store: box(), streaming: true });
                expect('Site 3 has 3.23 Å, between 3 and 3.23 Å.'.startsWith(live.replace(/\{$/, ''))).toBe(true);
            }
        });

        it('keeps both numbers where two lines of the ended answer read the same and only one is an echo', () => {
            const raw = 'CN 3 {{r1.n_sites}}\nCN 3 {{r1.cn.X_per_Y}}';
            expect(collapseFilledEchoes('CN 3 3\nCN 3 3', raw, box())).toBe('CN 3 3\nCN 3 3');
        });

        it('finds the lines of an answer whose Outcome line was taken out', () => {
            const raw = '  d 3.23 Å {{r1.mean_d_A}}\n\nOutcome: achieved\n\nSite 3 has {{r1.mean_d_A}} Å';
            expect(collapseFilledEchoes('d 3.23 Å 3.23\n\nSite 3 has 3.23 Å', raw, box())).toBe('d 3.23 Å\n\nSite 3 has 3.23 Å');
        });
    });
});
