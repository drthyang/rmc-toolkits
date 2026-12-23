// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// A number the model typed directly before a computed one (copilot/
// echoedReferences.js): "2.64 Å (2.637)", once where the digits are the same.
// In the examples {n} stands for a reference whose value is n.

import { createElement } from 'react';
import { renderToStaticMarkup } from 'react-dom/server';
import { describe, expect, it } from 'vitest';
import { answerParts } from '../components/answerParts';
import MarkdownMessage from '../components/MarkdownMessage';
import { displayReferences } from '../components/referenceDisplay';
import { fillForDock } from '../copilot/echoedReferences';
import { createReferenceStore, fillReferences } from '../copilot/references';
import { applyTurnEvent, closeTurn, newAssistantTurn } from '../copilot/turnState';
import { parseOutcome } from '../copilot/verification/outcome';
import { computeOutcome } from '../copilot/verification/verdict';

// "2.64 {2.637} Å" → the text with references, and the store that fills them.
const written = (example) => {
    const values = [];
    const raw = example.replace(/\{([-+\d.e]+|\[[^\]]*\]|[A-Z][a-z]?)\}/g, (_, value) => {
        values.push(/^[A-Z]/.test(value) ? value : JSON.parse(value));
        return `{{r1.v.${values.length - 1}}}`;
    });
    const store = createReferenceStore();
    store.put('r1', { v: values });
    return { raw, store, data: { v: values } };
};
const shown = (example) => { const { raw, store } = written(example); return fillForDock(raw, store); };
// What is read on the screen: KaTeX's drawing without its MathML copy.
const html = (example) => { const { raw, store } = written(example); return renderToStaticMarkup(createElement(MarkdownMessage, { references: store }, raw)); };
const read = (example) => html(example).replace(/<span class="katex-mathml">[\s\S]*?<\/math><\/span>/g, '').replace(/<[^>]*>/g, ' ')
    .replace(/&quot;/g, '"').replace(/&gt;/g, '>').replace(/[\u200b\s]+/g, ' ').replace(/ (?=[),.])|(?<=\() /g, '').trim();

const SENTENCES = [
    // No typed number directly before it: filled as it is
    ['between 3 and {3.23} Å', 'between 3 and 3.23 Å'],
    ['Site 3 has {3.23} Å', 'Site 3 has 3.23 Å'],
    ['2, {3}', '2, 3'],
    ['6 neighbours {6}', '6 neighbours 6'],
    ['3 and/or {3.23} Å', '3 and/or 3.23 Å'],
    ['3.23(4) {3.23}', '3.23(4) 3.23'],
    ['R² {0.98}', 'R² 0.98'],
    ['CN 6.\n\n{3.23} Å', 'CN 6.\n\n3.23 Å'],
    ['Site 3\n\n{3.23} Å', 'Site 3\n\n3.23 Å'],
    ['window 3 {[31, 32]}', 'window 3 [31, 32]'],
    ['Site 3 {X}', 'Site 3 X'],
    // Other digits: in brackets
    ['2.64 Å {2.637}', '2.64 Å (2.637)'],
    ['2.64 {2.637} Å', '2.64 (2.637) Å'],
    ['>= 3.25 {3.254}', '>= 3.25 (3.254)'],
    ['±0.125 {0.1254}', '±0.125 (0.1254)'],
    ['3.20 {3.2}', '3.20 (3.2)'],
    ['1e-3 {0.001}', '1e-3 (0.001)'],
    ['Site 3 {2.637} Å', 'Site 3 (2.637) Å'],
    ['Y1 {2.637} Å', 'Y1 (2.637) Å'],
    ['Site 3\n{2.637} Å', 'Site 3\n(2.637) Å'],
    ['6{3} neighbours', '6 (3) neighbours'],
    ['2.64Å{2.637}', '2.64Å (2.637)'],
    ['2.64\u00a0Å {2.637}', '2.64\u00a0Å (2.637)'],
    ['2.64\u202f{2.637} Å', '2.64\u202f(2.637) Å'],
    ['2.64\t{2.637}', '2.64\t(2.637)'],
    ['3.4 Se/Ta {3.25}', '3.4 Se/Ta (3.25)'],
    // At most nine spaces, as in a sentence and not a column
    [`2.64${' '.repeat(9)}{2.637}`, `2.64${' '.repeat(9)}(2.637)`],
    [`2.64${' '.repeat(10)}{2.637}`, `2.64${' '.repeat(10)}2.637`],
    // Unclear whether it is the same number: in brackets
    ['2.64 ± 0.125 {0.125}', '2.64 ± 0.125 (0.125)'],
    ['3.23 ± 0.02 Å {0.02}', '3.23 ± 0.02 Å (0.02)'],
    ['3.23 +/- 0.02 Å {0.02}', '3.23 +/- 0.02 Å (0.02)'],
    ['$3.23 \\pm 0.02 {0.02}$', '$3.23 \\pm 0.02 (0.02)$'],
    ['3.1 – 3.23 {3.23}', '3.1 – 3.23 (3.23)'],
    ['3.1 - 3.23 Å {3.23}', '3.1 - 3.23 Å (3.23)'],
    ['3.1 Å – 3.23 Å {3.23}', '3.1 Å – 3.23 Å (3.23)'],
    ['3.1 − 3.23 {3.23}', '3.1 − 3.23 (3.23)'],
    ['CN13.25 Se per Ta {3.25}', 'CN13.25 Se per Ta (3.25)'],
    ['13.25 {3.25}', '13.25 (3.25)'],
    ['1.3.25 {3.25}', '1.3.25 (3.25)'],
    ['Y3.25 {3.25}', 'Y3.25 (3.25)'],
    ['-1.5 {1.5}', '-1.5 (1.5)'],
    ['−1.5 {1.5}', '−1.5 (1.5)'],
    ['2−1.5 {-1.5}', '2−1.5 (-1.5)'],
    ['+1.5 {1.5}', '+1.5 (1.5)'],
    ['±0.125 {0.125}', '±0.125 (0.125)'],
    ['3.1–3.23 {3.23}', '3.1–3.23 (3.23)'],
    ['3.1‑3.23 {3.23}', '3.1‑3.23 (3.23)'],
    ['1/3.23 {3.23}', '1/3.23 (3.23)'],
    ['10^3.5 {3.5}', '10^3.5 (3.5)'],
    ['2,3 {23}', '2,3 (23)'],
    ['12,34.5 {1234.5}', '12,34.5 (1234.5)'],
    ['12345,678 {12345678}', '12345,678 (12345678)'],
    ['Site 3 {3} neighbours', 'Site 3 (3) neighbours'],
    ['6 {6} neighbours', '6 (6) neighbours'],
    ['-6 {-6}', '-6 (-6)'],
    ['90 {90}°', '90 (90)°'],
    ['3.23\n{3.23}', '3.23\n(3.23)'],
    // The same digits: once
    ['3.23 {3.23}', '3.23'],
    ['3.23 Å {3.23}.', '3.23 Å.'],
    ['3.23 {3.23} Å', '3.23 Å'],
    ['(3.23 Å {3.23})', '(3.23 Å)'],
    ['3.23 Å {3.23}, so', '3.23 Å, so'],
    ['3.23 {3.23}Å', '3.23 Å'],
    ['3.23\u00a0Å\u00a0{3.23}.', '3.23\u00a0Å.'],
    ['3.25 Se/Ta {3.25}', '3.25 Se/Ta'],
    ['- 3.23 Å {3.23}', '- 3.23 Å'],
    ['Site 3\n- 3.23 Å {3.23}', 'Site 3\n- 3.23 Å'],
    ['the mean – 3.23 Å {3.23}', 'the mean – 3.23 Å'],
    // One space goes with it, and only where nothing would run together
    ['3.23   {3.23}\nNext', '3.23  \nNext'],
    ['3.23 {3.23}(4)', '3.23 (4)'],
    ['3.23 {3.23}**6**', '3.23 **6**'],
    ['3.23 {3.23}$6$', '3.23 $6$'],
    ['3.23 {3.23}.5', '3.23 .5'],
    ['3.23{3.23} Å', '3.23 Å'],
    ['3.25 Se per Ta {3.25}', '3.25 Se per Ta'],
    ['6 Se per Ta {6}', '6 Se per Ta'],
    ['90° {90}', '90°'],
    ['−1.5 {-1.5}', '−1.5'],
    ['-1.5 {-1.5}', '-1.5'],
    ['215,252 {215252} atoms', '215,252 atoms'],
    ['1,234.5 Å³ {1234.5}', '1,234.5 Å³'],
    ['1e-7 {1e-7}', '1e-7'],
    // Each reference by itself
    ['Site 3 has {3.23} Å, 2.64 Å {2.637}, CN 6 {6}, d 3.23 Å {3.23}.', 'Site 3 has 3.23 Å, 2.64 Å (2.637), CN 6 (6), d 3.23 Å.'],
    // Code, and a reference that names nothing
    ['`{"n":{6}}`', '`{"n":6}`'],
    ['6 {{r1.no}}', '6 {{r1.no}}'],
    // Known limits: only what stands before counts
    ['{6}5', '65'],
    ['{6}{7}', '67'],
    ['2,{3}', '2,3'],
    ['3.23 Å {3.23} Å', '3.23 Å Å'],
    ['25 K {25}', '25 K 25'],
    ['2.64 **{2.637}**Å', '2.64 **(2.637)**Å'],
    ['`{"d": 2.64 {2.637}}`', '`{"d": 2.64 (2.637)}`'],
    ['[x](https://y.z/2{6})', '[x](https://y.z/2 (6))'],
    ['$2.64\\,\\text{Å} {2.637}$', '$2.64\\,\\text{Å} 2.637$']
];

// Where the look counts, as MarkdownMessage draws it.
const DRAWN = [
    ['$d = 2.64 {2.637}$', 'd = 2.64 (2.637)'],
    ['$$\nd = 2.64 {2.637}\n$$', 'd = 2.64 (2.637)'],
    ['- Y\n\n  $$\n  d = 2.64 {2.637}\n  $$', 'Y d = 2.64 (2.637)'],
    ['$$\n\\begin{aligned} d &= 2.64 {2.637} \\\\ n &= {8.5} \\end{aligned}\n$$', 'd n = 2.64 (2.637) = 8.5'],
    ['$CN = 6 {6}$', 'C N = 6 (6)'],
    ['$d = 3.23 {3.23}$', 'd = 3.23'],
    ['$d = 2.64$ {2.637}', 'd = 2.64 (2.637)'],
    ['$10^{3}$', '1 0 3'],
    ['$d = {{r1.no}}$', 'd = [number missing]'],
    ['d = 6 {{r1.no}}', 'd = 6 number missing'],
    ['| a | b |\n|---|---|\n| 2.64 | {2.637} |\n| 2.64 {2.637} | 3.23 Å {3.23} |', 'a b 2.64 2.637 2.64 (2.637) 3.23 Å'],
    ['[2.64 Å {2.637}](https://y.z)', '2.64 Å (2.637)'],
    ['**2.64 Å** {2.637}', '2.64 Å (2.637)'],
    ['**2.64** Å {2.637}', '2.64 Å (2.637)'],
    ['2.64 **{2.637}** Å', '2.64 (2.637) Å'],
    ['6 **{6}** neighbours', '6 (6) neighbours'],
    ['**3.23** {3.23}', '3.23 (3.23)'],
    ['**3.23 Å {3.23}** there', '3.23 Å there'],
    ['`2.64` {2.637}', '2.64 (2.637)'],
    ['Site 3\n* {3.23} Å\n* {3.4} Å', 'Site 3 3.23 Å 3.4 Å'],
    ['Site 3\n  * **{3.23}** Å', 'Site 3 3.23 Å'],
    ['Site 3\n- {3.23} Å', 'Site 3 3.23 Å'],
    ['Site 3\n+ {3.23} Å', 'Site 3 3.23 Å'],
    ['Site 3\n1. {3.23} Å', 'Site 3 3.23 Å'],
    ['Site 3\n**{3.23}** Å', 'Site 3 (3.23) Å']
];

describe('a typed number directly before a computed one', () => {
    it.each(SENTENCES)('%s', (example, expected) => {
        expect(shown(example)).toBe(expected);
    });

    it.each(DRAWN)('drawn: %s', (example, expected) => {
        expect(read(example)).toBe(expected);
    });

    it('draws a fraction, bold text and a link as such, and leaves JSON valid', () => {
        expect(html('$\\frac{{3}}{{4}}$')).toContain('<mfrac><mn>3</mn><mn>4</mn></mfrac>');
        expect(html('**3.23 Å {3.23}** there')).toContain('<strong>3.23 Å</strong>');
        expect(html('[2.64 Å {2.637}](https://y.z)')).toMatch(/<a href="https:\/\/y\.z"[^>]*>2\.64 Å \(2\.637\)<\/a>/);
        expect(JSON.parse(shown('{"n":{6}, "d": 3.23 {3.23}}'))).toEqual({ n: 6, d: 3.23 });
    });

    it.each([
        ['**3.23 {3.23}**-fold', '<strong>3.23</strong>-fold'], ['**3.23 Å {3.23}**—short', '<strong>3.23 Å</strong>—short'],
        ['__3.23 Å {3.23}__ here', '<strong>3.23 Å</strong> here'], ['_3.23 Å {3.23}_ here', '<em>3.23 Å</em> here'],
        ['*3.23 Å {3.23}* here', '<em>3.23 Å</em> here'], ['~~3.23 {3.23}~~ here', '<del>3.23</del> here'],
        ['**3.23 Å {3.23}**<br>next', '<strong>3.23 Å</strong><br/>next'], ['**3.23 Å {3.23}**–4', '<strong>3.23 Å</strong>–4'],
        ['**3.23 Å {3.23}**/x', '<strong>3.23 Å</strong>/x'], ['3.23   {3.23}\nNext', '3.23<br/>\nNext']
    ])('keeps the marks around a left-out number working: %s', (example, expected) => {
        expect(html(example)).toBe(`<p>${expected}</p>`);
    });

    it('a pair counts as one number where a long answer folds', () => {
        const pairs = 'The octahedra are slightly distorted.\n\nThe analysis gives a mean distance of 2.64 Å {2.637}, a second shell at 3.41 {3.412} Å, '
            + 'a contact of **3.34 Å** {3.338}, an angle spread of 4.1° {4.12}, and a displacement of 0.12 Å {0.124} for the site.';
        expect(shown(pairs)).toContain('2.64 Å (2.637), a second shell at 3.41 (3.412) Å, a contact of **3.34 Å** (3.338)');
        expect(answerParts(shown(pairs)).rest).toBe('');
        // Other numbers in brackets still count.
        expect(answerParts(shown(pairs).replace(/ \(/g, ' x (')).rest).not.toBe('');
        expect(answerParts(shown(pairs).replace(/ \(/g, ' (n = ')).rest).not.toBe('');
    });

    it.each([
        'Å', '\u212b', 'A\u030a', 'angstrom', 'Angstroms', 'Å²', 'Å^2', 'Å^{2}', 'Å**2', 'Å³', 'Å^3', 'Å**3', 'Å⁻¹', 'Å^-1', 'Å^{-1}', 'Å**-1',
        '°', 'deg', 'degree', 'degrees', '°²', 'deg²', 'deg^2', 'deg**2', 'σ', 'sigma', '%', '\\%', 'percent', 'X per Y'
    ])('knows the unit %s', (unit) => {
        const { store } = written('{6}{2.637}');
        expect(fillForDock(`6 ${unit} {{r1.v.0}}.`, store)).toBe(`6 ${unit}.`);
        expect(fillForDock(`2.64 ${unit} {{r1.v.1}}`, store)).toBe(`2.64 ${unit} (2.637)`);
    });

    it('text with no store, or no text, is returned as given', () => {
        expect(fillForDock('3.23 {{r1.x}}', null)).toBe('3.23 {{r1.x}}');
        expect(fillForDock(undefined, createReferenceStore())).toBe(undefined);
    });

    it('on random answers: every typed character stays, and a value is left out only after its own digits', () => {
        let seed = 11;
        const pick = (list) => { seed = (seed * 48271) % 2147483647; return list[seed % list.length]; };
        const TYPED = [
            '3.23', '3.23', '6', '2.64', '-1.5', '−1.5', '215,252', ' ', ' ', ' ', '  ', ' Å', '°', ' X per Y', ' and ', 'Site ', '.', ',', '-', '–', '±', ' ± ', ' – ', ' - ',
            '(', ')', '**', '*', '_', '__', '~~', '`', '$', '\n', '\n* ', '\n- ', '\n1. ', '  \n', '\n\n', '|', '^', '{', '}', '\\'
        ];
        const VALUES = ['3.23', '6', '2.637', '-1.5', '1.5', '215252'];
        const literal = (text) => text.replace(/[.*+?^${}()|[\]\\]/g, '\\$&');
        // The check's own reading of "the same digits directly before it".
        const sameBefore = (before, value) => {
            const number = before.trimEnd().replace(/ *(?:Å|°|X per Y)$/, '');
            const run = number.match(/[\p{L}\p{N}.,+−±^–-]*$/u)[0].replace('−', '-').replace(/^215,252$/, '215252');
            return run === value && !(value === '6' && number === before.trimEnd())
                && !/(?:± *|\d *(?:Å|°|X per Y)? *[–-] +)$/.test(number.slice(0, number.length - run.length));
        };
        for (let round = 0; round < 4000; round += 1) {
            const store = createReferenceStore();
            store.put('r1', { v: VALUES.map(Number) });
            const texts = [];
            const values = [];
            for (let n = 0; n < 2; n += 1) {
                texts.push(Array.from({ length: 1 + (round % 5) }, () => pick(TYPED)).join(''));
                values.push(pick(VALUES));
            }
            const end = pick(['', ' Å', '.', ' there', '**', '__', '_ x', '~~', '\n', '/', '–']);
            const raw = texts.map((text, n) => `${text}{{r1.v.${VALUES.indexOf(values[n])}}}`).join('') + end;
            // Typed text in full, then the value, the value in brackets, or nothing (one space may go with it).
            const found = fillForDock(raw, store).match(new RegExp(`^${texts.map((text, n) => (
                `(?:${literal(text)}(?:( ?\\(${literal(values[n])}\\)|${literal(values[n])})|())|${literal(text.replace(/ $/, ''))}())`
            )).join('')}${literal(end)}$`));
            expect({ raw, kept: Boolean(found) }).toEqual({ raw, kept: true });
            texts.forEach((text, n) => {
                if (found[3 * n + 1] == null) expect({ raw, n, same: sameBefore(text, values[n]) }).toEqual({ raw, n, same: true });
            });
        }
    });

    it('while the answer streams, what is shown only grows', () => {
        for (const [example] of [...SENTENCES, ...DRAWN]) {
            const { raw, store } = written(example);
            // Spaces aside: the one before a left-out number may still come back.
            const bare = (text) => text.replace(/\s+/g, '');
            const whole = bare(fillForDock(raw, store));
            for (let end = 1; end <= raw.length; end += 1) {
                const live = displayReferences(raw.slice(0, end), { store, streaming: true }).replace(/\[number missing\]\([^)]*\)$|\\text\{\[number missing\]\}$/, '');
                if (!raw.includes('r1.no')) expect({ raw, end, grows: whole.startsWith(bare(live).replace(/\{$/, '')) }).toEqual({ raw, end, grows: true });
            }
        }
    });
});

describe('the dock\'s turn', () => {
    const turnOf = (example) => {
        const { raw, data } = written(example);
        return {
            raw,
            turn: [
                { type: 'round', round: 0 },
                { type: 'tool_start', id: 't1', name: 'find_gr_peaks', label: 'g(r) peaks', args: {} },
                { type: 'tool_end', id: 't1', name: 'find_gr_peaks', status: 'ok', args: {}, data, checks: [], error: null, ms: 1, ref: 'r1', analysis: true },
                { type: 'round', round: 1 },
                { type: 'text', delta: raw }
            ].reduce((current, event) => applyTurnEvent(current, event, 0), newAssistantTurn(0))
        };
    };
    const done = (example, text = null) => {
        const { raw, turn } = turnOf(example);
        const { store } = written(example);
        const answer = text ?? fillReferences(raw, store).text;
        const outcome = computeOutcome({ text: answer, modelOutcome: parseOutcome(answer) });
        return { answer, outcome, turn: applyTurnEvent(turn, { type: 'done', text: answer, rawText: raw, outcome, stoppedBy: 'answer', audit: [], gates: [] }, 0) };
    };

    it('shows the finished answer and its Outcome sentence by the rule, and the model reads back the plain fill', () => {
        const { turn, outcome } = done('Mean 2.64 Å {2.637}.\n\nOutcome: achieved — CN 6 {6}, $$x$$\n\nSite 3 has {3.23} Å.');
        expect(turn.items.at(-1).text).toBe('Mean 2.64 Å (2.637).\n\nSite 3 has 3.23 Å.');
        expect(turn.outcome.note).toBe(outcome.note.replace('CN 6 6', 'CN 6 (6)'));
        expect(turn.outcome.note).toContain('CN 6 (6), $$x$$');
        expect(turn.text).toBe('Mean 2.64 Å 2.637.\n\nOutcome: achieved — CN 6 6, $$x$$\n\nSite 3 has 3.23 Å.');
    });

    it('shows an answer without an Outcome line, and one the turn\'s own results fill otherwise as it came', () => {
        expect(done(' Mean 2.64 Å {2.637}. ').turn.items.at(-1).text).toBe('Mean 2.64 Å (2.637).');
        expect(done('Mean 2.64 Å {2.637}.', 'Mean 2.64 Å 2.6371.').turn.items.at(-1).text).toBe('Mean 2.64 Å 2.6371.');
    });

    it('a stopped answer is remembered as it was shown', () => {
        const closed = closeTurn(turnOf('Mean 2.64 Å {2.637}, d 3.23 Å {3.23}.').turn, 'user');
        expect(closed.items.at(-1).text).toBe('Mean 2.64 Å (2.637), d 3.23 Å.');
        expect(closed.text).toBe('Mean 2.64 Å (2.637), d 3.23 Å.\n\n(Interrupted before the answer was finished.)');
    });
});
