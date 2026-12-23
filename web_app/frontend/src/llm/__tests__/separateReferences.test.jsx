// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// A number the dock writes in place of a reference never runs into what stands
// beside it ("has 6{{…}} neighbours" read "66 neighbours"; math drops spaces,
// so "$CN = 6 {{…}}$" did too). Read on the text as MarkdownMessage draws it.

import { describe, expect, it } from 'vitest';
import { renderToStaticMarkup } from 'react-dom/server';
import MarkdownMessage from '../components/MarkdownMessage';
import { displayReferences } from '../components/referenceDisplay';
import { collapseFilledEchoes } from '../copilot/echoedReferences';
import { createReferenceStore, fillReferences } from '../copilot/references';
import { applyTurnEvent, closeTurn, newAssistantTurn } from '../copilot/turnState';

const DATA = { cn: { X_per_Y: 6 }, mean_d_A: 2.637, area_A2: 0.0123, shift_A: -7.5, big: 8421, el: 'X', list: [31, 32] };
const store = () => {
    const references = createReferenceStore();
    references.put('r1', DATA);
    return references;
};

// What is read on the screen: KaTeX's drawing without its MathML copy, blocks
// and cells apart, everything inline side by side.
const read = (text, options = {}) => renderToStaticMarkup(<MarkdownMessage {...options}>{text}</MarkdownMessage>)
    .replace(/<span class="katex-mathml">[\s\S]*?<\/math><\/span>/g, '')
    .replace(/<\/?(?:p|li|ul|ol|t[drh]|table|thead|tbody|pre|h\d|div|br|blockquote|hr)\b[^>]*>/g, '\n')
    .replace(/<[^>]*>/g, '')
    .replace(/&nbsp;|\u00a0/g, ' ').replace(/&lt;/g, '<').replace(/&gt;/g, '>').replace(/&quot;/g, '"').replace(/&#x27;/g, "'").replace(/&amp;/g, '&')
    .replace(/[\u200b\ufeff]/g, '').replace(/[ \n]+/g, ' ').trim();
const live = (raw, streaming = false) => read(raw, { references: store(), streaming });
const ended = (raw) => read(collapseFilledEchoes(fillReferences(raw, store()).text, raw, store()));

describe('a filled-in number never runs into its neighbours', () => {
    it.each([
        ['The CN is 6{{r1.cn.X_per_Y}} here.', 'The CN is 6 6 here.'],
        ['Each Y has 6{{r1.cn.X_per_Y}} neighbours.', 'Each Y has 6 6 neighbours.'],
        ['$CN = 6 {{r1.cn.X_per_Y}}$', 'CN=6 6'],
        ['$d = 2.637 {{r1.mean_d_A}}$', 'd=2.637 2.637'],
        ['$CN =\n6 {{r1.cn.X_per_Y}}$', 'CN=6 6'],
        ['$$\nn = 6 {{r1.cn.X_per_Y}}\n$$', 'n=6 6'],
        ['$$\nn = 6 {{r1.cn.X_per_Y}}', 'n=6 6'],
        ['$$\n\nn = 6 {{r1.cn.X_per_Y}}\n$$', 'n=6 6'],
        ['Y $$n = 6 {{r1.cn.X_per_Y}}$$', 'Y n=6 6'],
        // Dollar signs that open no math
        ['\\$5 and 6{{r1.big}} is $x$', '$5 and 6 8421 is x'],
        ['$5 and 6{{r1.big}}\n\nfor $x$', '$5 and 6 8421 for x'],
        ['for $5 {{r1.cn.X_per_Y}}\n$$\nn = 6 {{r1.big}}\n$$', 'for $5 6 n=6 8421'],
        ['```\n$a = {{r1.big}}$\n```', '$a = 8421 $'],
        // Two references, a digit after, a sign, a decimal point
        ['{{r1.cn.X_per_Y}}{{r1.big}} there', '6 8421 there'],
        ['{{r1.cn.X_per_Y}}.{{r1.big}} there', '6 . 8421 there'],
        ['({{r1.cn.X_per_Y}},{{r1.big}})', '(6 , 8421)'],
        ['${{r1.cn.X_per_Y}} {{r1.big}}$', '6 8421'],
        ['{{r1.cn.X_per_Y}}5 there', '6 5 there'],
        ['5.{{r1.cn.X_per_Y}} there', '5. 6 there'],
        ['{{r1.cn.X_per_Y}}.5 there', '6 .5 there'],
        ['2.637 Å {{r1.mean_d_A}}.5 there', '2.637 Å 2.637 .5 there'],
        ['d -{{r1.mean_d_A}} there', 'd - 2.637 there'],
        ['-{{r1.mean_d_A}}', '- 2.637'],
        ['3–{{r1.shift_A}} there', '3– -7.5 there'],
        // Exponents, superscripts and subscripts
        ['{{r1.cn.X_per_Y}}² there', '6 ² there'],
        ['{{r1.cn.X_per_Y}}e5 there', '6 e5 there'],
        ['6<sup>{{r1.big}}</sup> there', '6 8421 there'],
        ['{{r1.big}}<sub>2</sub> there', '8421 2 there'],
        ['$x^{{r1.big}}$', 'x 8421'],
        ['$x_{{{r1.big}}}$', 'x 8421'],
        ['${{r1.big}}^2$', '8421 2'],
        // Units and labels
        ['{{r1.mean_d_A}}Å there', '2.637 Å there'],
        ['${{r1.mean_d_A}}\\mathrm{Å}$', '2.637 A˚'],
        // Marks and edges that draw nothing
        ['6**{{r1.big}}** there', '6 8421 there'],
        ['**6**{{r1.big}} there', '6 8421 there'],
        ['**{{r1.big}}**6 there', '8421 6 there'],
        ['{{r1.big}}**6** there', '8421 6 there'],
        ['6${{r1.big}}$ there', '6 8421 there'],
        ['${{r1.big}}$6 there', '8421 6 there'],
        ['$6${{r1.big}} there', '6 8421 there'],
        ['`6{{r1.big}}` there', '6 8421 there'],
        ['6\u200b{{r1.big}} there', '6 8421 there'],
        ['6\ufeff{{r1.big}} there', '6 8421 there'],
        ['{{r1.big}}\ufeff6 there', '8421 6 there'],
        ['{{r1.big}}-5 there', '8421 -5 there'],
        ['6[{{r1.big}}](https://x.y) there', '6 8421 there'],
        ['[{{r1.big}}](https://x.y)6 there', '8421 6 there'],
        // Table cells
        ['| a | b |\n|---|---|\n|6{{r1.big}}|{{r1.cn.X_per_Y}}|', 'a b 6 8421 6']
    ])('%s', (raw, expected) => {
        expect(live(raw)).toBe(expected);
        expect(ended(raw)).toBe(expected);
    });

    it.each([
        ['d = {{r1.mean_d_A}} Å, CN {{r1.cn.X_per_Y}}.', 'd = 2.637 Å, CN 6.'],
        ['**{{r1.mean_d_A}} Å** (~{{r1.big}}): {{r1.cn.X_per_Y}}-fold, 3.1–{{r1.big}}, {{r1.big}}%, {{r1.big}}°, {{r1.big}}×', null],
        ['{{r1.el}}–Y, 1/{{r1.cn.X_per_Y}} and {{r1.cn.X_per_Y}}/{{r1.big}}; [{{r1.big}}]', 'X–Y, 1/6 and 6/8421; [8421]'],
        ['window {{r1.list}} Å', 'window [31, 32] Å'],
        ['$d = {{r1.mean_d_A}}$ and $( {{r1.big}} )$', '$d = {2.637}$ and $( {8421} )$']
    ])('adds nothing where a gap is there already: %s', (raw, expected) => {
        expect(displayReferences(raw, { store: store() })).toBe(expected ?? fillReferences(raw, store()).text);
    });

    it('writes a number whole where math takes one character', () => {
        const drawn = renderToStaticMarkup(<MarkdownMessage references={store()}>{'$\\frac{{r1.big}}{{r1.cn.X_per_Y}} + \\sqrt{{r1.mean_d_A}}$'}</MarkdownMessage>);
        expect(drawn).not.toContain('katex-error');
        expect(drawn).toMatch(/<mfrac><mrow>.*8421.*<\/mrow><mrow>.*6.*<\/mrow><\/mfrac>.*<msqrt><mrow>.*2\.637.*<\/mrow><\/msqrt>/);
    });

    it('on random texts, drawn live, streaming and ended', () => {
        let seed = 7;
        const pick = (list) => { seed = (seed * 48271) % 2147483647; return list[seed % list.length]; };
        const PLAIN = ['6', '2.637', '5', ' ', ' ', '-', '−', '+', '±', '.', ',', 'Å', 'e', '²', '**', '*', '(', ')', ' = ', '–', '%', 'CN ', '\n', '|', ': ', '/', '`', '<sub>2</sub>'];
        const MATH = ['6', '2.637', '5', ' ', ' ', '-', '+', '.', ',', 'x', '^', '_', '=', '\\,', '\\approx ', '\\frac', '\\text{Å}', '{6}', '('];
        const REFS = ['{{r1.big}}', '{{r1.cn.X_per_Y}}', '{{r1.mean_d_A}}', '{{r1.shift_A}}'];
        // The values 8421 and 7.5 are never typed: what stands around them is what was drawn.
        const touches = (text) => /[\p{L}\p{N}.,+−±-](?:8421|-7\.5)|(?:8421|7\.5)(?:[\p{L}\p{N}+−±]|[.,-]\d)/u.test(text);
        for (let round = 0; round < 60; round += 1) {
            const math = round % 2 === 1;
            const parts = Array.from({ length: 7 }, (_, index) => (index % 3 === 1 ? pick(REFS) : pick(math ? MATH : PLAIN)));
            const raw = math ? `${pick(['', '6', 'd '])}$${parts.join('')}$${pick(['', '6', ' Å'])}` : `Y${parts.join('')}`;
            for (const drawn of [live(raw), live(raw, true), ended(raw)]) {
                expect({ raw, drawn, touches: !drawn.includes('\\') && touches(drawn) }).toEqual({ raw, drawn, touches: false });
            }
        }
    });

    it('a finished answer, its Outcome note, and the text a stopped one leaves', () => {
        const raw = 'Each Y has 6{{r1.cn.X_per_Y}} neighbours.\n\nOutcome: achieved — CN 6{{r1.cn.X_per_Y}} found';
        const turn = [
            { type: 'round', round: 0 },
            { type: 'tool_start', id: 't1', name: 'find_gr_peaks', label: 'g(r) peaks', args: {} },
            { type: 'tool_end', id: 't1', name: 'find_gr_peaks', status: 'ok', args: {}, data: DATA, checks: [], error: null, ms: 1, ref: 'r1', analysis: true },
            { type: 'round', round: 1 },
            { type: 'text', delta: raw }
        ].reduce((current, event) => applyTurnEvent(current, event, 0), newAssistantTurn(0));
        const text = fillReferences(raw, store()).text;
        const done = applyTurnEvent(turn, {
            type: 'done', text, rawText: raw, outcome: { status: 'achieved', note: '1 analysis ran. CN 66 found', body: 'Each Y has 66 neighbours.' }, stoppedBy: 'answer', audit: [], gates: []
        }, 0);
        expect(read(done.items.at(-1).text)).toBe('Each Y has 6 6 neighbours.');
        expect(read(done.outcome.note)).toBe('1 analysis ran. CN 6 6 found');
        expect(read(closeTurn(turn, 'user').text)).toContain('Each Y has 6 6 neighbours.');
    });
});
