// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// A number the model typed AND quoted by reference, as the dock shows it.
// Some local models (gemma4:26b) write "2.637 Å {{r1.first_shell.mean_d_A}}":
// the value, then its reference, so the filled answer read "2.637 Å 2.637".
// The dock leaves such a reference out and shows what was typed.
//
// A repeated number is harmless, a lost one is not. So a reference is left
// out only where its value is written, digit for digit, just before it (a
// rounded number is another number: "a cutoff of 3.50 Å {{…}}"), and:
//   - between them stands at most a unit or an "X per Y" that the reference's
//     own path names (mean_d_A is in Å, cn.Se_per_Ta is Se per Ta);
//   - the clause ends after it, or goes on with "and" ("At 3.23 Å {{…}} is
//     the mean" needs both), its unit or label first where none was typed;
//   - a word, "=" or the like, or nothing leads to the typed number: no
//     range, list, limit sign, uncertainty or minus;
//   - a whole number, which may number a site or an atom, has such a unit or
//     label ("atoms" is not enough), or follows "CN", or is written with
//     thousands separators;
//   - it is not in code.
// Anything else shows both.
//
// For the dock's transcript (turnState.js) and its streaming text
// (components/referenceDisplay.js). What is judged, and what the model reads
// back, keep both numbers. Pure, no React.

import { fillReferences } from './references';
import { fillSeparated } from './separateReferences';

// A number (thousands separators well formed only: "215,252", never "1,2"),
// at most 24 characters with no digit or brace, then a reference in double
// braces on the same line. It does not start inside a word.
const ECHO = new RegExp(
    '(?<!\\p{L})([-−]?(?:\\d{1,3}(?:,\\d{3})+|\\d+)(?:\\.\\d+)?)([^\\d\\n{}]{0,24}?)\\{\\{([^{}\\n]{1,120})\\}\\}',
    'gu'
);

// How the tools' keys end (mean_d_A, mean_deg2, n_atoms), and the unit typed.
const UNITS = {
    A: ['Å'], A2: ['Å²'], A3: ['Å³'], deg: ['°', 'deg'], deg2: ['deg²', '°²'], sigma: ['σ'], percent: ['%'], pct: ['%'], atoms: ['atoms']
};
// The units and labels a reference's path names: "Å" for first_shell.mean_d_A,
// "Se per Ta" and "per Ta" for cn.Se_per_Ta.
const pathLabels = (path) => [
    ...path.split(/[.[\]_]+/).flatMap((key) => (Object.hasOwn(UNITS, key) ? UNITS[key] : [])),
    ...[...path.matchAll(/([A-Za-z]+)_(per_[A-Za-z]+)/g)].flatMap(([, x, per]) => [`${x} ${per}`, per].map((label) => label.replaceAll('_', ' ')))
];

// What may stand before the typed number on its line, and after the reference
// (" a", " an": an "and" still being streamed).
const LEAD = /(?:^|[|(]|(?:(?<![\p{L}\p{N}.])(?!(?:minus|negative|to|and|or)$)\p{L}[\p{L}\p{M}\p{N}]*|\))\s*[:=≈~]?)$/iu;
const CLAUSE_END = /^[*_]*(?:\)|[.,;:!?](?=[\s*_)]|$)| *(?:$|[\n|])| (?:an?$|and\b))/;
const COORDINATION = /\b(?:CN|coordination number)(?: is| of)?\s*[:=≈~]?$/i;
// Code: any fence or code tag so far, a backtick earlier in the paragraph, an
// indented line. Wider than Markdown's own rules, so that no code is missed.
const FENCE = /^[\s>*+\d.)-]*(?:`{3}|~{3})|<(?:code|pre)\b/im;
const INDENTED = /^[\s>*+\d.)-]*(?: {4}|\t)/;
const inCode = (before, line) => FENCE.test(before) || INDENTED.test(line) || before.split(/\n\s*\n/).at(-1).includes('`');

// Whether the clause ends after the reference, or after its unit or label
// (`labels`), which may still be on its way in a text being written.
const clauseEnds = (after, labels) => {
    const rest = after.normalize('NFC');
    return CLAUSE_END.test(rest) || labels.some((label) => (
        ` ${label}`.normalize('NFD').startsWith(after.normalize('NFD'))
        || (rest.startsWith(` ${label}`) && CLAUSE_END.test(rest.slice(label.length + 1)))
    ));
};

const isEcho = ({ literal, between, path, value, before, after }) => {
    if (literal.replaceAll(',', '').replace('−', '-') !== value) return false;
    if (/\t|\s{2}/.test(between)) return false; // columns
    const labels = pathLabels(path);
    const label = between.trim().normalize('NFC');
    if (label && !labels.includes(label)) return false;
    if (!clauseEnds(after, label ? [] : labels)) return false;
    const line = before.slice(before.lastIndexOf('\n') + 1);
    if (inCode(before, line)) return false;
    // Without the line's quote and list marks, and emphasis.
    const lead = line.replace(/^[\s>]*(?:(?:[-*+]|\d+[.)])\s+)?/, '').replace(/[\s*]+$/, '');
    if (!LEAD.test(lead)) return false;
    if (/^[-−]?\d+$/.test(literal) && (!label || label === 'atoms')) {
        return !label && COORDINATION.test(lead) && /(?:^|[._])cn(?:[._]|$)/.test(path);
    }
    return true;
};

/**
 * The text without each reference whose value is typed just before it:
 * "2.637 Å {{r1.x_A}}." → "2.637 Å.". `store` the turn's reference store (its
 * `resolve`). Any other text is returned as given. A text still being written
 * only gains by it: a reference at its end is left out until what follows
 * says that both are needed.
 */
export const collapseEchoes = (text, store) => {
    if (typeof text !== 'string' || !text.includes('{{') || !store) return text;
    return text.replace(ECHO, (whole, literal, between, inner, offset) => {
        const path = inner.trim();
        const { text: value, filled } = fillReferences(`{{${path}}}`, store);
        return filled && isEcho({
            literal, between, path, value, before: text.slice(0, offset), after: text.slice(offset + whole.length)
        }) ? `${literal}${between.trimEnd()}` : whole;
    });
};

/** `raw` (an answer as the model wrote it) as the dock writes it: echoes shown once, each value apart from its neighbours. */
export const fillForDock = (raw, store) => fillSeparated(collapseEchoes(raw, store), store);

/**
 * `filled` (the answer as the verification filled it, its Outcome line taken
 * out) as the dock writes `raw` (the same answer as the model wrote it): each
 * line of `filled` that is a line of the plain fill, in order, as fillForDock
 * has it; any other line is left alone.
 */
export const collapseFilledEchoes = (filled, raw, store) => {
    if (typeof filled !== 'string' || typeof raw !== 'string') return filled;
    const once = fillForDock(raw, store).split('\n');
    const shown = new Map();
    fillReferences(raw, store).text.split('\n').forEach((line, index) => {
        const key = line.trim();
        shown.set(key, [...(shown.get(key) || []), once[index].trim()]);
    });
    return filled.split('\n').map((line) => {
        const key = line.trim();
        const next = key && shown.get(key)?.shift();
        return next ? line.split(key).join(next) : line;
    }).join('\n');
};
