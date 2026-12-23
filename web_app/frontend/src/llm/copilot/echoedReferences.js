// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// A number the model typed AND quoted by reference, as the dock shows it.
// Some local models (gemma4:26b) write "2.64 Å {{r1.first_shell.mean_d_A}}":
// the value, then its reference, so the filled answer read "2.64 Å 2.64".
// The dock shows the engine's value once, with the unit that sat between them
// ("3.25 Se per Ta {{r2.…}}" → "3.25 Se per Ta").
//
// Only where the two are certainly one quantity: a repeated number is
// harmless, a lost one is not ("between 3 and {{…}} Å", "Site 3 has {{…}} Å").
// So an echo needs all of these, and anything else is left as written:
//   - the same value, exactly or rounded to three or more digits, same sign;
//   - between them at most a unit or an "X per Y" that the reference's own
//     path names (mean_d_A is in Å, cn.Se_per_Ta is Se per Ta);
//   - a small whole number (it may number a site or a shell) has such a unit
//     or label, or stands right after "CN" before a coordination number;
//   - the typed number is no range end, limit, uncertainty or list item, and
//     no unit or uncertainty follows a reference that has its unit already.
//
// Display only: the dock's transcript (turnState.js) and its streaming text
// (components/referenceDisplay.js) use it. The verification and the
// validation never do: what is judged is what the model wrote. Pure, no React.

import { fillReferences, isReferenceName } from './references';

// A number (thousands separators well formed only: "215,252", never "1,2"),
// at most 24 characters with no digit or brace, then a reference in double
// braces on the same line. It does not start inside a word or a number.
const ECHO = new RegExp(
    '(?<![\\p{L}\\p{M}\\p{N}_.,])([-−]?(?:\\d{1,3}(?:,\\d{3})+|\\d+)(?:\\.\\d+)?)([^\\d\\n{}]{0,24}?)\\{\\{([^{}\\n]{1,120})\\}\\}',
    'gu'
);

// A unit as it is typed, and as the tools' keys end (mean_d_A, mean_deg2).
const UNITS = {
    'Å': ['A'], 'Å²': ['A2'], 'Å³': ['A3'], '°': ['deg'], deg: ['deg'], 'deg²': ['deg2'], '°²': ['deg2'],
    'σ': ['sigma'], '%': ['percent', 'pct'], atoms: ['atoms']
};
const UNIT_NEXT = /^ ?(?:[Å°σ%]|(?:deg|atoms)(?!\p{L}))/u;
const PER = /^(?:\p{L}+ )?\p{L}+ per \p{L}+$/u;

// What the typed number belongs to when it is not the reference's value: a
// range, a limit, an uncertainty, a product, a row of numbers before it, or
// the name of an atom or a site.
const OTHER_NUMBER = new RegExp(
    '(?:[\\d^+±×/<>≤≥–—−-]|(?<!\\p{L})(?:to|from|between|between.*(?:and|or)|until|through|within|below|above|under|over|beyond|than|least|most|versus|vs\\.?'
    + '|(?:cut-?off|limit|threshold|tolerance)(?: of| is|\\s*[=:])?|atom|site|cell|step|no\\.)|#)$',
    'iu'
);
const COORDINATION = /(?:\bCN|\bcoordination number)\s*(?:[=:≈~]|is|of)?$/i;

const plain = (literal) => literal.replaceAll(',', '').replace('−', '-');

// Whether `value` (the reference's text) is the typed number.
const sameNumber = (literal, value) => {
    const typed = Number(plain(literal));
    const engine = value.trim() ? Number(value) : NaN;
    if (!Number.isFinite(typed) || !Number.isFinite(engine)) return false;
    if (typed === engine) return true;
    const digits = plain(literal).replace(/^-?[0.]*/, '').replace('.', '');
    const decimals = plain(literal).split('.')[1]?.length ?? 0;
    return digits.length >= 3 && engine.toFixed(decimals) === typed.toFixed(decimals);
};

// Whether the reference's path names the unit or label typed before it.
const pathNames = (path, label) => {
    const keys = PER.test(label) ? [label.replaceAll(' ', '_')] : (Object.hasOwn(UNITS, label) ? UNITS[label] : []);
    return keys.some((key) => `_${path.replace(/[.[\]]+/g, '_')}_`.includes(`_${key}_`));
};

const isEcho = ({ literal, between, path, value, before, after }) => {
    if (!sameNumber(literal, value)) return false;
    if (/\t|\s{2}/.test(between)) return false; // columns
    const label = between.trim().normalize('NFC');
    if (label && !pathNames(path, label)) return false;
    if (label && (/^[\d([–—−±-]/.test(after) || UNIT_NEXT.test(after) || after.trimStart().startsWith(label.split(' ')[0]))) return false;
    // The line up to the number, without its list bullet and emphasis marks.
    const lead = before.slice(before.lastIndexOf('\n') + 1).replace(/^\s*[-*+]\s+/, '').replace(/[\s*_]+$/, '');
    if (OTHER_NUMBER.test(lead)) return false;
    if ((before.match(/^[ \t]*(?:```|~~~)/gm) || []).length % 2) return false; // a code block's columns
    const small = /^[-−]?\d{1,3}$/.test(literal);
    if (small && (!label || label === 'atoms')) {
        return !label && COORDINATION.test(lead) && /(?:^|[._])cn(?:[._]|$)/.test(path);
    }
    return true;
};

/**
 * The text with each echoed number dropped before its reference:
 * "2.64 Å {{r1.x_A}}" → "{{r1.x_A}} Å" (filled as usual afterwards). `store`
 * the turn's reference store (its `resolve`). Any other text is returned as given.
 */
export const collapseEchoes = (text, store) => {
    if (typeof text !== 'string' || !text.includes('{{') || !store) return text;
    return text.replace(ECHO, (whole, literal, between, inner, offset) => {
        const path = inner.trim();
        const value = isReferenceName(path) ? store.resolve(path) : null;
        if (value == null) return whole;
        const echo = isEcho({
            literal, between, path, value: String(value), before: text.slice(0, offset), after: text.slice(offset + whole.length)
        });
        return echo ? `{{${path}}}${between.trimEnd()}` : whole;
    });
};

/**
 * `filled` (the answer as the verification filled it, its Outcome line taken
 * out) with each number that `raw` (the same answer as the model wrote it)
 * typed before its own reference shown once: "2.64 Å 2.64" → "2.64 Å". Line
 * by line, so that a number is only dropped in the sentence it echoes in; a
 * line that is not found as `raw` fills it is left alone.
 */
export const collapseFilledEchoes = (filled, raw, store) => {
    if (typeof filled !== 'string' || typeof raw !== 'string') return filled;
    const collapsed = collapseEchoes(raw, store);
    if (collapsed === raw) return filled;
    const fill = (line) => fillReferences(line, store).text.trim();
    const once = collapsed.split('\n');
    const shown = new Map();
    raw.split('\n').forEach((line, index) => {
        const key = fill(line);
        // Two lines that read the same but collapse differently: keep both numbers.
        const text = fill(once[index]);
        shown.set(key, shown.has(key) && shown.get(key) !== text ? key : text);
    });
    return filled.split('\n').map((line) => {
        const key = line.trim();
        return key && shown.has(key) ? line.replace(key, () => shown.get(key)) : line;
    }).join('\n');
};
