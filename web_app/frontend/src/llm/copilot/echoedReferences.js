// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// A number the model typed AND quoted by reference, as the dock shows it.
// Some local models (gemma4:26b) write "2.64 Å {{r1.first_shell.mean_d_A}}":
// the value, then its reference. The dock shows the computed number in
// brackets after the typed one, "2.64 Å (2.637)", or once when the digits are
// the same, "2.637 Å". What the model typed stays as typed, but for one space
// before a number that is left out.
//
// One test decides, on the text just before the reference, the same in prose,
// tables, code and math. A typed number stands directly before it when that
// text ends in a digit, then at most a unit or an "X per Y" ("Se per Ta"),
// then only spaces (at most nine), one line break or the marks * ` $. The computed number is
// left out when the typed one is certainly the same: character for character
// (a thousands comma and "−" aside), no mark between them, nothing that could
// belong to a longer number, an uncertainty or a range before it ("CN13.25",
// "± 0.125", "3.1 – 3.23"), and
// not a bare whole number, which may name a site ("Site 3 (3) neighbours").
// Any other reference is filled as it is ("between 3 and 3.23 Å").
//
// For the dock's transcript (turnState.js) and its streaming text
// (components/referenceDisplay.js); what is judged is the plain fill. Pure, no React.

import { fillReferences } from './references';

// The units of the tools' numbers (their keys end in _A, _A2, _A3, _deg, _deg2,
// _sigma, _percent, _pct; Q is in Å⁻¹), as models write them.
const POWER = (digits, raised) => `(?:${raised}|(?:\\^|\\*\\*)\\{?${digits}\\}?)`;
const UNIT = [
    `(?:Å|A\\u030a|\\u212b|[Aa]ngstr[oö]ms?)(?:${POWER('[23]', '[²³]')}|${POWER('[-−]1', '⁻¹')})?`,
    `(?:°|deg(?:rees?)?)${POWER('2', '²')}?`, 'σ|sigma', '\\\\?%|percent', '\\p{L}+ per \\p{L}+', '\\p{Lu}\\p{L}*/\\p{Lu}\\p{L}*'
].join('|');
const SPACES = '[ \\t\\u00a0\\u202f*`$]{0,9}';
// ("* " after a line break is a list's mark, not emphasis.)
const TYPED = new RegExp(`(?<=\\d)(?:(${SPACES})(${UNIT}))?((?:${SPACES}\\n(?!\\s*\\*\\s))?${SPACES})$`, 'u');
/** A computed number in brackets after a typed one: with it, one number (answerParts.js). */
export const BRACKETED = new RegExp(`(?<=\\d(?:${SPACES}(?:${UNIT}))?${SPACES})\\([-\\d.e+]+\\)`, 'gu');
const REFERENCE = /\{\{\s*[^{}]{1,120}?\s*\}\}/g;

// Thousands commas in their full form ("215,252", never "2,3") and a typed "−".
const GROUPED = /(?<![\p{L}\p{N}.,])\d{1,3}(?:,\d{3})+(?=(?:\.\d+)?$)/u;
const MINUS = /−(?=[\d,.]+$)/;
const LONGER = new RegExp(`(?:[\\p{L}\\p{N}\\p{Pd}.,+±^/]|(?:±|\\+/[-−]|\\\\pm) *|\\d *(?:${UNIT})? *[\\p{Pd}−] +)$`, 'u');
// Where the space before a left-out number stays: what follows would run into the typed one.
const KEEPS_SPACE = /^(?:[\p{L}(]|[*_~`$]*\p{N}|[.,]\d)/u;

const isSame = (typed, unit, value) => {
    const number = typed.replace(MINUS, '-').replace(GROUPED, (digits) => digits.replaceAll(',', ''));
    return number.endsWith(value) && !LONGER.test(number.slice(0, -value.length))
        && (/\D/.test(value.slice(1)) || Boolean(unit) || GROUPED.test(typed));
};

/** `text` with every reference `store` can fill written in as the dock shows it (see the header). */
export const fillForDock = (text, store) => {
    if (typeof text !== 'string' || !store) return text;
    let end = 0;
    let out = '';
    for (const match of text.matchAll(REFERENCE)) {
        const value = fillReferences(match[0], store).text;
        const before = text.slice(0, match.index);
        const typed = Number.isFinite(Number(value)) && value.trim() ? before.match(TYPED) : null;
        out += text.slice(end, match.index);
        end = match.index + match[0].length;
        if (!typed) out += value;
        else if (!/[*`$\n]/.test(`${typed[1]}${typed[3]}`) && isSame(before.slice(0, typed.index), typed[2], value)) {
            if (typed[3] && !KEEPS_SPACE.test(text.slice(end))) out = out.slice(0, -1);
        } else out += `${typed[0] === '' || (typed[2] && !typed[3]) ? ' ' : ''}(${value})`;
    }
    return out + text.slice(end);
};
