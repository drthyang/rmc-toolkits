// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// References filled for the screen: each value apart from what stands beside
// it. Filled as it is, "has 6{{r1.cn}} neighbours" reads "66 neighbours", and
// math drops spaces, so "$CN = 6 {{r1.cn}}$" does too. Here a no-break space
// stands wherever a value would touch anything but a space or a mark that
// cannot be read as part of a number (LEFT, RIGHT); in math it is "\ ", inside
// a group of its own, so that x^{{r1.n}} raises the whole number.
//
// For the dock only (turnState.js, components/referenceDisplay.js): the
// verification judges the plain fill (references.js). Pure, no React.

import { fillReferences } from './references';

// Code (fenced, then inline) and math (display, open while it streams, then
// inline), in the order remark reads them; the odd pieces of a split are these.
export const SEGMENTS = /(```[\s\S]*?(?:```|$(?![\s\S]))|`[^`\n]*`|^\$\$[\s\S]*?(?:\$\$|$(?![\s\S]))|(?<!\\)\$(?:[^$\n]|\n(?!\s*(?:\n|\$\$)))+\$)/gm;
export const kindOf = (segment) => {
    if (segment.startsWith('`')) return 'code';
    if (segment.startsWith('$')) return 'math';
    return 'prose';
};

// A reference, with the emphasis or code marks that wrap it alone.
const WRAPPED = /(\*{1,3}|_{1,3}|~~|`|)(\{\{[^{}]{1,120}\}\})\1/g;
// What draws nothing: marks, link brackets and targets, zero-width characters.
const UNDRAWN_BEFORE = /[*_`~[\p{Cf}]+$/u;
const UNDRAWN_AFTER = /^(?:[*_`~\p{Cf}]|\]\([^)\s]*\))+/u;
// What a value may touch.
const LEFT = /(?:^|[\s=≤≥≈×/(|:"“‘–—…])$/;
const RIGHT = /^(?:$|[\s=≤≥≈×/()\]|:;!?%°"'”’–—…]|-\p{L}|[.,][*_`~)\]"'”’|]*(?:\s|$))/u;
const MATH_LEFT = /[=(|&:/]$/;
const MATH_RIGHT = /^(?:[=)|&:/]|[.,]$)/;

const clearBefore = (text) => LEFT.test(text.replace(UNDRAWN_BEFORE, ''));
const clearAfter = (text) => RIGHT.test(text.replace(UNDRAWN_AFTER, ''));

// Math: spaces and braces draw nothing; at its ends, what stands outside counts.
const mathClear = (before, after, outside) => {
    const left = before.replace(/[\s{}]+$/, '');
    const right = after.replace(/^[\s{}]+/, '');
    return [
        /^\$*$/.test(left) ? clearBefore(outside.before) : MATH_LEFT.test(left),
        /^\$*$/.test(right) ? clearAfter(outside.after) : MATH_RIGHT.test(right)
    ];
};

/** `text` with every reference `store` can fill written in, apart from its neighbours. */
export const fillSeparated = (text, store) => {
    if (typeof text !== 'string' || !text.includes('{{')) return text;
    let out = '';
    let rest = text;
    text.split(SEGMENTS).forEach((segment, index) => {
        const math = index % 2 === 1 && kindOf(segment) === 'math';
        const outside = { before: out, after: rest.slice(segment.length) };
        let from = 0;
        for (const match of segment.matchAll(WRAPPED)) {
            const [whole, marks, reference] = match;
            const { text: value, filled } = fillReferences(reference, store);
            if (!filled) continue;
            out += segment.slice(from, match.index);
            from = match.index + whole.length;
            if (math) {
                const [left, right] = mathClear(out.slice(outside.before.length), segment.slice(from), outside);
                out += `${marks}{${left ? '' : '\\ '}${value}${right ? '' : '\\ '}}${marks}`;
            } else {
                const left = clearBefore(out) && !(/[–—]$/.test(out) && /^[-−+±]/.test(value));
                out += `${left ? '' : '\u00a0'}${marks}${value}${marks}${clearAfter(rest.slice(from)) ? '' : '\u00a0'}`;
            }
        }
        out += segment.slice(from);
        rest = rest.slice(segment.length);
    });
    return out;
};
