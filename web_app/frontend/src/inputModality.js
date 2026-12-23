// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// Browsers count a clicked <select> as :focus-visible, so CSS alone cannot
// keep the keyboard's focus ring off it. This marks the page: data-input =
// "pointer" on <html> from a press until the next key; index.css reads it.

const MODIFIERS = new Set(['Shift', 'Control', 'Alt', 'Meta']);

/** Start tracking; returns the function that stops it. */
export const trackInputModality = () => {
    const root = document.documentElement;
    const press = () => { root.dataset.input = 'pointer'; };
    const key = (event) => { if (!MODIFIERS.has(event.key)) delete root.dataset.input; };
    document.addEventListener('pointerdown', press, true);
    document.addEventListener('keydown', key, true);
    return () => {
        document.removeEventListener('pointerdown', press, true);
        document.removeEventListener('keydown', key, true);
        delete root.dataset.input;
    };
};
