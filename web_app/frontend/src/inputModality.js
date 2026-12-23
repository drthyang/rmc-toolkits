// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// Browsers count a clicked <select> as :focus-visible, so CSS alone cannot
// keep the keyboard's focus ring off it. This marks the page: data-input =
// "pointer" on <html> from a press until the next key; index.css reads it.
// data-pressing is there only while the browser may still focus what was
// pressed, so a field the app focuses on a click is not taken for it (App.css).

const MODIFIERS = new Set(['Shift', 'Control', 'Alt', 'Meta']);

/** Start tracking; returns the function that stops it. */
export const trackInputModality = () => {
    const root = document.documentElement;
    const press = () => { root.dataset.input = 'pointer'; root.dataset.pressing = ''; };
    const release = () => { delete root.dataset.pressing; };
    // Runs before the click's own handlers. A label focuses its control after them.
    const click = (event) => { if (!event.target.closest?.('label')) release(); };
    const key = (event) => {
        if (MODIFIERS.has(event.key)) return;
        delete root.dataset.input;
        release();
    };
    document.addEventListener('pointerdown', press, true);
    document.addEventListener('pointercancel', release, true);
    document.addEventListener('click', click, true);
    document.addEventListener('keydown', key, true);
    return () => {
        document.removeEventListener('pointerdown', press, true);
        document.removeEventListener('pointercancel', release, true);
        document.removeEventListener('click', click, true);
        document.removeEventListener('keydown', key, true);
        delete root.dataset.input;
        release();
    };
};
