// @vitest-environment jsdom
// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// The page tabs for a keyboard and a screen reader: every tab in turn is the
// one aria-current, and a tab that takes keyboard focus while the row is
// scrolled (a phone) comes wholly into view, with its ring. Also what tells
// the style sheets a click from a key (inputModality.js).

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { act } from 'react';
import { createRoot } from 'react-dom/client';

vi.mock('axios', () => ({ default: { get: vi.fn(async () => ({ data: { files: [] } })), post: vi.fn(async () => ({ data: {} })), isCancel: () => false } }));
vi.mock('../components/Dashboard', () => ({ default: () => null }));
vi.mock('../components/StructurePage', () => ({ default: () => null }));
vi.mock('../components/BondGeometryPage', () => ({ default: () => null }));
vi.mock('../components/PcaKdePage', () => ({ default: () => null }));
vi.mock('../components/OrientationPage', () => ({ default: () => null }));

import App from '../App';
import { trackInputModality } from '../inputModality';

globalThis.IS_REACT_ACT_ENVIRONMENT = true;

describe('page tabs', () => {
    let host;
    let root;
    beforeEach(async () => {
        host = document.body.appendChild(document.createElement('div'));
        root = createRoot(host);
        await act(async () => { root.render(<App />); });
    });
    afterEach(async () => {
        await act(async () => { root.unmount(); });
        host.remove();
    });
    const tabs = () => [...host.querySelectorAll('.page-tabs button')];

    it('each tab, once picked, is the only aria-current', async () => {
        expect(tabs()).toHaveLength(5);
        for (const [index] of tabs().entries()) {
            await act(async () => { tabs()[index].click(); });
            expect(tabs().map((tab) => tab.getAttribute('aria-current')))
                .toEqual(tabs().map((_, i) => (i === index ? 'page' : null)));
        }
    });

    it('a tab focused with the keyboard scrolls into view, one clicked does not', async () => {
        const tab = tabs()[2];
        tab.scrollIntoView = vi.fn();
        const matches = vi.spyOn(tab, 'matches').mockImplementation((selector) => selector === ':focus-visible');
        await act(async () => { tab.focus(); });
        expect(tab.scrollIntoView).toHaveBeenCalledWith({ block: 'nearest', inline: 'nearest' });
        tab.blur();
        tab.scrollIntoView.mockClear();
        matches.mockReturnValue(false);
        await act(async () => { tab.focus(); });
        expect(tab.scrollIntoView).not.toHaveBeenCalled();
    });
});

describe('trackInputModality', () => {
    it('marks the page from a press until the next key', () => {
        const stop = trackInputModality();
        const mark = () => document.documentElement.dataset.input;
        expect(mark()).toBeUndefined();
        document.body.dispatchEvent(new Event('pointerdown', { bubbles: true }));
        expect(mark()).toBe('pointer');
        document.body.dispatchEvent(new KeyboardEvent('keydown', { key: 'Shift', bubbles: true }));
        expect(mark()).toBe('pointer');
        document.body.dispatchEvent(new KeyboardEvent('keydown', { key: 'Tab', bubbles: true }));
        expect(mark()).toBeUndefined();
        stop();
        document.body.dispatchEvent(new Event('pointerdown', { bubbles: true }));
        expect(mark()).toBeUndefined();
    });
});
