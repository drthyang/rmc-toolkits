// @vitest-environment jsdom
// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { readdirSync, readFileSync } from 'node:fs';
import { dirname, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import { act } from 'react';
import { createRoot } from 'react-dom/client';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { renderToStaticMarkup } from 'react-dom/server';
import InfoBadge from '../InfoBadge';
import * as popover from '../popoverEdge';

const { popoverEdge } = popover;

globalThis.IS_REACT_ACT_ENVIRONMENT = true;

const render = (props) => renderToStaticMarkup(<InfoBadge {...props} />);

describe('InfoBadge', () => {
    it('renders an accessible trigger described by the popover', () => {
        const html = render({ label: 'How it works', children: <p>Detail text.</p> });
        expect(html).toContain('aria-label="How it works"');
        expect(html).toContain('role="tooltip"');
        expect(html).toContain('Detail text.');
        // Trigger's aria-describedby points at the popover's id.
        const describedBy = html.match(/aria-describedby="([^"]+)"/)?.[1];
        expect(describedBy).toBeTruthy();
        expect(html).toContain(`id="${describedBy}"`);
    });

    it('aligns the popover to the requested edge', () => {
        expect(render({ align: 'end', children: 'x' })).toContain('ui-info__popover--end');
        expect(render({ children: 'x' })).toContain('ui-info__popover--start');
    });

    it('opens above on request, below by default', () => {
        expect(render({ side: 'above', align: 'end', children: 'x' }))
            .toContain('class="ui-info__popover ui-info__popover--end ui-info__popover--above"');
        expect(render({ children: 'x' })).toContain('class="ui-info__popover ui-info__popover--start"');
    });
});

describe('popover edge', () => {
    const at = (left, align = 'start') => popoverEdge({
        align, left, right: left + 16, viewportWidth: 820, popoverWidth: 300, gap: 11
    });

    it('keeps the requested edge when the popover fits beside it', () => {
        expect(at(100)).toBe('start');
        expect(at(600, 'end')).toBe('end');
    });

    it('turns to the other edge when the requested one runs off the window', () => {
        // Displacement Directions at 820 px: "About smoothing" sat at x = 532,
        // and its start-aligned 300 px popover reached 832.
        expect(at(532)).toBe('end');
        expect(at(100, 'end')).toBe('start');
    });

    it('keeps the requested edge when neither fits', () => {
        const narrow = { left: 150, right: 166, viewportWidth: 320, popoverWidth: 300, gap: 11 };
        expect(popoverEdge({ ...narrow, align: 'start' })).toBe('start');
        expect(popoverEdge({ ...narrow, align: 'end' })).toBe('end');
    });
});

describe('popover on a phone', () => {
    // A 402 × 874 phone, the header pinned to 70 px, the Copilot rail from 832.
    const RAIL = 832;
    let host;
    let root;
    let screen;

    const box = (top, height) => ({ top, bottom: top + height, height, left: 0, right: 16, width: 16 });
    const px = (value) => parseFloat(value) || 0;
    const pop = () => host.querySelector('.ui-info__popover');
    // Where the open popover lands: its containing block, the offset the badge set.
    const spot = () => {
        const height = Math.min(screen.text, px(pop().style.getPropertyValue('--popover-max-h')) || Infinity);
        const top = screen.origin + px(pop().style.getPropertyValue('--popover-top'));
        return { top, bottom: top + height };
    };
    const open = (type = 'mouseover') => act(() => {
        host.querySelector('.ui-info').dispatchEvent(new MouseEvent(type, { bubbles: true }));
    });

    beforeEach(() => {
        screen = { trigger: 400, text: 200, origin: 0, header: 70, shown: true, sheet: true };
        vi.stubGlobal('innerHeight', 874);
        vi.stubGlobal('matchMedia', (query) => ({ matches: screen.sheet && (query === popover.PLACED_QUERY || !screen.wide) }));
        vi.spyOn(Element.prototype, 'getBoundingClientRect').mockImplementation(function rect() {
            if (this.matches('.app-header')) return box(screen.header - 195, 195);
            if (this.matches('.main-content')) return box(0, RAIL);
            if (this.matches('.ui-info__popover')) return screen.shown ? { ...box(spot().top, spot().bottom - spot().top), width: 300 } : box(0, 0);
            const left = screen.left ?? 0;
            return { ...box(screen.trigger, 16), left, right: left + 16 };
        });
        vi.spyOn(Element.prototype, 'getClientRects').mockImplementation(() => (screen.shown ? [{}] : []));
        vi.spyOn(Element.prototype, 'scrollHeight', 'get').mockImplementation(() => screen.text);
        host = document.createElement('div');
        document.body.append(host);
        root = createRoot(host);
        act(() => root.render(
            <div className="main-content">
                <div className="app-header" />
                <InfoBadge>Text</InfoBadge>
            </div>
        ));
    });

    afterEach(() => {
        act(() => root.unmount());
        host.remove();
        vi.restoreAllMocks();
        vi.unstubAllGlobals();
    });

    it('opens under its badge as the page is scrolled now', () => {
        open();
        expect(spot().top).toBeCloseTo(422, 0);
        expect(spot().bottom).toBeLessThan(RAIL);
    });

    it('opens over its badge when there is no room under it', () => {
        screen.trigger = 780;
        open();
        expect(spot().bottom).toBeCloseTo(774, 0);
    });

    it('never covers its badge: a long text takes the roomier side and scrolls there', () => {
        // A tap that lands on the popover instead of the badge closes it again (Chromium).
        screen.text = 700;
        open();
        expect(spot().top).toBeGreaterThanOrEqual(416);
        expect(spot().bottom).toBeLessThan(RAIL);
        screen.trigger = 600;
        open('mouseout');
        open();
        expect(spot().top).toBeGreaterThan(70);
        expect(spot().bottom).toBeLessThanOrEqual(600);
    });

    it('hides while its badge is scrolled off the screen, so it covers no other badge', () => {
        const scrollTo = (trigger) => {
            screen.trigger = trigger;
            window.dispatchEvent(new Event('scroll'));
        };
        open();
        [-300, 50, RAIL, 1500].forEach((trigger) => {
            scrollTo(trigger);
            expect(pop().style.visibility).toBe('hidden');
            scrollTo(400);
            expect(pop().style.visibility).toBe('');
        });
        // Half under the header: still open, and below the header.
        scrollTo(60);
        expect(pop().style.visibility).toBe('');
        expect(spot().top).toBeGreaterThan(70);
        // Hidden, then the window grows to a desktop's: nothing stays hidden.
        scrollTo(-300);
        screen.sheet = false;
        window.dispatchEvent(new Event('resize'));
        expect(pop().style.visibility).toBe('');
    });

    it('lands in the same place when an ancestor, not the window, holds the fixed box', () => {
        screen.origin = -500;
        open();
        expect(spot().top).toBeCloseTo(422, 0);
    });

    it('follows its badge while the page scrolls, and stops once closed', () => {
        open();
        screen.trigger = 200;
        window.dispatchEvent(new Event('scroll'));
        expect(spot().top).toBeCloseTo(222, 0);
        // A scroll of its own long text moves nothing.
        screen.trigger = 300;
        pop().dispatchEvent(new Event('scroll'));
        expect(spot().top).toBeCloseTo(222, 0);
        screen.shown = false;
        window.dispatchEvent(new Event('scroll'));
        screen.shown = true;
        window.dispatchEvent(new Event('scroll'));
        expect(spot().top).toBeCloseTo(222, 0);
    });

    it('takes the edge that fits the window as it is now, also once the phone is turned', () => {
        const left = () => px(pop().style.getPropertyValue('--popover-left'));
        open();
        // Turned: the badge is near the right edge of an 874 px window.
        Object.assign(screen, { wide: true, left: 800 });
        vi.stubGlobal('innerWidth', 874);
        window.dispatchEvent(new Event('resize'));
        expect(left()).toBe(816 - 300);
        window.dispatchEvent(new Event('scroll'));
        expect(left()).toBe(816 - 300);
    });

    it('is placed again when the header strip changes its height', () => {
        const observers = [];
        vi.stubGlobal('ResizeObserver', class {
            constructor(callback) { observers.push(callback); }

            observe() {}

            disconnect() {}
        });
        Object.assign(screen, { trigger: 700, text: 2000 });
        open();
        expect(spot().top).toBeCloseTo(76, 0);
        screen.header = 120;
        observers.forEach((callback) => callback([]));
        expect(spot().top).toBeCloseTo(126, 0);
    });

    it('leaves no listener behind when it is taken off the page while open', () => {
        const live = new Set();
        const key = (type, listener) => `${type} ${listener}`;
        const { addEventListener, removeEventListener } = window;
        vi.spyOn(window, 'addEventListener').mockImplementation((type, listener, ...rest) => {
            live.add(key(type, listener));
            addEventListener.call(window, type, listener, ...rest);
        });
        vi.spyOn(window, 'removeEventListener').mockImplementation((type, listener, ...rest) => {
            live.delete(key(type, listener));
            removeEventListener.call(window, type, listener, ...rest);
        });
        const ours = () => [...live].filter((name) => /^(scroll|resize) /.test(name));
        open();
        expect(ours()).toHaveLength(2);
        act(() => root.render(null));
        expect(ours()).toHaveLength(0);
    });

    it('no page style sheet places the popover itself', () => {
        const src = resolve(dirname(fileURLToPath(import.meta.url)), '../..');
        const placing = readdirSync(src, { recursive: true })
            .filter((file) => file.endsWith('.css') && !file.endsWith('ui.css'))
            .flatMap((file) => [...readFileSync(resolve(src, file), 'utf8').matchAll(/([^{}]*\.ui-info[^{}]*)\{([^{}]*)\}/g)]
                .filter(([, , body]) => /(^|[\s;])(position|inset|top|right|bottom|left|max-height|overflow[-\w]*|transform)\s*:/.test(body))
                .map(([, selector]) => `${file}: ${selector.trim()}`));
        expect(placing).toEqual([]);
    });

    it('sets nothing on a desktop window', () => {
        screen.sheet = false;
        open();
        expect(pop().getAttribute('style')).toBeNull();
    });

    it('the style sheet reads the measured place at the sizes the badge measures it for', () => {
        const css = readFileSync(resolve(dirname(fileURLToPath(import.meta.url)), '../ui.css'), 'utf8');
        const block = css.split('@media ').find((part) => part.includes('var(--popover-top'));
        expect(block).toBeTruthy();
        expect(block.startsWith(`${popover.PLACED_QUERY} {`)).toBe(true);
        // Fixed: a card that clips its content does not cut it.
        expect(block).toMatch(/position: fixed/);
        expect(block).toMatch(/left: var\(--popover-left/);
        expect(block).toMatch(/max-height: var\(--popover-max-h/);
        expect(block).toMatch(/overflow-y: auto/);
    });
});
