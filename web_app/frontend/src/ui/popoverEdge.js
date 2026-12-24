// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// Where an InfoBadge popover opens, so that it stays on the screen.
// Sideways: the requested edge when it fits, else the other one when that
// fits, else the requested one. Phones show every popover as a sheet across
// the screen (ui.css), so there the requested edge is kept.
// Up and down, on phones and short windows (PLACED_QUERY), where the shell
// scrolls: measured when it opens and while the page scrolls (placePopover).

const SHEET_QUERY = '(max-width: 760px)';
// The popover's widest box (ui.css max-width) and the gap it keeps from the
// window's edge, in rem.
const POPOVER_MAX_REM = 20;
const EDGE_GAP_REM = 0.75;

/** Pure: the edge for a trigger spanning [left, right] in a window this wide. */
export const popoverEdge = ({ align, left, right, viewportWidth, popoverWidth, gap }) => {
    const fitsStart = left + popoverWidth <= viewportWidth - gap;
    const fitsEnd = right - popoverWidth >= gap;
    if (align === 'end') return fitsEnd || !fitsStart ? 'end' : 'start';
    return fitsStart || !fitsEnd ? 'start' : 'end';
};

/** The edge for a badge element as it sits in the window now. */
export const measurePopoverEdge = (element, align) => {
    if (typeof window === 'undefined' || !element) return align;
    if (window.matchMedia?.(SHEET_QUERY).matches) return align;
    const rect = element.getBoundingClientRect();
    const viewportWidth = document.documentElement.clientWidth || window.innerWidth;
    const rem = parseFloat(window.getComputedStyle(document.documentElement).fontSize) || 15;
    return popoverEdge({
        align,
        left: rect.left,
        right: rect.right,
        viewportWidth,
        popoverWidth: Math.min(POPOVER_MAX_REM * rem, viewportWidth),
        gap: EDGE_GAP_REM * rem
    });
};

/** Phones and short windows: ui.css takes the vertical place from placePopover. */
export const PLACED_QUERY = '(max-width: 760px), (max-height: 540px)';
// The gap to the badge and to the ends of the visible area, in rem.
const PLACE_GAP_REM = 0.4;

/**
 * Pure: the popover's top and its height limit. On the asked side of the badge
 * when it fits there, else on the other side, else on the roomier one, where
 * the limit makes it scroll. Never over the badge: a tap that ends on the
 * popover does not focus the badge, and Chromium then closes it again.
 */
export const popoverTop = ({ side, badge, area, height, gap }) => {
    const first = area.top + gap;
    const last = area.bottom - gap;
    const start = badge.bottom + gap;
    const end = badge.top - gap;
    const room = { below: last - start, above: end - first };
    const other = side === 'above' ? 'below' : 'above';
    const roomier = room[other] > room[side] ? other : side;
    const chosen = [side, other].find((name) => height <= room[name]) ?? roomier;
    const maxHeight = Math.max(0, room[chosen]);
    return { top: chosen === 'below' ? start : end - Math.min(height, maxHeight), maxHeight };
};

// What a popover may cover: the window inside its safe insets; for a badge on
// a page, also below the header strip on screen and above the Copilot's rail.
const visibleArea = (badge) => {
    const root = window.getComputedStyle(document.documentElement);
    const inset = (name) => parseFloat(root.getPropertyValue(name)) || 0;
    let top = inset('--safe-top');
    let bottom = window.innerHeight - inset('--safe-bottom');
    const shell = badge.closest('.main-content');
    if (shell) {
        bottom = Math.min(bottom, shell.getBoundingClientRect().bottom);
        const header = badge.closest('.app-header') ? null : shell.querySelector('.app-header');
        if (header) top = Math.max(top, header.getBoundingClientRect().bottom);
    }
    return { top, bottom };
};

const place = (badge, popover, { side, align }) => {
    const { style } = popover;
    // The offsets count from the box that holds a fixed popover: the window or,
    // in older WebKit, the scrolling shell. Read where 0 lands, less the
    // opening animation's shift.
    style.setProperty('--popover-top', '0px');
    style.setProperty('--popover-left', '0px');
    const { transform } = window.getComputedStyle(popover);
    const shift = parseFloat(transform?.match(/^matrix\((?:[^,]+,){5}([^)]+)\)/)?.[1]) || 0;
    const origin = popover.getBoundingClientRect();
    const at = badge.getBoundingClientRect();
    const rem = parseFloat(window.getComputedStyle(document.documentElement).fontSize) || 15;
    const area = visibleArea(badge);
    const { top, maxHeight } = popoverTop({
        side,
        badge: at,
        area,
        height: popover.scrollHeight + popover.offsetHeight - popover.clientHeight,
        gap: PLACE_GAP_REM * rem
    });
    const left = measurePopoverEdge(badge, align) === 'end' ? at.right - origin.width : at.left;
    style.setProperty('--popover-top', `${top - origin.top + shift}px`);
    style.setProperty('--popover-left', `${left - origin.left}px`);
    style.setProperty('--popover-max-h', `${maxHeight}px`);
    // Not left behind over the page, and its other badges, once its own is gone.
    style.visibility = at.bottom > area.top && at.top < area.bottom ? '' : 'hidden';
};

/**
 * Place an open popover, and keep it by its badge until it closes.
 * Returns what ends that (its next opening and its unmount call it).
 */
export const placePopover = (badge, popover, options) => {
    const wanted = () => popover.getClientRects().length > 0 && window.matchMedia?.(PLACED_QUERY).matches;
    if (!wanted()) return undefined;
    // The shell measures its pinned header after a resize event (App.jsx).
    let header = null;
    const stop = () => {
        popover.style.visibility = '';
        header?.disconnect();
        window.removeEventListener('scroll', follow, true);
        window.removeEventListener('resize', follow);
    };
    const follow = (event) => {
        if (event.target === popover) return;
        if (wanted()) place(badge, popover, options);
        else stop();
    };
    place(badge, popover, options);
    window.addEventListener('scroll', follow, true);
    window.addEventListener('resize', follow);
    const strip = document.querySelector('.app-header');
    if (strip && typeof ResizeObserver !== 'undefined') {
        header = new ResizeObserver(follow);
        header.observe(strip);
    }
    return stop;
};
