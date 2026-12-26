// @vitest-environment jsdom
// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// What the style sheets promise a reader: text contrast (WCAG AA, 4.5 : 1), a
// focus ring that shows (3 : 1) on the controls whose own look used to hide
// it, and element symbols in their own case. The colours are read from the
// style sheets, so a token that turns too light fails here.

import { readFileSync } from 'node:fs';
import { dirname, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import { afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { renderToStaticMarkup } from 'react-dom/server';
import { act } from 'react';
import { createRoot } from 'react-dom/client';
import FoldedCellPanel from '../../components/FoldedCellPanel';
import InteractivePlot from '../../components/InteractivePlot';
import ModelSummary from '../../components/ModelSummary';
import { CELL_AXIS_INKS, PC_CSS_INKS } from '../../components/sceneAxes';
import { trackInputModality } from '../../inputModality';
import { Kpi, Segmented, SegmentedButton, Stat, StatRail } from '..';

// jsdom has no WebGL: the Bonds card draws into a renderer that does nothing.
vi.mock('three', async (original) => ({
    ...await original(),
    WebGLRenderer: class {
        domElement = document.createElement('canvas');

        setPixelRatio() {}

        setClearColor() {}

        setSize() {}

        render() {}

        forceContextLoss() {}

        dispose() {}
    },
}));

globalThis.IS_REACT_ACT_ENVIRONMENT = true;
globalThis.ResizeObserver ??= class { observe() {} disconnect() {} };

const SRC = resolve(dirname(fileURLToPath(import.meta.url)), '../..');
const read = (path) => readFileSync(resolve(SRC, path), 'utf8').replace(/\/\*[\s\S]*?\*\//g, '');
const INDEX = read('index.css');
const SHEETS = [
    INDEX, read('ui/ui.css'), read('components/InteractivePlot.css'), read('components/ModelSummary.css'),
    read('components/OrientationView.css'), read('App.css'), read('llm/components/Copilot.css'), read('llm/components/CopilotChat.css'),
];

// The light theme (the only one the app sets) over the theme-invariant tokens.
const tokens = {};
for (const [, selector, body] of INDEX.matchAll(/(:root[^{]*)\{([^}]*)\}/g)) {
    if (selector.includes('dark')) continue;
    for (const [, name, value] of body.matchAll(/(--[\w-]+):\s*([^;]+);/g)) {
        if (!(name in tokens) || selector.includes('light')) tokens[name] = value.trim();
    }
}

const rgb = (hex) => {
    const digits = hex.slice(1).length === 3 ? [...hex.slice(1)].map((c) => c + c).join('') : hex.slice(1);
    return [0, 2, 4].map((i) => parseInt(digits.slice(i, i + 2), 16));
};
const color = (name) => rgb(tokens[name]);
const mix = (a, b, share) => a.map((v, i) => v * share + b[i] * (1 - share));
const luminance = (c) => c
    .map((v) => (v / 255 <= 0.04045 ? v / 255 / 12.92 : ((v / 255 + 0.055) / 1.055) ** 2.4))
    .reduce((sum, v, i) => sum + v * [0.2126, 0.7152, 0.0722][i], 0);
const contrast = (a, b) => {
    const [low, high] = [luminance(a), luminance(b)].sort((x, y) => x - y);
    return (high + 0.05) / (low + 0.05);
};

const SURFACES = ['--app-bg', '--panel-bg', '--panel-raised', '--panel-soft', '--canvas-bg'];

it('rounds both top corners when the stat rail title spans the card', () => {
    // jsdom matches screen media but does not measure a viewport.
    const style = document.createElement('style');
    style.textContent = SHEETS[1].replaceAll('@media (max-width: 760px)', '@media screen');
    const host = document.createElement('div');
    host.innerHTML = renderToStaticMarkup(<StatRail heading="Model information"><Stat label="Cell">1</Stat></StatRail>);
    document.body.append(style, host);
    try {
        const title = getComputedStyle(host.querySelector('h2'));
        expect(title.width).toBe('auto');
        const radius = getComputedStyle(host.querySelector('.ui-card')).borderRadius;
        expect(title.borderRadius).toBe(`${radius} ${radius} 0 0`);
    } finally {
        host.remove();
        style.remove();
    }
});

describe('text contrast', () => {
    const accent = () => color('--accent');
    const white = [255, 255, 255];

    it.each(['--subtle', '--muted', '--text', '--accent', '--success', '--warning', '--danger'])('%s on every surface', (ink) => {
        SURFACES.forEach((surface) => expect(contrast(color(ink), color(surface)), surface).toBeGreaterThanOrEqual(4.5));
    });

    it('the two greys on the accent tint of a picked row or provider', () => {
        const picked = mix(accent(), color('--panel-soft'), 0.1);
        expect(contrast(color('--subtle'), picked)).toBeGreaterThanOrEqual(4.5);
        expect(contrast(color('--muted'), picked)).toBeGreaterThanOrEqual(4.5);
    });

    it('the greys keep their order: subtle, muted, text', () => {
        const [subtle, muted, text] = ['--subtle', '--muted', '--text'].map((name) => luminance(color(name)));
        expect(subtle).toBeGreaterThan(muted);
        expect(muted).toBeGreaterThan(text);
    });

    it('status inks on their own 12% tint, accent-strong on the accent tint', () => {
        ['--success', '--warning'].forEach((ink) => {
            expect(contrast(color(ink), mix(color(ink), color('--panel-soft'), 0.12)), ink).toBeGreaterThanOrEqual(4.5);
        });
        expect(contrast(color('--accent-strong'), mix(accent(), color('--panel-soft'), 0.1))).toBeGreaterThanOrEqual(4.5);
    });

    it('white on the crystal-frame segment', () => {
        expect(contrast(white, color('--crystal'))).toBeGreaterThanOrEqual(4.5);
    });

    it('the axis names a, b, c and PC1-PC3 on a panel and on an active toggle', () => {
        const active = mix(accent(), color('--panel-bg'), 0.08);
        [...CELL_AXIS_INKS, ...PC_CSS_INKS].forEach((ink) => [color('--panel-bg'), color('--canvas-bg'), active]
            .forEach((surface) => expect(contrast(rgb(ink), surface), ink).toBeGreaterThanOrEqual(4.5)));
    });

    it('labels laid over a 3D view or a map, whatever is behind them', () => {
        const share = Number(tokens['--overlay-bg'].match(/var\(--canvas-bg\) (\d+)%/)[1]) / 100;
        [[0, 0, 0], [68, 1, 84], [255, 255, 255]].forEach((behind) => ['--subtle', '--muted', '--danger'].forEach((ink) => {
            expect(contrast(color(ink), mix(color('--canvas-bg'), behind, share)), `${ink} over ${behind}`).toBeGreaterThanOrEqual(4.5);
        }));
        expect(SHEETS[1].match(/background: var\(--overlay-bg\)/g)).toHaveLength(3);
    });

    it('an axis name on a hovered view sits on its own light plate, not on the scrim', () => {
        const css = read('components/OrientationView.css');
        expect(css).toMatch(/\.orient-multiview-zone:hover \.orient-multiview-label \{[^}]*background: var\(--canvas-bg\)/);
    });

    it('the Cloud tag has an opaque ground, so a selected provider does not tint it', () => {
        const tag = SHEETS.at(-2).split('.llm-preset-cloud {')[1].split('}')[0];
        expect(tag).toMatch(/background: color-mix\(in srgb, var\(--warning, #9a4608\) 12%, var\(--panel-bg\)\)/);
        expect(contrast(color('--warning'), mix(color('--warning'), color('--panel-bg'), 0.12))).toBeGreaterThanOrEqual(4.5);
    });

    it('axis names are written in the inks, not in the lighter 3D colours', () => {
        ['PcaKdePage', 'SiteStructurePanel', 'OrientationView'].forEach((name) => {
            const source = readFileSync(resolve(SRC, `components/${name}.jsx`), 'utf8');
            expect(source, name).toMatch(/color(s)?: [^\n]*CELL_AXIS_INKS/);
            expect(source, name).not.toMatch(/[{ ]colors?: [^\n]*(CELL_AXIS_CSS|PC_CSS_COLORS)/);
        });
    });

    it('no rule sets accent text on the accent tint', () => {
        const rules = SHEETS.flatMap((css) => [...css.matchAll(/([^{}]+)\{([^{}]*)\}/g)]);
        const weak = rules.filter(([, , body]) => /(^|[\s;])color:\s*var\(--accent[,)]/.test(body) && /background:\s*var\(--accent-soft\)/.test(body));
        expect(weak.map(([, selector]) => selector.trim())).toEqual([]);
    });

    it('a file chip names its kind legibly, shown and hidden', () => {
        const kinds = Object.keys(tokens).filter((name) => name.startsWith('--kind-'));
        expect(kinds).toHaveLength(9);
        const rule = (selector) => SHEETS[1].split(`${selector} {`)[1].split('}')[0];
        const ink = (selector) => rule(selector).match(/[^-]color: color-mix\(in srgb, var\(--kind-color\) (\d+)%, var\((--[\w-]+)\)\)/);
        [['.ui-file-chip__kind', 0.1], ['.ui-file-chip.is-hidden .ui-file-chip__kind', 0.06]].forEach(([selector, tint]) => {
            const [, share, base] = ink(selector) ?? [];
            expect(share, selector).toBeDefined();
            kinds.forEach((kind) => expect(
                contrast(mix(color(kind), color(base), share / 100), mix(color(kind), color('--panel-soft'), tint)),
                `${selector} ${kind}`,
            ).toBeGreaterThanOrEqual(4.5));
        });
    });
});

describe('with the style sheets loaded', () => {
    beforeAll(() => {
        // A class has the specificity of the pseudo-class it stands in for, so
        // the cascade is the browser's.
        SHEETS.forEach((css) => {
            const style = document.createElement('style');
            style.textContent = css.replaceAll(':focus-visible', '.has-focus');
            document.head.append(style);
        });
    });
    afterEach(() => { document.body.innerHTML = ''; });

    const mount = (node, selector) => {
        document.body.innerHTML = typeof node === 'string' ? node : renderToStaticMarkup(node);
        return document.querySelector(selector);
    };

    it('the focus ring is a solid accent line, 3 : 1 on every surface', () => {
        ['--focus-ring', '--focus-ring-inset'].forEach((ring) => expect(tokens[ring], ring).toMatch(/2px var\(--accent(-strong)?\)|4px var\(--accent\)/));
        SURFACES.forEach((surface) => expect(contrast(color('--accent'), color(surface))).toBeGreaterThanOrEqual(3));
    });

    it.each([
        ['a page tab', <Segmented key="t" as="nav" variant="nav"><SegmentedButton className="has-focus">A</SegmentedButton></Segmented>],
        ['the active page tab', <Segmented key="a" as="nav" variant="nav"><SegmentedButton active className="has-focus">A</SegmentedButton></Segmented>],
        ['a legend chip', '<div class="plot-legend"><button class="has-focus">F(Q)</button></div>'],
        ['a hidden legend chip', '<div class="plot-legend"><button class="muted has-focus">F(Q)</button></div>'],
        ['a menu option', '<span class="ui-dropdown__list"><button class="is-selected has-focus">c</button></span>'],
        ['the Demo button, on', '<button class="ui-btn-brand is-active has-focus">Demo</button>'],
        ['the picked symmetry rung', '<div class="sym-ladder"><button class="sym-brick is-active has-focus">P1</button></div>'],
        ['the Copilot rail', '<button class="llm-dock-rail has-focus">AI Copilot</button>'],
        ['a Copilot link button', '<button class="llm-link-btn has-focus">New conversation</button>'],
        ['the selected Copilot provider', '<button class="llm-preset is-active has-focus">Ollama</button>'],
        ['a Copilot icon button', '<button class="llm-icon-btn has-focus">x</button>'],
    ])('focus shows on %s', (_, node) => {
        const button = mount(node, 'button');
        expect(getComputedStyle(button).boxShadow).toMatch(/var\(--focus-ring/);
        button.classList.remove('has-focus');
        expect(getComputedStyle(button).boxShadow).not.toMatch(/var\(--focus-ring/);
    });

    it.each([
        ['Ask first | Auto', '<div class="llm-approval"><button class="llm-approval-option is-active has-focus">Ask first</button></div>'],
        ['the Copilot rail', '<button class="llm-dock-rail has-focus">AI Copilot</button>'],
    ])('the ring of %s is inset: its container clips it', (_, html) => {
        expect(getComputedStyle(mount(html, 'button')).boxShadow).toBe('var(--focus-ring-inset)');
    });

    it('a select shows the ring for the keyboard, not after a click', () => {
        ['ui-select', 'ui-select-native', 'llm-model-select'].forEach((name) => {
            const select = mount(`<select class="${name} has-focus"><option>Ga</option></select>`, 'select');
            expect(getComputedStyle(select).outline, name).toBe('2px solid var(--accent)');
            document.documentElement.dataset.input = 'pointer';
            expect(getComputedStyle(select).outlineStyle, name).toBe('none');
            expect(getComputedStyle(select).boxShadow, name).not.toMatch(/var\(--focus-ring/);
            delete document.documentElement.dataset.input;
        });
    });

    it.each([
        ['a number box with its unit', '<span class="ui-unit-field"><input class="ui-unit-field__input"></span>', 'var(--focus-ring)'],
        ['the same, invalid', '<span class="ui-unit-field is-invalid"><input class="ui-unit-field__input"></span>', 'var(--focus-ring-danger)'],
        ['the run-folder bar', '<form class="ui-fieldbar"><input type="text"><button>Load</button></form>', 'var(--focus-ring)'],
        ['the Copilot question box', '<form class="llm-composer"><textarea class="llm-composer-input"></textarea><button>Send</button></form>', 'var(--focus-ring)'],
    ])('%s wears the ring while its field has focus, not its button', (_, html, ring) => {
        const field = mount(html, '.ui-unit-field, .ui-fieldbar, .llm-composer');
        const shadow = () => getComputedStyle(field).boxShadow;
        expect(shadow()).not.toBe(ring);
        field.querySelector('input, textarea').classList.add('has-focus');
        expect(shadow()).toBe(ring);
        field.querySelector('input, textarea').classList.remove('has-focus');
        field.querySelector('button')?.classList.add('has-focus');
        expect(shadow()).not.toBe(ring);
    });

    it('links and disclosure summaries have an accent outline', () => {
        ['<a class="has-focus" href="#x">AGPLv3</a>', '<details><summary class="has-focus">More</summary></details>'].forEach((html) => {
            expect(getComputedStyle(mount(html, '.has-focus')).outline).toBe('2px solid var(--accent)');
        });
    });

    it('placeholders are the subtle grey in every browser', () => {
        expect(INDEX).toMatch(/\n::placeholder \{\s*color: var\(--subtle\);\s*opacity: 1;/);
    });

    it('a control that takes focus stops clear of the pinned header, but the one being pressed does not move', () => {
        const rule = SHEETS.join('').match(/([^{}]*\.workspace-pages :is\([^{}]*)\{\s*scroll-margin-block: calc\(var\(--header-pinned-h, 0px\)/);
        const page = mount('<div class="workspace-pages"><label>A <select></select></label><button>Compute</button></div>', 'div');
        const [label, select, button] = ['label', 'select', 'button'].map((name) => page.querySelector(name));
        const margin = () => select.matches(rule[1].trim());
        const fire = (type, target) => target.dispatchEvent(new Event(type, { bubbles: true }));
        const stop = trackInputModality();
        try {
            expect(margin()).toBe(true);
            // From the press to its click: the browser focuses what is pressed.
            fire('pointerdown', select);
            expect(margin()).toBe(false);
            fire('click', button);
            // What the click's own handler focuses is out of the finger's reach.
            expect(margin()).toBe(true);
            // A pressed label focuses its control after the click.
            fire('pointerdown', label);
            fire('click', label);
            expect(margin()).toBe(false);
            // A press that became a scroll, and a key, end it too.
            fire('pointercancel', label);
            expect(margin()).toBe(true);
            fire('pointerdown', select);
            document.dispatchEvent(new KeyboardEvent('keydown', { key: 'Tab' }));
            expect(margin()).toBe(true);
            fire('pointerdown', select);
        } finally {
            stop();
        }
        expect(margin()).toBe(true);
    });

    it('a hidden series keeps a legible name: no fade on its button', () => {
        const button = mount('<div class="plot-legend"><button class="muted">F(Q)</button></div>', 'button');
        expect(getComputedStyle(button).opacity || '1').toBe('1');
    });

    it('labels that name elements keep their case; the others stay in capitals', () => {
        const label = (node) => getComputedStyle(mount(node, 'dt')).textTransform;
        expect(label(<Stat symbol label="Ga">1</Stat>)).toBe('none');
        expect(label(<Stat label="Supercell">1</Stat>)).toBe('uppercase');
        expect(label(<Kpi label="Ga–O bond" value="1.9" />)).not.toBe('uppercase');
        const source = mount('<li class="ui-issue"><span class="ui-issue__source">GaO_FQ1.csv</span></li>', 'span');
        expect(getComputedStyle(source).textTransform).not.toBe('uppercase');
    });
});

// A cubic box with one site per cell corner and one at the centre: the ladder
// runs from the exact group to a higher one as the tolerance grows.
const box = {
    source: 'run/box.rmc6f',
    totalAtoms: 2,
    supercell: [1, 1, 1],
    latticeVectors: [[4, 0, 0], [0, 4, 0], [0, 0, 4]],
    elementCounts: { Ga: 1, O: 1 },
    atomIndices: { Ga: [1], O: [2] },
    basis: [
        { el: 'Ga', referenceNumber: 1, frac: [0, 0, 0], dispA: 0.1 },
        { el: 'O', referenceNumber: 2, frac: [0.5, 0.5, 0.53], dispA: 0.1 },
    ],
};

describe('states a screen reader can tell', () => {
    const buttons = (node, selector) => {
        document.body.innerHTML = renderToStaticMarkup(node);
        return [...document.querySelectorAll(selector)];
    };

    it('a legend chip is pressed while its series shows', () => {
        const series = [{ label: 'shown', x: [0, 1], y: [0, 1] }, { label: 'hidden', x: [0, 1], y: [1, 2], defaultHidden: true }];
        const chips = buttons(<InteractivePlot file={{ path: 'p', name: 'p' }} plotData={{ title: 't', series }} />, '.plot-legend button');
        expect(Object.fromEntries(chips.map((chip) => [chip.textContent, chip.getAttribute('aria-pressed')])))
            .toEqual({ shown: 'true', hidden: 'false' });
    });

    it('the ±σ band\'s chip is pressed while the band is drawn', () => {
        const chip = (hidden) => buttons(
            <InteractivePlot
                file={{ path: 'p', name: 'p' }}
                plotData={{ title: 't', series: [{ label: 'G(r)', x: [0, 1, 2], y: [0, 1, 0], defaultHidden: hidden }, { label: 'other', x: [0, 1, 2], y: [1, 2, 1] }] }}
                ribbon={{ series: 'G(r)', sigma: [0.1, 0.1, 0.1], label: '±1σ' }}
            />,
            '.plot-legend button',
        ).at(-1);
        expect([chip(false).textContent, chip(false).getAttribute('aria-pressed')]).toEqual(['±1σ', 'true']);
        expect([chip(true).className, chip(true).disabled, chip(true).getAttribute('aria-pressed')]).toEqual(['muted', true, 'false']);
    });

    it('the Bonds card\'s a b c toggle is pressed while the axes show, and follows a click', async () => {
        const host = document.body.appendChild(document.createElement('div'));
        const root = createRoot(host);
        await act(async () => { root.render(<FoldedCellPanel />); });
        const toggle = host.querySelector('.ui-tool-btn--axes');
        expect(toggle.getAttribute('aria-pressed')).toBe('true');
        await act(async () => { toggle.click(); });
        expect(toggle.getAttribute('aria-pressed')).toBe('false');
        await act(async () => { root.unmount(); });
    });

    it('the picked symmetry rung is pressed, and every rung is legible', () => {
        const rungs = buttons(<ModelSummary structure={box} />, '.sym-brick');
        expect(rungs.length).toBeGreaterThan(1);
        expect(rungs.map((rung) => rung.getAttribute('aria-pressed')))
            .toEqual(rungs.map((rung) => String(rung.classList.contains('is-active'))));
        expect(rungs.filter((rung) => rung.classList.contains('is-active'))).toHaveLength(1);
        rungs.forEach((rung) => {
            const style = rung.getAttribute('style');
            const [, base, share] = style.match(/color-mix\(in srgb, var\((--[\w-]+)\) (\d+)%/);
            const ink = style.match(/;color:var\((--[\w-]+)\)/)[1];
            expect(contrast(color(ink), mix(color(base), color('--panel-raised'), share / 100)), style).toBeGreaterThanOrEqual(4.5);
        });
    });

    it('the element labels of the model card are marked as symbols', () => {
        const labels = buttons(<ModelSummary structure={box} />, '.ui-stat--symbol dt');
        expect(labels.map((label) => label.textContent)).toEqual(['Ga', 'O']);
    });
});
