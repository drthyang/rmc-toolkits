// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang
/* @vitest-environment jsdom */

// The Detected SG card's Max. tolerance: the ladder, the headline and the CIF follow it.

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { expect, it } from 'vitest';
import { act } from 'react';
import { createRoot } from 'react-dom/client';
import { structureFromRmc6f } from '../browserData';
import ModelSummary from '../components/ModelSummary';
import { copilotRun } from '../copilotRun';
import { brickCif } from '../symmetryCif';
import { fillingBox } from './fixtures/fillingBox.js';
import { describeSymmetry, toleranceLadder } from '../symmetryModel';

globalThis.IS_REACT_ACT_ENVIRONMENT = true;
const text = readFileSync(resolve('public/demo/GTS_250K.rmc6f'), 'utf8');
const structure = structureFromRmc6f({ path: 'Demo/GTS_250K.rmc6f', text });

it('sets where the ladder ends, moves a looser pick onto it, and refuses a limit out of range', async () => {
    const host = document.createElement('div');
    const root = createRoot(host);
    await act(async () => root.render(<ModelSummary structure={structure} />));
    const toggle = host.querySelector('.sym-toggle');
    const arrow = toggle.querySelector('[aria-hidden="true"]');
    expect(toggle.textContent).toBe('Options ▾');
    expect(arrow.textContent.trim()).toBe('▾');
    expect(toggle.getAttribute('aria-expanded')).toBe('false');
    expect(host.querySelector('[aria-label="Maximum tolerance"]')).toBeNull();
    await act(async () => toggle.click());
    expect(toggle.getAttribute('aria-expanded')).toBe('true');
    expect(arrow.textContent.trim()).toBe('▴');
    const input = host.querySelector('[aria-label="Maximum tolerance"]');
    const set = async (value) => {
        await act(async () => {
            Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set.call(input, value);
            input.dispatchEvent(new Event('input', { bubbles: true }));
        });
        await act(async () => input.dispatchEvent(new KeyboardEvent('keydown', { key: 'Enter', bubbles: true })));
    };
    const last = () => [...host.querySelectorAll('.sym-brick')].at(-1);
    expect([input.value, last().title]).toEqual(['1', expect.stringContaining('–1.00 Å')]);
    await set('1.5');
    expect(last().title).toContain('–1.50 Å');
    await set('0.1');
    expect(last().title).toContain('–0.10 Å');
    expect(last().getAttribute('aria-pressed')).toBe('true');
    await set('1');   // the pick (0.2 Å) holds again
    expect(host.querySelector('.sym-brick[aria-pressed="true"]').textContent).toBe('F-43m');
    await set('0.104');   // kept to 0.01 Å
    for (const refused of ['0', '1.6', '']) {
        await set(refused);
        expect([input.value, last().title]).toEqual(['0.1', expect.stringContaining('–0.10 Å')]);
    }
    await act(async () => toggle.click());
    expect(toggle.getAttribute('aria-expanded')).toBe('false');
    expect(toggle.textContent).toBe('Options · max. 0.1 Å ▾');
    await act(async () => root.unmount());
});

it('a tighter limit analyses a cell that 1 Å leaves out: headline, ladder, CIF and the Copilot\'s run agree', () => {
    // 27 sites, 2 Å apart, each off its place by up to 0.25 Å along each axis: within 1 Å every shift by 2 Å maps them.
    const sites = [...Array(27)].map((_, n) => [Math.floor(n / 9), Math.floor(n / 3) % 3, n % 3]
        .map((v, axis) => (v / 3 + (((n + 1) * [7, 11, 13][axis]) % 17 / 17 - 0.5) / 12 + 1) % 1));
    const dense = fillingBox(sites, Array(27).fill({ Cu: 125 }));
    expect(describeSymmetry(dense).spaceGroup).toBe('not analysed');
    expect(() => brickCif(dense, { from: 0, to: 0.1, spaceGroup: 'P1' })).toThrow(/pure translations/);
    const ladder = toleranceLadder(dense, 0.1);
    expect(ladder.at(-1)).toMatchObject({ spaceGroup: 'P1', to: 0.1 });
    expect(brickCif(dense, ladder[0], { tolMax: 0.1 }).text).toContain("'P 1'");
    const run = copilotRun({ name: 'dense', files: [], structure: dense, structurePath: null, settings: null, engine: null },
        { toleranceA: 0.2, toleranceMaxA: 0.1 });
    expect(run.view.toleranceA).toBe(0.1);   // a pick above the limit reads as the limit
    expect(run.props.symmetry).toMatchObject({ spaceGroup: 'P1', toleranceMaxA: 0.1, ladder });
});

const cubic = (box, edge) => ({ ...box, latticeVectors: [[edge, 0, 0], [0, edge, 0], [0, 0, edge]] });

it('a looser limit declines a box, and never lowers the group at the same pick or blocks the page', () => {
    const grid = [...Array(27)].map((_, n) => [Math.floor(n / 9), Math.floor(n / 3) % 3, n % 3].map((v) => [0, 3.7, 6.2][v] / 9.9));
    const mixed = cubic(fillingBox(grid, grid.map((_, n) => (n === 1 ? { Cu: 13, Ni: 14 } : { Cu: 14, Ni: 13 })), { n: 3 }), 29.7);
    expect(describeSymmetry(mixed, 0.2, 1).spaceGroup).toBe('Pm-3m');
    expect(describeSymmetry(mixed, 0.2, 1.5).spaceGroup).toBe('not analysed');
    // One element on a grid of side `m`, 3.5 Å apart, each off its place by up to `move` Å along each axis.
    const noisy = (m, move) => {
        let seed = 1;
        const offset = () => move * (2 * (seed = seed * 16807 % 2147483647) / 2147483647 - 1);
        const sites = [...Array(m ** 3)].map((_, n) => [Math.floor(n / m ** 2), Math.floor(n / m) % m, n % m]
            .map((v) => ((v * 3.5 + offset()) / (3.5 * m) + 1) % 1));
        return cubic(fillingBox(sites, Array(m ** 3).fill({ Cu: 1 }), { n: 1 }), 3.5 * m);
    };
    expect(describeSymmetry(noisy(5, 1), 0.2, 1).spaceGroup).toBe('P1');
    for (const [box, limit] of [[noisy(5, 1), 1.5], [noisy(8, 0.25), 0.5]]) {
        expect(describeSymmetry(box, 0.2, limit).reason).toMatch(/Set a smaller Max\. tolerance/);
    }
}, 60000);
