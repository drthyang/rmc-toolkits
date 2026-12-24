// @vitest-environment jsdom
// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// The Volume Fit page: when it reads, what it lets go, and that the numbers
// under the pointer are those of the pixel that was painted there. jsdom has no
// canvas and no layout, so both are stood in for; the painted colours of real
// browsers were read back by hand (docs/algorithms/volume-fit.md).

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { act } from 'react';
import { createRoot } from 'react-dom/client';

import { sampleColormap } from '../../colormaps';
import { LEFT_OUT, onScale } from '../../volumeMap';
import { VolumeFitError } from '../../volumeFiles';

const { readVolumeFit } = vi.hoisted(() => ({ readVolumeFit: vi.fn() }));
vi.mock('../../volumeFit', () => ({ readVolumeFit }));

import { IssueScope, IssueStoreProvider } from '../../ui';
import VolumeFitPage from '../VolumeFitPage';

globalThis.IS_REACT_ACT_ENVIRONMENT = true;
globalThis.ImageData ??= class {
    constructor(data, width, height) { Object.assign(this, { data, width, height }); }
};

// 8 × 6 × 5 voxels, h from 0, k from −1, l downwards from 1; (3, 2, 2) is left out.
const SIZE = [8, 6, 5];
const measured = (h, k, l) => (h === 3 && k === 2 && l === 2 ? 0 : 1 + h + 10 * k + 100 * l);
const volumeOf = (more = {}, data = measured, fitted = (h, k, l) => 0.5 * (1 + h + 10 * k + 100 * l)) => {
    const count = 240;
    const volume = {
        grid: { size: SIZE, corner: [0, -1, 1], step: [0.25, 0.5, -0.5], axes: ['h', 'k', 'l'], cell: { lengths: [4, 5, 7], angles: [80, 95, 112] } },
        data: new Float64Array(count), fitted: new Float64Array(count), leftOut: new Uint8Array(count),
        scale: 12.66, offset: -0.15, rw: 0.21195, logarithmic: false, ...more
    };
    for (let i = 0; i < count; i += 1) {
        const at = [i % 8, Math.floor(i / 8) % 6, Math.floor(i / 48)];
        volume.data[i] = data(...at);
        volume.fitted[i] = fitted(...at);
        volume.leftOut[i] = volume.data[i] === 0 ? 1 : 0;
    }
    return volume;
};

let host;
let root;
let painted;
beforeEach(() => {
    painted = null;
    readVolumeFit.mockReset();
    vi.spyOn(HTMLCanvasElement.prototype, 'getContext').mockImplementation(() => ({ putImageData: (image) => { painted = image; } }));
    vi.spyOn(Element.prototype, 'clientWidth', 'get').mockReturnValue(700);
    vi.spyOn(Element.prototype, 'clientHeight', 'get').mockReturnValue(560);
    host = document.body.appendChild(document.createElement('div'));
    root = createRoot(host);
});
afterEach(async () => {
    await act(async () => { root.unmount(); });
    host.remove();
    vi.restoreAllMocks();
});

const source = (name = 'v.h5', more = {}) => ({ name, control: 'LINEAR ::', open: vi.fn(async () => ({ data: 'D', calc: 'C' })), ...more });
const show = (run, { active = true, key = 'a' } = {}) => act(async () => {
    root.render(
        <IssueStoreProvider><IssueScope page="volume">
            <VolumeFitPage key={key} run={{ textOnly: [], note: null, ...run }} active={active} />
        </IssueScope></IssueStoreProvider>
    );
});
const button = (name) => [...host.querySelectorAll('button')].find((each) => (each.getAttribute('aria-label') || each.textContent) === name);
const press = (name) => act(async () => { button(name).click(); });
const canvas = () => host.querySelector('canvas');
const readout = () => host.querySelector('.volume-readout').textContent;
const slider = () => host.querySelector('input[type=range]');
/** Move the pointer to the middle of a pixel of the picture; gives the colour painted there. */
const pointAtPixel = async (column, row) => {
    const { width, height } = canvas();
    canvas().getBoundingClientRect = () => ({ left: 40, top: 60, width: width / 2, height: height / 2 }); // two pixels per CSS pixel
    await act(async () => {
        canvas().dispatchEvent(new MouseEvent('pointermove', { bubbles: true, clientX: 40 + (column + 0.5) / 2, clientY: 60 + (row + 0.5) / 2 }));
    });
    const at = 4 * (column + width * row);
    return [...painted.data.slice(at, at + 4)];
};
const numbers = () => {
    const found = /^h (\S+?)k (\S+?)l (\S+?)data (.+?)calculated (.+?)difference (.+)$/.exec(readout());
    return found && { h: +found[1], k: +found[2], l: +found[3], data: found[4], calculated: found[5], difference: found[6] };
};

describe('reading', () => {
    it('begins when the page is first shown, never before', async () => {
        readVolumeFit.mockReturnValue(new Promise(() => {}));
        const volume = source();
        await show({ volumes: [volume] }, { active: false });
        expect(volume.open).not.toHaveBeenCalled();
        await show({ volumes: [volume] });
        expect(volume.open).toHaveBeenCalledOnce();
        expect(host.querySelector('[aria-busy=true]').textContent).toContain('Reading');
        await show({ volumes: [volume] }, { active: false });
        await show({ volumes: [volume] });
        expect(volume.open).toHaveBeenCalledOnce();
        expect(readVolumeFit).toHaveBeenCalledWith({ data: 'D', calc: 'C', control: 'LINEAR ::', signal: expect.any(AbortSignal) });
    });

    it('ends when another run is opened', async () => {
        readVolumeFit.mockReturnValue(new Promise(() => {}));
        await show({ volumes: [source()] });
        const { signal } = readVolumeFit.mock.calls[0][0];
        expect(signal.aborted).toBe(false);
        await show({ volumes: [source()] }, { key: 'b', active: false });
        expect(signal.aborted).toBe(true);
        expect(readVolumeFit).toHaveBeenCalledOnce();
    });

    it('offers a choice between the volumes of several blocks, the first one first', async () => {
        readVolumeFit.mockImplementation(async () => volumeOf());
        const volumes = [source('one.h5'), source('two.h5')];
        await show({ volumes });
        expect(volumes[1].open).not.toHaveBeenCalled();
        const select = host.querySelector('select');
        await act(async () => { select.value = '1'; select.dispatchEvent(new Event('change', { bubbles: true })); });
        expect(volumes[1].open).toHaveBeenCalledOnce();
        expect(readVolumeFit.mock.calls[0][0].signal.aborted).toBe(true);
    });

    it('puts a refusal in the Problems section in the reader\'s words, and draws nothing', async () => {
        readVolumeFit.mockRejectedValue(new VolumeFitError('grid', 'The grid of the data file is tilted.'));
        await show({ volumes: [source('v.h5')] });
        expect(host.querySelector('.ui-issues').textContent).toContain('The grid of the data file is tilted.');
        expect(host.querySelector('.ui-issues').textContent).toContain('v.h5');
        expect(canvas()).toBeNull();
    });

    it('says plainly that a file is not there yet, or that the data are text', async () => {
        await show({ volumes: [source('v.h5', { open: async () => { throw new VolumeFitError('missing', 'v_calc.h5 was not found (looked in “run”).'); } })] });
        expect(host.querySelector('.ui-hint').textContent).toContain('v_calc.h5 was not found (looked in “run”)');
        expect(host.querySelector('.ui-issues')).toBeNull();
        await show({ volumes: [], textOnly: ['v.dat'] }, { key: 'b' });
        expect(host.querySelector('.ui-hint').textContent).toMatch(/text \(v\.dat\).*RMCProfile writes its result as HDF5/);
    });
});

describe('the picture and the pointer', () => {
    beforeEach(async () => {
        readVolumeFit.mockImplementation(async () => volumeOf());
        await show({ volumes: [source()] });
    });

    it('opens on Split at the slice nearest 0, with both halves named', () => {
        expect(button('Split').getAttribute('aria-pressed')).toBe('true');
        expect([...host.querySelectorAll('.volume-half')].map((half) => [half.dataset.half, half.textContent])).toEqual([['lower', 'Data'], ['upper', 'Calculated']]);
        expect(host.querySelector('.ui-card__header').textContent).toContain('HK plane at l = 0');
        expect(host.querySelector('.ui-card__header').textContent).toContain('scale 12.66 · offset -0.15 · Rw 0.2119');
    });

    it.each(['HK', 'HL', 'KL'])('%s: the numbers are those of the voxel painted at the pointer, one slice on and in every view', async (plane) => {
        await press(plane);
        await press('Next slice');
        const [low, high] = [...host.querySelectorAll('.volume-limit')].map((input) => Number(input.value));
        const seen = { Data: 0, Calculated: 0 };
        const { width, height } = canvas();
        for (const [u, v] of [[0.3, 0.8], [0.5, 0.75], [0.35, 0.6], [0.55, 0.3], [0.7, 0.45], [0.62, 0.2], [0.5, 0.52]]) {
            const [column, row] = [Math.floor(u * width), Math.floor(v * height)];
            const colour = await pointAtPixel(column, row);
            const found = numbers();
            const at = [found.h / 0.25, (found.k + 1) / 0.5, (found.l - 1) / -0.5];
            const [data, calculated] = [measured(...at), 0.5 * (1 + at[0] + 10 * at[1] + 100 * at[2])];
            if (data !== 0) {
                expect(Number(found.data)).toBe(data);
                expect(Number(found.difference)).toBeCloseTo(data - calculated, 9);
                const half = [data, calculated].findIndex((value) => (
                    sampleColormap('viridis', onScale(value, { low, high })).join() === colour.slice(0, 3).join()
                ));
                seen[['Data', 'Calculated'][half]] += 1;
            } else expect([found.data, colour.slice(0, 3)]).toEqual(['left out of the fit', LEFT_OUT]);
            expect(Number(found.calculated)).toBe(calculated);
        }
        expect(seen.Data).toBeGreaterThan(1);
        expect(seen.Calculated).toBeGreaterThan(1);
    });

    it('keeps the voxel and reads it anew when the slice changes, by the buttons, the slider and to the ends', async () => {
        await pointAtPixel(Math.floor(canvas().width * 0.4), Math.floor(canvas().height * 0.7));
        const before = numbers();
        expect(before.l).toBe(0);
        await press('Next slice');
        expect(numbers()).toMatchObject({ h: before.h, k: before.k, l: -0.5, data: String(Number(before.data) + 100) });
        const setValue = Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set;
        await act(async () => { setValue.call(slider(), '0'); slider().dispatchEvent(new Event('input', { bubbles: true })); });
        expect(numbers().l).toBe(1);
        expect(button('Previous slice').disabled).toBe(true);
        expect(slider().getAttribute('aria-valuetext')).toBe('l = 1 r.l.u.');
    });

    // A tap leaves its voxel read out; the keyboard changes the plane while the mouse rests on the map.
    it.each([['HK', 'HL'], ['HK', 'KL'], ['HL', 'HK'], ['HL', 'KL'], ['KL', 'HK'], ['KL', 'HL']])('a voxel read out in %s is not carried over to %s, nor back', async (from, to) => {
        const errors = vi.spyOn(console, 'error').mockImplementation(() => {});
        await press(from);
        const { width, height } = canvas();
        for (const [u, v] of [[0.72, 0.02], [0.3, 0.98], [0.5, 0.5]]) { // the top row, the bottom row, the middle
            await pointAtPixel(Math.floor(u * width), Math.floor(v * height));
            expect(numbers()).not.toBeNull();
            const shown = [];
            const watch = new MutationObserver(() => { shown.push(readout()); });
            watch.observe(host, { childList: true, subtree: true, characterData: true });
            await press(to);
            watch.disconnect();
            expect(canvas()).not.toBeNull();
            expect([...shown, readout()].every((text) => text.startsWith('Point at the map'))).toBe(true);
            expect(host.querySelector('.volume-pointed')).toBeNull();
            await press(from);
            expect(numbers()).toBeNull();
        }
        expect(errors).not.toHaveBeenCalled();
    });

    it.each(['HK', 'HL', 'KL'])('%s: the HKL grid runs through whole numbers, and each mark names the voxel it stands at', async (plane) => {
        await press(plane);
        const [left, top] = [parseFloat(canvas().style.left), parseFloat(canvas().style.top)];
        const ends = (path) => [...path.getAttribute('d').matchAll(/[ML](\S+?) (-?[\d.]+)/g)].map(([, x, y]) => [Number(x) - left, Number(y) - top]);
        const [across, up] = plane.toLowerCase().split('');
        const whole = { h: [0, 1], k: [-1, 0, 1], l: [-1, 0, 1] };
        const found = { [across]: [], [up]: [] };
        const lines = [...host.querySelectorAll('.volume-hkl-grid path')];
        expect(lines).toHaveLength(whole[across].length + whole[up].length);
        for (const [i, line] of lines.entries()) {
            const [[x0, y0], [x1, y1]] = ends(line);
            await pointAtPixel(Math.floor((x0 + x1) / 2), Math.floor((y0 + y1) / 2));
            found[i < whole[across].length ? across : up].push(numbers()[i < whole[across].length ? across : up]);
        }
        expect(found).toEqual({ [across]: whole[across], [up]: whole[up] });
        const step = { h: 0.25, k: 0.5, l: 0.5 };
        for (const tick of host.querySelectorAll('.volume-tick')) {
            const [[x, y], [outX]] = ends(tick);
            const bottom = Math.abs(outX - x) < 0.01; // straight down: a mark of the first axis
            await pointAtPixel(Math.floor(x + (bottom ? 0 : 3)), Math.floor(y - (bottom ? 2 : 0)));
            const axis = bottom ? across : up;
            expect(Math.abs(numbers()[axis] - Number(tick.parentElement.querySelector('text').textContent))).toBeLessThanOrEqual(step[axis] / 2 + 0.02);
        }
        expect(host.querySelectorAll('.volume-tick').length).toBeGreaterThan(4);
    });

    it('says that a voxel was left out, and still gives what was calculated there', async () => {
        const { width, height } = canvas();
        for (let row = 5; row < height; row += 12) {
            for (let column = 5; column < width; column += 12) {
                if (painted.data[4 * (column + width * row)] === LEFT_OUT[0] && painted.data[4 * (column + width * row) + 1] === LEFT_OUT[1]) {
                    await pointAtPixel(column, row);
                    expect(numbers()).toEqual({ h: 0.75, k: 0, l: 0, data: 'left out of the fit', calculated: '112', difference: '—' });
                    return;
                }
            }
        }
        throw new Error('no grey pixel');
    });

    it('takes limits typed in, not a pair the wrong way round, and goes back to its own', async () => {
        const setValue = Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set;
        const field = (name) => host.querySelector(`input[aria-label="${name}"]`);
        const type = (name, value) => act(async () => { setValue.call(field(name), value); field(name).dispatchEvent(new Event('input', { bubbles: true })); });
        const legend = () => host.querySelector('.ui-legend').textContent;
        const own = legend();
        await type('To', '1000');
        expect(legend()).toContain('1000');
        await type('From', '2000');
        expect(field('From').getAttribute('aria-invalid')).toBe('true');
        expect(legend()).not.toContain('2000');
        await press('Auto');
        expect(legend()).toBe(own);
    });

    it('tells the two ends of a narrow scale apart in the legend', async () => {
        for (const [i, [low, high, shown]] of [[2000000, 2000500, ['2e+6', '2.0005e+6']], [123456, 123500, ['123456', '123500']], [0.5, 40, ['0.5', '40']]].entries()) {
            readVolumeFit.mockImplementation(async () => volumeOf({}, (h) => (h < 4 ? low : high), (h) => (h < 4 ? low : high)));
            await show({ volumes: [source()] }, { key: `narrow${i}` });
            const [from, , to] = host.querySelectorAll('.ui-legend__item:first-child > span');
            expect([from.textContent, to.textContent]).toEqual(shown);
        }
    });

    describe('limits typed on one scale', () => {
        const setValue = Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set;
        const field = (name) => host.querySelector(`input[aria-label="${name}"]`);
        const type = async (name, value) => {
            await act(async () => { setValue.call(field(name), value); field(name).dispatchEvent(new Event('input', { bubbles: true })); });
            await act(async () => { field(name).dispatchEvent(new FocusEvent('focusout', { bubbles: true })); });
        };
        const limits = () => ['From', 'To'].map((name) => Number(field(name).value));
        const drawn = () => { // [low, the bar, high]
            const [low, , high] = host.querySelectorAll('.ui-legend__item:first-child > span');
            return [low, high].map((each) => Number(each.textContent));
        };

        it('stay with it: the other scale keeps its own, and From is below To on both', async () => {
            const linear = limits();
            await press('Log');
            const log = limits();
            await type('To', '400');
            await type('From', '300');
            await press('Linear');
            expect(limits()).toEqual(linear);
            await type('To', '100');
            await press('Log');
            expect(limits()).toEqual([300, 400]);
            expect(drawn()).toEqual([300, 400]);
            await press('Auto');
            expect(limits()).toEqual(log);
            await press('Linear');
            expect(limits()).toEqual([linear[0], 100]);
        });

        it('hold From < To after any order of entries', async () => {
            const entries = ['Log', ['To', '3'], 'Linear', ['From', '2'], ['To', '2'], 'Log', ['From', '3'], ['From', '2.9'], ['To', '2.8'], 'Linear',
                ['To', '2.5'], 'Log', 'Linear', ['From', '-7'], 'Log', ['From', '-7'], ['To', '1e9'], 'Linear', 'Auto', 'Log', 'Auto'];
            for (const entry of entries) {
                await (typeof entry === 'string' ? press(entry) : type(...entry));
                const [low, high] = limits();
                expect([entry, low < high]).toEqual([entry, true]);
                expect(drawn()).toEqual([low, high]);
                if (button('Log').getAttribute('aria-pressed') === 'true') expect(low).toBeGreaterThan(0);
            }
        });
    });
});

describe('logarithms', () => {
    const stored = (h, k, l) => (h === 1 && k === 0 && l === 2 ? 900 : measured(h, k, l) && 0.01 * measured(h, k, l));

    it('of a logarithmic run are shown as intensity, with the line about it and Rw by its name', async () => {
        readVolumeFit.mockImplementation(async () => volumeOf({ logarithmic: true }, stored, () => 0.5));
        await show({ volumes: [source()] });
        expect(host.textContent).toContain('RMCProfile fitted the logarithms. The map shows intensities, so the difference here is not the one it made small.');
        expect(host.textContent).toContain('Rw of the logarithms 0.2119');
        expect(host.textContent).toContain('Too large to show: 1 voxel of this slice');
        await pointAtPixel(Math.floor(canvas().width * 0.4), Math.floor(canvas().height * 0.7));
        const { h, k, l, data } = numbers();
        expect(Number(data)).toBeCloseTo(Math.exp(stored(h / 0.25, (k + 1) / 0.5, (l - 1) / -0.5)), 2);
        expect(host.textContent).not.toContain('Values are logarithms');
        expect(host.querySelector('.ui-legend').textContent).toMatch(/^Intensity/);
        await press('Calculated');
        expect(host.textContent).not.toContain('Too large to show');
    });

    it('are not guessed: values as stored, until the switch says otherwise', async () => {
        readVolumeFit.mockImplementation(async () => volumeOf({ logarithmic: null }, stored, () => 0.5));
        await show({ volumes: [source()] });
        expect(host.textContent).toContain('Linear or logarithmic: not known. Shown as stored.');
        expect(host.querySelector('.ui-legend').textContent).toMatch(/^As stored/);
        const box = [...host.querySelectorAll('label')].find((label) => label.textContent === 'Values are logarithms').querySelector('input');
        expect(box.checked).toBe(false);
        await pointAtPixel(Math.floor(canvas().width * 0.4), Math.floor(canvas().height * 0.7));
        const asStored = Number(numbers().data);
        await act(async () => { box.click(); });
        expect(Number(numbers().data)).toBeCloseTo(Math.exp(asStored), 3);
        expect(host.textContent).toContain('as you chose');
        // Limits typed for the stored values mean nothing for the intensities, and the other way round.
        const setValue = Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set;
        const field = host.querySelector('input[aria-label="To"]');
        const own = field.value;
        await act(async () => { setValue.call(field, '77'); field.dispatchEvent(new Event('input', { bubbles: true })); });
        await act(async () => { box.click(); });
        const without = host.querySelector('input[aria-label="To"]').value;
        expect(['77', own]).not.toContain(without);
        await act(async () => { box.click(); });
        expect(host.querySelector('input[aria-label="To"]').value).toBe(own);
        expect(host.querySelector('.ui-legend').textContent).toMatch(/^Intensity/);
    });
});
