// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang
/* @vitest-environment jsdom */

// A saved chart: the legend on screen travels with it, above the plot and
// clear of it; the run's name leads the file name; and no two figures of a
// "Save all figures" ZIP share one name.

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { act } from 'react';
import { createRoot } from 'react-dom/client';
import InteractivePlot from '../components/InteractivePlot';
import { saveSvgFigure, saveSvgFiguresAsZip, svgToPngBlob, svgToSvgString } from '../figureExport';

const x = [1, 2, 3, 4];
const series = (label, extra = {}) => ({ label, x, y: [0, 1, 4, 1], ...extra });
const plot = (title, list) => ({ title, xLabel: 'r (Å)', yLabel: 'g(r)', series: list });
const PAIR = plot('F(Q)', [series('F(Q)_RMC'), series('F(Q)_Expt')]);

let container;
let root;
let downloads;

beforeEach(() => {
    globalThis.IS_REACT_ACT_ENVIRONMENT = true;
    container = document.createElement('div');
    document.body.appendChild(container);
    root = createRoot(container);
    downloads = [];
    URL.createObjectURL = (blob) => { downloads.push({ blob }); return 'blob:figure'; };
    URL.revokeObjectURL = () => {};
    vi.spyOn(HTMLAnchorElement.prototype, 'click').mockImplementation(function click() {
        downloads[downloads.length - 1].name = this.download;
    });
    // jsdom has no canvas: text widths fall back to the estimate.
    vi.spyOn(HTMLCanvasElement.prototype, 'getContext').mockReturnValue(null);
});

afterEach(() => {
    act(() => root.unmount());
    container.remove();
    vi.restoreAllMocks();
    vi.unstubAllGlobals();
});

// Charts by run file name; returns their svgs.
const render = (charts) => {
    act(() => root.render(charts.map(({ name, plotData, ...props }, index) => (
        <InteractivePlot key={index} file={{ path: `p${index}`, name }} plotData={plotData} {...props} />
    ))));
    return [...container.querySelectorAll('.plot-stage svg')];
};
// jsdom's serializer writes the root's xmlns twice, which its parser refuses.
const parse = (text) => new DOMParser()
    .parseFromString(text.replace(/(<svg xmlns="[^"]*"[^>]*?) xmlns="[^"]*"/, '$1'), 'image/svg+xml').documentElement;
const legendOf = (svg) => [...svg.querySelectorAll('.figure-legend > g')].map((entry) => {
    const mark = entry.firstElementChild;
    return {
        text: entry.querySelector('text').textContent,
        shape: mark.tagName,
        color: mark.getAttribute(mark.getAttribute('fill') === 'none' ? 'stroke' : 'fill'),
    };
});
const zipNames = async (blob) => {
    const bytes = new Uint8Array(await new Promise((resolve) => {
        const reader = new FileReader();
        reader.onload = () => resolve(reader.result);
        reader.readAsArrayBuffer(blob);
    }));
    const view = new DataView(bytes.buffer);
    const names = [];
    for (let at = 0; view.getUint32(at, true) === 0x04034b50;) {
        const length = view.getUint16(at + 26, true);
        names.push(new TextDecoder().decode(bytes.subarray(at + 30, at + 30 + length)));
        at += 30 + length + view.getUint32(at + 18, true);
    }
    return names;
};

describe('the legend of a saved chart', () => {
    it('has the names, colours and order on screen', () => {
        const [svg] = render([{
            name: 'box_a_FQ1.csv',
            plotData: plot('F(Q)', [series('F(Q)_RMC'), series('F(Q)_Expt'), series('theory', { role: 'guide' }), series('edge', { role: 'guide', legend: false })]),
        }]);
        // Measured data come first on screen, as hollow markers.
        expect(legendOf(parse(svgToSvgString(svg)))).toEqual([
            { text: 'F(Q)_Expt', shape: 'circle', color: 'rgb(31, 111, 214)' },
            { text: 'F(Q)_RMC', shape: 'circle', color: 'rgb(232, 89, 12)' },
            { text: 'theory', shape: 'line', color: 'rgb(152, 162, 179)' },
        ]);
    });

    it('names the ±σ band', () => {
        const [svg] = render([{ name: 'box_a_FT_XFQ1.csv', plotData: PAIR, ribbon: { series: 'F(Q)_Expt', sigma: [1, 1, 1, 1], label: '±1σ' } }]);
        expect(legendOf(parse(svgToSvgString(svg))).at(-1)).toEqual({ text: '±1σ', shape: 'rect', color: 'rgb(31, 111, 214)' });
    });

    it('leaves out a curve hidden on screen, and goes when none is left', () => {
        const [svg] = render([{ name: 'box_a_FQ1.csv', plotData: PAIR }]);
        const chips = container.querySelectorAll('.plot-legend button');
        act(() => chips[0].click());
        expect(legendOf(parse(svgToSvgString(svg))).map((entry) => entry.text)).toEqual(['F(Q)_RMC']);
        act(() => chips[1].click());
        const bare = parse(svgToSvgString(svg));
        expect(bare.querySelector('.figure-legend')).toBeNull();
        expect(bare.getAttribute('height')).toBe('450');
    });

    it('adds none to a chart that shows none', () => {
        const [svg] = render([{ name: 'box_a_FQ1.csv', plotData: PAIR, legend: false }]);
        expect(parse(svgToSvgString(svg)).querySelector('.figure-legend')).toBeNull();
    });

    it('sits above the plot, wrapped inside its width, and moves nothing below it', () => {
        const many = Array.from({ length: 14 }, (_, index) => series(`Element${index}-Element${index}`));
        const [svg] = render([{ name: 'box_a_PDFpartials.csv', plotData: plot('Partial g(r)', [...many, series('W'.repeat(120))]) }]);
        const saved = parse(svgToSvgString(svg));
        const [left, top, width, height] = saved.getAttribute('viewBox').split(' ').map(Number);
        expect([left, width, top + height]).toEqual([0, 720, 450]);
        expect(Number(saved.getAttribute('height'))).toBe(height);
        const frame = saved.querySelector('.plot-frame');
        const right = Number(frame.getAttribute('x')) + Number(frame.getAttribute('width'));
        const rows = new Map();
        saved.querySelectorAll('.figure-legend text').forEach((text) => {
            const y = Number(text.getAttribute('y'));
            const from = Number(text.getAttribute('x'));
            const size = Number(text.getAttribute('textLength')) || text.textContent.length * 14.5 * 0.62;
            // Inside the added strip: above y = 0, where the old figure starts.
            expect(y).toBeLessThan(0);
            expect(y - 14.5).toBeGreaterThanOrEqual(top);
            expect(from + size).toBeLessThanOrEqual(right + 0.01);
            expect(from).toBeGreaterThan(rows.get(y) ?? 0);
            rows.set(y, from + size);
        });
        expect(rows.size).toBeGreaterThan(1);
        // Everything else is the svg on screen, element for element.
        saved.querySelector('.figure-legend').remove();
        const shape = (node) => [...node.querySelectorAll('*')].map((element) => [
            element.tagName, element.children.length ? '' : element.textContent,
            ...[...element.attributes].filter(({ name }) => name !== 'style').map(({ name, value }) => `${name}=${value}`),
        ]);
        expect(shape(saved)).toEqual(shape(svg));
    });

    it('is in the PNG, whose canvas grows by the same strip', async () => {
        const [svg] = render([{ name: 'box_a_FQ1.csv', plotData: PAIR }]);
        const seen = {};
        vi.stubGlobal('Image', class {
            set src(value) { seen.svg = parse(decodeURIComponent(value.split(',').slice(1).join(','))); this.onload(); }
        });
        HTMLCanvasElement.prototype.getContext.mockReturnValue({ fillRect() {}, drawImage() {}, measureText: () => ({ width: 60 }) });
        HTMLCanvasElement.prototype.toBlob = function toBlob(done) { seen.size = [this.width, this.height]; done(new Blob(['png'])); };
        await svgToPngBlob(svg);
        delete HTMLCanvasElement.prototype.toBlob;
        expect(legendOf(seen.svg)).toHaveLength(2);
        expect(seen.size).toEqual([1440, 2 * Number(seen.svg.getAttribute('height'))]);
        expect(seen.size[1]).toBeGreaterThan(900);
    });
});

describe('the file name of a saved chart', () => {
    const saveOne = async (name, title = 'F(Q)', file = {}) => {
        act(() => root.render(<InteractivePlot file={{ path: 'p', name, ...file }} plotData={{ ...PAIR, title }} />));
        await saveSvgFigure(container.querySelector('.plot-stage svg'), title, 'svg');
        return downloads.at(-1).name;
    };

    it("starts with the run's name, whichever of its files is drawn", async () => {
        expect(await saveOne('box_a_FQ1.csv')).toBe('box_a_F_Q.svg');
        expect(await saveOne('box_a_FT_XFQ1.csv', 'xPDF')).toBe('box_a_xPDF.svg');
        expect(await saveOne('box_a_PDFpartials.csv', 'Partial g(r)')).toBe('box_a_Partial_g_r.svg');
        expect(await saveOne('box_a_bragg.csv', 'BRAGG')).toBe('box_a_BRAGG.svg');
        expect(await saveOne('box_a-EXAFS-Xx_Q_OUTPUT.csv', 'EXAFS Q-space')).toBe('box_a_EXAFS_Q-space.svg');
        expect(await saveOne('box_a-01.log', 'chi')).toBe('box_a_chi.svg');
        // The joined χ² history is named by its title; its logs name the run.
        expect(await saveOne('χ² history: R1', 'χ² history: R1', { sourceNames: ['box_a-00.log', 'box_a-01.log'] }))
            .toBe('box_a_history_R1.svg');
    });

    it('is the figure name alone for a chart of no run file', async () => {
        expect(await saveOne('partial-gr', 'Partial g(r)')).toBe('Partial_g_r.svg');
    });

    it('is safe on macOS, Windows and Linux', async () => {
        expect(await saveOne('a:b*c?"<d>|_FQ1.csv')).toBe('a_b_c_d_F_Q.svg');
        expect(await saveOne('.hidden_FQ1.csv')).toBe('hidden_F_Q.svg');
        expect(await saveOne('con.1_FQ1.csv')).toBe('_con.1_F_Q.svg');
        expect(await saveOne('试样_FQ1.csv')).toBe('F_Q.svg');
        expect((await saveOne(`${'n'.repeat(240)}_FQ1.csv`)).length).toBeLessThan(200);
    });
});

describe('"Save all figures"', () => {
    const saveAll = async (charts) => {
        const svgs = render(charts.map(([name]) => ({ name, plotData: PAIR })));
        await saveSvgFiguresAsZip(svgs.map((svgElement, index) => ({ svgElement, name: charts[index][1] })), 'svg', 'figures-svg.zip');
        const { blob, name } = downloads.at(-1);
        return { zip: name, names: await zipNames(blob) };
    };

    it('keeps every figure when a numbered repeat meets a title with that number', async () => {
        const { zip, names } = await saveAll([
            ['box_a_FQ1.csv', 'F(Q)'], ['box_a_SQ1.csv', 'F(Q)'], ['box_a_SQ2.csv', 'F(Q) #2'],
        ]);
        expect(names).toEqual(['box_a_F_Q.svg', 'box_a_F_Q_3.svg', 'box_a_F_Q_2.svg']);
        expect(zip).toBe('box_a_figures-svg.zip');
    });

    it('counts names that differ in case only as one (macOS, Windows)', async () => {
        const { names } = await saveAll([['box_a_FQ1.csv', 'G(r)'], ['box_a_FT_XFQ1.csv', 'g(r)']]);
        expect(new Set(names.map((name) => name.toLowerCase())).size).toBe(2);
    });

    it('names each figure by its own run, and the ZIP by none, when two runs are open', async () => {
        const { zip, names } = await saveAll([['box_a_FQ1.csv', 'F(Q)'], ['box_b_FQ1.csv', 'F(Q)']]);
        expect(names).toEqual(['box_a_F_Q.svg', 'box_b_F_Q.svg']);
        expect(zip).toBe('figures-svg.zip');
    });
});
