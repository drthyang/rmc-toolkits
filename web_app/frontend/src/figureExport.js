// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { distinctNames, runFilename, sanitizeFilename } from './figureNames';
import { buildZip } from './zipArchive';

export { sanitizeFilename };

// Export figures from the dashboard and KDE pages.
//
// Charts are inline <svg>, so they export as PNG (raster) or SVG (true vector).
// The SVG path clones the element and freezes the *computed* value of a small
// set of presentation properties onto each node — this resolves CSS custom
// properties to concrete colors and makes the file self-contained, since the
// charts are otherwise styled through external CSS classes.
//
// The KDE/3D panels render to <canvas> (a pixel heatmap and a WebGL scene), so
// they export as PNG only — at native or higher resolution.
//
// A chart's legend is HTML beside its <svg>. The export draws the entries on
// screen (InteractivePlot's `.plot-legend` chips, hidden curves left out) in a
// strip added above the figure; nothing inside the figure moves.

// Presentation properties that actually affect how a chart renders. Keeping the
// list tight avoids bloating the serialized markup with irrelevant declarations.
const STYLE_PROPS = [
    'fill',
    'fill-opacity',
    'stroke',
    'stroke-width',
    'stroke-dasharray',
    'stroke-linejoin',
    'stroke-linecap',
    'opacity',
    'font-family',
    'font-size',
    'font-weight',
    'font-style',
    'letter-spacing',
    'text-anchor',
    'font-variant-numeric',
    'vector-effect',
];

// Walk the source tree and the clone in lockstep, freezing computed styles.
const inlineComputedStyles = (source, target) => {
    const computed = window.getComputedStyle(source);
    let declaration = '';
    for (const property of STYLE_PROPS) {
        const value = computed.getPropertyValue(property);
        if (value) declaration += `${property}:${value};`;
    }
    if (declaration) target.setAttribute('style', declaration);

    const sourceChildren = source.children;
    const targetChildren = target.children;
    for (let index = 0; index < sourceChildren.length; index += 1) {
        inlineComputedStyles(sourceChildren[index], targetChildren[index]);
    }
};

// --- The legend strip ------------------------------------------------------

const SVG_NS = 'http://www.w3.org/2000/svg';
const LEGEND = { row: 22, pad: 4, swatch: 14, gap: 6, between: 18, fontSize: 14.5, fontWeight: 550 };

const svgNode = (tag, attributes) => {
    const node = document.createElementNS(SVG_NS, tag);
    Object.entries(attributes).forEach(([name, value]) => node.setAttribute(name, value));
    return node;
};

// The entries on screen: label, swatch kind and colour, in order.
const legendEntries = (svgElement) => {
    const chips = svgElement.closest('.interactive-plot')?.querySelectorAll('.plot-legend button:not(.muted)') || [];
    return [...chips].map((chip) => {
        const swatch = chip.querySelector('span');
        const style = window.getComputedStyle(swatch);
        const kind = ['hollow', 'guide', 'band'].find((name) => swatch.classList.contains(`swatch-${name}`)) || 'dot';
        const outlined = kind === 'hollow' || kind === 'guide';
        return {
            label: chip.textContent.trim(),
            kind,
            color: outlined ? style.borderTopColor : style.backgroundColor,
            opacity: style.opacity || '1',
        };
    });
};

const legendSwatch = ({ kind, color, opacity }, x, y) => {
    const { swatch } = LEGEND;
    if (kind === 'guide') {
        return svgNode('line', { x1: x, x2: x + swatch, y1: y, y2: y, fill: 'none', stroke: color, 'stroke-width': 2, 'stroke-dasharray': '4 3' });
    }
    if (kind === 'band') return svgNode('rect', { x, y: y - 3.5, width: swatch, height: 7, rx: 2, fill: color, opacity });
    const circle = { cx: x + swatch / 2, cy: y, r: 4 };
    return svgNode('circle', kind === 'hollow'
        ? { ...circle, fill: 'none', stroke: color, 'stroke-width': 2 }
        : { ...circle, fill: color });
};

// Text widths in the page's font, with room for the wider font the file may
// be shown in; an estimate where there is no canvas to measure on.
const textMeasurer = (fontFamily) => {
    const context = document.createElement('canvas').getContext('2d');
    if (!context) return (text) => text.length * LEGEND.fontSize * 0.62;
    context.font = `${LEGEND.fontWeight} ${LEGEND.fontSize}px ${fontFamily}`;
    return (text) => context.measureText(text).width * 1.12;
};

// `text`, or as much of it as fits `room` with "…" at its end.
const fitText = (text, room, measure) => {
    if (measure(text) <= room) return text;
    const letters = [...text];
    while (letters.length && measure(`${letters.join('')}…`) > room) letters.pop();
    return `${letters.join('')}…`;
};

// The legend as rows ending at y = 0, as wide as the plot area, and the
// height they take. Null for a chart that shows no legend.
const legendStrip = (svgElement, width) => {
    const entries = legendEntries(svgElement);
    if (!entries.length) return null;
    const { row, pad, swatch, gap, between, fontSize, fontWeight } = LEGEND;
    const frame = svgElement.querySelector('.plot-frame');
    const left = Number(frame?.getAttribute('x')) || 0;
    const right = left + (Number(frame?.getAttribute('width')) || width - left);
    const { fontFamily } = window.getComputedStyle(svgElement);
    const axisLabel = svgElement.querySelector('.axis-label');
    const ink = (axisLabel && window.getComputedStyle(axisLabel).fill) || '#1d2939';
    const measure = textMeasurer(fontFamily);
    const room = right - left - swatch - gap;

    let x = left;
    let rows = 1;
    const placed = entries.map((entry) => {
        const label = fitText(entry.label, room, measure);
        const size = swatch + gap + measure(label);
        if (x > left && x + size > right) {
            x = left;
            rows += 1;
        }
        const place = { entry, label, x, row: rows - 1 };
        x += size + between;
        return place;
    });

    const height = rows * row + pad;
    const group = svgNode('g', { class: 'figure-legend' });
    placed.forEach(({ entry, label, x: at, row: index }) => {
        const y = pad - height + (index + 0.5) * row;
        const item = svgNode('g', {});
        const text = svgNode('text', { x: at + swatch + gap, y: y + 5 });
        // As a property: a font family's quotes never have to be escaped.
        Object.assign(text.style, { fill: ink, fontFamily, fontSize: `${fontSize}px`, fontWeight: String(fontWeight) });
        text.textContent = label;
        item.append(legendSwatch(entry, at, y), text);
        group.append(item);
    });
    return { group, height };
};

// Clone an inline <svg>, inline its computed styles, and stamp explicit
// dimensions so it stands on its own outside the page. The legend strip
// extends the viewBox upwards, so every coordinate of the figure stays.
const standaloneSvg = (svgElement) => {
    const box = svgElement.viewBox?.baseVal;
    const width = box?.width || svgElement.clientWidth || 720;
    const plotHeight = box?.height || svgElement.clientHeight || 450;
    const clone = svgElement.cloneNode(true);
    inlineComputedStyles(svgElement, clone);
    // Screen-only marks (a chart's hover crosshair, which a tap leaves up on
    // touch) are not part of the figure. After the lockstep walk above.
    clone.querySelectorAll('[data-export="omit"]').forEach((node) => node.remove());
    const legend = legendStrip(svgElement, width);
    const height = plotHeight + (legend?.height ?? 0);
    if (legend) {
        clone.append(legend.group);
        clone.setAttribute('viewBox', `${box?.x || 0} ${(box?.y || 0) - legend.height} ${width} ${height}`);
    }
    clone.setAttribute('xmlns', SVG_NS);
    clone.setAttribute('width', width);
    clone.setAttribute('height', height);
    return { clone, width, height };
};

// The figure's markup without the characters XML 1.0 does not allow (a column
// header can carry one): with one, no program reads the file.
const NOT_XML = /[^\t\n\r\u0020-\uD7FF\uE000-\uFFFD\u{10000}-\u{10FFFF}]/gu;
const serializeFigure = (clone) => new XMLSerializer().serializeToString(clone).replace(NOT_XML, '');

const loadImage = (src) => new Promise((resolve, reject) => {
    const image = new Image();
    image.onload = () => resolve(image);
    image.onerror = () => reject(new Error('Could not rasterize the figure'));
    image.src = src;
});

// The run a chart on screen draws (InteractivePlot states it on its root).
const runOfFigure = (svgElement) => svgElement.closest('.interactive-plot')?.dataset.figureRun || null;
const figureFilename = (svgElement, name) => {
    const plot = svgElement.closest('.interactive-plot');
    return plot?.dataset.figureName || runFilename(plot?.dataset.figureRun, name);
};

// Prompt the browser to download a Blob under `filename`.
export const downloadBlob = (blob, filename) => {
    const url = URL.createObjectURL(blob);
    const link = document.createElement('a');
    link.href = url;
    link.download = filename;
    document.body.appendChild(link);
    link.click();
    link.remove();
    window.setTimeout(() => URL.revokeObjectURL(url), 0);
};

// --- SVG charts ------------------------------------------------------------

// Rasterize an inline <svg> element into a PNG Blob at `scale`x its viewBox.
export const svgToPngBlob = async (svgElement, { scale = 2, background = '#ffffff' } = {}) => {
    const { clone, width, height } = standaloneSvg(svgElement);
    const serialized = serializeFigure(clone);
    const svgUrl = `data:image/svg+xml;charset=utf-8,${encodeURIComponent(serialized)}`;

    const image = await loadImage(svgUrl);
    const canvas = document.createElement('canvas');
    canvas.width = Math.round(width * scale);
    canvas.height = Math.round(height * scale);
    const context = canvas.getContext('2d');
    if (background) {
        context.fillStyle = background;
        context.fillRect(0, 0, canvas.width, canvas.height);
    }
    context.drawImage(image, 0, 0, canvas.width, canvas.height);

    return new Promise((resolve, reject) => {
        canvas.toBlob(
            (blob) => (blob ? resolve(blob) : reject(new Error('Could not encode the figure'))),
            'image/png'
        );
    });
};

// Serialize an inline <svg> into a standalone, self-styled SVG document string.
export const svgToSvgString = (svgElement) => {
    const { clone } = standaloneSvg(svgElement);
    const serialized = serializeFigure(clone);
    return `<?xml version="1.0" encoding="UTF-8"?>\n${serialized}`;
};

// Convenience: rasterize an inline <svg> and save it as `<run>_<name>.png`.
export const saveSvgAsPng = async (svgElement, name, options) => {
    const blob = await svgToPngBlob(svgElement, options);
    downloadBlob(blob, `${figureFilename(svgElement, name)}.png`);
    return blob;
};

// Convenience: serialize an inline <svg> and save it as a vector `<run>_<name>.svg`.
export const saveSvgAsSvg = (svgElement, name) => {
    const blob = new Blob([svgToSvgString(svgElement)], { type: 'image/svg+xml;charset=utf-8' });
    downloadBlob(blob, `${figureFilename(svgElement, name)}.svg`);
    return blob;
};

// Save an inline <svg> in the requested format ('png' | 'svg').
export const saveSvgFigure = (svgElement, name, format = 'png') => (
    format === 'svg'
        ? saveSvgAsSvg(svgElement, name)
        : saveSvgAsPng(svgElement, name)
);

// Bundle several charts into one .zip download (one entry per figure) so a
// "save all" is a single file instead of N separately-blocked downloads.
// figures: [{ svgElement, name }]; format is 'png' | 'svg'.
export const saveSvgFiguresAsZip = async (figures, format, zipName) => {
    const names = distinctNames(figures.map(({ svgElement, name }) => figureFilename(svgElement, name)));
    const entries = [];
    for (const [index, { svgElement }] of figures.entries()) {
        if (format === 'svg') {
            entries.push({ name: `${names[index]}.svg`, data: new TextEncoder().encode(svgToSvgString(svgElement)) });
        } else {
            const blob = await svgToPngBlob(svgElement);
            entries.push({ name: `${names[index]}.png`, data: new Uint8Array(await blob.arrayBuffer()) });
        }
    }
    // The ZIP carries the run's name too, unless its figures are of several runs.
    const runs = new Set(figures.map(({ svgElement }) => runOfFigure(svgElement)));
    downloadBlob(buildZip(entries), runs.size === 1 ? runFilename([...runs][0], zipName) : zipName);
};

// --- Canvas figures (KDE slice, slab, three.js model) ----------------------

// Rasterize a <canvas> element to a PNG Blob.
export const canvasToPngBlob = (canvas) => new Promise((resolve, reject) => {
    canvas.toBlob(
        (blob) => (blob ? resolve(blob) : reject(new Error('Could not encode the figure'))),
        'image/png'
    );
});

// Convenience: save a <canvas> (or already-rendered offscreen canvas) as PNG.
export const saveCanvasAsPng = async (canvas, name) => {
    const blob = await canvasToPngBlob(canvas);
    downloadBlob(blob, `${sanitizeFilename(name)}.png`);
    return blob;
};
