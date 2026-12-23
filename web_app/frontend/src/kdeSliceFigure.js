// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// What stands around the KDE map on the Atomic Density page: the names and
// ticks of its two in-plane axes, the colour scale and the caption. It only
// describes the map it is given (its frame, its vmin / vmax, its lookup table)
// and never chooses a range. The canvas context is passed in, so the live
// canvas and the saved PNG get the same figure.

// Room kept free around the map, in design px (times uiScale; StructurePage.css
// adds the same room to the canvas, in rem). The caption makes `top` larger
// when it needs more lines.
export const FIGURE_INSETS = { left: 54, right: 76, top: 62, bottom: 46 };

const LINE = 16;
const TICK = 4;
const MAX_INDEX = 20;
const AXIS_LETTERS = { '1 0 0': 'a', '0 1 0': 'b', '0 0 1': 'c' };

// The lattice direction of an in-plane unit vector (fractional components):
// { name, length }. A position on the axis is t * [direction] with
// t = coordinate / length, so `a` runs 0..1 over the cell and [1 -1 0] counts
// whole [1 -1 0] vectors. A vector along no direction with indices up to
// MAX_INDEX keeps its own components as its name and its own coordinate; it can
// be named `shorter` where that does not fit: two decimals, unless one of them
// would read 0, then the bare letter (the page's help gives its components).
export const planeAxis = (unit, letter) => {
    const largest = Math.max(...unit.map(Math.abs));
    for (let k = 1; k <= MAX_INDEX; k += 1) {
        const scaled = unit.map((value) => (value * k) / largest);
        const indices = scaled.map((value) => Math.round(value) + 0);
        if (scaled.every((value, i) => Math.abs(value - indices[i]) < 1e-6)) {
            const key = indices.join(' ');
            return { name: AXIS_LETTERS[key] ?? `[${key}]`, length: Math.hypot(...indices) };
        }
    }
    const spelled = (digits) => `${letter} = [${unit.map((value) => String(Number(value.toFixed(digits)) + 0)).join(' ')}]`;
    const vanishes = unit.some((value) => Math.abs(value) >= 0.0005 && Math.abs(value) < 0.005);
    return { name: spelled(3), length: 1, shorter: vanishes ? [letter] : [spelled(2), letter] };
};

// Round tick values inside [min, max], at most `most` intervals.
export const axisTicks = (min, max, most = 5) => {
    const span = max - min;
    if (!(span > 0)) return [];
    const power = 10 ** Math.floor(Math.log10(span / most));
    const step = [1, 2, 5, 10].map((m) => m * power).find((s) => span / s <= most + 1e-9);
    const digits = Math.max(0, -Math.floor(Math.log10(step) + 1e-9));
    const ticks = [];
    for (let i = Math.ceil(min / step - 1e-9); i * step <= max + step * 1e-9; i += 1) {
        ticks.push({ value: i * step, label: (i * step).toFixed(digits).replace(/^-(0(\.0*)?)$/, '$1') });
    }
    return ticks;
};

// Colour-scale ticks: evenly spaced, the first and last being the map's own
// vmin and vmax, with as many digits as it takes to tell them apart.
export const scaleTicks = (vmin, vmax, count = 5) => {
    const values = Array.from({ length: count }, (_, i) => (
        i === count - 1 ? vmax : vmin + ((vmax - vmin) * i) / (count - 1)
    ));
    const text = (value, digits) => {
        if (value === 0) return '0';
        const size = Math.abs(value);
        if (size >= 1e4 || size < 1e-3) return value.toExponential(digits - 1);
        return value.toFixed(Math.max(0, digits - 1 - Math.floor(Math.log10(size))));
    };
    let labels = [];
    for (let digits = 3; digits <= 15; digits += 1) {
        labels = values.map((value) => text(value, digits));
        if (new Set(labels).size === count) break;
    }
    return values.map((value, i) => ({ value, label: labels[i] }));
};

// The density is per unit area of the engine's (u, v) coordinates. For a, b, c
// that is the fractional area the ticks count; on a custom plane the ticks count
// lattice vectors, so the unit names (u, v) instead (the page's help relates them).
export const scaleTitle = (log, custom) => (
    `${log ? 'log₁₀ density' : 'density'} (per unit ${custom ? '(u, v)' : 'fractional'} area)`
);

const labelFont = (s) => `500 ${11 * s}px Inter, system-ui`;
const widestLabel = (ctx, ticks, s) => {
    ctx.save();
    ctx.font = labelFont(s);
    const widest = Math.max(0, ...ticks.map(({ label }) => ctx.measureText(label).width));
    ctx.restore();
    return widest;
};
export const BAR_GAP = 12;
const BAR_WIDTH = 12;
const TITLE_GAP = 13; // label to the middle of the title
const LABEL_HEIGHT = 13;
const MIN_SCALE_HEIGHT = 4 * LABEL_HEIGHT + 12; // its five labels stay apart beside a flat map

// The room this map's own labels need, at least the usual insets.
export const scaleRoom = (ctx, vmin, vmax, s) => Math.max(
    FIGURE_INSETS.right * s,
    widestLabel(ctx, scaleTicks(vmin, vmax), s) + (BAR_GAP + BAR_WIDTH + 4 + TITLE_GAP + 8) * s
);
export const axisRoom = (ctx, frame, vAxis, s) => Math.max(
    FIGURE_INSETS.left * s,
    widestLabel(ctx, axisTicks(frame[2] / vAxis.length, frame[3] / vAxis.length), s) + (TICK + 3 + 10 + 8) * s
);

// The first entry has a line of its own; the rest fill lines up to `maxWidth`.
export const captionLines = (ctx, [first, ...pieces], maxWidth) => {
    const lines = [first];
    pieces.forEach((piece, index) => {
        const joined = `${lines[lines.length - 1]}   ${piece}`;
        if (index > 0 && ctx.measureText(joined).width <= maxWidth) lines[lines.length - 1] = joined;
        else lines.push(piece);
    });
    return lines;
};

export const captionFont = (s) => `500 ${12 * s}px Inter, system-ui`;
export const captionHeight = (lines, s) => (lines.length * LINE + 14) * s;

export const drawCaption = (ctx, lines, { x, s, color }) => {
    ctx.save();
    ctx.font = captionFont(s);
    ctx.fillStyle = color;
    ctx.textAlign = 'left';
    ctx.textBaseline = 'alphabetic';
    lines.forEach((line, index) => ctx.fillText(line, x, (index * LINE + 18) * s));
    ctx.restore();
};

// The most ticks, at most five intervals, whose labels do not touch: `room` is
// the axis's length on the canvas, `size` a label's extent along it.
const roomyTicks = (min, max, room, size) => {
    const choices = [5, 4, 3, 2, 1].map((most) => axisTicks(min, max, most));
    return choices.find((ticks) => {
        const step = ticks.length > 1 ? ticks[1].value - ticks[0].value : max - min;
        return ticks.length < 2 || (step / (max - min)) * room >= size(ticks);
    }) ?? choices.at(-1).slice(0, 1);
};

// The four corners of a text (or bar) centred on (x, y) and turned by `angle`.
const boxAt = (x, y, width, height, angle = 0) => {
    const [cos, sin] = [Math.cos(angle), Math.sin(angle)];
    return [[-1, -1], [1, -1], [1, 1], [-1, 1]].map(([i, j]) => {
        const [along, across] = [(i * width) / 2, (j * height) / 2];
        return { x: x + along * cos - across * sin, y: y + along * sin + across * cos };
    });
};

// Two boxes are apart when a side of one of them separates them.
const apart = (one, other) => [one, other].some((box) => [0, 1].some((side) => {
    const normal = { x: box[side + 1].y - box[side].y, y: box[side].x - box[side + 1].x };
    const [p, q] = [one, other].map((corners) => corners.map((corner) => corner.x * normal.x + corner.y * normal.y));
    return Math.max(...p) <= Math.min(...q) || Math.max(...q) <= Math.min(...p);
}));

// What an axis can be called, longest first. A lattice direction is never
// shortened to a letter, since its ticks count that direction.
const nameForms = ({ name, shorter }) => (shorter
    ? [name, ...shorter].map((form) => `${form} (fractional)`)
    : [`${name} (fractional)`, name]);

// The first name, and the first of its `spots`, inside `area` and clear of
// every box in `taken`; the last one if there is none.
const placeName = (ctx, axis, spots, { left, top, right, bottom }, taken, s) => {
    let place;
    for (const text of nameForms(axis)) {
        const width = ctx.measureText(text).width;
        for (const { x, y, angle } of spots(width)) {
            const box = boxAt(x, y, width, LABEL_HEIGHT * s, angle);
            place = { text, x, y, angle, box };
            if (box.every((corner) => corner.x >= left && corner.x <= right && corner.y >= top && corner.y <= bottom)
                && taken.every((other) => apart(box, other))) return place;
        }
    }
    return place;
};

const drawName = (ctx, { text, x, y, angle }) => {
    ctx.save();
    ctx.textAlign = 'center';
    ctx.textBaseline = 'middle';
    ctx.translate(x, y);
    ctx.rotate(angle);
    ctx.fillText(text, 0, 0);
    ctx.restore();
};

// Axes along the lower and left edges of the frame [uMin, uMax, vMin, vMax]
// (`map` takes plane coordinates to the canvas; the left edge leans in an
// oblique cell and its ticks and name follow it). The left name stands upright
// beside an edge shorter than itself. Both names stay between the caption (`top`)
// and the canvas edges and cross no label, the colour scale's boxes (`scale`)
// included: a name that would is moved along its axis, then written shorter.
export const drawAxes = (ctx, { map, frame, uAxis, vAxis, top, width, height, scale = [], s, color, lineColor }) => {
    const [uMin, uMax, vMin, vMax] = frame;
    ctx.save();
    ctx.font = labelFont(s);
    ctx.fillStyle = color;
    ctx.strokeStyle = lineColor;
    ctx.lineWidth = 1;
    const origin = map(uMin, vMin);
    const uEnd = map(uMax, vMin);
    const vEnd = map(uMin, vMax);
    const line = (from, to) => {
        ctx.beginPath();
        ctx.moveTo(from.x, from.y);
        ctx.lineTo(to.x, to.y);
        ctx.stroke();
    };
    line(origin, uEnd);
    line(origin, vEnd);

    const taken = [...scale];
    ctx.textAlign = 'center';
    ctx.textBaseline = 'top';
    // Fewer ticks where the labels would touch (long ones, or a narrow map).
    roomyTicks(
        uMin / uAxis.length, uMax / uAxis.length, uEnd.x - origin.x, (ticks) => widestLabel(ctx, ticks, s) + 4 * s
    ).forEach(({ value, label }) => {
        const at = map(value * uAxis.length, vMin);
        line(at, { x: at.x, y: at.y + TICK * s });
        ctx.fillText(label, at.x, at.y + (TICK + 3) * s);
        taken.push(boxAt(at.x, at.y + (TICK + 3 + LABEL_HEIGHT / 2) * s, ctx.measureText(label).width, LABEL_HEIGHT * s));
    });

    ctx.textAlign = 'right';
    ctx.textBaseline = 'middle';
    let widest = 0;
    roomyTicks(vMin / vAxis.length, vMax / vAxis.length, origin.y - vEnd.y, () => LABEL_HEIGHT * s).forEach(({ value, label }) => {
        const at = map(uMin, value * vAxis.length);
        line(at, { x: at.x - TICK * s, y: at.y });
        ctx.fillText(label, at.x - (TICK + 3) * s, at.y);
        const labelWidth = ctx.measureText(label).width;
        taken.push(boxAt(at.x - (TICK + 3) * s - labelWidth / 2, at.y, labelWidth, LABEL_HEIGHT * s));
        widest = Math.max(widest, labelWidth);
    });
    const area = { left: 0, top, right: width, bottom: height };
    const dx = vEnd.x - origin.x;
    const dy = vEnd.y - origin.y;
    const length = Math.hypot(dx, dy) || 1;
    const outward = { x: dy / length, y: -dx / length };
    const clear = (widest + (TICK + 3) * s) * Math.abs(outward.x) + 6 * s * Math.abs(outward.y) + 10 * s;
    const beside = {
        x: (origin.x + vEnd.x) / 2 + outward.x * clear,
        y: (origin.y + vEnd.y) / 2 + outward.y * clear,
        angle: Math.atan2(dy, dx)
    };
    const vName = placeName(ctx, vAxis, (nameWidth) => [
        ...(nameWidth > length ? [] : [beside]),
        {
            x: Math.min(origin.x, vEnd.x) - widest - (TICK + 3 + 10) * s,
            y: Math.max(top + nameWidth / 2, Math.min(height - nameWidth / 2, (origin.y + vEnd.y) / 2)),
            angle: -Math.PI / 2
        }
    ], area, taken, s);

    // The lower name: centred, else as near to that as it is free, under its axis.
    const uLength = uEnd.x - origin.x;
    const uName = placeName(ctx, uAxis, (nameWidth) => {
        const steps = Math.floor((nameWidth + uLength) / 2 / (2 * s));
        return Array.from({ length: 2 * steps + 1 }, (_, i) => ({
            x: (origin.x + uEnd.x) / 2 + Math.ceil(i / 2) * (i % 2 ? 2 : -2) * s,
            y: origin.y + 29.5 * s,
            angle: 0
        }));
    }, area, [...taken, vName.box], s);
    drawName(ctx, uName);
    drawName(ctx, vName);
    ctx.restore();
};

// The colour scale of the map on screen: `lut` is the table its pixels were
// painted with, entry 0 at vmin (bottom) and entry 255 at vmax (top). Returns the
// boxes it fills (bar with labels, title) for drawAxes to keep clear of.
export const drawColorScale = (ctx, { x, top: mapTop, bottom: mapBottom, height, lut, vmin, vmax, title, s, color, lineColor }) => {
    const grow = Math.max(0, MIN_SCALE_HEIGHT * s - (mapBottom - mapTop)) / 2;
    const top = mapTop - grow;
    const bottom = mapBottom + grow;
    const strip = document.createElement('canvas');
    strip.width = 1;
    strip.height = 256;
    const stripCtx = strip.getContext('2d');
    const image = stripCtx.createImageData(1, 256);
    for (let row = 0; row < 256; row += 1) {
        const entry = (255 - row) * 3;
        image.data.set([lut[entry], lut[entry + 1], lut[entry + 2], 255], row * 4);
    }
    stripCtx.putImageData(image, 0, 0);
    const barWidth = BAR_WIDTH * s;
    ctx.save();
    ctx.drawImage(strip, 0, 0, 1, 256, x, top, barWidth, bottom - top);
    ctx.strokeStyle = lineColor;
    ctx.lineWidth = 1;
    ctx.strokeRect(x, top, barWidth, bottom - top);
    ctx.font = labelFont(s);
    ctx.fillStyle = color;
    ctx.textAlign = 'left';
    ctx.textBaseline = 'middle';
    let widest = 0;
    scaleTicks(vmin, vmax).forEach(({ label }, index, all) => {
        const y = bottom - ((bottom - top) * index) / (all.length - 1);
        ctx.fillText(label, x + barWidth + 4 * s, y);
        widest = Math.max(widest, ctx.measureText(label).width);
    });
    // Beside the bar, moved only as far as the canvas edge asks on a short map.
    const titleWidth = ctx.measureText(title).width;
    const half = titleWidth / 2 + 4 * s;
    const middle = Math.max(half, Math.min(height - half, (top + bottom) / 2));
    const titleX = x + barWidth + widest + TITLE_GAP * s;
    ctx.translate(titleX, middle);
    ctx.rotate(-Math.PI / 2);
    ctx.textAlign = 'center';
    ctx.fillText(title, 0, 0);
    ctx.restore();
    const barAndLabels = barWidth + 4 * s + widest;
    return [
        boxAt(x + barAndLabels / 2, (top + bottom) / 2, barAndLabels, bottom - top + LABEL_HEIGHT * s),
        boxAt(titleX, middle, LABEL_HEIGHT * s, titleWidth)
    ];
};
