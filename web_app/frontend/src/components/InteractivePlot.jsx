// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import React, { useEffect, useId, useMemo, useRef, useState } from 'react';
import { createPortal } from 'react-dom';
import { isExperimental } from '../browserData';
import { saveSvgFigure } from '../figureExport';
import { chartFilename, figureRun } from '../figureNames';
import { markWindow, nearestFiniteIndex, niceDomain } from '../plotDomain';
import { followPlotData } from '../plotDataCache';
import { GUIDE_STROKE, PLOT_PALETTE } from '../plotPalette';
import { Banner, Pill, useIssue, useReportIssue } from '../ui';
import { uiScale } from '../uiScale';
import SaveMenu from '../ui/SaveMenu';
import './InteractivePlot.css';

const palette = PLOT_PALETTE;

const CHART_SAVE_OPTIONS = [
    { id: 'png', label: 'PNG image', hint: '.png' },
    { id: 'svg', label: 'SVG vector', hint: '.svg' },
];

// Theory/reference lines (series with role: 'guide') are drawn dashed and
// muted, and are excluded from the palette rotation and from hover snapping. A
// caller may set an explicit `color` to tie one to the series it belongs to.
//
// Opt-in axis and series options (each does nothing when absent, so a payload
// without them renders exactly as before — pinned by interactivePlotAxes.test):
//   plotData.xDomain    [min, max]: the un-zoomed x range, unpadded; also
//                       bounds the wheel zoom.
//   plotData.xTicks     labelled major ticks while un-zoomed (nice ticks after
//                       a zoom).
//   plotData.xMinorStep unlabelled minor tick marks at this step, un-zoomed.
//   plotData.xGrid      vertical grid lines at the major ticks.
//   plotData.yMin       the un-zoomed y range starts here (e.g. 0).
//   series.curve        'step': a histogram outline, flat across each x ± half
//                       a bin (series.binWidth, else the x spacing).
//   series.fill         a light area under the curve, down to y = 0.
//   series.width        stroke width in px.
//   series.legend       false: left out of the legend (e.g. window guides).
//
// Opt-in toolbar props (absent, the toolbar row renders as before):
//   legend={false}      no series legend — for a card whose title already
//                       names the curves; the actions stay on the right.
//   marks               [{ x, label }]: positions the AI Copilot points at
//                       (highlight_cards), drawn as dashed blue guides with a
//                       ▽ and a label over the plot area; outside the x range
//                       they are not drawn. New marks zoom x to them (markWindow;
//                       Reset zoom undoes it), and the zoom goes when they do.
//   actionsTarget       an element the caller owns (a card header slot): the
//                       actions (Reset zoom, Save) render there, and with
//                       legend={false} the plot has no toolbar row at all, so
//                       a short card gives that height to the plot. While the
//                       prop is present but null (the slot not mounted yet)
//                       the actions render nowhere, never inline.
//   onHoverX            (x | null) => void: told the snapped x of the readout
//                       whenever it moves to another point, and null when it
//                       goes. With it a step series' hovered bin is shaded,
//                       and on touch a tap pins the readout until a tap on
//                       the same point or anywhere off the chart clears it.
//   range, onRangeChange, rangeStep
//                       an x range to pick (the Bond Geometry angle range):
//                       with onRangeChange a drag on the plot sets it, its
//                       edges and the whole band drag (by touch too), a
//                       double-click clears it, and it is drawn as a shaded
//                       band with grips — the Slab In Cell band's look. Edges
//                       snap to multiples of rangeStep (the bin width), so a
//                       bin is wholly in or out. The box zoom gives way to it;
//                       ⌘/ctrl + wheel still zooms. `range` is [lo, hi] or null.
//                       A knob on the x axis under the band moves the whole
//                       window (width kept): shown on touch and narrow
//                       screens, elsewhere under keyboard focus (arrow keys
//                       one step, shift five, Home/End the axis ends).
//   ribbon              { series, sigma, label }: a ±σ band around the series
//                       labelled `series` (sigma[i] at its x[i]; a non-finite
//                       σ or y is a gap), drawn under it in its colour and
//                       inside the y range, a legend entry `label` (a click
//                       hides it), and the readout gives that value ± σ.

const MARKER_RADIUS = 2.8;

// Wheel zoom (x only, anchored at the pointer) takes ctrl/⌘ + wheel, which is
// also how browsers deliver a trackpad pinch; a plain wheel is left to scroll
// the page, as it does over any other content (a dashboard is a grid of charts).
// A notched wheel (≥ 20 px, or a line/page delta) zooms 1.22× either way, so
// out and in are exact inverses; a pinch's small pixel deltas zoom in
// proportion (Chromium reports a pinch as deltaY = −100·ln(scale)), so the
// chart follows the fingers instead of taking a full step per event.
const WHEEL_STEP = Math.log(1.22);
const wheelZoomFactor = (event) => {
    const step = event.deltaMode === 0 ? event.deltaY / 100 : Math.sign(event.deltaY) * WHEEL_STEP;
    return Math.exp(Math.max(-WHEEL_STEP, Math.min(WHEEL_STEP, step)));
};

// A finger (pointerType 'touch') that starts sideways selects an x range; a
// vertical start scrolls the page and a pinch zooms it (touch-action: pan-y
// pinch-zoom). It never zooms y: a finger drifts far more than the 8-unit box
// threshold (≈ 4 CSS px on a phone's chart card), so every swipe would also
// squash y. A finger that travels at most TOUCH_SWIPE_PX across is a tap,
// which shows the readout touch has no hover for.
const TOUCH_SWIPE_PX = 16;


const formatNumber = (value) => {
    const abs = Math.abs(value);
    if (abs >= 1e6 || (abs > 0 && abs < 0.01)) return value.toExponential(2);
    if (abs >= 1000) return Math.round(value).toLocaleString();
    return value.toPrecision(4);
};

const SUPERSCRIPTS = { '-': '⁻', '0': '⁰', '1': '¹', '2': '²', '3': '³', '4': '⁴', '5': '⁵', '6': '⁶', '7': '⁷', '8': '⁸', '9': '⁹' };

// Render `Q (Å^{-1})` style labels as plain text with unicode superscripts.
const labelToText = (label = '') => String(label ?? '').replace(/\^\{([^}]+)\}/g, (_, exponent) =>
    exponent.split('').map((ch) => SUPERSCRIPTS[ch] || ch).join('')
);

// Decimal places needed so consecutive ticks of `step` stay distinct.
const decimalsForStep = (step) => {
    if (!Number.isFinite(step) || step <= 0) return 2;
    const exponent = Math.floor(Math.log10(step));
    return exponent >= 0 ? 0 : Math.min(6, -exponent);
};

// Compact tick labels: 12.5k / 3.2M instead of 1.25e4, exponents only at extremes.
// The unit (k/M) follows the axis maximum so every tick on an axis shares it.
const formatTick = (value, step, axisMax) => {
    if (Math.abs(value) < 1e-12) return '0';
    const magnitude = Math.max(Math.abs(axisMax ?? value), Math.abs(value));
    if (magnitude >= 1e9 || magnitude < 1e-4) return value.toExponential(1).replace('e+', 'e');
    if (magnitude >= 1e6) return `${(value / 1e6).toFixed(decimalsForStep(step / 1e6))}M`;
    if (magnitude >= 1e4) return `${(value / 1e3).toFixed(decimalsForStep(step / 1e3))}k`;
    return value.toFixed(decimalsForStep(step));
};

// Round ticks at 1/2/5 x 10^n steps, clipped to the domain.
const niceTicks = (domain, count = 5) => {
    const [min, max] = domain;
    const span = max - min;
    if (!Number.isFinite(span) || span <= 0) return { ticks: [min], step: 1 };
    const raw = span / Math.max(1, count);
    const magnitude = 10 ** Math.floor(Math.log10(raw));
    const normalized = raw / magnitude;
    const multiplier = normalized < 1.5 ? 1 : normalized < 3 ? 2 : normalized < 7 ? 5 : 10;
    const step = multiplier * magnitude;
    const start = Math.ceil(min / step) * step;
    const ticks = [];
    for (let value = start; value <= max + step * 1e-6; value += step) {
        ticks.push(Math.abs(value) < step * 1e-9 ? 0 : value);
    }
    return { ticks, step };
};

const finitePair = (pair) => Array.isArray(pair) && pair.length === 2
    && pair.every(Number.isFinite) && pair[1] > pair[0];

// Half the bin width of a step series: its own binWidth, else the smallest
// positive spacing of its x values (bin centres of a uniform histogram).
const stepHalfWidth = (series) => {
    if (Number.isFinite(series.binWidth) && series.binWidth > 0) return series.binWidth / 2;
    let spacing = Infinity;
    for (let index = 1; index < series.x.length; index += 1) {
        const gap = series.x[index] - series.x[index - 1];
        if (gap > 0 && gap < spacing) spacing = gap;
    }
    return Number.isFinite(spacing) ? spacing / 2 : 0.5;
};

const AxisLabel = ({ label: rawLabel, x, y, textAnchor = 'middle', rotate = false }) => {
    const label = String(rawLabel ?? '');
    const superscriptMatch = label.match(/^(.*)\^\{([^}]+)\}(.*)$/);
    const transform = rotate ? `rotate(-90 ${x} ${y})` : undefined;
    if (!superscriptMatch) {
        return <text className="axis-label" x={x} y={y} textAnchor={textAnchor} transform={transform}>{label}</text>;
    }
    const [, before, superscript, after] = superscriptMatch;
    return (
        <text className="axis-label" x={x} y={y} textAnchor={textAnchor} transform={transform}>
            <tspan>{before}</tspan>
            <tspan baselineShift="super" fontSize="70%">{superscript}</tspan>
            <tspan>{after}</tspan>
        </text>
    );
};

// The band of a ribbon as closed SVG subpaths (upper edge left to right, the
// lower edge back), one per run of points with finite x, y and σ inside the x
// range; `sx`/`sy` map data to the view.
const ribbonPath = (series, sigma, xDomain, sx, sy) => {
    const runs = [];
    let run = null;
    series.x.forEach((x, index) => {
        const y = series.y[index];
        const s = sigma[index];
        if (!Number.isFinite(x) || !Number.isFinite(y) || !Number.isFinite(s) || x < xDomain[0] || x > xDomain[1]) {
            run = null;
            return;
        }
        if (!run) {
            run = [];
            runs.push(run);
        }
        run.push([sx(x), sy(y + s), sy(y - s)]);
    });
    const fmt = (value) => value.toFixed(2);
    return runs.filter((points) => points.length > 1).map((points) => {
        const upper = points.map(([px, top], index) => `${index ? 'L' : 'M'} ${fmt(px)} ${fmt(top)}`).join(' ');
        const lower = [...points].reverse().map(([px, , bottom]) => `L ${fmt(px)} ${fmt(bottom)}`).join(' ');
        return `${upper} ${lower} Z`;
    }).join(' ');
};

const InteractivePlot = ({ file, variant, plotData, refreshKey, attempt = 0, legend = true, actionsTarget, marks = null, ribbon = null, onHoverX = null,
    range = null, onRangeChange = null, rangeStep = null, figureName = null, run = null }) => {
    const wide = variant === 'wide';
    // 'fit' takes its viewBox from the rendered box instead of a fixed aspect,
    // so the drawing fills the card rather than letterboxing inside it. Opt-in:
    // it only suits callers that give the plot a definite height.
    const fit = variant === 'fit';
    const stageRef = useRef(null);
    const [stageSize, setStageSize] = useState(null);
    useEffect(() => {
        if (!fit) return undefined;
        const node = stageRef.current;
        if (!node) return undefined;
        const observer = new ResizeObserver(([entry]) => {
            const { width, height } = entry.contentRect;
            // Round to whole pixels: sub-pixel churn would rebuild the viewBox
            // (and every tick label) on any reflow. The UI scale (2K / 4K root
            // type size) is read with the size: a window resize changes both.
            setStageSize((current) => {
                const next = { width: Math.round(width), height: Math.round(height), scale: uiScale() };
                return current && current.width === next.width && current.height === next.height
                    && current.scale === next.scale
                    ? current
                    : next;
            });
        });
        observer.observe(node);
        return () => observer.disconnect();
    }, [fit]);
    // The fetched curve and the last failure, each with the run it is of (`run`:
    // whose history the chart shows): another run's is never drawn or listed.
    const [fetched, setFetched] = useState(null);
    const [failed, setFailed] = useState(null);
    const plot = fetched?.run === run ? fetched.plot : null;
    const error = failed?.run === run ? failed.message : null;
    // A failed figure save goes to the page's Problems section; outside a page
    // scope it shows under the toolbar (the chart stays), cleared by the next
    // save. Separate from `error`, which replaces an unloaded chart.
    const [saveError, setSaveError] = useState(null);
    const reportIssue = useReportIssue();
    const [hidden, setHidden] = useState(() => new Set());
    const [xDomain, setXDomain] = useState(null);
    const [yDomain, setYDomain] = useState(null);
    const [hover, setHover] = useState(null);
    const [drag, setDrag] = useState(null);
    // Unique clip-path id so a rectangle-zoomed series is clipped to the plot area
    // (and does not draw over the axes) even with several charts on the page.
    const clipId = `plot-clip-${useId().replace(/[^a-zA-Z0-9_-]/g, '')}`;
    const svgRef = useRef(null);
    const loadedPathRef = useRef(file.path);
    const effectivePlot = plotData || plot;
    // A chart that could not load (or reload: an older chart may stay on
    // screen) is listed in the page's Problems section, named by its file.
    useIssue(`plot-load:${clipId}`, error, { source: file?.name || 'Plot' });

    // Follow the shared read, including a retry by the badge or Copilot.
    // An answer for a file or version no longer shown is dropped.
    // `attempt` moves when a failed request is worth another.
    useEffect(() => {
        if (plotData) return undefined;
        return followPlotData(file.path, refreshKey, {
            onData(payload) {
                setFailed(null);
                if (loadedPathRef.current !== file.path) {
                    setHidden(new Set());
                    setXDomain(null);
                    setYDomain(null);
                    setHover(null);
                    setDrag(null);
                    loadedPathRef.current = file.path;
                }
                setFetched((current) => (current?.plot === payload && current.run === run ? current : { run, plot: payload }));
            },
            onFailure(failure) {
                // A body that is not plot data replaces the chart; a failed
                // reload keeps the older chart on screen.
                if (failure.invalidPayload) setFetched(null);
                setFailed({ run, message: failure.message });
            }
        });
    }, [file.path, run, plotData, refreshKey, attempt]);

    // Reset view state (zoom, hover, hidden series) when direct plotData is
    // swapped for a different dataset, honoring per-series defaultHidden flags.
    // Render-time adjustment (not an effect) per the React "adjusting state
    // when a prop changes" pattern.
    const [lastPlotData, setLastPlotData] = useState(null);
    // With an initialYDomain, double-click toggles out to the full data
    // extent (and back); without one it just resets zoom as before.
    const [fullExtent, setFullExtent] = useState(false);
    if (plotData && plotData !== lastPlotData) {
        setLastPlotData(plotData);
        setHidden(new Set((plotData.series || [])
            .filter((entry) => entry.defaultHidden)
            .map((entry) => entry.label)));
        setXDomain(null);
        setYDomain(null);
        setHover(null);
        setDrag(null);
        setFullExtent(false);
    }

    // Measured data first (drawn underneath, first palette color); the
    // calculated curve follows and is drawn on top of the hollow markers.
    // Guide series draw last (on top, dashed) and never consume palette slots.
    const orderedSeries = useMemo(() => {
        const series = effectivePlot?.series || [];
        const guides = series.filter((entry) => entry.role === 'guide');
        const data = series.filter((entry) => entry.role !== 'guide');
        const experimental = data.filter((entry) => isExperimental(entry.label));
        const calculated = data.filter((entry) => !isExperimental(entry.label));
        const paired = experimental.length > 0 && calculated.length > 0;
        const reordered = paired ? [...experimental, ...calculated] : data;
        return [
            ...reordered.map((entry, index) => ({
                ...entry,
                marker: paired && isExperimental(entry.label),
                color: entry.color || palette[index % palette.length]
            })),
            ...guides.map((entry) => ({
                ...entry,
                marker: false,
                guide: true,
                color: entry.color || GUIDE_STROKE
            }))
        ];
    }, [effectivePlot]);

    const visibleSeries = useMemo(() => {
        return orderedSeries.filter((series) => !hidden.has(series.label));
    }, [orderedSeries, hidden]);

    // The ±σ band (the `ribbon` prop) around a visible series, unless its
    // legend entry hid it or its σ does not line up with the series' points.
    const ribbonSeries = useMemo(() => {
        if (!ribbon || !(Array.isArray(ribbon.sigma) || ArrayBuffer.isView(ribbon.sigma))) return null;
        const series = visibleSeries.find((entry) => entry.label === ribbon.series && !entry.guide);
        if (!series || hidden.has(ribbon.label) || ribbon.sigma.length !== series.x.length) return null;
        return { series, sigma: ribbon.sigma, label: ribbon.label };
    }, [ribbon, visibleSeries, hidden]);

    const domains = useMemo(() => {
        const fixedX = finitePair(effectivePlot?.xDomain) ? effectivePlot.xDomain : null;
        const baseX = fixedX || niceDomain(visibleSeries.flatMap((series) => series.x));
        const currentX = xDomain || baseX;
        const allY = visibleSeries.flatMap((series) =>
            series.y.filter((_, index) => series.x[index] >= currentX[0] && series.x[index] <= currentX[1])
        );
        // The band stays inside the y range, never clipped flat.
        if (ribbonSeries) {
            const { series, sigma } = ribbonSeries;
            series.x.forEach((x, index) => {
                const y = series.y[index];
                if (x >= currentX[0] && x <= currentX[1] && Number.isFinite(y) && Number.isFinite(sigma[index])) {
                    allY.push(y + sigma[index], y - sigma[index]);
                }
            });
        }
        let baseY = niceDomain(allY.length ? allY : visibleSeries.flatMap((series) => series.y));
        const yMin = effectivePlot?.yMin;
        if (Number.isFinite(yMin)) baseY = [yMin, Math.max(baseY[1], yMin + 1e-9)];
        // A caller-supplied initial y window (e.g. the Auto StoG low-r zoom)
        // acts as the un-zoomed default; user zooms override it, and
        // double-click toggles the full data extent.
        const initialY = fullExtent ? null : effectivePlot?.initialYDomain;
        return { x: currentX, y: yDomain || initialY || baseY, baseX, baseY };
    }, [visibleSeries, ribbonSeries, xDomain, yDomain, effectivePlot, fullExtent]);

    // New Copilot marks zoom x to them (y follows the visible range); when they
    // are cleared, that zoom goes too, unless the user has zoomed since.
    // Adjusted during render, React's pattern for state that follows a prop.
    const marksKey = Array.isArray(marks) && marks.length ? marks.map((mark) => mark?.x).join(',') : '';
    const [marksSeen, setMarksSeen] = useState({ key: '', zoom: null });
    if (marksKey !== marksSeen.key && (!marksKey || visibleSeries.length)) {
        const zoom = marksKey ? markWindow(marks, domains.baseX) : null;
        if (zoom) {
            setXDomain(zoom);
            setYDomain(null);
        } else if (!marksKey && marksSeen.zoom && xDomain === marksSeen.zoom) {
            setXDomain(null);
            setYDomain(null);
        }
        setMarksSeen({ key: marksKey, zoom });
    }

    // Under 'fit' the box is whatever the card gives, so tick density follows
    // it — roughly one y tick per 70px and one x tick per 95px, clamped to the
    // range the fixed variants use. A short card otherwise crams in six y ticks.
    // The fitted box is in user units: one unit is uiScale() CSS pixels, so
    // margins, tick labels and tick density grow with the rest of the UI on
    // 2K / 4K monitors (one unit is one pixel at the 15px design size).
    const fitted = fit && stageSize?.width && stageSize?.height
        ? { width: stageSize.width / stageSize.scale, height: stageSize.height / stageSize.scale }
        : null;
    const clampTicks = (value, low, high) => Math.max(low, Math.min(high, Math.round(value)));
    const yTicks = niceTicks(
        domains.y,
        fitted ? clampTicks(fitted.height / 70, 3, 8) : wide ? 4 : 6
    );
    // Caller-fixed major ticks hold only while un-zoomed; a zoom hands the
    // axis back to nice ticks.
    const fixedTicks = !xDomain && Array.isArray(effectivePlot?.xTicks)
        ? effectivePlot.xTicks.filter((tick) => Number.isFinite(tick) && tick >= domains.x[0] && tick <= domains.x[1])
        : null;
    const xTicks = fixedTicks?.length
        ? { ticks: fixedTicks, step: fixedTicks.length > 1 ? fixedTicks[1] - fixedTicks[0] : 1 }
        : niceTicks(
            domains.x,
            fitted ? clampTicks(fitted.width / 95, 4, 12) : wide ? 11 : 7
        );
    const minorStep = effectivePlot?.xMinorStep;
    const xMinorTicks = [];
    if (!xDomain && Number.isFinite(minorStep) && minorStep > 0) {
        const span = domains.x[1] - domains.x[0];
        if (span / minorStep <= 400) {
            const first = Math.ceil(domains.x[0] / minorStep - 1e-9);
            const last = Math.floor(domains.x[1] / minorStep + 1e-9);
            for (let k = first; k <= last; k += 1) {
                const tick = k * minorStep;
                if (!xTicks.ticks.some((major) => Math.abs(major - tick) < minorStep * 1e-6)) xMinorTicks.push(tick);
            }
        }
    }
    const yAxisMax = Math.max(...yTicks.ticks.map(Math.abs), 0);
    const xAxisMax = Math.max(...xTicks.ticks.map(Math.abs), 0);

    // The default left margin fits ~3-character y ticks beside the rotated
    // axis label (the historical look). Wider ticks — e.g. counts like 7000 —
    // push the plot area right by one 14.5px tabular digit per extra
    // character, so they never run into the label.
    const widestYTick = Math.max(
        ...yTicks.ticks.map((tick) => formatTick(tick, yTicks.step, yAxisMax).length),
        1
    );
    // 8.7px per extra 14.5px tabular digit, plus a fixed 6px of breathing
    // room once padding engages (the default margin fits 3 characters with
    // no slack left over).
    const leftPad = widestYTick > 3 ? (widestYTick - 3) * 8.7 + 6 : 0;

    // 8:5 (golden-ish) for grid cards, a slim strip for the wide variant, the
    // measured box for 'fit'. Under 'fit' one user unit is one CSS pixel at
    // the 15px design size (uiScale() pixels above it), so the margins below
    // keep the size they have relative to the UI; before the first
    // measurement it falls back to the 8:5 box.
    const view = fitted
        ? {
            width: fitted.width,
            height: fitted.height,
            left: 60 + leftPad,
            right: 18,
            top: 16,
            bottom: 58
        }
        : wide
            ? { width: 1440, height: 320, left: 64 + leftPad, right: 20, top: 18, bottom: 58 }
            : { width: 720, height: 450, left: 60 + leftPad, right: 18, top: 16, bottom: 58 };
    const plotWidth = view.width - view.left - view.right;
    const plotHeight = view.height - view.top - view.bottom;

    const xScale = (x) => view.left + ((x - domains.x[0]) / (domains.x[1] - domains.x[0] || 1)) * plotWidth;
    const yScale = (y) => view.top + plotHeight - ((y - domains.y[0]) / (domains.y[1] - domains.y[0] || 1)) * plotHeight;
    const xInvert = (px) => domains.x[0] + ((px - view.left) / plotWidth) * (domains.x[1] - domains.x[0]);
    const yInvert = (py) => domains.y[0] + ((view.top + plotHeight - py) / plotHeight) * (domains.y[1] - domains.y[0]);

    // Geometry is memoized so hover re-renders skip rebuilding the (large)
    // marker paths; only domain or series changes recompute them.
    const seriesShapes = useMemo(() => {
        const sx = (x) => view.left + ((x - domains.x[0]) / (domains.x[1] - domains.x[0] || 1)) * plotWidth;
        const sy = (y) => view.top + plotHeight - ((y - domains.y[0]) / (domains.y[1] - domains.y[0] || 1)) * plotHeight;
        const fmt = (value) => value.toFixed(2);
        return visibleSeries.map((series) => {
            const extra = {
                width: Number.isFinite(series.width) ? series.width : undefined,
                step: series.curve === 'step'
            };
            if (series.curve === 'step') {
                // Flat across each bin, vertical at the shared edges; a gap
                // (non-finite y) or a missing bin breaks the outline.
                const half = stepHalfWidth(series);
                const runs = [];
                let run = null;
                series.x.forEach((x, index) => {
                    const y = series.y[index];
                    if (!Number.isFinite(x) || !Number.isFinite(y)
                        || x + half < domains.x[0] || x - half > domains.x[1]) {
                        run = null;
                        return;
                    }
                    const left = x - half;
                    if (!run || Math.abs(left - run.right) > half * 1e-6) {
                        run = { right: x + half, points: [] };
                        runs.push(run);
                    }
                    run.points.push([sx(left), sx(x + half), sy(y)]);
                    run.right = x + half;
                });
                const d = runs.map(({ points }) => points.map(([px0, px1, py], index) => (
                    `${index ? 'L' : 'M'} ${fmt(px0)} ${fmt(py)} L ${fmt(px1)} ${fmt(py)}`
                )).join(' ')).join(' ');
                const base = sy(0);
                const area = series.fill
                    ? runs.map(({ points }) => {
                        const first = points[0];
                        const last = points[points.length - 1];
                        const top = points.map(([px0, px1, py]) => `L ${fmt(px0)} ${fmt(py)} L ${fmt(px1)} ${fmt(py)}`).join(' ');
                        return `M ${fmt(first[0])} ${fmt(base)} ${top} L ${fmt(last[1])} ${fmt(base)} Z`;
                    }).join(' ')
                    : null;
                return { label: series.label, color: series.color, marker: false, guide: Boolean(series.guide), d, area, ...extra };
            }
            const points = [];
            series.x.forEach((x, index) => {
                if (x < domains.x[0] || x > domains.x[1]) return;
                const y = series.y[index];
                if (!Number.isFinite(x) || !Number.isFinite(y)) return;
                points.push([sx(x), sy(y)]);
            });
            if (series.marker) {
                const r = MARKER_RADIUS;
                const commands = points.map(([cx, cy]) =>
                    `M ${(cx - r).toFixed(2)} ${cy.toFixed(2)} a ${r} ${r} 0 1 0 ${r * 2} 0 a ${r} ${r} 0 1 0 ${-r * 2} 0`
                );
                return { label: series.label, color: series.color, marker: true, guide: false, d: commands.join(' ') };
            }
            const d = points.map(([px, py], index) => `${index ? 'L' : 'M'} ${px.toFixed(2)} ${py.toFixed(2)}`).join(' ');
            const base = sy(0);
            const area = series.fill && points.length
                ? `M ${fmt(points[0][0])} ${fmt(base)} ${points.map(([px, py]) => `L ${fmt(px)} ${fmt(py)}`).join(' ')} L ${fmt(points[points.length - 1][0])} ${fmt(base)} Z`
                : null;
            return { label: series.label, color: series.color, marker: false, guide: Boolean(series.guide), d, area, ...extra };
        });
    }, [visibleSeries, domains, view.left, view.top, plotWidth, plotHeight]);

    const ribbonShape = useMemo(() => {
        if (!ribbonSeries) return null;
        const sx = (x) => view.left + ((x - domains.x[0]) / (domains.x[1] - domains.x[0] || 1)) * plotWidth;
        const sy = (y) => view.top + plotHeight - ((y - domains.y[0]) / (domains.y[1] - domains.y[0] || 1)) * plotHeight;
        const d = ribbonPath(ribbonSeries.series, ribbonSeries.sigma, domains.x, sx, sy);
        return d ? { d, color: ribbonSeries.series.color } : null;
    }, [ribbonSeries, domains, view.left, view.top, plotWidth, plotHeight]);

    const pointerToView = (event) => {
        const svg = svgRef.current;
        if (!svg) return { x: view.left, y: view.top };
        const transform = svg.getScreenCTM();
        if (!transform) return { x: view.left, y: view.top };
        const point = new DOMPoint(event.clientX, event.clientY).matrixTransform(transform.inverse());
        return { x: point.x, y: point.y };
    };
    const pointerToViewX = (event) => pointerToView(event).x;

    const clampPlotX = (x) => Math.max(view.left, Math.min(view.width - view.right, x));
    const clampPlotY = (y) => Math.max(view.top, Math.min(view.height - view.bottom, y));

    const nearestHover = (event, { unpinX = null } = {}) => {
        const hoverSeries = visibleSeries.filter((series) => !series.guide);
        if (!effectivePlot || !hoverSeries.length) return;
        const x = pointerToViewX(event);
        if (x < view.left || x > view.width - view.right) {
            setHover(null);
            return;
        }
        const dataX = xInvert(x);
        // Only drawable (finite x AND y) points can be snapped to: a masked
        // region arrives as null/NaN gaps, which must not win the search.
        const values = hoverSeries.map((series) => {
            const best = nearestFiniteIndex(series.x, series.y, dataX);
            if (best < 0) return null;
            const sigma = ribbonSeries && ribbonSeries.series.label === series.label ? ribbonSeries.sigma[best] : null;
            return {
                label: series.label,
                color: series.color,
                // A step series' bin, shaded under the readout (onHoverX).
                bin: series.curve === 'step'
                    ? (series.binWidth ?? Math.abs((series.x[1] ?? series.x[0] + 1) - series.x[0]))
                    : null,
                x: series.x[best],
                y: series.y[best],
                sigma: Number.isFinite(sigma) ? sigma : null,
                cx: xScale(series.x[best]),
                cy: yScale(series.y[best])
            };
        }).filter(Boolean);
        if (!values.length) {
            setHover(null);
            return;
        }
        // A tap on the pinned point clears it (onHoverX).
        if (unpinX !== null && values[0].x === unpinX) {
            setHover(null);
            return;
        }
        setHover({ x: values[0].x, px: xScale(values[0].x), values, touch: event.pointerType === 'touch' });
    };

    // --- The x range (onRangeChange): drag to set, edges and band drag. ----
    const rangeMode = typeof onRangeChange === 'function';
    const rangeDragRef = useRef(null);
    const [rangeCursor, setRangeCursor] = useState(null);
    const [knobHeld, setKnobHeld] = useState(false);
    const rangeUnit = rangeStep > 0 ? rangeStep : (domains.baseX[1] - domains.baseX[0]) / 1000;
    const clampRangeX = (value) => Math.min(domains.baseX[1], Math.max(domains.baseX[0], value));
    const snapRange = (value, round = Math.round) => clampRangeX(round(value / rangeUnit) * rangeUnit);
    // Which part of the band a pointer at view x is on: an edge (a finger
    // gets a wider grip), the band itself, or neither.
    const rangeZone = (px, pointerType) => {
        if (!range) return null;
        const slop = pointerType === 'touch' ? 22 : 8;
        const toLo = Math.abs(px - xScale(range[0]));
        const toHi = Math.abs(px - xScale(range[1]));
        if (toLo <= slop || toHi <= slop) return toLo <= toHi ? 'lo' : 'hi';
        return px > xScale(range[0]) && px < xScale(range[1]) ? 'move' : null;
    };
    const ZONE_CURSORS = { lo: 'ew-resize', hi: 'ew-resize', move: 'grab' };
    const startRange = (event) => {
        const pinnedX = onHoverX && hover?.touch ? hover.x : null;
        setHover(null);
        const { x } = pointerToView(event);
        if (x < view.left || x > view.width - view.right) return;
        try {
            event.currentTarget.setPointerCapture(event.pointerId);
        } catch {
            // Pointer capture is best-effort.
        }
        const zone = rangeZone(x, event.pointerType) ?? 'new';
        rangeDragRef.current = {
            zone, anchor: xInvert(x), start: range, clientX: event.clientX, moved: false, pinnedX,
            touch: event.pointerType === 'touch'
        };
        if (zone === 'move') setRangeCursor('grabbing');
    };
    const moveRange = (event) => {
        const current = rangeDragRef.current;
        const { x } = pointerToView(event);
        if (!current) {
            if (event.pointerType !== 'touch') {
                nearestHover(event);
                setRangeCursor(ZONE_CURSORS[rangeZone(x, event.pointerType)] ?? null);
            }
            return;
        }
        // A finger's new range waits for a swipe (a tap previews a bin); a
        // grabbed edge or band follows at once.
        const still = current.touch && current.zone === 'new' ? TOUCH_SWIPE_PX : 3;
        if (!current.moved && Math.abs(event.clientX - current.clientX) <= still) return;
        current.moved = true;
        const at = clampRangeX(xInvert(clampPlotX(x)));
        const [lo0, hi0] = current.start ?? [current.anchor, current.anchor];
        let next;
        if (current.zone === 'new') {
            const lo = snapRange(Math.min(current.anchor, at));
            next = [lo, Math.max(snapRange(Math.max(current.anchor, at)), lo + rangeUnit)];
        } else if (current.zone === 'lo') {
            next = [Math.min(snapRange(at), hi0 - rangeUnit), hi0];
        } else if (current.zone === 'hi') {
            next = [lo0, Math.max(snapRange(at), lo0 + rangeUnit)];
        } else {
            const width = hi0 - lo0;
            const lo = Math.min(Math.max(lo0 + Math.round((at - current.anchor) / rangeUnit) * rangeUnit,
                domains.baseX[0]), domains.baseX[1] - width);
            next = [lo, lo + width];
        }
        if (!range || next[0] !== range[0] || next[1] !== range[1]) onRangeChange(next);
    };
    const finishRange = (event) => {
        const current = rangeDragRef.current;
        rangeDragRef.current = null;
        try {
            event.currentTarget.releasePointerCapture?.(event.pointerId);
        } catch {
            // No capture was held for this pointer.
        }
        if (!current) return;
        setRangeCursor(current.zone === 'move' ? 'grab' : null);
        // A tap (no drag) on touch shows, or clears, the readout.
        if (!current.moved && current.touch) nearestHover(event, { unpinX: current.pinnedX ?? null });
    };

    // --- The range knob: a grip under the band that moves the whole window.
    // The same drag as the band's ('move' in moveRange), from a target a
    // thumb can hold; shown on touch and narrow screens (InteractivePlot.css).
    const moveRangeBy = (bins) => {
        if (!range) return;
        const width = range[1] - range[0];
        const lo = Math.min(Math.max(range[0] + bins * rangeUnit, domains.baseX[0]), domains.baseX[1] - width);
        if (lo !== range[0]) onRangeChange([lo, lo + width]);
    };
    // Under the band's centre, on the x axis; none while a zoom has it off the plot.
    const rangeKnobCentre = rangeMode && range ? xScale((range[0] + range[1]) / 2) : null;
    const rangeKnobX = rangeKnobCentre !== null && rangeKnobCentre >= view.left && rangeKnobCentre <= view.width - view.right
        ? rangeKnobCentre
        : null;
    const startKnob = (event) => {
        if (!range || (event.pointerType === 'mouse' && event.button !== 0)) return;
        event.preventDefault();
        setHover(null);
        try {
            event.currentTarget.setPointerCapture(event.pointerId);
        } catch {
            // Pointer capture is best-effort.
        }
        rangeDragRef.current = {
            zone: 'move', knob: true, anchor: xInvert(pointerToView(event).x), start: range,
            clientX: event.clientX, moved: false, pinnedX: null, touch: event.pointerType === 'touch'
        };
        setKnobHeld(true);
    };
    const moveKnob = (event) => {
        if (rangeDragRef.current?.knob) moveRange(event);
    };
    const finishKnob = (event) => {
        if (!rangeDragRef.current?.knob) return;
        rangeDragRef.current = null;
        setKnobHeld(false);
        try {
            event.currentTarget.releasePointerCapture?.(event.pointerId);
        } catch {
            // No capture was held for this pointer.
        }
    };
    const keyKnob = (event) => {
        const bins = { ArrowLeft: -1, ArrowDown: -1, ArrowRight: 1, ArrowUp: 1, Home: -Infinity, End: Infinity }[event.key];
        if (bins === undefined) return;
        event.preventDefault();
        moveRangeBy(event.shiftKey && Number.isFinite(bins) ? bins * 5 : bins);
    };

    const startDrag = (event) => {
        if (rangeMode) {
            startRange(event);
            return;
        }
        // Any press clears the readout; on touch, that is how a tap's goes.
        const pinnedX = onHoverX && hover?.touch ? hover.x : null;
        setHover(null);
        const { x, y } = pointerToView(event);
        if (x < view.left || x > view.width - view.right) return;
        try {
            event.currentTarget.setPointerCapture(event.pointerId);
        } catch {
            // Pointer capture is best-effort; drag still works without it.
        }
        // A finger selects an x range, previewed as a band the plot's height.
        const touch = event.pointerType === 'touch';
        const y0 = touch ? view.top : clampPlotY(y);
        const y1 = touch ? view.top + plotHeight : y0;
        setDrag({ x0: clampPlotX(x), y0, x1: clampPlotX(x), y1, touch, clientX: event.clientX, pinnedX });
    };

    const moveDrag = (event) => {
        if (rangeMode) {
            moveRange(event);
            return;
        }
        if (!drag) {
            // Touch has no hover: a tap shows the readout (finishDrag).
            if (event.pointerType !== 'touch') nearestHover(event);
            return;
        }
        const { x, y } = pointerToView(event);
        setDrag((current) => current && ({ ...current, x1: clampPlotX(x), y1: current.touch ? current.y1 : clampPlotY(y) }));
    };

    const finishDrag = (event) => {
        if (rangeMode) {
            finishRange(event);
            return;
        }
        if (!drag) return;
        const { x, y } = pointerToView(event);
        const xLo = Math.min(drag.x0, clampPlotX(x));
        const xHi = Math.max(drag.x0, clampPlotX(x));
        const yLo = Math.min(drag.y0, clampPlotY(y));
        const yHi = Math.max(drag.y0, clampPlotY(y));
        setDrag(null);
        if (drag.touch) {
            // A finger zooms x only, and y re-fits to the new range; a tap
            // shows the readout, which stays until the next press.
            if (Math.abs(event.clientX - drag.clientX) <= TOUCH_SWIPE_PX) nearestHover(event, { unpinX: drag.pinnedX ?? null });
            else if (xHi - xLo > 8) setXDomain([xInvert(xLo), xInvert(xHi)]);
        } else {
            // Zoom whichever dimension(s) the drag actually spans (> 8px): a real box
            // zooms both axes to it, a thin horizontal/vertical drag zooms just that
            // axis. Screen y grows downward, so the top pixel is the higher value.
            const zoomX = xHi - xLo > 8;
            const zoomY = yHi - yLo > 8;
            if (zoomX) setXDomain([xInvert(xLo), xInvert(xHi)]);
            if (zoomY) setYDomain([yInvert(yHi), yInvert(yLo)]);
        }
        try {
            event.currentTarget.releasePointerCapture?.(event.pointerId);
        } catch {
            // No capture was held for this pointer.
        }
    };

    // A finger leaves as it lifts, which would take a tap's readout at once.
    const leavePlot = (event) => {
        if (event.pointerType !== 'touch') setHover(null);
        if (!rangeDragRef.current) setRangeCursor(null);
    };

    const zoom = (event) => {
        if (!event.ctrlKey && !event.metaKey) return;
        // Not the browser's page zoom (ctrl + wheel, a pinch) over a chart.
        event.preventDefault();
        const fraction = (clampPlotX(pointerToViewX(event)) - view.left) / plotWidth;
        const factor = wheelZoomFactor(event);
        const [lo, hi] = domains.baseX;
        // From the latest range, not this render's: a pinch's events can
        // arrive faster than the chart re-renders, and each must compose.
        // The value under the pointer stays under it, so many small steps
        // zoom without panning.
        setXDomain((current) => {
            const [x0, x1] = current || domains.baseX;
            const anchor = x0 + fraction * (x1 - x0);
            const span = (x1 - x0) * factor;
            const next = [Math.max(lo, anchor - fraction * span), Math.min(hi, anchor + (1 - fraction) * span)];
            return next[1] - next[0] > 1e-9 ? next : current;
        });
    };

    // React registers wheel listeners as passive, where preventDefault is
    // ignored (and logged), so the zoom listens natively. The svg mounts with
    // the plot; the listener calls the latest zoom through a ref.
    const zoomRef = useRef(zoom);
    useEffect(() => {
        zoomRef.current = zoom;
    });
    const hasPlot = Boolean(effectivePlot);

    // onHoverX hears the readout's point, once per change.
    const onHoverXRef = useRef(onHoverX);
    useEffect(() => {
        onHoverXRef.current = onHoverX;
    });
    const hoverX = hover ? hover.x : null;
    useEffect(() => {
        onHoverXRef.current?.(hoverX);
    }, [hoverX]);
    useEffect(() => () => onHoverXRef.current?.(null), []);
    // A pinned (tapped) readout goes with a tap anywhere off the chart.
    const pinned = Boolean(onHoverX && hover?.touch);
    useEffect(() => {
        if (!pinned) return undefined;
        const clear = (event) => {
            if (!svgRef.current?.contains(event.target)) setHover(null);
        };
        document.addEventListener('pointerdown', clear, true);
        return () => document.removeEventListener('pointerdown', clear, true);
    }, [pinned]);
    useEffect(() => {
        const svg = svgRef.current;
        if (!svg) return undefined;
        const onWheel = (event) => zoomRef.current(event);
        svg.addEventListener('wheel', onWheel, { passive: false });
        return () => svg.removeEventListener('wheel', onWheel);
    }, [hasPlot]);

    const saveFigure = async (format) => {
        if (!svgRef.current) return;
        setSaveError(null);
        try {
            await saveSvgFigure(svgRef.current, effectivePlot?.title || file.name, format);
        } catch (failure) {
            // In a page, SaveMenu lists it in the Problems section.
            if (reportIssue) throw failure;
            setSaveError(failure?.message || 'Could not save the figure');
        }
    };

    if (error && !effectivePlot) return <div className="ui-loading ui-loading--error">{error}</div>;
    if (!effectivePlot) return <div className="ui-loading">Loading plot…</div>;

    // Keep the tooltip on the emptier side of the crosshair.
    const hoverOnLeftHalf = hover && hover.px < view.width / 2;

    const actions = (
        <div className="plot-actions">
            {(xDomain || yDomain || fullExtent) && (
                <Pill
                    tint
                    onClick={() => { setXDomain(null); setYDomain(null); setFullExtent(false); }}
                >
                    Reset zoom
                </Pill>
            )}
            <SaveMenu onSave={saveFigure} options={CHART_SAVE_OPTIONS} label="Save" name={effectivePlot?.title || file.name} align="right" issueKey={clipId} />
        </div>
    );
    const actionsElsewhere = actionsTarget !== undefined;

    return (
        <div
            className={`interactive-plot${wide ? ' interactive-plot--wide' : ''}${fit ? ' interactive-plot--fit' : ''}`}
            data-figure-run={figureRun(file) || undefined}
            data-figure-name={figureName ?? (file.name?.endsWith('.csv') ? chartFilename(file, effectivePlot.title) : undefined)}
        >
            {actionsElsewhere && actionsTarget && createPortal(actions, actionsTarget)}
            {(legend || !actionsElsewhere) && (
                <div className="plot-toolbar">
                    <div className="plot-legend">
                        {legend && orderedSeries.filter((series) => series.legend !== false).map((series) => (
                            <button
                                key={series.label}
                                type="button"
                                className={hidden.has(series.label) ? 'muted' : ''}
                                aria-pressed={!hidden.has(series.label)}
                                onClick={() => {
                                    setHidden((current) => {
                                        const next = new Set(current);
                                        if (next.has(series.label)) next.delete(series.label);
                                        else next.add(series.label);
                                        return next;
                                    });
                                }}
                            >
                                <span
                                    className={series.marker ? 'swatch-hollow' : series.guide ? 'swatch-guide' : ''}
                                    style={series.marker
                                        ? { borderColor: series.color }
                                        : series.guide
                                            ? { borderColor: series.color }
                                            : { background: series.color }}
                                />
                                {series.label}
                            </button>
                        ))}
                        {legend && ribbon && orderedSeries.some((series) => series.label === ribbon.series) && (
                            <button
                                type="button"
                                // Without a band on the plot (its curve is hidden) the
                                // entry is muted, and a click has nothing to toggle.
                                className={ribbonShape ? '' : 'muted'}
                                aria-pressed={Boolean(ribbonShape)}
                                disabled={!ribbonShape && !hidden.has(ribbon.label)}
                                onClick={() => {
                                    setHidden((current) => {
                                        const next = new Set(current);
                                        if (next.has(ribbon.label)) next.delete(ribbon.label);
                                        else next.add(ribbon.label);
                                        return next;
                                    });
                                }}
                            >
                                <span
                                    className="swatch-band"
                                    style={{ background: orderedSeries.find((series) => series.label === ribbon.series).color }}
                                />
                                {ribbon.label}
                            </button>
                        )}
                    </div>
                    {!actionsElsewhere && actions}
                </div>
            )}
            {saveError && (
                <Banner tone="danger" sm role="alert" className="plot-save-error" onDismiss={() => setSaveError(null)}>
                    {saveError}
                </Banner>
            )}
            <div className="plot-stage" ref={stageRef}>
                <svg
                    ref={svgRef}
                    viewBox={`0 0 ${view.width} ${view.height}`}
                    role="img"
                    aria-label={effectivePlot.title}
                    onPointerDown={startDrag}
                    onPointerMove={moveDrag}
                    onPointerUp={finishDrag}
                    onPointerCancel={() => { setDrag(null); rangeDragRef.current = null; }}
                    onPointerLeave={leavePlot}
                    style={rangeCursor ? { cursor: rangeCursor } : undefined}
                    onDoubleClick={() => {
                        // A double-click clears a picked range first.
                        if (rangeMode && range) {
                            onRangeChange(null);
                            return;
                        }
                        const atDefault = !xDomain && !yDomain;
                        setXDomain(null);
                        setYDomain(null);
                        // Its crosshair was placed in the old range.
                        setHover(null);
                        if (effectivePlot?.initialYDomain) {
                            setFullExtent(atDefault ? !fullExtent : false);
                        }
                    }}
                >
                    <defs>
                        <clipPath id={clipId}>
                            <rect x={view.left} y={view.top} width={plotWidth} height={plotHeight} />
                        </clipPath>
                    </defs>
                    <rect className="plot-bg" x={view.left} y={view.top} width={plotWidth} height={plotHeight} />
                    {effectivePlot.xGrid && xTicks.ticks.map((tick) => (
                        <line key={`xg-${tick}`} className="plot-grid-line" x1={xScale(tick)} x2={xScale(tick)} y1={view.top} y2={view.top + plotHeight} />
                    ))}
                    {yTicks.ticks.map((tick) => (
                        <g key={`y-${tick}`}>
                            <line className="plot-grid-line" x1={view.left} x2={view.width - view.right} y1={yScale(tick)} y2={yScale(tick)} />
                            <text className="plot-tick" x={view.left - 10} y={yScale(tick) + 4.5} textAnchor="end">
                                {formatTick(tick, yTicks.step, yAxisMax)}
                            </text>
                        </g>
                    ))}
                    {xTicks.ticks.map((tick) => (
                        <g key={`x-${tick}`}>
                            <line
                                className="plot-tick-mark"
                                x1={xScale(tick)}
                                x2={xScale(tick)}
                                y1={view.top + plotHeight}
                                y2={view.top + plotHeight + 5}
                            />
                            <text className="plot-tick" x={xScale(tick)} y={view.height - 36} textAnchor="middle">
                                {formatTick(tick, xTicks.step, xAxisMax)}
                            </text>
                        </g>
                    ))}
                    {xMinorTicks.map((tick) => (
                        <line
                            key={`xm-${tick}`}
                            className="plot-tick-mark plot-tick-mark--minor"
                            x1={xScale(tick)}
                            x2={xScale(tick)}
                            y1={view.top + plotHeight}
                            y2={view.top + plotHeight + 5}
                        />
                    ))}
                    <g clipPath={`url(#${clipId})`}>
                        {ribbonShape && (
                            <path className="series-ribbon" d={ribbonShape.d} fill={ribbonShape.color} aria-label={ribbon.label} />
                        )}
                        {seriesShapes.filter((series) => series.area).map((series) => (
                            <path key={`area-${series.label}`} className="series-area" d={series.area} fill={series.color} />
                        ))}
                        {seriesShapes.map((series) => (
                            <path
                                key={series.label}
                                className={series.marker
                                    ? 'series-markers'
                                    : `${series.guide ? 'series-path series-path--guide' : 'series-path'}${series.step ? ' series-path--step' : ''}`}
                                d={series.d}
                                stroke={series.color}
                                style={series.width !== undefined ? { strokeWidth: series.width } : undefined}
                            />
                        ))}
                    </g>
                    {Array.isArray(marks) && marks.length > 0 && (
                        <g className="plot-copilot-marks" clipPath={`url(#${clipId})`} aria-label="Marked by the AI Copilot">
                            {marks
                                .filter((mark) => Number.isFinite(mark?.x) && mark.x >= domains.x[0] && mark.x <= domains.x[1])
                                .map((mark, index) => {
                                    const px = xScale(mark.x);
                                    // Labels alternate between two rows so close marks stay legible,
                                    // and sit left of a mark in the right half of the plot.
                                    const row = index % 2;
                                    const right = px > view.left + plotWidth * 0.6;
                                    return (
                                        <g key={`${mark.x}-${index}`} className="plot-copilot-mark">
                                            <line x1={px} x2={px} y1={view.top + 12} y2={view.top + plotHeight} />
                                            <path d={`M${px - 5},${view.top + 2} L${px + 5},${view.top + 2} L${px},${view.top + 10} Z`} />
                                            {mark.label && (
                                                <text
                                                    x={right ? px - 7 : px + 7}
                                                    y={view.top + 22 + row * 17}
                                                    textAnchor={right ? 'end' : 'start'}
                                                >
                                                    {mark.label}
                                                </text>
                                            )}
                                        </g>
                                    );
                                })}
                        </g>
                    )}
                    <rect className="plot-frame" x={view.left} y={view.top} width={plotWidth} height={plotHeight} />
                    <AxisLabel label={effectivePlot.xLabel} x={view.left + plotWidth / 2} y={view.height - 10} />
                    <AxisLabel label={effectivePlot.yLabel} x={18} y={view.top + plotHeight / 2} rotate />
                    {rangeMode && range && (
                        <g className="plot-range" clipPath={`url(#${clipId})`} data-export="omit" aria-label="Picked range">
                            <rect
                                className="plot-range__band"
                                x={xScale(range[0])}
                                y={view.top}
                                width={Math.max(0, xScale(range[1]) - xScale(range[0]))}
                                height={plotHeight}
                            />
                            {range.map((edge) => (
                                <g key={edge} className="plot-range__edge">
                                    <line x1={xScale(edge)} x2={xScale(edge)} y1={view.top} y2={view.top + plotHeight} />
                                    <rect x={xScale(edge) - 3} y={view.top + plotHeight / 2 - 12} width="6" height="24" rx="3" />
                                </g>
                            ))}
                        </g>
                    )}
                    {hover && (
                        <g clipPath={`url(#${clipId})`} data-export="omit">
                            {onHoverX && hover.values[0].bin > 0 && (
                                <rect
                                    className="hover-bin"
                                    x={Math.min(xScale(hover.x - hover.values[0].bin / 2), xScale(hover.x + hover.values[0].bin / 2))}
                                    y={view.top}
                                    width={Math.abs(xScale(hover.x + hover.values[0].bin / 2) - xScale(hover.x - hover.values[0].bin / 2))}
                                    height={plotHeight}
                                />
                            )}
                            <line className="hover-line" x1={hover.px} x2={hover.px} y1={view.top} y2={view.top + plotHeight} />
                            {hover.values.map((value) => (
                                <circle key={value.label} className="hover-dot" cx={value.cx} cy={value.cy} r="3.6" fill={value.color} />
                            ))}
                        </g>
                    )}
                    {drag && (
                        <rect
                            className="zoom-selection"
                            x={Math.min(drag.x0, drag.x1)}
                            y={Math.min(drag.y0, drag.y1)}
                            width={Math.abs(drag.x1 - drag.x0)}
                            height={Math.abs(drag.y1 - drag.y0)}
                        />
                    )}
                </svg>
                {rangeKnobX !== null && (
                    <div
                        className={knobHeld ? 'plot-range-knob plot-range-knob--held' : 'plot-range-knob'}
                        role="slider"
                        tabIndex={0}
                        aria-label="Move the picked range"
                        aria-orientation="horizontal"
                        aria-valuemin={domains.baseX[0]}
                        aria-valuemax={domains.baseX[1] - (range[1] - range[0])}
                        aria-valuenow={range[0]}
                        aria-valuetext={`${Number(range[0].toFixed(6))} to ${Number(range[1].toFixed(6))}`}
                        title="Drag to move the range"
                        style={{
                            left: `${(rangeKnobX / view.width) * 100}%`,
                            top: `${((view.top + plotHeight) / view.height) * 100}%`
                        }}
                        onPointerDown={startKnob}
                        onPointerMove={moveKnob}
                        onPointerUp={finishKnob}
                        onPointerCancel={finishKnob}
                        onKeyDown={keyKnob}
                    >
                        <span aria-hidden="true" />
                    </div>
                )}
                {hover && (
                    <div
                        className="plot-tooltip"
                        style={hoverOnLeftHalf
                            ? { left: `calc(${(hover.px / view.width) * 100}% + 14px)` }
                            : { right: `calc(${100 - (hover.px / view.width) * 100}% + 14px)` }}
                    >
                        <strong>{labelToText(effectivePlot.xLabel)}: {formatNumber(hover.x)}</strong>
                        {hover.values.map((value) => (
                            <span key={value.label}>
                                <i style={{ background: value.color }} />
                                {value.label}
                                <em>{formatNumber(value.y)}{value.sigma !== null && value.sigma !== undefined ? ` ± ${formatNumber(value.sigma)}` : ''}</em>
                            </span>
                        ))}
                    </div>
                )}
            </div>
        </div>
    );
};

export default InteractivePlot;
