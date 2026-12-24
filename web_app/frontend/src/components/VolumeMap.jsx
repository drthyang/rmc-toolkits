// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// Volume Fit's map: one slice as parallelograms, one per voxel, with the HKL
// grid and the marks over it. volumeMap.js says which voxel each pixel of the
// canvas shows; the pointer looks its voxel up in the very numbers the canvas
// was painted from.

import React, { useEffect, useLayoutEffect, useMemo, useRef, useState } from 'react';
import { formatIndex } from '../volumeNumbers';
import { marksBetween, markStep, paintSlice, pixelMap, pointAt, sliceColours, sliceGeometry } from '../volumeMap';
import './VolumeMap.css';

// Room for the marks and the names of the axes, in root type sizes.
const ROOM = { left: 4.2, right: 1.2, top: 0.8, bottom: 3.4 };
// Lines of the HKL grid closer than this many pixels are thinned out.
const CLOSEST_LINES = 7;
const MARK_ROOM = 44;

/** The size of an element, and the pixels of the screen per CSS pixel. */
const useBox = (ref) => {
    const [box, setBox] = useState(null);
    useLayoutEffect(() => {
        const element = ref.current;
        const measure = () => {
            const { clientWidth: width, clientHeight: height } = element;
            const rem = parseFloat(getComputedStyle(document.documentElement).fontSize) || 16;
            const dpr = window.devicePixelRatio || 1;
            setBox((old) => (old && old.width === width && old.height === height && old.rem === rem && old.dpr === dpr
                ? old : { width, height, rem, dpr }));
        };
        measure();
        if (typeof ResizeObserver === 'undefined') return undefined;
        const observer = new ResizeObserver(measure);
        observer.observe(element);
        return () => observer.disconnect();
    }, [ref]);
    return box;
};

export default function VolumeMap({ slice, cell, view, scales, showGrid, point, onPoint, label }) {
    const stageRef = useRef(null);
    const canvasRef = useRef(null);
    const box = useBox(stageRef);
    // The shape of the picture: the same for every slice of a plane.
    const { plane } = slice;
    // eslint-disable-next-line react-hooks/exhaustive-deps
    const geometry = useMemo(() => sliceGeometry(slice, cell), [plane, cell]);

    const picture = useMemo(() => {
        if (!box?.width || !box.height) return null;
        const room = Object.fromEntries(Object.entries(ROOM).map(([side, size]) => [side, size * box.rem]));
        const scale = Math.max(1 / geometry.width, Math.min(
            (box.width - room.left - room.right) / geometry.width,
            (box.height - room.top - room.bottom) / geometry.height
        ));
        // Whole pixels of the screen, so that none is mixed from two voxels.
        const width = Math.max(1, Math.round(geometry.width * scale * box.dpr));
        const height = Math.max(1, Math.round((width * geometry.height) / geometry.width));
        const snap = (value) => Math.round(value * box.dpr) / box.dpr;
        return {
            width,
            height,
            left: snap(room.left + Math.max(0, box.width - room.left - room.right - width / box.dpr) / 2),
            top: snap(room.top),
            map: pixelMap(geometry, width, height)
        };
    }, [geometry, box]);

    const colours = useMemo(() => sliceColours(slice, view, scales), [slice, view, scales]);

    useLayoutEffect(() => {
        const context = picture && canvasRef.current?.getContext('2d');
        if (!context) return;
        context.putImageData(new ImageData(paintSlice(picture.map, colours), picture.width, picture.height), 0, 0);
    }, [picture, colours]);

    // The voxel under the pointer goes with the shape of the plane.
    useEffect(() => () => onPoint(null), [geometry, onPoint]);

    const handlePointer = (event) => {
        const area = canvasRef.current.getBoundingClientRect();
        const column = Math.floor(((event.clientX - area.left) / area.width) * picture.width);
        const row = Math.floor(((event.clientY - area.top) / area.height) * picture.height);
        const inside = column >= 0 && row >= 0 && column < picture.width && row < picture.height;
        const shown = inside ? picture.map[column + picture.width * row] : -1;
        onPoint(shown < 0 ? null : shown % slice.leftOut.length);
    };

    return (
        <div className="volume-stage ui-stage" ref={stageRef}>
            {picture && (
                <>
                    <canvas
                        ref={canvasRef}
                        className="volume-canvas"
                        width={picture.width}
                        height={picture.height}
                        style={{ left: picture.left, top: picture.top, width: picture.width / box.dpr, height: picture.height / box.dpr }}
                        role="img"
                        aria-label={label}
                        onPointerMove={handlePointer}
                        onPointerDown={handlePointer}
                        onPointerLeave={(event) => { if (event.pointerType !== 'touch') onPoint(null); }}
                    />
                    <Marks geometry={geometry} picture={picture} box={box} view={view} showGrid={showGrid} point={point} />
                </>
            )}
        </div>
    );
}

function Marks({ geometry, picture, box, view, showGrid, point }) {
    const { x, y, cos, sin } = geometry;
    const width = picture.width / box.dpr;
    const at = (across, up) => {
        const [px, py] = pointAt(geometry, width, [across, up]);
        return [picture.left + px, picture.top + py];
    };
    const path = (...points) => points.map(([px, py], i) => `${i ? 'L' : 'M'}${px.toFixed(2)} ${py.toFixed(2)}`).join('');
    const corners = [at(x.from, y.from), at(x.to, y.from), at(x.to, y.to), at(x.from, y.to)];
    const perUnit = (side) => side.unit * (width / geometry.width);

    // Lines at whole h, k, l, thinned to every 2nd, 5th, 10th … where they would run together.
    const whole = (side) => {
        if (side.count === 1) return [];
        const across = sin * perUnit(side);
        return marksBetween(side.from, side.to, across >= CLOSEST_LINES ? 1 : Math.max(1, markStep(CLOSEST_LINES / across, 1)));
    };
    const marks = (side) => {
        if (side.count === 1) return [side.first];
        const most = Math.max(2, Math.floor(((side.to - side.from) * perUnit(side)) / MARK_ROOM));
        return marksBetween(side.from, side.to, markStep(side.to - side.from, most));
    };
    // Away from the left edge, at a right angle to it.
    const beside = ([px, py], distance) => [px - sin * distance, py - cos * distance];
    const { rem } = box;
    const middle = (a, b) => [(a[0] + b[0]) / 2, (a[1] + b[1]) / 2];
    const bottomName = middle(corners[0], corners[1]);
    const leftName = beside(middle(corners[0], corners[3]), 3.1 * rem);
    const pointed = point && (() => {
        const [across, up] = [x.start + point.ix * x.step, y.start + point.iy * y.step];
        return [at(across, up), at(across + x.step, up), at(across + x.step, up + y.step), at(across, up + y.step)];
    })();

    return (
        <>
            <svg className="volume-marks" aria-hidden="true">
                {showGrid && (
                    <g className={`volume-hkl-grid${view === 'difference' ? ' is-dark' : ''}`}>
                        {whole(x).map((value) => <path key={`x${value}`} d={path(at(value, y.from), at(value, y.to))} />)}
                        {whole(y).map((value) => <path key={`y${value}`} d={path(at(x.from, value), at(x.to, value))} />)}
                    </g>
                )}
                {view === 'split' && (
                    <>
                        <path className="volume-split-edge" d={path(corners[3], corners[1])} />
                        <path className="volume-split-line" d={path(corners[3], corners[1])} />
                    </>
                )}
                <path className="volume-frame" d={`${path(...corners)}Z`} />
                {pointed && <path className="volume-pointed" d={`${path(...pointed)}Z`} />}
                {marks(x).map((value) => {
                    const [px, py] = at(value, y.from);
                    return (
                        <g key={`x${value}`}>
                            <path className="volume-tick" d={path([px, py], [px, py + 0.3 * rem])} />
                            <text className="volume-tick-text" x={px} y={py + 1.3 * rem} textAnchor="middle">{formatIndex(value)}</text>
                        </g>
                    );
                })}
                {marks(y).map((value) => {
                    const edge = at(x.from, value);
                    const [px, py] = beside(edge, 0.55 * rem);
                    return (
                        <g key={`y${value}`}>
                            <path className="volume-tick" d={path(edge, beside(edge, 0.3 * rem))} />
                            <text className="volume-tick-text" x={px} y={py + 0.32 * rem} textAnchor="end">{formatIndex(value)}</text>
                        </g>
                    );
                })}
                <text className="volume-axis-text" x={bottomName[0]} y={bottomName[1] + 2.8 * rem} textAnchor="middle">
                    <tspan className="volume-axis-name">{x.axis}</tspan> (r.l.u.)
                </text>
                <text
                    className="volume-axis-text"
                    textAnchor="middle"
                    transform={`translate(${leftName[0]} ${leftName[1]}) rotate(${(-Math.atan2(sin, cos) * 180) / Math.PI})`}
                >
                    <tspan className="volume-axis-name">{y.axis}</tspan> (r.l.u.)
                </text>
            </svg>
            {view === 'split' && (
                <>
                    <span className="volume-half" style={{ left: corners[0][0], top: corners[0][1] }} data-half="lower">Data</span>
                    <span className="volume-half" style={{ left: corners[2][0], top: corners[2][1] }} data-half="upper">Calculated</span>
                </>
            )}
        </>
    );
}
