// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import React, { useCallback, useEffect, useMemo, useRef, useState } from 'react';
import axios from 'axios';
import * as THREE from 'three';
import { OrbitControls } from 'three/examples/jsm/controls/OrbitControls.js';
import API_BASE_URL from '../api';
import { isStaticMode } from '../browserData';
import { markUnread, matchesSave } from '../modelFile';
import { COLORMAP_NAMES, getLut } from '../colormaps';
import { buildElementColors, DEFAULT_ELEMENT_COLOR, elementColorNote } from '../atomColors';
import { canvasToPngBlob, downloadBlob, sanitizeFilename, saveCanvasAsPng } from '../figureExport';
import {
    KERNEL_ANISOTROPY_NOTE,
    freePlaneBasis,
    isInSlab,
    kdeSliceQuery,
    kernelSigmaAngstrom,
    millerPlaneFileLabel,
    millerPlaneLabel,
    slabThicknessAngstrom
} from '../workers/slabSelection';
import ModelSummary from './ModelSummary';
import { Card, CardHeader, CardMeta, CardNote, Control, ControlsBar, EmptyState, Hint, Page, PageIssues, Switch, useIssue } from '../ui';
import SaveMenu from '../ui/SaveMenu';
import InfoBadge from '../ui/InfoBadge';
import AppFooter from './AppFooter';
import { BASE_ROOT_FONT_PX, uiScale } from '../uiScale';
import {
    BAR_GAP,
    FIGURE_INSETS,
    axisRoom,
    captionFont,
    captionHeight,
    captionLines,
    drawAxes,
    drawCaption,
    drawColorScale,
    planeAxis,
    scaleRoom,
    scaleTitle
} from '../kdeSliceFigure';
import useCopilotViewer from '../useCopilotViewer';
import './StructurePage.css';
import { isDisplayed } from './pageVisibility';
import { readServer, usable } from '../serverReads';
import useSceneRenderer from './useSceneRenderer';
import LostView from './LostView';

const vectorLength = (vector) => Math.sqrt(vector.reduce((sum, value) => sum + value * value, 0));
const dot = (a, b) => a.reduce((sum, value, index) => sum + value * b[index], 0);
const add = (a, b) => a.map((value, index) => value + b[index]);
const subtract = (a, b) => a.map((value, index) => value - b[index]);
const scale = (vector, factor) => vector.map((value) => value * factor);
const normalize = (vector, fallback = [0, 0, 1]) => {
    const length = vectorLength(vector);
    if (length <= 1e-9) return fallback;
    return vector.map((value) => value / length);
};

const CUBE_CORNERS = [
    [0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0],
    [0, 0, 1], [1, 0, 1], [0, 1, 1], [1, 1, 1]
];
const CUBE_EDGES = [
    [0, 1], [0, 2], [1, 3], [2, 3],
    [4, 5], [4, 6], [5, 7], [6, 7],
    [0, 4], [1, 5], [2, 6], [3, 7]
];
const STRUCTURE_MAX_POINTS = 1000000;

// One short line per reason a slab drew no map (keyed on the payload's
// messageCode, a kde.py KDE_MESSAGES key); the full payload sentence is the
// note's title and the reasons are in the KDE Slice ? help. An unknown code
// shows the payload message as it is.
const KDE_DECLINE_NOTES = {
    bandwidth: 'Invalid bandwidth — enter a positive number.',
    too_few: 'Fewer than 5 atoms in slab — thicken the slab.',
    few_unique: 'Fewer than 3 distinct positions in slab — no kernel.',
    collinear: 'Slab atoms collinear in this plane — no kernel.',
    singular: 'Slab covariance singular — no kernel.',
    engine: 'Server SciPy incompatible — update rmc_toolkits or SciPy.',
};
// The same for a drawn map's warnings (keyed on warning.code).
const KDE_WARNING_NOTES = {
    subgrid: 'Kernel < ½ grid step — map aliased; raise bandwidth or grid.',
    unresolved: 'Kernel falls between grid nodes — raise bandwidth or grid.',
};
const SLAB_CANVAS_MAX_POINTS = 1000000;

// Whether a KDE result is painted. An `unresolved` map is kernel tails between
// the grid nodes; stretching the per-slice colour scale over it would paint
// round-off as structure.
const isDrawnMap = (kde) => Boolean(
    kde?.density && kde.grid > 0 && kde.vmax > kde.vmin
    && !kde.warnings?.some((warning) => warning.code === 'unresolved')
);

const SLICE_PRESETS = {
    a: { label: 'a', normal: [1, 0, 0], u: [0, 1, 0], v: [0, 0, 1] },
    b: { label: 'b', normal: [0, 1, 0], u: [1, 0, 0], v: [0, 0, 1] },
    c: { label: 'c', normal: [0, 0, 1], u: [1, 0, 0], v: [0, 1, 0] }
};
const NORMAL_OPTIONS = [
    { value: 'a', label: 'a' },
    { value: 'b', label: 'b' },
    { value: 'c', label: 'c' },
    { value: 'custom', label: 'Plane (hkl)' }
];
// The custom slice is a lattice-plane family (h k l), not a direction [h k l]:
// see millerPlaneLabel() in workers/slabSelection.js.
const CUSTOM_DIRECTION_LABELS = ['h', 'k', 'l'];

// KDE/3D panels are raster, so they export as PNG at native or 3x resolution.
const PANEL_SAVE_OPTIONS = [
    { id: 'png', label: 'PNG image', hint: '1×' },
    { id: 'png3x', label: 'High-res PNG', hint: '3×' },
];

const projectionRange = (normal) => {
    const values = CUBE_CORNERS.map((corner) => dot(corner, normal));
    return [Math.min(...values), Math.max(...values)];
};

// One frame for the KDE map (both runtimes), the Slab In Cell panel and the
// panel aspect: see freePlaneBasis() in workers/slabSelection.js.
const makeFreePlaneBasis = freePlaneBasis;

const makeSliceConfig = (sliceDirection, customDirection) => {
    if (sliceDirection !== 'custom') {
        const preset = SLICE_PRESETS[sliceDirection] || SLICE_PRESETS.c;
        const normal = normalize(preset.normal);
        return {
            key: sliceDirection,
            label: preset.label,
            normal,
            u: normalize(preset.u),
            v: normalize(preset.v),
            range: projectionRange(normal)
        };
    }
    const normal = normalize(customDirection, [0, 0, 1]);
    const { u, v } = makeFreePlaneBasis(normal);
    return {
        key: 'custom',
        label: millerPlaneLabel(customDirection),
        fileLabel: millerPlaneFileLabel(customDirection),
        normal,
        u,
        v,
        range: projectionRange(normal)
    };
};

const vectorFromFraction = (fraction, basis) => basis.reduce(
    (acc, vector, index) => add(acc, scale(vector, fraction[index])),
    [0, 0, 0]
);

const toVector3 = (vector) => new THREE.Vector3(vector[0], vector[1], vector[2]);

const makePlane = (uVector, vVector) => {
    const uLength = vectorLength(uVector);
    const vLength = vectorLength(vVector);
    const cosine = dot(uVector, vVector) / Math.max(uLength * vLength, 1e-12);
    const clamped = Math.max(-1, Math.min(1, cosine));
    const sine = Math.sqrt(Math.max(0, 1 - clamped * clamped));
    const u = [uLength, 0];
    const v = [vLength * clamped, vLength * sine];
    const corners = [
        [0, 0],
        u,
        add(u, v),
        v
    ];
    const xs = corners.map((corner) => corner[0]);
    const ys = corners.map((corner) => corner[1]);
    const bounds = {
        minX: Math.min(...xs),
        maxX: Math.max(...xs),
        minY: Math.min(...ys),
        maxY: Math.max(...ys)
    };
    return {
        u,
        v,
        bounds,
        aspect: (bounds.maxX - bounds.minX) / Math.max(bounds.maxY - bounds.minY, 1e-9)
    };
};

const makeProjectedPlane = (uVector, vVector, uvPoints) => {
    const base = makePlane(uVector, vVector);
    const projected = uvPoints.map(([uValue, vValue]) => (
        add(scale(base.u, uValue), scale(base.v, vValue))
    ));
    const xs = projected.map((point) => point[0]);
    const ys = projected.map((point) => point[1]);
    return {
        u: base.u,
        v: base.v,
        bounds: {
            minX: Math.min(...xs),
            maxX: Math.max(...xs),
            minY: Math.min(...ys),
            maxY: Math.max(...ys)
        },
        aspect: (Math.max(...xs) - Math.min(...xs)) / Math.max(Math.max(...ys) - Math.min(...ys), 1e-9)
    };
};

// `padding` is the free room around the plane: { left, right, top, bottom }.
const makePlaneMapper = (plane, width, height, padding) => {
    const spanX = plane.bounds.maxX - plane.bounds.minX || 1;
    const spanY = plane.bounds.maxY - plane.bounds.minY || 1;
    const scaleFactor = Math.min(
        (width - padding.left - padding.right) / spanX,
        (height - padding.top - padding.bottom) / spanY
    );
    const offsetX = (width + padding.left - padding.right - spanX * scaleFactor) / 2;
    const offsetY = (height + padding.top - padding.bottom - spanY * scaleFactor) / 2;

    const map = (uFraction, vFraction) => {
        const x = plane.u[0] * uFraction + plane.v[0] * vFraction;
        const y = plane.u[1] * uFraction + plane.v[1] * vFraction;
        return {
            x: offsetX + (x - plane.bounds.minX) * scaleFactor,
            y: offsetY + (plane.bounds.maxY - y) * scaleFactor
        };
    };

    // Recover the (uFraction, vFraction) plane coordinates from a screen point.
    const invert = (screenX, screenY) => {
        const x = (screenX - offsetX) / scaleFactor + plane.bounds.minX;
        const y = plane.bounds.maxY - (screenY - offsetY) / scaleFactor;
        const det = plane.u[0] * plane.v[1] - plane.v[0] * plane.u[1];
        if (Math.abs(det) < 1e-12) return { uFraction: 0, vFraction: 0 };
        return {
            uFraction: (x * plane.v[1] - plane.v[0] * y) / det,
            vFraction: (plane.u[0] * y - x * plane.u[1]) / det
        };
    };

    return { map, invert };
};

const drawPolygon = (ctx, points) => {
    ctx.beginPath();
    points.forEach((point, index) => {
        if (index === 0) ctx.moveTo(point.x, point.y);
        else ctx.lineTo(point.x, point.y);
    });
    ctx.closePath();
};

const cellCorners = (basis, center) => CUBE_CORNERS.map((fraction) => (
    toVector3(subtract(vectorFromFraction(fraction, basis), center))
));

const makeCellEdgeGeometry = (corners) => {
    const points = CUBE_EDGES.flatMap(([start, end]) => [corners[start], corners[end]]);
    return new THREE.BufferGeometry().setFromPoints(points);
};

const planeSectionVertices = (normal, offset) => {
    const vertices = [];
    CUBE_EDGES.forEach(([start, end]) => {
        const p0 = CUBE_CORNERS[start];
        const p1 = CUBE_CORNERS[end];
        const d0 = dot(p0, normal) - offset;
        const d1 = dot(p1, normal) - offset;
        if (Math.abs(d0) <= 1e-9) vertices.push(p0);
        if (Math.abs(d1) <= 1e-9) vertices.push(p1);
        if (d0 * d1 < 0) {
            const t = d0 / (d0 - d1);
            vertices.push(add(p0, scale(subtract(p1, p0), t)));
        }
    });

    const unique = [];
    vertices.forEach((vertex) => {
        if (!unique.some((existing) => vectorLength(subtract(vertex, existing)) <= 1e-8)) {
            unique.push(vertex);
        }
    });
    if (unique.length < 3) return [];

    const { u, v } = makeFreePlaneBasis(normal);
    const center = scale(unique.reduce((acc, vertex) => add(acc, vertex), [0, 0, 0]), 1 / unique.length);
    return unique.sort((a, b) => {
        const aDelta = subtract(a, center);
        const bDelta = subtract(b, center);
        return Math.atan2(dot(aDelta, v), dot(aDelta, u)) - Math.atan2(dot(bDelta, v), dot(bDelta, u));
    });
};

const makeSlabGeometry = (sections) => {
    const corners = sections.flat();
    if (!corners.length) return new THREE.BufferGeometry();
    const vertices = new Float32Array(corners.flatMap((corner) => [corner.x, corner.y, corner.z]));
    const indices = [];
    let offset = 0;
    sections.forEach((section) => {
        if (section.length >= 3) {
            for (let index = 1; index < section.length - 1; index += 1) {
                indices.push(offset, offset + index, offset + index + 1);
            }
        }
        offset += section.length;
    });
    const geometry = new THREE.BufferGeometry();
    geometry.setAttribute('position', new THREE.BufferAttribute(vertices, 3));
    geometry.setIndex(indices);
    geometry.computeVertexNormals();
    return geometry;
};

const makeSectionEdgeGeometry = (sections) => {
    const points = [];
    sections.forEach((section) => {
        section.forEach((point, index) => {
            points.push(point, section[(index + 1) % section.length]);
        });
    });
    if (sections.length === 2 && sections[0].length === sections[1].length) {
        sections[0].forEach((point, index) => {
            points.push(point, sections[1][index]);
        });
    }
    return new THREE.BufferGeometry().setFromPoints(points);
};

// `dataEpoch` (Flask mode) changes when the run's .rmc6f changes on disk under
// the same directory: the structure is re-read in place, which in turn
// re-requests the KDE slice, while the element, slice normal and slab
// position, KDE settings and 3D camera are kept.
const StructurePage = ({ directory, localRun, modelSave, saveNotice, theme, dataEpoch = 0 }) => {
    const [structure, setStructure] = useState(null);
    const [error, setError] = useState(null);
    const [loading, setLoading] = useState(false);
    const [selectedElement, setSelectedElement] = useState('all');
    const [sliceDirection, setSliceDirection] = useState('c');
    const [normalMenuOpen, setNormalMenuOpen] = useState(false);
    const [customDirection, setCustomDirection] = useState([1, 1, 0]);
    const [zCenter, setZCenter] = useState(0.5);
    const [thickness, setThickness] = useState(0.08);
    const [bandwidth, setBandwidth] = useState(0.03);
    const [gridSize, setGridSize] = useState(120);
    const [colormap, setColormap] = useState('viridis');
    const [showContours, setShowContours] = useState(true);
    const [logScale, setLogScale] = useState(true);
    // The last KDE answer with the request it answers: { request, kde, error }.
    const [kdeResult, setKdeResult] = useState(null);
    // Why the KDE worker itself stopped, whatever it was asked; the next
    // request starts a new one.
    const [kdeWorkerError, setKdeWorkerError] = useState(null);
    // Flask: { directory } the structure on screen was read from.
    const [structureOwner, setStructureOwner] = useState(null);
    // Bumped whenever a panel's layout size changes, so the 2D slice canvases
    // re-measure and re-draw at the real display resolution (see the ResizeObserver
    // effect). Guards the first-visit race where a panel is measured before layout
    // settles and the canvas falls back to its minimum size ("raw resolution").
    const [sizeTick, setSizeTick] = useState(0);
    const pageRef = useRef(null);
    const canvasRef = useRef(null);
    const slabCanvasRef = useRef(null);
    const mountRef = useRef(null);
    // three.js render context (renderer/scene/camera + size), used to re-render
    // the model at a higher resolution for export.
    const modelExportRef = useRef(null);
    const modelRendererRef = useRef(null);
    const modelView = useSceneRenderer(modelExportRef);
    const { build: modelBuild, open: openModel, close: closeModel } = modelView;
    // The AI Copilot's handle on the folded-cell 3D view (viewer3d.js).
    useCopilotViewer('density-cell', {
        orbit: {
            getHandle: () => modelExportRef.current,
            getCell: () => modelExportRef.current?.cell ?? null,
            onReset: () => modelExportRef.current?.reset?.()
        },
        ready: () => Boolean(modelExportRef.current?.controls)
    });
    // Geometry of the last "Slab In Cell" render, used to drag the slice band.
    const slabGeometryRef = useRef(null);
    const slabDragRef = useRef(null);
    const zCenterRef = useRef(zCenter);
    const normalMenuRef = useRef(null);
    const cameraStateRef = useRef(null);
    const localStructureWorkerRef = useRef(null);
    const localStructureRequestRef = useRef(0);
    const localKdeWorkerRef = useRef(null);
    // The request the KDE worker is on: { id, request }.
    const localKdeRequestRef = useRef({ id: 0, request: null });
    const isLocalStructure = Boolean(localRun);
    // eslint-disable-next-line react-hooks/exhaustive-deps -- the run on screen when its read failed
    useEffect(() => { if (error) markUnread(localRun?.structureFile?.sourceFile); }, [error]);
    const themeVars = useMemo(() => {
        if (typeof window === 'undefined') {
            return {
                canvasBg: '#101419',
                text: '#ecf1f7',
                muted: '#9ba7b5',
                border: '#2d3540',
                contour: 'rgba(40, 44, 48, 0.85)'
            };
        }
        const styles = getComputedStyle(document.documentElement);
        return {
            canvasBg: styles.getPropertyValue('--canvas-bg').trim() || '#101419',
            text: styles.getPropertyValue('--text').trim() || '#ecf1f7',
            muted: styles.getPropertyValue('--muted').trim() || '#9ba7b5',
            border: styles.getPropertyValue('--border-strong').trim() || '#2d3540',
            contour: theme === 'light' ? 'rgba(21, 34, 50, 0.72)' : 'rgba(230, 236, 244, 0.76)'
        };
    }, [theme]);

    useEffect(() => {
        if (!isLocalStructure) return undefined;
        const worker = new Worker(new URL('../workers/localStructureWorker.js', import.meta.url), {
            type: 'module'
        });
        localStructureWorkerRef.current = worker;

        worker.onmessage = (event) => {
            if (event.data.id !== localStructureRequestRef.current) return;
            setLoading(false);
            if (event.data.error) {
                setStructure(null);
                setError(event.data.error);
                return;
            }
            setStructure(event.data.result);
            setError(null);
        };

        worker.onerror = () => {
            setLoading(false);
            setStructure(null);
            setError('Browser structure parser failed');
        };

        return () => {
            worker.terminate();
            localStructureWorkerRef.current = null;
        };
    }, [isLocalStructure]);

    const startKdeWorker = useCallback(() => {
        const worker = new Worker(new URL('../workers/localKdeWorker.js', import.meta.url), {
            type: 'module'
        });
        localKdeWorkerRef.current = worker;

        worker.onmessage = (event) => {
            const { id, request } = localKdeRequestRef.current;
            if (event.data.id !== id) return;
            const { result, error: failure } = event.data;
            setKdeResult({ request, kde: failure ? null : result, error: failure || null });
        };

        worker.onerror = () => {
            if (localKdeWorkerRef.current !== worker) return;
            worker.terminate();
            localKdeWorkerRef.current = null;
            setKdeWorkerError('Browser KDE worker failed');
        };
    }, []);

    useEffect(() => {
        if (!isLocalStructure) return undefined;
        startKdeWorker();
        return () => {
            localKdeWorkerRef.current?.terminate();
            localKdeWorkerRef.current = null;
        };
    }, [isLocalStructure, startKdeWorker]);

    useEffect(() => {
        setKdeWorkerError(null); // the previous run's worker says nothing about this one
        if (localRun) {
            setKdeResult(null);
            setStructureOwner(null);
            if (localRun.structure) {
                setStructure(localRun.structure);
                setError(null);
                setLoading(false);
                return;
            }
            if (localRun.structureFile) {
                const worker = localStructureWorkerRef.current;
                if (!worker) {
                    setStructure(null);
                    setError('Browser structure parser is not available');
                    setLoading(false);
                    return;
                }
                const id = localStructureRequestRef.current + 1;
                localStructureRequestRef.current = id;
                setStructure(null);
                setError(null);
                setLoading(true);
                worker.postMessage({
                    id,
                    file: localRun.structureFile,
                    maxPoints: STRUCTURE_MAX_POINTS
                });
                return;
            }
            setStructure(null);
            setError(localRun.structureError || 'No structure data available in this folder');
            setLoading(false);
            return;
        }

        // Static mode has no Flask backend; structure data comes from a selected
        // local run. Without one the page shows the no-run hint (noRun), not an error.
        if (isStaticMode()) {
            setStructure(null);
            setError(null);
            setLoading(false);
            return;
        }

        // The previous structure stays on screen until the new one arrives, so
        // a Live Data reload does not blank the page; a response for a
        // directory or configuration that has since been replaced is dropped.
        setLoading(true);
        setError(null);
        return readServer(() => axios.get(`${API_BASE_URL}/api/structure`, {
            params: { dir: directory || '.', maxPoints: STRUCTURE_MAX_POINTS }
        }).then((response) => usable('structure')(response.data)), {
            pageRef,
            onAnswer: (data) => {
                const changed = !matchesSave(modelSave, data);
                setStructure(changed ? null : data);
                setStructureOwner({ directory, changed });
                setError(null);
                setLoading(false);
            },
            onFailure: (err) => {
                setStructure(null);
                setStructureOwner(null);
                setError(err.response?.data?.error || 'No usable answer from the server about the model structure');
                setLoading(false);
            }
        });
    }, [directory, localRun, modelSave, dataEpoch]);

    useEffect(() => {
        if (!normalMenuOpen) return undefined;
        const handlePointerDown = (event) => {
            if (!normalMenuRef.current?.contains(event.target)) {
                setNormalMenuOpen(false);
            }
        };
        const handleKeyDown = (event) => {
            if (event.key === 'Escape') {
                setNormalMenuOpen(false);
            }
        };
        document.addEventListener('pointerdown', handlePointerDown);
        document.addEventListener('keydown', handleKeyDown);
        return () => {
            document.removeEventListener('pointerdown', handlePointerDown);
            document.removeEventListener('keydown', handleKeyDown);
        };
    }, [normalMenuOpen]);

    const points = useMemo(() => {
        const allPoints = structure?.points || [];
        if (selectedElement === 'all') {
            return allPoints;
        }
        return allPoints.filter((point) => point.element === selectedElement);
    }, [structure, selectedElement]);

    // One distinct color per element, stable across element filtering and shared
    // by the slab-in-cell canvas and the folded-unit-cell 3D view.
    const elementColors = useMemo(() => {
        const elements = structure?.elements?.length
            ? structure.elements
            : (structure?.points || []).map((point) => point.element);
        return buildElementColors(elements, structure?.elementCounts);
    }, [structure]);

    const unitCell = useMemo(() => {
        if (!structure?.latticeVectors || !structure?.supercell) {
            const unitVectors = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
            return {
                lengths: [1, 1, 1],
                unitVectors,
                basis: unitVectors,
                center: [0.5, 0.5, 0.5]
            };
        }
        const unitVectors = structure.latticeVectors.map((vector, index) => (
            vector.map((value) => value / Math.max(structure.supercell[index], 1e-12))
        ));
        const lengths = unitVectors.map(vectorLength);
        const maxLength = Math.max(...lengths, 1e-9);
        const basis = unitVectors.map((vector) => scale(vector, 1 / maxLength));
        const center = scale(basis.reduce((acc, vector) => add(acc, vector), [0, 0, 0]), 0.5);
        return {
            lengths,
            unitVectors,
            basis,
            center
        };
    }, [structure]);

    const sliceConfig = useMemo(() => makeSliceConfig(sliceDirection, customDirection), [sliceDirection, customDirection]);
    const slicePanelGeometry = useMemo(() => {
        const planePoints = CUBE_CORNERS.map((corner) => [dot(corner, sliceConfig.u), dot(corner, sliceConfig.v)]);
        const sidePoints = CUBE_CORNERS.map((corner) => [dot(corner, sliceConfig.u), dot(corner, sliceConfig.normal)]);
        return {
            planeAspect: makeProjectedPlane(
                vectorFromFraction(sliceConfig.u, unitCell.unitVectors),
                vectorFromFraction(sliceConfig.v, unitCell.unitVectors),
                planePoints
            ).aspect,
            sideAspect: makeProjectedPlane(
                vectorFromFraction(sliceConfig.u, unitCell.unitVectors),
                vectorFromFraction(sliceConfig.normal, unitCell.unitVectors),
                sidePoints
            ).aspect
        };
    }, [sliceConfig, unitCell]);

    const updateCustomDirection = (axisIndex, value) => {
        setCustomDirection((current) => current.map((axisValue, index) => (
            index === axisIndex ? Number(value) : axisValue
        )));
    };

    const chooseSliceDirection = (value) => {
        setSliceDirection(value);
        setNormalMenuOpen(false);
    };

    // Native PNG reads the live canvas; "png3x" re-renders the same drawing onto
    // a 3x offscreen canvas so the export is genuinely higher-resolution.
    // `name` is used as the file name as given (see sliceFileName), so the
    // Miller-index parentheses of a custom plane survive.
    const savePngAs = async (canvas, name) => {
        downloadBlob(await canvasToPngBlob(canvas), `${name}.png`);
    };
    const save2dPanel = async (canvas, drawFn, name, minW, minH, format) => {
        if (!canvas) throw new Error('Nothing to save yet: the panel has not been drawn');
        if (format === 'png3x') {
            const rect = canvas.getBoundingClientRect();
            const width = Math.max(minW, Math.floor(rect.width));
            const height = Math.max(minH, Math.floor(rect.height));
            const scale = 3;
            const off = document.createElement('canvas');
            off.width = width * scale;
            off.height = height * scale;
            const ctx = off.getContext('2d');
            ctx.setTransform(scale, 0, 0, scale, 0, 0);
            drawFn(ctx, width, height);
            await savePngAs(off, name);
        } else {
            await savePngAs(canvas, name);
        }
    };
    // `KDE_Slice_c`, or `KDE_Slice_(1_1_0)` for a custom (h k l) plane.
    const sliceFileName = (prefix) => (
        sliceConfig.fileLabel
            ? `${sanitizeFilename(prefix)}_${sliceConfig.fileLabel}`
            : sanitizeFilename(`${prefix}_${sliceConfig.label}`)
    );

    // Re-render the three.js scene at a higher pixel ratio, capture, then restore.
    const captureModelBlob = (scale) => new Promise((resolve) => {
        const context = modelExportRef.current;
        if (!context) {
            resolve(null);
            return;
        }
        const { renderer, scene, camera, width, height } = context;
        const previousRatio = renderer.getPixelRatio();
        renderer.setPixelRatio(scale);
        renderer.setSize(width, height, false);
        renderer.render(scene, camera);
        renderer.domElement.toBlob((blob) => {
            renderer.setPixelRatio(previousRatio);
            renderer.setSize(width, height, false);
            renderer.render(scene, camera);
            resolve(blob);
        }, 'image/png');
    });

    const saveKdeSlice = (format) => {
        // The file is named after the settings on screen, so it waits for their map.
        // So does a new configuration of the run whose structure is being read.
        if (kdePending || loading) throw new Error('The new slice is still being computed: save it again once it is drawn');
        if (kdeError) throw new Error(`No map to save: ${kdeError}`);
        return save2dPanel(canvasRef.current, drawKdeSlice, sliceFileName('KDE_Slice'), 320, 260, format);
    };
    const saveSlab = (format) => save2dPanel(slabCanvasRef.current, drawSlab, sliceFileName('Slab_In_Cell'), 220, 260, format);
    const saveModel = async (format) => {
        modelView.assertDrawn();
        if (format === 'png3x') {
            const blob = await captureModelBlob(3);
            if (!blob) throw new Error('Could not capture the 3D view');
            modelView.assertDrawn();
            downloadBlob(blob, `${sanitizeFilename('Folded_Unit_Cell')}.png`);
        } else {
            const canvas = mountRef.current?.querySelector('canvas');
            if (!canvas) throw new Error('Nothing to save yet: the view has not been drawn');
            await saveCanvasAsPng(canvas, 'Folded_Unit_Cell');
        }
    };

    const pointDepth = useCallback((point) => {
        const rawDepth = dot([point.x, point.y, point.z], sliceConfig.normal);
        const span = sliceConfig.range[1] - sliceConfig.range[0] || 1;
        return (rawDepth - sliceConfig.range[0]) / span;
    }, [sliceConfig]);

    // Same membership test (and face tolerance) as the KDE in both runtimes.
    const inActiveSlab = useCallback(
        (point) => isInSlab(pointDepth(point), zCenter, thickness),
        [pointDepth, zCenter, thickness]
    );

    // Default the slice to the densest band so the view is populated on load
    // (the geometric midpoint can fall in a gap between atomic layers). Only a
    // new run, element or slice normal re-defaults it: a new configuration of
    // the SAME run (Live Data, either runtime) keeps the band the user placed.
    const datasetKey = localRun?.runId ?? directory ?? null;
    const slabDefaultKeyRef = useRef(null);
    useEffect(() => {
        if (!points.length) return;
        const previous = slabDefaultKeyRef.current;
        slabDefaultKeyRef.current = { datasetKey, selectedElement, sliceConfig };
        if (
            previous
            && previous.datasetKey === datasetKey
            && previous.selectedElement === selectedElement
            && previous.sliceConfig === sliceConfig
        ) return;
        const bins = 50;
        const counts = new Array(bins).fill(0);
        points.forEach((point) => {
            const bin = Math.max(0, Math.min(bins - 1, Math.floor(pointDepth(point) * bins)));
            counts[bin] += 1;
        });
        let best = 0;
        counts.forEach((count, index) => {
            if (count > counts[best]) best = index;
        });
        setZCenter((best + 0.5) / bins);
    // datasetKey is read but deliberately not a dependency: a new directory
    // must re-default against ITS points, which arrive later (the old
    // structure stays on screen until then) and re-run this effect.
    // eslint-disable-next-line react-hooks/exhaustive-deps
    }, [points, selectedElement, sliceConfig, pointDepth]);

    // Everything a KDE map depends on. A result belongs to the settings on
    // screen only while it carries this very object.
    const kdeRequest = useMemo(() => ({
        structure, points, directory, selectedElement, sliceDirection, sliceConfig, zCenter, thickness, bandwidth, gridSize, logScale
    }), [structure, points, directory, selectedElement, sliceDirection, sliceConfig, zCenter, thickness, bandwidth, gridSize, logScale]);
    const kdeAnswered = kdeResult?.request === kdeRequest;
    const kdePending = !kdeAnswered && !kdeWorkerError;
    const kdeError = kdeAnswered ? kdeResult.error : kdeWorkerError;
    // While a new map is computed the previous one stays, marked as such, only
    // if it shows the same atoms in the same plane and direction (a slider
    // moved). Anything else, "no atoms" included, says nothing about the new
    // settings and is dropped.
    const slice = useMemo(() => {
        const last = kdeResult?.kde ?? null;
        if (kdeAnswered || !last) return last;
        if (!kdePending) return null;
        const { request } = kdeResult;
        const sameView = ['structure', 'directory', 'selectedElement', 'sliceConfig']
            .every((key) => request?.[key] === kdeRequest[key]);
        return sameView && isDrawnMap(last) ? last : null;
    }, [kdeResult, kdeAnswered, kdePending, kdeRequest]);
    const kde = matchesSave(structure?.modelSave, slice) ? slice : null;
    // After a folder change the previous folder's structure stays on screen until
    // the new one is read. The new folder's density waits for it: it must not be
    // drawn on the other cell.
    const structureReady = isLocalStructure || (structureOwner !== null && structureOwner.directory === directory);

    // Fetch a real server-side gaussian_kde slice, or compute a lightweight
    // browser-side density field for uploaded static-mode data.
    useEffect(() => {
        if (!structure || !structureReady) return undefined;
        if (isLocalStructure) {
            const handle = setTimeout(() => {
                if (!localKdeWorkerRef.current) startKdeWorker();
                setKdeWorkerError(null);
                const id = localKdeRequestRef.current.id + 1;
                localKdeRequestRef.current = { id, request: kdeRequest };
                localKdeWorkerRef.current.postMessage({
                    id,
                    points,
                    normal: sliceConfig.normal,
                    uVector: sliceConfig.u,
                    vVector: sliceConfig.v,
                    range: sliceConfig.range,
                    zCenter,
                    thickness,
                    bandwidth,
                    gridSize,
                    logScale
                });
            }, 80);

            return () => clearTimeout(handle);
        }

        const controller = new AbortController();
        const params = {
            dir: directory || '.',
            element: selectedElement,
            // Orientation, normal and -- for a custom plane -- the
            // in-plane frame (ux..vz) the page draws in, so the
            // Flask map is not rotated against the Slab In Cell panel.
            ...kdeSliceQuery(sliceDirection, sliceConfig),
            z: zCenter,
            dz: thickness,
            bw: bandwidth,
            grid: gridSize,
            log: logScale,
            levels: 8
        };
        let cancel = null;
        const handle = setTimeout(() => {
            cancel = readServer(() => axios.get(`${API_BASE_URL}/api/kde/slice`, { params, signal: controller.signal })
                .then((response) => usable('slice')(response.data)), {
                pageRef,
                onAnswer: (data) => setKdeResult({ request: kdeRequest, kde: data, error: null }),
                onFailure: (err) => setKdeResult({
                    request: kdeRequest,
                    kde: null,
                    error: err.response?.data?.error || 'KDE computation failed'
                })
            });
        }, 160);

        return () => {
            cancel?.();
            controller.abort();
            clearTimeout(handle);
        };
    }, [kdeRequest, structure, structureReady, startKdeWorker, isLocalStructure, points, directory, selectedElement, sliceDirection, sliceConfig, zCenter, thickness, bandwidth, gridSize, logScale]);

    // Render the KDE density grid + contour overlay into a 2D context sized to
    // (width, height) CSS units. The caller sets the backing resolution and the
    // matching transform, so the same draw serves the live canvas and a
    // higher-resolution offscreen canvas for export.
    // The kernel's principal sigmas in Angstrom (through the cell metric), for the
    // overlay and the anisotropy note; null when no kernel was drawn.
    const kernelAngstrom = useMemo(() => {
        if (!kde?.kernel) return null;
        const uVector = kde.uVector || sliceConfig.u;
        const vVector = kde.vVector || sliceConfig.v;
        return kernelSigmaAngstrom(
            kde.kernel.covariance,
            vectorFromFraction(uVector, unitCell.unitVectors),
            vectorFromFraction(vVector, unitCell.unitVectors)
        );
    }, [kde, sliceConfig, unitCell]);

    const drawKdeSlice = useCallback((ctx, width, height) => {
        // Overlay text and its margins grow with the UI on 2K / 4K monitors.
        const s = uiScale();
        ctx.clearRect(0, 0, width, height);
        ctx.fillStyle = themeVars.canvasBg;
        ctx.fillRect(0, 0, width, height);

        const extent = kde?.extent || [-0.5, 0.5, -0.5, 0.5];
        const [xMin, xMax, yMin, yMax] = extent;
        const uVector = kde?.uVector || sliceConfig.u;
        const vVector = kde?.vVector || sliceConfig.v;
        const planePolygon = kde?.planePolygon?.length
            ? kde.planePolygon
            : [[xMin, yMin], [xMax, yMin], [xMax, yMax], [xMin, yMax]];
        // The caption stands above the map, the colour scale to its right.
        const caption = [];
        if (kde) {
            caption.push(kdePending
                ? 'Computing the new slice… previous map shown'
                : `${kde.slabCount} atoms in slab (fit ${kde.fitCount})`);
            // d is a fraction of the depth span along the normal; its real
            // thickness in Angstrom follows from the cell metric.
            const thicknessA = slabThicknessAngstrom(kde.thickness, sliceConfig.normal, sliceConfig.range, unitCell.unitVectors);
            const thicknessText = Number.isFinite(thicknessA) ? ` (${thicknessA.toPrecision(3)} Å)` : '';
            caption.push(`${sliceConfig.label}=${kde.center.toFixed(3)}`, `d=${kde.thickness.toFixed(3)}${thicknessText}`, `bw=${kde.bw}`);
            if (kernelAngstrom) {
                caption.push(`kernel σ ${kernelAngstrom.minor.toPrecision(2)} × ${kernelAngstrom.major.toPrecision(2)} Å`);
            }
        }
        ctx.font = captionFont(s);
        const lines = caption.length ? captionLines(ctx, caption, width - 28 * s) : [];
        // The axes frame: the section's own (u, v) box, sheared like the cell.
        const uValues = planePolygon.map(([uValue]) => uValue);
        const vValues = planePolygon.map(([, vValue]) => vValue);
        const frame = [Math.min(...uValues), Math.max(...uValues), Math.min(...vValues), Math.max(...vValues)];
        const uAxis = planeAxis(uVector, 'u');
        const vAxis = planeAxis(vVector, 'v');
        const projectedPlane = makeProjectedPlane(
            vectorFromFraction(uVector, unitCell.unitVectors),
            vectorFromFraction(vVector, unitCell.unitVectors),
            [[frame[0], frame[2]], [frame[1], frame[2]], [frame[1], frame[3]], [frame[0], frame[3]]]
        );
        const top = Math.max(FIGURE_INSETS.top * s, captionHeight(lines, s));
        const mapper = makePlaneMapper(projectedPlane, width, height, {
            left: axisRoom(ctx, frame, vAxis, s),
            right: isDrawnMap(kde) ? scaleRoom(ctx, kde.vmin, kde.vmax, s) : FIGURE_INSETS.right * s,
            top,
            bottom: FIGURE_INSETS.bottom * s
        });
        const cellOutline = [
            ...planePolygon.map(([uValue, vValue]) => mapper.map(uValue, vValue))
        ];
        const density = kde?.density;
        const grid = kde?.grid || 0;
        let scaleBoxes = [];
        ctx.save();
        // A map that waits for its successor is drawn faint, scale included.
        if (kde && kdePending) ctx.globalAlpha = 0.45;
        if (isDrawnMap(kde)) {
            const lut = getLut(colormap);
            const offscreen = document.createElement('canvas');
            offscreen.width = grid;
            offscreen.height = grid;
            const offCtx = offscreen.getContext('2d');
            const imageData = offCtx.createImageData(grid, grid);
            const span = kde.vmax - kde.vmin || 1;
            for (let py = 0; py < grid; py += 1) {
                const densityRow = density[py];
                for (let px = 0; px < grid; px += 1) {
                    const normalized = (densityRow[px] - kde.vmin) / span;
                    const lutIndex = Math.max(0, Math.min(255, Math.round(normalized * 255))) * 3;
                    const offset = (py * grid + px) * 4;
                    imageData.data[offset] = lut[lutIndex];
                    imageData.data[offset + 1] = lut[lutIndex + 1];
                    imageData.data[offset + 2] = lut[lutIndex + 2];
                    imageData.data[offset + 3] = 255;
                }
            }
            offCtx.putImageData(imageData, 0, 0);
            ctx.imageSmoothingEnabled = true;
            const origin = mapper.map(xMin, yMin);
            const uEdge = mapper.map(xMax, yMin);
            const vEdge = mapper.map(xMin, yMax);
            ctx.save();
            drawPolygon(ctx, cellOutline);
            ctx.clip();
            ctx.transform(
                uEdge.x - origin.x,
                uEdge.y - origin.y,
                vEdge.x - origin.x,
                vEdge.y - origin.y,
                origin.x,
                origin.y
            );
            ctx.drawImage(offscreen, 0, 0, grid, grid, 0, 0, 1, 1);
            ctx.restore();

            if (showContours && kde.contours?.length) {
                // Within the section, like the colours: past it they would run
                // through the axis labels and the colour scale.
                ctx.save();
                drawPolygon(ctx, cellOutline);
                ctx.clip();
                ctx.lineWidth = 1;
                ctx.strokeStyle = themeVars.contour;
                kde.contours.forEach((contour) => {
                    contour.lines.forEach((line) => {
                        ctx.beginPath();
                        line.forEach(([dataX, dataY], index) => {
                            const point = mapper.map(dataX, dataY);
                            if (index === 0) ctx.moveTo(point.x, point.y);
                            else ctx.lineTo(point.x, point.y);
                        });
                        ctx.stroke();
                    });
                });
                ctx.restore();
            }
            const corners = [[0, 2], [1, 2], [0, 3], [1, 3]].map(([u, v]) => mapper.map(frame[u], frame[v]));
            scaleBoxes = drawColorScale(ctx, {
                x: Math.max(...corners.map((corner) => corner.x)) + BAR_GAP * s,
                top: corners[2].y,
                bottom: corners[0].y,
                height,
                lut,
                vmin: kde.vmin,
                vmax: kde.vmax,
                title: scaleTitle(kde.log, sliceConfig.key === 'custom'),
                s,
                color: themeVars.text,
                lineColor: themeVars.border
            });
        } else {
            // Only an answer to the settings on screen may call the slab empty.
            // A slab with atoms but no density was declined by the estimator;
            // the reason is noted under the canvas. After a KDE error (listed
            // in Problems) nothing is printed.
            const emptyText = kdePending
                ? 'Computing KDE…'
                : !kde
                    ? null
                    : kde.slabCount > 0 ? 'No density drawn for this slab' : 'No atoms in this slab';
            if (emptyText) {
                ctx.save();
                ctx.fillStyle = themeVars.muted;
                ctx.font = `500 ${13 * s}px Inter, system-ui`;
                ctx.textAlign = 'center';
                ctx.textBaseline = 'middle';
                ctx.fillText(
                    emptyText,
                    cellOutline.reduce((sum, point) => sum + point.x, 0) / cellOutline.length,
                    cellOutline.reduce((sum, point) => sum + point.y, 0) / cellOutline.length
                );
                ctx.restore();
            }
        }

        ctx.strokeStyle = themeVars.border;
        ctx.lineWidth = 1;
        drawPolygon(ctx, cellOutline);
        ctx.stroke();
        // Without a result there is no section to put axes on.
        if (kde) {
            drawAxes(ctx, {
                map: mapper.map,
                frame,
                uAxis,
                vAxis,
                top,
                width,
                height,
                scale: scaleBoxes,
                s,
                color: themeVars.text,
                lineColor: themeVars.border
            });
        }
        ctx.restore();
        drawCaption(ctx, lines, { x: 14 * s, s, color: themeVars.text });
    }, [kde, colormap, showContours, kdePending, themeVars, unitCell, sliceConfig, kernelAngstrom]);

    // Colormap and contour visibility are pure client-side re-renders (no refetch).
    useEffect(() => {
        const canvas = canvasRef.current;
        if (!canvas) return;
        const ctx = canvas.getContext('2d');
        const size = canvas.getBoundingClientRect();
        const width = Math.max(320, Math.floor(size.width));
        const height = Math.max(260, Math.floor(size.height));
        const dpr = window.devicePixelRatio || 1;
        canvas.width = width * dpr;
        canvas.height = height * dpr;
        ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
        drawKdeSlice(ctx, width, height);
    }, [drawKdeSlice, sizeTick]);

    // Draw the "Slab In Cell" side view into a 2D context sized to (width,
    // height) CSS units. Returns the band geometry the drag handler needs; the
    // live effect publishes it, export ignores it. Like drawKdeSlice, the caller
    // owns the backing resolution and transform.
    const drawSlab = useCallback((ctx, width, height) => {
        // Labels and their margins grow with the UI on 2K / 4K monitors.
        const s = uiScale();
        ctx.clearRect(0, 0, width, height);
        ctx.fillStyle = themeVars.canvasBg;
        ctx.fillRect(0, 0, width, height);

        const uVector = vectorFromFraction(sliceConfig.u, unitCell.unitVectors);
        const normalVector = vectorFromFraction(sliceConfig.normal, unitCell.unitVectors);
        const projectedCorners = CUBE_CORNERS.map((corner) => [dot(corner, sliceConfig.u), dot(corner, sliceConfig.normal)]);
        const depthSpan = sliceConfig.range[1] - sliceConfig.range[0] || 1;
        const centerDepth = sliceConfig.range[0] + zCenter * depthSpan;
        const depthThickness = thickness * depthSpan;
        const depthStart = Math.max(sliceConfig.range[0], centerDepth - depthThickness / 2);
        const depthEnd = Math.min(sliceConfig.range[1], centerDepth + depthThickness / 2);
        const uValues = projectedCorners.map(([uValue]) => uValue);
        const uMin = Math.min(...uValues);
        const uMax = Math.max(...uValues);
        const sidePlane = makeProjectedPlane(uVector, normalVector, [
            ...projectedCorners,
            [uMin, depthStart],
            [uMax, depthStart],
            [uMax, depthEnd],
            [uMin, depthEnd]
        ]);
        // The caption and the in-plane axis name share the strip under the cell.
        const mapper = makePlaneMapper(sidePlane, width, height, {
            left: 18 * s, right: 18 * s, top: 20 * s, bottom: 30 * s
        });
        // Band geometry so the drag handler can map cursor -> slice (returned below).
        const geometry = {
            invert: mapper.invert,
            uMin,
            uMax,
            depthStart,
            depthEnd,
            rangeMin: sliceConfig.range[0],
            depthSpan
        };
        const cellOutline = [
            mapper.map(uMin, sliceConfig.range[0]),
            mapper.map(uMax, sliceConfig.range[0]),
            mapper.map(uMax, sliceConfig.range[1]),
            mapper.map(uMin, sliceConfig.range[1])
        ];
        const slabOutline = [
            mapper.map(uMin, depthStart),
            mapper.map(uMax, depthStart),
            mapper.map(uMax, depthEnd),
            mapper.map(uMin, depthEnd)
        ];

        ctx.strokeStyle = themeVars.border;
        ctx.lineWidth = 1;
        drawPolygon(ctx, cellOutline);
        ctx.stroke();

        ctx.fillStyle = 'rgba(79, 140, 255, 0.18)';
        drawPolygon(ctx, slabOutline);
        ctx.fill();
        ctx.strokeStyle = '#74a7ff';
        drawPolygon(ctx, slabOutline);
        ctx.stroke();

        const sampleLimit = Math.min(points.length, SLAB_CANVAS_MAX_POINTS);
        const stride = Math.max(1, Math.floor(points.length / sampleLimit));
        for (let index = 0; index < points.length; index += stride) {
            const point = points[index];
            const fraction = [point.x, point.y, point.z];
            const projected = mapper.map(dot(fraction, sliceConfig.u), dot(fraction, sliceConfig.normal));
            const inSlab = inActiveSlab(point);
            ctx.fillStyle = inSlab ? (elementColors[point.element] || DEFAULT_ELEMENT_COLOR) : 'rgba(166, 176, 188, 0.22)';
            ctx.fillRect(projected.x, projected.y, inSlab ? 2 : 1, inSlab ? 2 : 1);
        }

        ctx.fillStyle = themeVars.text;
        ctx.font = `500 ${12 * s}px Inter, system-ui`;
        const normalLabel = mapper.map(uMin, sliceConfig.range[1]);
        const stripY = Math.max(...cellOutline.map((point) => point.y)) + 18 * s;
        ctx.fillText(sliceConfig.label, Math.max(8 * s, normalLabel.x - 12 * s), Math.max(14 * s, normalLabel.y - 6 * s));
        ctx.fillText(`${sliceConfig.label}=${zCenter.toFixed(3)}   d=${thickness.toFixed(3)}`, 10 * s, stripY);
        ctx.textAlign = 'right';
        ctx.fillText(planeAxis(sliceConfig.u, 'u').name, width - 10 * s, stripY);
        ctx.textAlign = 'left';
        return geometry;
    }, [points, zCenter, thickness, unitCell, themeVars, sliceConfig, inActiveSlab, elementColors]);

    useEffect(() => {
        const canvas = slabCanvasRef.current;
        if (!canvas) return;
        const ctx = canvas.getContext('2d');
        const size = canvas.getBoundingClientRect();
        const width = Math.max(220, Math.floor(size.width));
        const height = Math.max(260, Math.floor(size.height));
        const dpr = window.devicePixelRatio || 1;
        canvas.width = width * dpr;
        canvas.height = height * dpr;
        ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
        // Publish the band geometry so the drag handler can map cursor -> slice.
        slabGeometryRef.current = drawSlab(ctx, width, height);
    }, [drawSlab, sizeTick]);

    // Re-measure and re-draw the 2D slice canvases when their layout size settles.
    // On the first visit a panel can be measured before the browser finishes layout,
    // so the canvas falls back to its minimum size and looks raw; observing the
    // canvases and bumping sizeTick once the real size lands redraws them crisp.
    useEffect(() => {
        const targets = [canvasRef.current, slabCanvasRef.current].filter(Boolean);
        if (!targets.length) return undefined;
        let raf = 0;
        const observer = new ResizeObserver(() => {
            cancelAnimationFrame(raf);
            raf = requestAnimationFrame(() => setSizeTick((tick) => tick + 1));
        });
        targets.forEach((target) => observer.observe(target));
        return () => {
            cancelAnimationFrame(raf);
            observer.disconnect();
        };
    }, [structure]);

    useEffect(() => {
        zCenterRef.current = zCenter;
    }, [zCenter]);

    // Let users drag the highlighted band in "Slab In Cell" to move the slice.
    useEffect(() => {
        const canvas = slabCanvasRef.current;
        if (!canvas) return undefined;

        const planeCoordsAt = (event) => {
            const geometry = slabGeometryRef.current;
            if (!geometry) return null;
            const rect = canvas.getBoundingClientRect();
            return geometry.invert(event.clientX - rect.left, event.clientY - rect.top);
        };

        const overBand = (coords) => {
            const geometry = slabGeometryRef.current;
            if (!geometry || !coords) return false;
            return (
                coords.uFraction >= geometry.uMin &&
                coords.uFraction <= geometry.uMax &&
                coords.vFraction >= geometry.depthStart &&
                coords.vFraction <= geometry.depthEnd
            );
        };

        const zCenterAt = (coords) => {
            const geometry = slabGeometryRef.current;
            return (coords.vFraction - geometry.rangeMin) / geometry.depthSpan;
        };

        const handlePointerDown = (event) => {
            const coords = planeCoordsAt(event);
            if (!overBand(coords)) return;
            slabDragRef.current = { offset: zCenterRef.current - zCenterAt(coords) };
            canvas.setPointerCapture(event.pointerId);
            canvas.style.cursor = 'grabbing';
            event.preventDefault();
        };

        const handlePointerMove = (event) => {
            const coords = planeCoordsAt(event);
            if (!coords) return;
            if (slabDragRef.current) {
                const next = zCenterAt(coords) + slabDragRef.current.offset;
                setZCenter(Math.min(1, Math.max(0, next)));
                event.preventDefault();
            } else {
                canvas.style.cursor = overBand(coords) ? 'grab' : 'default';
            }
        };

        const endDrag = (event) => {
            if (!slabDragRef.current) return;
            slabDragRef.current = null;
            if (canvas.hasPointerCapture?.(event.pointerId)) {
                canvas.releasePointerCapture(event.pointerId);
            }
            canvas.style.cursor = overBand(planeCoordsAt(event)) ? 'grab' : 'default';
        };

        const handlePointerLeave = () => {
            if (!slabDragRef.current) canvas.style.cursor = 'default';
        };

        canvas.addEventListener('pointerdown', handlePointerDown);
        canvas.addEventListener('pointermove', handlePointerMove);
        canvas.addEventListener('pointerup', endDrag);
        canvas.addEventListener('pointercancel', endDrag);
        canvas.addEventListener('pointerleave', handlePointerLeave);

        return () => {
            canvas.removeEventListener('pointerdown', handlePointerDown);
            canvas.removeEventListener('pointermove', handlePointerMove);
            canvas.removeEventListener('pointerup', endDrag);
            canvas.removeEventListener('pointercancel', endDrag);
            canvas.removeEventListener('pointerleave', handlePointerLeave);
        };
    // Re-attach once the slab canvas mounts (it only renders after a structure loads).
    }, [structure]);

    // One renderer for as long as there is a model to draw. The scene below is
    // built anew at every step of the slab's sliders; a new context for each
    // step made Safari drop the oldest ones, the other pages' 3D views.
    const hasModel = points.length > 0;
    useEffect(() => {
        const mount = mountRef.current;
        if (!mount || !hasModel) return undefined;
        // preserveDrawingBuffer keeps the rendered frame readable so the figure
        // can be captured for PNG export at any time.
        const renderer = openModel({ antialias: true, preserveDrawingBuffer: true });
        if (!renderer) return undefined;
        mount.prepend(renderer.domElement);
        modelRendererRef.current = renderer;
        return () => {
            modelRendererRef.current = null;
            closeModel(renderer);
        };
    }, [hasModel, modelBuild, openModel, closeModel]);

    useEffect(() => {
        const mount = mountRef.current;
        const renderer = modelRendererRef.current;
        if (!mount || !renderer || points.length === 0) return undefined;

        const width = mount.clientWidth;
        const height = mount.clientHeight;
        const scene = new THREE.Scene();
        scene.background = new THREE.Color(themeVars.canvasBg);
        const camera = new THREE.PerspectiveCamera(45, width / height, 0.01, 20);

        renderer.setPixelRatio(Math.min(window.devicePixelRatio, 2));
        renderer.setSize(width, height);

        const controls = new OrbitControls(camera, renderer.domElement);
        controls.enableDamping = true;
        controls.dampingFactor = 0.08;
        controls.enablePan = true;

        const group = new THREE.Group();
        scene.add(group);

        const byElement = points.reduce((acc, point) => {
            acc[point.element] = acc[point.element] || [];
            acc[point.element].push(point);
            return acc;
        }, {});

        Object.entries(byElement).forEach(([element, elementPoints]) => {
            const geometry = new THREE.BufferGeometry();
            const positions = new Float32Array(elementPoints.length * 3);
            elementPoints.forEach((point, index) => {
                const position = subtract(
                    vectorFromFraction([point.x, point.y, point.z], unitCell.basis),
                    unitCell.center
                );
                positions[index * 3] = position[0];
                positions[index * 3 + 1] = position[1];
                positions[index * 3 + 2] = position[2];
            });
            geometry.setAttribute('position', new THREE.BufferAttribute(positions, 3));
            const material = new THREE.PointsMaterial({
                color: elementColors[element] || DEFAULT_ELEMENT_COLOR,
                size: 0.018,
                sizeAttenuation: true
            });
            group.add(new THREE.Points(geometry, material));
        });

        const corners = cellCorners(unitCell.basis, unitCell.center);
        const cellEdgeGeometry = makeCellEdgeGeometry(corners);
        const cellEdgeMaterial = new THREE.LineBasicMaterial({ color: '#737c86' });
        const cellEdges = new THREE.LineSegments(cellEdgeGeometry, cellEdgeMaterial);
        scene.add(cellEdges);

        const depthSpan = sliceConfig.range[1] - sliceConfig.range[0] || 1;
        const centerDepth = sliceConfig.range[0] + zCenter * depthSpan;
        const depthThickness = thickness * depthSpan;
        const depthStart = Math.max(sliceConfig.range[0], centerDepth - depthThickness / 2);
        const depthEnd = Math.min(sliceConfig.range[1], centerDepth + depthThickness / 2);
        const slabSections = [depthStart, depthEnd].map((depth) => (
            planeSectionVertices(sliceConfig.normal, depth).map((fraction) => (
                toVector3(subtract(vectorFromFraction(fraction, unitCell.basis), unitCell.center))
            ))
        ));
        const slabGeometry = makeSlabGeometry(slabSections);
        const slabMaterial = new THREE.MeshBasicMaterial({
            color: '#4f8cff',
            transparent: true,
            opacity: 0.12,
            side: THREE.DoubleSide,
            depthWrite: false
        });
        const slabMesh = new THREE.Mesh(slabGeometry, slabMaterial);
        scene.add(slabMesh);

        const slabEdgeGeometry = makeSectionEdgeGeometry(slabSections);
        const slabEdgeMaterial = new THREE.LineBasicMaterial({
            color: '#8c96a3',
            transparent: true,
            opacity: 0.95
        });
        const slabEdges = new THREE.LineSegments(slabEdgeGeometry, slabEdgeMaterial);
        scene.add(slabEdges);

        const bounds = new THREE.Box3().setFromPoints(corners);
        const sphere = new THREE.Sphere();
        bounds.getBoundingSphere(sphere);
        const radius = Math.max(sphere.radius, 0.5);
        camera.near = radius / 100;
        camera.far = radius * 20;
        controls.minDistance = radius * 0.35;
        controls.maxDistance = radius * 8;
        if (cameraStateRef.current) {
            camera.position.fromArray(cameraStateRef.current.position);
            controls.target.fromArray(cameraStateRef.current.target);
            camera.zoom = cameraStateRef.current.zoom;
        } else {
            camera.position.copy(sphere.center).add(new THREE.Vector3(radius * 1.7, radius * 1.45, radius * 1.55));
            controls.target.copy(sphere.center);
        }
        camera.lookAt(controls.target);
        camera.updateProjectionMatrix();

        // Expose the render context so the figure can be re-rendered at a higher
        // pixel ratio for export.
        modelExportRef.current = {
            renderer, scene, camera, width, height, controls,
            // For the AI Copilot's view tools: the cell directions (the scaled
            // unit-cell rows) and the default framing Reset restores.
            cell: unitCell.basis,
            reset: () => {
                controls.target.copy(sphere.center);
                camera.up.set(0, 1, 0);
                camera.position.copy(sphere.center).add(new THREE.Vector3(radius * 1.7, radius * 1.45, radius * 1.55));
                camera.lookAt(controls.target);
                camera.updateProjectionMatrix();
                controls.update();
            }
        };

        let frameId;
        const animate = () => {
            // A page the app keeps mounted but hidden draws nothing.
            if (isDisplayed(renderer.domElement)) {
                controls.update();
                renderer.render(scene, camera);
            }
            frameId = requestAnimationFrame(animate);
        };
        animate();

        // Track the mount so a first-visit build at 0x0 (measured before layout) or
        // any later panel resize updates the camera + renderer in place, rather than
        // leaving the model invisible or stretched.
        const resizeObserver = new ResizeObserver(() => {
            const w = mount.clientWidth;
            const h = mount.clientHeight;
            if (!w || !h) return;
            camera.aspect = w / h;
            camera.updateProjectionMatrix();
            renderer.setSize(w, h);
            if (modelExportRef.current) {
                modelExportRef.current.width = w;
                modelExportRef.current.height = h;
            }
        });
        resizeObserver.observe(mount);

        return () => {
            resizeObserver.disconnect();
            cameraStateRef.current = {
                position: camera.position.toArray(),
                target: controls.target.toArray(),
                zoom: camera.zoom
            };
            modelExportRef.current = null;
            cancelAnimationFrame(frameId);
            controls.dispose();
            slabGeometry.dispose();
            slabMaterial.dispose();
            cellEdgeGeometry.dispose();
            cellEdgeMaterial.dispose();
            slabEdgeGeometry.dispose();
            slabEdgeMaterial.dispose();
            group.traverse((object) => {
                object.geometry?.dispose?.();
                object.material?.dispose?.();
            });
        };
    }, [points, unitCell, zCenter, thickness, themeVars, sliceConfig, elementColors, modelBuild]);

    // For the help: what u and v of the scale's unit are on a custom plane.
    const customAxes = sliceConfig.key === 'custom' ? [planeAxis(sliceConfig.u, 'u'), planeAxis(sliceConfig.v, 'v')] : null;
    const noRun = isStaticMode() && !localRun;

    // Failures go to the page's Problems section (a slab the estimator declined
    // is not a failure: the map card says so itself).
    useIssue('structure', error, { source: 'Structure' });
    // Only with a structure on screen, as the old banner was: a later folder
    // without one must not list the previous folder's KDE failure.
    useIssue('kde', structure ? kdeError : null, { source: 'KDE slice' });

    return (
        <Page ref={pageRef}>
            <PageIssues />
            {(structureOwner?.changed || slice !== kde) && saveNotice}

            {noRun && <Hint>Open a run folder with an <code>.rmc6f</code> file.</Hint>}

            {loading && !structure && <EmptyState>Loading structure…</EmptyState>}

            {structure && (
                <>
                    <ModelSummary structure={structure} />

                    <ControlsBar variant="dense">
                        <Control label="Element">
                            <select className="ui-select" value={selectedElement} onChange={(event) => setSelectedElement(event.target.value)}>
                                <option value="all">All</option>
                                {structure.elements.map((element) => (
                                    <option key={element} value={element}>{element}</option>
                                ))}
                            </select>
                        </Control>
                        {/* A div, not a label: Safari forwards a tap on an option to the
                            label's first button, which opened the menu again. */}
                        <Control as="div" label="Normal">
                            <span className="ui-dropdown" ref={normalMenuRef}>
                                <button
                                    type="button"
                                    className="ui-dropdown__button"
                                    aria-haspopup="listbox"
                                    aria-expanded={normalMenuOpen}
                                    onClick={() => setNormalMenuOpen((open) => !open)}
                                >
                                    {NORMAL_OPTIONS.find((option) => option.value === sliceDirection)?.label || 'c'}
                                </button>
                                {normalMenuOpen && (
                                    <span className="ui-dropdown__list" role="listbox" aria-label="Normal">
                                        {NORMAL_OPTIONS.map((option) => (
                                            <button
                                                key={option.value}
                                                type="button"
                                                role="option"
                                                aria-selected={sliceDirection === option.value}
                                                className={sliceDirection === option.value ? 'is-selected' : ''}
                                                onClick={() => chooseSliceDirection(option.value)}
                                            >
                                                {option.label}
                                            </button>
                                        ))}
                                    </span>
                                )}
                            </span>
                        </Control>
                        {sliceDirection === 'custom' && (
                            <Control
                                label="Plane (h k l)"
                                title="Miller indices of the lattice planes to slice along: the slab normal is h a* + k b* + l c*, which differs from the direction [h k l] in a non-orthogonal cell"
                            >
                                {customDirection.map((value, index) => (
                                    <input
                                        key={CUSTOM_DIRECTION_LABELS[index]}
                                        className="ui-input-compact"
                                        type="number"
                                        step="0.1"
                                        value={value}
                                        aria-label={`Miller index ${CUSTOM_DIRECTION_LABELS[index]}`}
                                        onChange={(event) => updateCustomDirection(index, event.target.value)}
                                    />
                                ))}
                            </Control>
                        )}
                        <Control label="Slice" valueWide value={<>{zCenter.toFixed(2)}</>}>
                            <input
                                className="ui-range ui-range--lg"
                                type="range"
                                min="0"
                                max="1"
                                step="0.001"
                                value={zCenter}
                                onChange={(event) => setZCenter(Number(event.target.value))}
                            />
                        </Control>
                        <Control label="Thickness" valueWide value={<>{thickness.toFixed(2)}</>}>
                            <input className="ui-range ui-range--lg" type="range" min="0.01" max="0.5" step="0.01" value={thickness} onChange={(event) => setThickness(Number(event.target.value))} />
                        </Control>
                        <Control label="Bandwidth" valueWide value={<>{bandwidth.toFixed(3)}</>}>
                            <input className="ui-range ui-range--lg" type="range" min="0.005" max="0.15" step="0.005" value={bandwidth} onChange={(event) => setBandwidth(Number(event.target.value))} />
                        </Control>
                        <Control label="Colormap">
                            <select className="ui-select" value={colormap} onChange={(event) => setColormap(event.target.value)}>
                                {COLORMAP_NAMES.map((name) => (
                                    <option key={name} value={name}>{name}</option>
                                ))}
                            </select>
                        </Control>
                        <Control label="Grid">
                            <select className="ui-select" value={gridSize} onChange={(event) => setGridSize(Number(event.target.value))}>
                                <option value={80}>80</option>
                                <option value={120}>120</option>
                                <option value={160}>160</option>
                                <option value={220}>220</option>
                            </select>
                        </Control>
                        <Switch label="Contours" checked={showContours} onChange={(event) => setShowContours(event.target.checked)} />
                        <Switch label="Log scale" checked={logScale} onChange={(event) => setLogScale(event.target.checked)} />
                    </ControlsBar>

                    <div className="analysis-layout">
                        <Card
                            roundEnds
                            data-copilot-card="kde-slice"
                            style={{
                                '--panel-aspect': slicePanelGeometry.planeAspect,
                                '--figure-x': (FIGURE_INSETS.left + FIGURE_INSETS.right) / BASE_ROOT_FONT_PX,
                                '--figure-y': (FIGURE_INSETS.top + FIGURE_INSETS.bottom) / BASE_ROOT_FONT_PX
                            }}
                        >
                            <CardHeader>
                                <span className="ui-card__label">
                                    KDE Slice
                                    <InfoBadge label="How the KDE slice works">
                                        <p>
                                            A 2D Gaussian KDE of the selected element&apos;s atoms, folded into one
                                            cell, in the slab depth ± thickness/2 about the plane. Smaller
                                            bandwidth resolves finer detail.
                                        </p>
                                        <p>
                                            The kernel is bandwidth² × the slab atoms&apos; covariance (SciPy&apos;s
                                            rule), so its shape follows the site layout, not the motion; its σ is
                                            printed above the map. Above 3 : 1 the map is flagged — take
                                            displacement shapes from PCA Ellipsoid.
                                        </p>
                                        <p>
                                            Both axes are fractional: a, b, c, or counts of the lattice
                                            direction named. The colour scale is this slice&apos;s own range.
                                            &quot;Previous map shown&quot; marks the old map while a new one is
                                            computed.
                                        </p>
                                        {customAxes && (
                                            <p>
                                                {`u and v run along ${customAxes[0].name} and ${customAxes[1].name} with length 1 in fractional coordinates; per unit of tick area the density is ${(customAxes[0].length * customAxes[1].length).toPrecision(3)} × as large. `}
                                                Near a corner of the cell the scale&apos;s range can include points
                                                outside the picture, so its peak may not be visible.
                                            </p>
                                        )}
                                        <p>
                                            No map is drawn for too few, collinear or coincident atoms. A kernel
                                            under half a grid step is aliased; raise the bandwidth or the grid.
                                        </p>
                                    </InfoBadge>
                                </span>
                                <span className="ui-card__actions">
                                    <CardMeta title={isLocalStructure ? "Visualization path — the Flask app's SciPy KDE gives reference-grade values" : undefined}>
                                        {isLocalStructure ? 'browser' : 'server'}
                                    </CardMeta>
                                    <SaveMenu
                                        onSave={saveKdeSlice} options={PANEL_SAVE_OPTIONS} label="Save"
                                        name="KDE slice" align="right" disabled={slice !== kde}
                                    />
                                </span>
                            </CardHeader>
                            <div className="kde-figure">
                                <canvas ref={canvasRef} className="ui-stage kde-canvas" />
                            </div>
                            {kde?.message && kde.slabCount > 0 && (
                                <CardNote emph role="status" title={kde.message}>
                                    {KDE_DECLINE_NOTES[kde.messageCode] ?? kde.message}
                                </CardNote>
                            )}
                            {kde?.warnings?.map((warning) => (
                                <CardNote key={warning.code} emph role="status" title={warning.message}>
                                    {KDE_WARNING_NOTES[warning.code] ?? warning.message}
                                </CardNote>
                            ))}
                            {kernelAngstrom && kernelAngstrom.major > KERNEL_ANISOTROPY_NOTE * kernelAngstrom.minor && (
                                <CardNote
                                    emph
                                    role="status"
                                    title="The kernel is bw² × the covariance of the slab's atoms: it follows how the sites are laid out in the slab, not how any atom moves."
                                >
                                    {`Kernel ${Math.round(kernelAngstrom.major / kernelAngstrom.minor)}:1 anisotropic — blob elongation is an artefact.`}
                                </CardNote>
                            )}
                        </Card>
                        <Card
                            clip
                            data-copilot-card="slab-in-cell"
                            className="slab-panel"
                            style={{ '--panel-aspect': slicePanelGeometry.sideAspect }}
                        >
                            <CardHeader as="div">
                                <span>Slab In Cell</span>
                                <div className="ui-card__cluster">
                                    <strong className="ui-card__readout">{sliceConfig.label} {(Math.max(0, zCenter - thickness / 2)).toFixed(2)} - {(Math.min(1, zCenter + thickness / 2)).toFixed(2)}</strong>
                                    <SaveMenu onSave={saveSlab} options={PANEL_SAVE_OPTIONS} label="Save" name="Slab in cell" align="right" />
                                </div>
                            </CardHeader>
                            <canvas ref={slabCanvasRef} className="ui-stage" />
                        </Card>
                        <Card
                            clip
                            data-copilot-card="density-cell"
                            style={{ '--panel-aspect': Math.max(slicePanelGeometry.planeAspect, 1) }}
                        >
                            <CardHeader>
                                Folded Unit Cell
                                <SaveMenu onSave={saveModel} options={PANEL_SAVE_OPTIONS} label="Save" name="Folded unit cell" align="right" />
                            </CardHeader>
                            <div ref={mountRef} className="ui-stage ui-stage--orbit three-mount">
                                <LostView view={modelView} />
                            </div>
                            {Object.keys(elementColors).length > 0 && (
                                <div className="ui-legend" aria-label="Atom colors by element">
                                    {Object.entries(elementColors).map(([element, color]) => (
                                        <span key={element} className="ui-legend__item" title={elementColorNote(elementColors, element)}>
                                            <span className="ui-legend__swatch" style={{ background: color }} />
                                            {element}
                                        </span>
                                    ))}
                                </div>
                            )}
                        </Card>
                    </div>
                </>
            )}
            
            <AppFooter />
        </Page>
    );
};

export default StructurePage;
