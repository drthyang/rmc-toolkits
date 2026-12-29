// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// Displacement-orientation sphere: the solid-angle histogram of a site's
// displacement directions (u = Δr/|Δr|), hex-binned on a Goldberg tiling and
// color-mapped on the unit sphere. The engine lives in workers/orientation.js
// (browser) and /api/pca/orientation (Flask); the host page (OrientationPage)
// owns the options and the two engine results (useDirectionHistogram), and
// this component renders and reads out: the sphere, colorbar and hover from
// `result` (the drawn, possibly smoothed map), every readout under it from
// `readout` (the raw histogram, the same whatever the smoothing). Following
// the PCA page's design logic, the controls sit in the page's top bar and the
// panel actions (frame toggle, Reset, Save) in the header.
//
// The root renders with display:contents, so its two panels — the fixed-angle
// mini-view column and the main sphere — sit directly in the page's
// three-column grid next to the site picker.
//
// What to look for that the ellipsoid cannot show: discrete spots (hop sites),
// and a +u/−u imbalance about the site mean (skewness: odd anharmonicity or
// unequally occupied off-centre wells) — the map is never antipodally folded,
// and the asymmetry readout flags a real imbalance against its exact
// inversion-symmetric null. Directions are measured from the site's own mean
// position, so a coherent off-centring of every copy is invisible here.

import React, { useCallback, useEffect, useMemo, useRef, useState } from 'react';
import * as THREE from 'three';
import { OrbitControls } from 'three/examples/jsm/controls/OrbitControls.js';
import {
    buildCellMesh,
    buildCellOutline,
    colorbarGradient,
    formatDirection,
    reliefFactors,
    vertexRadii
} from '../orientationSphere';
import { downloadBlob, sanitizeFilename, saveCanvasAsPng } from '../figureExport';
import { Card, CardHeader, CardMeta, Segmented, SegmentedButton, ToolButton, useIssue } from '../ui';
import InfoBadge from '../ui/InfoBadge';
import SaveMenu from '../ui/SaveMenu';
import { siteLabel } from '../siteLabel';
import {
    CELL_AXIS_COLORS,
    CELL_AXIS_CSS,
    CELL_AXIS_INKS,
    CELL_AXIS_LABELS,
    PC_CSS_COLORS,
    PC_CSS_INKS,
    TRIAD_COLORS,
    TRIAD_UP
} from './sceneAxes';
import useCopilotViewer from '../useCopilotViewer';
import './OrientationView.css';
import { tooltipPlace } from './tooltipPlace';
import { isDisplayed } from './pageVisibility';
import useSceneRenderer from './useSceneRenderer';
import LostView from './LostView';

// A touch that moves further than this (CSS px) orbits the view, not a tap.
const TAP_SLOP_PX = 8;

const SAVE_OPTIONS = [
    { id: 'png', label: 'Standard PNG', hint: '1×' },
    { id: 'png3x', label: 'High quality PNG', hint: '3×' }
];

const numberFormat = (value, digits = 2) =>
    Number.isFinite(value) ? value.toFixed(digits) : '—';

// A calibrated one-sided deviate (engine field) as "N.Nσ"; a deviate at or
// below 0 means the tail probability is >= 1/2, i.e. no evidence at all.
const sigmaFormat = (value) => {
    if (!Number.isFinite(value)) return '—';
    return value > 0 ? `${value.toFixed(1)}σ` : 'not significant';
};

// Thin axis rods through the sphere centre along ±dir (both signs, since a
// direction map has no preferred end of an axis), one mesh per sign.
const buildAxisRods = (axes, colors, radius, length) => {
    const rods = [];
    axes.forEach((axis, index) => {
        const dir = new THREE.Vector3(axis[0], axis[1], axis[2]);
        if (dir.lengthSq() < 1e-12) return;
        dir.normalize();
        for (const sign of [1, -1]) {
            const rod = new THREE.Mesh(
                new THREE.CylinderGeometry(radius, radius, length, 10),
                new THREE.MeshBasicMaterial({ color: colors[index], transparent: true, opacity: 0.9 })
            );
            rod.position.copy(dir.clone().multiplyScalar(sign * length / 2));
            rod.quaternion.setFromUnitVectors(TRIAD_UP, dir.clone().multiplyScalar(sign));
            rods.push(rod);
        }
    });
    return rods;
};

// Every readout under the sphere, read from the raw histogram (`readout`)
// exactly as analyze_displacement_directions reads it at the same settings.
// The engines pick the peak cell on the smoothed map, so the drawn map's own
// peak can move with the smoothing; this one never does.
export function DirectionReadouts({ readout }) {
    // A real inversion asymmetry: the engine's flag, A > null + 3 null SDs for
    // an inversion-symmetric population with the same antipodal-pair totals.
    const asymmetrySignificant = Boolean(readout.antipodalAsymmetrySignificant);
    return (
        <div className="ui-inline-stats">
            <span className="ui-inline-stat">
                peak <b>{numberFormat(readout.peakEnhancement, 2)}×</b> at {formatDirection(readout.peakDirection)}
                {/* How finely the peak names its direction: its cell's radius. */}
                {Number.isFinite(readout.peakCellRadiusDeg) && (
                    <span className="ui-inline-stat__null">
                        {` ± ${readout.peakCellRadiusDeg.toFixed(1)}°, the cell radius at ν = ${readout.frequency}`}
                    </span>
                )}
                {readout.peakTieCount > 1 && (
                    <span className="ui-inline-stat__null" title="Several cells share the maximum enhancement (within 1e-9); the lowest-index cell is reported">
                        {' '}(1 of {readout.peakTieCount} equal cells)
                    </span>
                )}
                {' '}· <b>{sigmaFormat(readout.peakSignificance)}</b>
                <InfoBadge label="About the peak significance" align="end">
                    <p>
                        How surprising the peak cell&apos;s raw count is for an isotropic
                        site: the exact Poisson probability of at least that many atoms
                        given the cell&apos;s expected count, corrected for having searched
                        all {readout.cellCount} cells for the maximum (Šidák), as a
                        one-sided normal deviate. A pure-noise map exceeds 2σ in at most
                        ~2% of cases. The hover z is local and uncorrected — the largest
                        of many cells, so it is not a significance.
                    </p>
                    <p>
                        Read from the raw counts at this resolution: smoothing redraws the
                        map but never moves this peak, its direction or its σ (the
                        brightest drawn cell can differ).
                    </p>
                    <p>
                        The direction is the peak cell&apos;s centre, and ± is the cell&apos;s
                        radius, the largest angle from its centre to its corners: every
                        direction counted in the cell lies within that angle of it, so the
                        peak direction is known no more finely — 37.4° at ν = 1, about 20°
                        at ν = 2. Wider than 15° it cannot tell the &lt;100&gt;, &lt;110&gt; and
                        &lt;111&gt; families apart; a finer ν places a lobe more closely, with
                        fewer atoms per cell.
                    </p>
                </InfoBadge>
            </span>
            <span className="ui-inline-stat">
                anisotropy <b>{numberFormat(readout.orientationAnisotropy, 2)}</b>
                {' '}<span className="ui-inline-stat__null">
                    (isotropic ≈ {numberFormat(readout.orientationAnisotropyNull, 2)})
                </span>
                {' '}· <b>{sigmaFormat(readout.orientationAnisotropySignificance)}</b>
                <InfoBadge label="About the orientation anisotropy" align="end">
                    <p>
                        3λ₁ − 1 of the orientation tensor ⟨u uᵀ⟩: 2 for a perfect single
                        axis, and 0 for an isotropic site only in the limit of many
                        atoms — a finite isotropic sample reads about 1.6/√N (shown in
                        brackets). The σ is Bingham&apos;s test of isotropy on the same
                        tensor (χ² with 5 degrees of freedom). Resolution independent
                        (computed from the vectors, not the bins).
                    </p>
                </InfoBadge>
            </span>
            <span className={`ui-inline-stat ${asymmetrySignificant ? 'is-flagged' : ''}`}>
                ± asymmetry <b>{numberFormat(readout.antipodalAsymmetry, 2)}</b>
                {' '}<span className="ui-inline-stat__null">
                    (symmetric null {numberFormat(readout.antipodalAsymmetryNull, 2)} ± {numberFormat(readout.antipodalAsymmetryNullSd, 2)})
                </span>
                {' '}· <b>{sigmaFormat(readout.antipodalAsymmetryZ)}</b>
                <InfoBadge label="About the antipodal asymmetry" align="end">
                    <p>
                        The +u vs −u imbalance, Σ|n(u) − n(−u)| / N over antipodal cell
                        pairs: 0 for an inversion-symmetric cloud, 1 for a fully
                        one-sided one. Counting noise alone makes it positive: the null
                        is its exact mean ± SD if every pair&apos;s atoms had split at
                        random between u and −u (same pair totals), and the readout
                        turns red above null + 3 SD. The thermal ellipsoid is blind to
                        this — a value well above the null means the cloud is skewed
                        about its mean: odd-order anharmonicity, or unequally occupied
                        opposite off-centre wells. Directions are measured from the
                        site&apos;s own mean position, so an off-centring shared by every
                        copy moves that mean and does not show here.
                    </p>
                </InfoBadge>
            </span>
            <span className="ui-inline-stat">
                map significance <b>{Number.isFinite(readout.mapSignificance) ? sigmaFormat(readout.mapSignificance) : '— (too sparse)'}</b>
                <InfoBadge label="About the map significance" align="end">
                    <p>
                        Pearson&apos;s χ² of the raw cell counts against an isotropic
                        site: χ² = {numberFormat(readout.mapChiSquare, 0)}, where pure
                        counting noise gives {readout.mapDegreesOfFreedom} ±{' '}
                        {numberFormat(readout.mapNullSd, 0)}. Its tail comes from a gamma
                        curve matched to the exact isotropic mean, spread and skewness of
                        χ², not from the textbook χ² curve: with well under one atom per
                        cell, χ² mostly counts the few pairs of atoms that share a cell,
                        which is far more skewed. Reported as a one-sided normal deviate;
                        pure counting noise exceeds 2σ in about 2% of maps and 3σ in
                        under 0.25%, at any resolution.
                    </p>
                    {!Number.isFinite(readout.mapSignificance) && (
                        <p>
                            Not reported here: only{' '}
                            {numberFormat(readout.mapExpectedPairs, 2)} pairs of atoms are
                            expected to share a cell (under 0.1), so χ² has almost nothing
                            to count. Use Auto resolution, or read the peak and anisotropy
                            tests.
                        </p>
                    )}
                </InfoBadge>
            </span>
        </div>
    );
}

export default function OrientationView({
    // The drawn map (smoothed when the page smooths) and the raw histogram the
    // readouts come from: the same object when smoothing is 0.
    result = null,
    readout = null,
    loading = false,
    error = null,
    // The site whose map is on screen.
    loadedRef = null,
    selectedRef,
    selectedEllipsoid,
    unitCell,
    frame,
    onFrameChange,
    colormap,
    contrast,
    relief,
    showOutline,
    showAxes,
    loadingSites = false,
    // Selecting a site from the AI Copilot (orient_3d_view's select_site):
    // the page's own setter and the refs it may take.
    onSelectSite = null,
    siteRefs = null
}) {
    // Also listed in the page's Problems section; the stage keeps its badge.
    useIssue('orientation', error, { source: 'Direction sphere' });
    // Hovered cell readout: { cell, x, y, map } in canvas-local coordinates,
    // `map` the result it was picked on.
    const [hover, setHover] = useState(null);
    // The axis views sit side by side in a wide, short panel (the stacked
    // layouts: phones, tablets) and one above another in the tall column.
    const [miniAcross, setMiniAcross] = useState(false);

    const mountRef = useRef(null);
    const sceneRef = useRef(null);
    // Fixed-angle mini views (down each of the three frame axes): one extra
    // renderer with scissored viewports, re-rendered only when the scene
    // changes — the cameras never move, so there is no per-frame cost.
    const miniMountRef = useRef(null);
    const miniRef = useRef(null);
    // Two canvases, so two contexts: either may be stopped, and "Draw again"
    // in either card builds both anew (they share the scene).
    const view = useSceneRenderer(sceneRef);
    const miniView = useSceneRenderer(sceneRef);
    const { build, open, close, restoreCamera, assertDrawn } = view;
    const { build: miniBuild, open: openMini, close: closeMini, restoreCamera: restoreFromMini } = miniView;
    const resultRef = useRef(result);
    // The site whose map is on screen (the Copilot waits for a newly selected
    // site's map before it describes the view).
    const loadedRefRef = useRef(loadedRef);
    const loadingRef = useRef(loading);

    // The three axes the mini views (and their labels) follow: the site's own
    // frame when the map is drawn in PCA coordinates (identity = PC1/2/3),
    // otherwise the crystallographic a/b/c edges when the cell is known, with
    // plain x/y/z as the fallback.
    const miniAxes = useMemo(() => {
        if (frame === 'pca' || !unitCell) {
            return { axes: [[1, 0, 0], [0, 1, 0], [0, 0, 1]], labels: frame === 'pca' ? ['PC1', 'PC2', 'PC3'] : ['x', 'y', 'z'], colors: frame === 'pca' ? PC_CSS_INKS : ['var(--muted)', 'var(--muted)', 'var(--muted)'] };
        }
        return { axes: unitCell, labels: CELL_AXIS_LABELS, colors: CELL_AXIS_INKS };
    }, [frame, unitCell]);
    const miniAxesRef = useRef(miniAxes);

    // The latest values for what outlives a render (the pointer handlers, the
    // Copilot's waits, the mini views): written after every render, before
    // the scene effects below (declared after this one) read them.
    useEffect(() => {
        resultRef.current = result;
        loadedRefRef.current = loadedRef;
        loadingRef.current = loading;
        miniAxesRef.current = miniAxes;
    });

    // Render the three fixed-angle views into the scissored mini renderer. The
    // cameras are static, so this runs only on scene rebuilds and resizes; it
    // reads refs, never state, so one stable callback serves every caller.
    const renderMinis = useCallback(() => {
        const handle = sceneRef.current;
        const mini = miniRef.current;
        const mount = miniMountRef.current;
        if (!handle || !mini || !mount) return;
        const width = mount.clientWidth;
        const height = mount.clientHeight;
        if (!width || !height) return;
        const { renderer, camera } = mini;
        renderer.setSize(width, height);
        // Panes stack vertically (axis 0 on top) in a tall panel, and sit side
        // by side (axis 0 on the left) in a wide one. WebGL viewport y runs
        // from the bottom, so a stacked pane i sits at y = height - (i + 1) * paneHeight.
        const across = width >= 1.5 * height;
        setMiniAcross(across);
        const paneWidth = across ? Math.floor(width / 3) : width;
        const paneHeight = across ? height : Math.floor(height / 3);
        renderer.setScissorTest(true);
        const { axes } = miniAxesRef.current;
        // Screen-up convention matching the density page's snap views: down
        // axis 1 or 2 the third axis points up, down axis 3 the second does.
        const upIndex = [2, 2, 1];
        for (let i = 0; i < 3; i += 1) {
            const dir = new THREE.Vector3(axes[i][0], axes[i][1], axes[i][2]).normalize();
            const up = new THREE.Vector3(axes[upIndex[i]][0], axes[upIndex[i]][1], axes[upIndex[i]][2]);
            up.addScaledVector(dir, -up.dot(dir));   // Gram–Schmidt for oblique cells
            if (up.lengthSq() < 1e-10) up.set(0, 1, 0);
            camera.up.copy(up.normalize());
            // Far enough back that a fully-inflated relief surface (radius
            // clamped at 2.2) never clips the pane edges.
            camera.position.copy(dir).multiplyScalar(5.6);
            camera.aspect = paneWidth / paneHeight;
            camera.updateProjectionMatrix();
            camera.lookAt(0, 0, 0);
            const x = across ? i * paneWidth : 0;
            const y = across ? 0 : height - (i + 1) * paneHeight;
            renderer.setViewport(x, y, paneWidth, paneHeight);
            renderer.setScissor(x, y, paneWidth, paneHeight);
            renderer.render(handle.scene, camera);
        }
        renderer.setScissorTest(false);
    }, []);

    // Snap the main camera to look down one of the frame axes (the same view a
    // mini shows), keeping the sphere centred.
    const snapMain = useCallback((axisIndex) => {
        const handle = sceneRef.current;
        if (!handle) return;
        const { camera, controls } = handle;
        const { axes } = miniAxesRef.current;
        const upIndex = [2, 2, 1];
        const dir = new THREE.Vector3(axes[axisIndex][0], axes[axisIndex][1], axes[axisIndex][2]).normalize();
        const up = new THREE.Vector3(axes[upIndex[axisIndex]][0], axes[upIndex[axisIndex]][1], axes[upIndex[axisIndex]][2]);
        up.addScaledVector(dir, -up.dot(dir));
        if (up.lengthSq() < 1e-10) up.set(0, 1, 0);
        controls.target.set(0, 0, 0);
        camera.up.copy(up.normalize());
        camera.position.copy(dir).multiplyScalar(3.05);
        camera.updateProjectionMatrix();
        controls.update();
    }, []);

    // --- Three.js scene: build once. ------------------------------------------
    useEffect(() => {
        const mount = mountRef.current;
        if (!mount) return undefined;
        const width = mount.clientWidth || 640;
        const height = mount.clientHeight || 520;

        const scene = new THREE.Scene();
        const camera = new THREE.PerspectiveCamera(45, width / height, 0.01, 100);
        camera.position.set(2.5, 1.85, 2.5);
        const renderer = open({ antialias: true, alpha: true, preserveDrawingBuffer: true });
        if (!renderer) return undefined;
        renderer.setPixelRatio(window.devicePixelRatio || 1);
        renderer.setSize(width, height);
        mount.appendChild(renderer.domElement);

        const controls = new OrbitControls(camera, renderer.domElement);
        controls.enableDamping = true;
        controls.dampingFactor = 0.12;
        controls.enablePan = false;

        const meshGroup = new THREE.Group();
        const outlineGroup = new THREE.Group();
        const axesGroup = new THREE.Group();
        scene.add(meshGroup, outlineGroup, axesGroup);

        // Raycast picking for the per-cell hover readout. Only re-renders React
        // when the hovered cell changes, so orbiting stays smooth.
        const raycaster = new THREE.Raycaster();
        const pointer = new THREE.Vector2();
        let lastCell = null;
        const readout = (event) => {
            const rect = renderer.domElement.getBoundingClientRect();
            pointer.x = ((event.clientX - rect.left) / rect.width) * 2 - 1;
            pointer.y = -((event.clientY - rect.top) / rect.height) * 2 + 1;
            raycaster.setFromCamera(pointer, camera);
            const hit = raycaster.intersectObjects(meshGroup.children, false)[0];
            const cell = hit ? hit.object.userData.triangleCell[hit.faceIndex] : null;
            const map = resultRef.current;
            const at = { x: event.clientX - rect.left, y: event.clientY - rect.top, w: rect.width };
            if (cell !== lastCell) {
                lastCell = cell;
                setHover(cell == null ? null : { cell, ...at, map });
            } else if (cell != null) {
                setHover({ cell, ...at, map });
            }
        };
        const clearReadout = () => { lastCell = null; setHover(null); };
        // Touch has no hover: a tap reads out the cell under it (a tap off the
        // sphere clears it), and it stays until the next tap or a drag, which
        // orbits the view instead.
        let touchStart = null;
        const onPointerDown = (event) => {
            if (event.pointerType === 'touch') touchStart = { x: event.clientX, y: event.clientY };
        };
        const onPointerMove = (event) => {
            if (event.pointerType !== 'touch') {
                readout(event);
                return;
            }
            if (touchStart && Math.hypot(event.clientX - touchStart.x, event.clientY - touchStart.y) > TAP_SLOP_PX) {
                touchStart = null;
                clearReadout();
            }
        };
        const onPointerUp = (event) => {
            if (event.pointerType !== 'touch' || !touchStart) return;
            touchStart = null;
            readout(event);
        };
        const onPointerLeave = (event) => {
            if (event.pointerType !== 'touch') clearReadout();
        };
        renderer.domElement.addEventListener('pointerdown', onPointerDown);
        renderer.domElement.addEventListener('pointermove', onPointerMove);
        renderer.domElement.addEventListener('pointerup', onPointerUp);
        renderer.domElement.addEventListener('pointerleave', onPointerLeave);

        let animationId = 0;
        const animate = () => {
            // A page the app keeps mounted but hidden draws nothing.
            if (isDisplayed(renderer.domElement)) {
                controls.update();
                renderer.render(scene, camera);
            }
            animationId = requestAnimationFrame(animate);
        };
        animate();

        // The stage is a flex item sized by its canvas, so resizing the canvas
        // inside the observer's callback changes the stage again and Safari
        // reports "ResizeObserver loop completed with undelivered
        // notifications". Resizing on the next frame settles it the same way
        // without the error.
        let resizeFrame = 0;
        const handleResize = () => {
            cancelAnimationFrame(resizeFrame);
            resizeFrame = requestAnimationFrame(() => {
                const w = mount.clientWidth || width;
                const h = mount.clientHeight || height;
                if (w === 0 || h === 0) return;
                camera.aspect = w / h;
                camera.updateProjectionMatrix();
                renderer.setSize(w, h);
            });
        };
        const resizeObserver = new ResizeObserver(handleResize);
        resizeObserver.observe(mount);

        sceneRef.current = { scene, camera, renderer, controls, meshGroup, outlineGroup, axesGroup };

        // Mini-view column: its own small renderer (a second context) with
        // three scissored viewports sharing the SAME scene; three.js uploads
        // GPU resources per renderer, so cross-renderer scene sharing is safe.
        const miniMount = miniMountRef.current;
        let miniResizeObserver = null;
        // Drawn once, not in a loop: a context given back needs its drawing too.
        const miniRenderer = miniMount
            && openMini({ antialias: true, alpha: true, preserveDrawingBuffer: true }, { onRestored: renderMinis });
        if (miniRenderer) {
            miniRenderer.setPixelRatio(window.devicePixelRatio || 1);
            miniRenderer.domElement.classList.add('orient-multiview-canvas');
            miniMount.appendChild(miniRenderer.domElement);
            miniRef.current = { renderer: miniRenderer, camera: new THREE.PerspectiveCamera(45, 1, 0.01, 100) };
            miniResizeObserver = new ResizeObserver(() => renderMinis());
            miniResizeObserver.observe(miniMount);
        }

        return () => {
            cancelAnimationFrame(animationId);
            cancelAnimationFrame(resizeFrame);
            resizeObserver.disconnect();
            renderer.domElement.removeEventListener('pointerdown', onPointerDown);
            renderer.domElement.removeEventListener('pointermove', onPointerMove);
            renderer.domElement.removeEventListener('pointerup', onPointerUp);
            renderer.domElement.removeEventListener('pointerleave', onPointerLeave);
            controls.dispose();
            // This component unmounts with its page — release the last-built
            // geometries and force the GL context loss so repeated page visits
            // can never pile up GPU buffers and live WebGL contexts.
            [meshGroup, outlineGroup, axesGroup].forEach((group) => {
                while (group.children.length) {
                    const child = group.children.pop();
                    child.geometry?.dispose();
                    child.material?.dispose();
                    group.remove(child);
                }
            });
            close(renderer);
            sceneRef.current = null;
            miniResizeObserver?.disconnect();
            const mini = miniRef.current;
            if (mini) {
                closeMini(mini.renderer);
                miniRef.current = null;
            }
        };
    }, [renderMinis, build, open, close, miniBuild, openMini, closeMini]);

    // --- Rebuild the sphere mesh when the histogram or display options change. -
    useEffect(() => {
        const handle = sceneRef.current;
        if (!handle) return;
        const { meshGroup, outlineGroup, axesGroup } = handle;
        const dispose = (group) => {
            while (group.children.length) {
                const child = group.children.pop();
                child.geometry?.dispose();
                child.material?.dispose();
                group.remove(child);
            }
        };
        dispose(meshGroup);
        dispose(outlineGroup);
        dispose(axesGroup);
        if (!result?.polygons) return renderMinis();

        // Amplitude relief: per-cell radial factors from the mean |Δr| of each
        // cell's movers, averaged at shared polygon vertices so the surface
        // stays crack-free while every cell keeps its flat color.
        const radii = relief > 0 && result.cellMeanAmplitude
            ? vertexRadii(result.polygons, reliefFactors(result.cellMeanAmplitude, result.meanAmplitude, relief))
            : null;

        const mesh = buildCellMesh(result.polygons, result.enhancement, colormap, result.vmax, radii, contrast);
        const geometry = new THREE.BufferGeometry();
        geometry.setAttribute('position', new THREE.BufferAttribute(mesh.positions, 3));
        geometry.setAttribute('color', new THREE.BufferAttribute(mesh.colors, 3));
        geometry.computeVertexNormals();
        const material = new THREE.MeshBasicMaterial({ vertexColors: true, side: THREE.FrontSide });
        const sphere = new THREE.Mesh(geometry, material);
        sphere.userData.triangleCell = mesh.triangleCell;
        meshGroup.add(sphere);

        if (showOutline) {
            const outline = buildCellOutline(result.polygons, 1.002, radii);
            const outlineGeometry = new THREE.BufferGeometry();
            outlineGeometry.setAttribute('position', new THREE.BufferAttribute(outline, 3));
            outlineGroup.add(new THREE.LineSegments(
                outlineGeometry,
                new THREE.LineBasicMaterial({ color: 0x10151c, transparent: true, opacity: 0.35 })
            ));
        }

        if (showAxes) {
            // Only the SELECTED coordinate frame's axes, so the sphere and the
            // fixed-angle mini views show one system at a time (no overlaid
            // second frame). PCA frame: PC1/2/3 = the view's own x/y/z. Crystal
            // frame: the a/b/c edges; with no cell metadata, fall back to the
            // site's PC axes so there is still a reference triad.
            if (frame === 'pca') {
                buildAxisRods([[1, 0, 0], [0, 1, 0], [0, 0, 1]], TRIAD_COLORS, 0.006, 2.7)
                    .forEach((rod) => axesGroup.add(rod));
            } else if (unitCell) {
                buildAxisRods(unitCell, CELL_AXIS_COLORS, 0.0045, 2.35)
                    .forEach((rod) => axesGroup.add(rod));
            } else {
                buildAxisRods(result.pcaAxes || [], TRIAD_COLORS, 0.006, 2.7)
                    .forEach((rod) => axesGroup.add(rod));
            }
        }

        // The scene just changed; refresh the static fixed-angle mini views.
        renderMinis();
    }, [result, colormap, contrast, relief, showOutline, showAxes, frame, unitCell, renderMinis, build, miniBuild]);

    // "Draw again" after a lost context: the camera of before, last of all.
    useEffect(() => {
        restoreCamera();
        restoreFromMini();
    }, [build, restoreCamera, miniBuild, restoreFromMini]);

    const resetView = useCallback(() => {
        const handle = sceneRef.current;
        if (!handle) return;
        const { camera, controls } = handle;
        controls.target.set(0, 0, 0);
        camera.up.set(0, 1, 0);
        camera.position.set(2.5, 1.85, 2.5);
        camera.updateProjectionMatrix();
        controls.update();
    }, []);

    // --- The AI Copilot's handle on the sphere (viewer3d.js). Directions
    // arrive in the crystal's Cartesian frame; in the PCA frame the sphere's
    // x/y/z are the site's PC1/PC2/PC3, so they are projected onto those.
    const pcaAxes = selectedEllipsoid?.axes || result?.pcaAxes || null;
    const inPca = frame === 'pca' && Boolean(pcaAxes);
    useCopilotViewer('direction-sphere', {
        orbit: {
            getHandle: () => sceneRef.current,
            getCell: () => unitCell,
            toScene: (v) => (inPca ? pcaAxes.map((axis) => axis[0] * v[0] + axis[1] * v[1] + axis[2] * v[2]) : v),
            fromScene: (v) => (inPca
                ? [0, 1, 2].map((k) => pcaAxes.reduce((sum, axis, i) => sum + v[i] * axis[k], 0))
                : v),
            onReset: () => resetView()
        },
        ready: () => Boolean(resultRef.current && sceneRef.current) && !loadingRef.current,
        settled: (ref) => loadedRefRef.current === ref && !loadingRef.current,
        cell: () => unitCell,
        pcaAxes: () => pcaAxes,
        describe: (orbit) => ({
            ...(orbit.describe() || {}),
            frame: inPca ? 'PCA (x, y, z = PC1, PC2, PC3 of the site)' : 'crystal',
            site: selectedRef
        }),
        selectSite: (ref) => {
            if (!onSelectSite || (siteRefs && !siteRefs.includes(ref))) return false;
            onSelectSite(ref);
            return true;
        },
        sites: () => (siteRefs || []).map((ref) => ({ ref }))
    });

    const saveView = useCallback(async (format) => {
        const handle = sceneRef.current;
        // A save that cannot happen says so (SaveMenu lists it), never passes as done.
        assertDrawn();
        if (!handle) throw new Error('Nothing to save yet: the view has not been drawn');
        const { renderer, scene, camera } = handle;
        const name = selectedEllipsoid
            ? `Orientation_${siteLabel(selectedEllipsoid)}_site${selectedEllipsoid.referenceNumber}`
            : 'Orientation_sphere';
        if (format === 'png3x') {
            const size = renderer.getSize(new THREE.Vector2());
            const previousRatio = renderer.getPixelRatio();
            renderer.setPixelRatio(3);
            renderer.setSize(size.x, size.y, false);
            renderer.render(scene, camera);
            const blob = await new Promise((resolve) => renderer.domElement.toBlob(resolve, 'image/png'));
            renderer.setPixelRatio(previousRatio);
            renderer.setSize(size.x, size.y, false);
            renderer.render(scene, camera);
            // A failed capture must say so (SaveMenu lists it), not do nothing.
            if (!blob) throw new Error('Could not capture the 3D view');
            assertDrawn();
            downloadBlob(blob, `${sanitizeFilename(name)}.png`);
        } else {
            renderer.render(scene, camera);
            await saveCanvasAsPng(renderer.domElement, name);
        }
    }, [selectedEllipsoid, assertDrawn]);

    const gradient = useMemo(
        () => colorbarGradient(colormap, 24, contrast, result?.vmax ?? 1),
        [colormap, contrast, result]
    );

    // Only a cell picked on the map on screen: a hover from the previous map
    // (another tiling, possibly with fewer cells) shows nothing until the
    // pointer moves; the bounds check stays as a second guard.
    const hoverCell = hover && result && hover.map === result && hover.cell < result.cellCount ? hover.cell : null;

    // display:contents root — the two panels below are direct grid items of the
    // page's 3 : 6.5 : 6.5 layout, next to the site picker panel.
    return (
        <>
            <Card roundEnds className="orient-mini-panel" data-copilot-card="direction-views">
                <CardHeader title="Axis views" />
                <div className={`ui-stage ui-stage--glow-faint orient-multiview${miniAcross ? ' is-across' : ''}`} ref={miniMountRef}>
                    {[0, 1, 2].map((axisIndex) => (
                        <button
                            key={axisIndex}
                            type="button"
                            className="orient-multiview-zone"
                            style={miniAcross ? { left: `${(axisIndex * 100) / 3}%` } : { top: `${(axisIndex * 100) / 3}%` }}
                            onClick={() => snapMain(axisIndex)}
                            title={`Snap the main view to look down ${miniAxes.labels[axisIndex]}`}
                        >
                            <span className="orient-multiview-label" style={{ color: miniAxes.colors[axisIndex] }}>
                                {miniAxes.labels[axisIndex]}
                            </span>
                        </button>
                    ))}
                    {/* Without the sphere's context there is no scene to view along the axes. */}
                    <LostView view={view.state === 'unavailable' ? view : miniView} />
                </div>
            </Card>

            <Card roundEnds className="orient-main-panel" data-copilot-card="direction-sphere">
                <CardHeader
                    className="orient-main-header"
                    title={selectedEllipsoid
                        ? `${siteLabel(selectedEllipsoid)} site #${selectedEllipsoid.referenceNumber} — displacement directions`
                        : 'Displacement directions'}
                    actions={(
                        <>
                            {selectedEllipsoid && (
                                <CardMeta>{selectedEllipsoid.count.toLocaleString()} atoms</CardMeta>
                            )}
                            {/* Direction frame: crystal Cartesian vs this site's principal
                                axes — mirrors the PCA page's PC | Crystal header toggle. */}
                            <Segmented role="group" aria-label="Direction frame">
                                <SegmentedButton
                                    type="button"
                                    active={frame === 'cartesian'}
                                    onClick={() => onFrameChange('cartesian')}
                                    aria-pressed={frame === 'cartesian'}
                                    title="Crystal Cartesian frame"
                                >
                                    Crystal
                                </SegmentedButton>
                                <SegmentedButton
                                    type="button"
                                    active={frame === 'pca'}
                                    onClick={() => onFrameChange('pca')}
                                    aria-pressed={frame === 'pca'}
                                    title="This site's principal-axis frame (PC1 = x)"
                                >
                                    PCA
                                </SegmentedButton>
                            </Segmented>
                            <ToolButton
                                onClick={resetView}
                                disabled={!result}
                                title="Reset the camera to the default view"
                            >
                                <svg width="12" height="12" viewBox="0 0 24 24" aria-hidden="true" fill="none" stroke="currentColor" strokeWidth="2.2" strokeLinecap="round" strokeLinejoin="round">
                                    <path d="M3 12a9 9 0 1 0 9-9 9.75 9.75 0 0 0-6.74 2.74L3 8" />
                                    <path d="M3 3v5h5" />
                                </svg>
                                Reset view
                            </ToolButton>
                            <SaveMenu
                                onSave={saveView}
                                name="Direction sphere"
                                options={SAVE_OPTIONS}
                                label="Save"
                                align="right"
                                disabled={!result}
                            />
                        </>
                    )}
                />
                <div className="ui-stage ui-stage--glow ui-stage--orbit orient-canvas" ref={mountRef}>
                    <LostView view={view} />
                    {loading && <div className="ui-overlay-badge">Computing…</div>}
                    {error && <div className="ui-overlay-badge is-error">{error}</div>}
                    {/* Nothing to draw and nothing pending: say so in the stage, where the
                        Computing… badge goes, so it shows above the fold (the PCA page's
                        wording: "Loading sites…", then "No site selected."). */}
                    {!result && loadedRef == null && !loading && !error && (
                        <div className="ui-overlay-badge">{loadingSites ? 'Loading sites…' : 'No site selected.'}</div>
                    )}
                    {hoverCell != null && result && (
                        <div className="orient-tooltip" style={tooltipPlace(hover)}>
                            <div>{formatDirection(result.centers[hoverCell])}</div>
                            <div>{numberFormat(result.enhancement[hoverCell], 2)}× isotropic</div>
                            <div>
                                {result.counts[hoverCell]} atoms · local z = {numberFormat(result.zScore[hoverCell], 1)}
                            </div>
                            {result.cellMeanAmplitude?.[hoverCell] > 0 && (
                                <div>⟨|Δr|⟩ = {numberFormat(result.cellMeanAmplitude[hoverCell], 3)} Å</div>
                            )}
                        </div>
                    )}
                </div>

                {result && (
                    <>
                        <div className="orient-colorbar-row">
                            <span className="orient-colorbar-label">0</span>
                            <div className="orient-colorbar" style={{ background: gradient }}>
                                {result.vmax > 1 && (
                                    <i
                                        className="orient-colorbar-marker"
                                        style={{ left: `${(100 / result.vmax).toFixed(2)}%` }}
                                        title="1× = isotropic"
                                    />
                                )}
                            </div>
                            <span className="orient-colorbar-label">{numberFormat(result.vmax, 1)}× isotropic</span>
                        </div>
                        {readout && <DirectionReadouts readout={readout} />}
                        <div className="ui-legend">
                            {frame === 'cartesian' && unitCell ? (
                                CELL_AXIS_LABELS.map((label, i) => (
                                    <span key={label} className="ui-legend__item">
                                        <i className="ui-legend__swatch" style={{ background: CELL_AXIS_CSS[i] }} /> {label}
                                    </span>
                                ))
                            ) : (
                                ['PC1', 'PC2', 'PC3'].map((label, i) => (
                                    <span key={label} className="ui-legend__item">
                                        <i className="ui-legend__swatch" style={{ background: PC_CSS_COLORS[i] }} /> {label}
                                    </span>
                                ))
                            )}
                            <span className="ui-legend__note">
                                {result.weight === 'count' ? 'direction distribution' : `weighted by ${result.weight === 'amplitude' ? '|Δr|' : '|Δr|²'}`}
                                {result.smoothing > 0 ? ` · smoothed ${result.smoothing}×` : ''}
                                {result.browserOrientation ? ' · browser' : ' · server'}
                            </span>
                        </div>
                    </>
                )}
            </Card>
        </>
    );
}
