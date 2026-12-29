// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import React, { useCallback, useEffect, useMemo, useRef, useState } from 'react';
import * as THREE from 'three';
import { OrbitControls } from 'three/examples/jsm/controls/OrbitControls.js';
import { isStaticMode } from '../browserData';
import { COLORMAP_NAMES, getLut, sampleColormap } from '../colormaps';
import { buildElementColors, DEFAULT_ELEMENT_COLOR, speciesCounts } from '../atomColors';
import { marchingCubes, sampleFieldTrilinear } from '../workers/marchingCubes';
import { downloadBlob, sanitizeFilename, saveCanvasAsPng } from '../figureExport';
import {
    Card, CardHeader, CardMeta, Control, ControlGroup, ControlsBar, Hint, Page, PageIssues, Segmented,
    SegmentedButton, Switch, ToolButton, useIssue,
} from '../ui';
import InfoBadge from '../ui/InfoBadge';
import SaveMenu from '../ui/SaveMenu';
import SiteStructurePanel from './SiteStructurePanel';
import {
    CELL_AXIS_COLORS,
    CELL_AXIS_CSS,
    CELL_AXIS_INKS,
    CELL_AXIS_LABELS,
    PC_CSS_COLORS,
    TRIAD_COLORS,
    buildAxisTriad,
    buildCrystalAxes
} from './sceneAxes';
import { matchesSave } from '../modelFile';
import useSiteCloud from '../useSiteCloud';
import useLabelIssues from '../useLabelIssues';
import { crystalOrientationRows, projectVolumeOntoFrame } from '../pcaCrystalFrame';
import { siteLabel } from '../siteLabel';
import AppFooter from './AppFooter';
import useCopilotViewer from '../useCopilotViewer';
import './PcaKdePage.css';
import { isDisplayed } from './pageVisibility';
import { readServer, usable } from '../serverReads';
import useSceneRenderer from './useSceneRenderer';
import LostView from './LostView';

// The main viewport exports as PNG at native or 3× resolution, matching the
// KDE / 3D page's save options.
const SAVE_OPTIONS = [
    { id: 'png', label: 'Standard PNG', hint: '1×' },
    { id: 'png3x', label: 'High quality PNG', hint: '3×' }
];

const GRID_OPTIONS = [24, 32, 40, 48, 56, 64];
const BW_OPTIONS = [
    { value: 'scott', label: 'Scott' },
    { value: 'silverman', label: 'Silverman' }
];
// The isosurface mass level and the ellipsoid probability default to the SAME level:
// the two surfaces are only comparable at equal p (a 25% surface sits inside a 50%
// ellipsoid by construction, which reads as false anharmonicity).
const DEFAULTS = { grid: 40, bw: 'scott', extent: 4, probability: 0.5, isoPercent: 50, colormap: 'viridis', shellColormap: 'viridis', shellContrast: 1, clusterThreshold: 1.5 };

const numberFormat = (value, digits = 4) =>
    Number.isFinite(value) ? value.toFixed(digits) : '—';

// One component of a [u v w] direction. Components that round to zero print as a
// clean 0.00 (never "-0.00"), so a direction along a cell axis reads as [1 0 0].
const uvwFormat = (value) => numberFormat(Math.abs(value) < 5e-3 ? 0 : value, 2);

// Cartesian point for a PCA-frame grid vertex (fractional grid indices) given the
// engine's per-axis coordinate arrays, principal axes (rows), and cloud mean.
const pcaVertexToCartesian = (fi, fj, fk, axisCoords, axes, mean, out) => {
    const px = axisCoords[0][0] + fi * (axisCoords[0][1] - axisCoords[0][0]);
    const py = axisCoords[1][0] + fj * (axisCoords[1][1] - axisCoords[1][0]);
    const pz = axisCoords[2][0] + fk * (axisCoords[2][1] - axisCoords[2][0]);
    out[0] = mean[0] + px * axes[0][0] + py * axes[1][0] + pz * axes[2][0];
    out[1] = mean[1] + px * axes[0][1] + py * axes[1][1] + pz * axes[2][1];
    out[2] = mean[2] + px * axes[0][2] + py * axes[1][2] + pz * axes[2][2];
    return out;
};

// Shell vertices that fall outside the sampled KDE box carry no density: they are
// drawn in this neutral grey and left out of the colour stretch.
const NO_DATA_RGB = [0.56, 0.58, 0.62];

// Solid p% ellipsoid whose surface is colored by the KDE density sampled at each
// vertex -- "projecting" the density onto the harmonic reference shell. For an
// infinitely large Gaussian sample the shell would be one colour; a finite cloud
// adds sampling-noise patches of tens of percent (at 10^3 copies), so only a
// systematic pattern marks anharmonicity. The ellipsoid-surface point for a
// unit-sphere vertex is (semi .* vertex) in the PCA frame, which both maps to
// world coordinates (baked in, like the isosurface) and indexes the grid.
// Coloring is stretched to the shell's OWN density range (not the global 0..vmax),
// so the small variation across an iso-probability shell reads with full contrast.
// A vertex outside the sampled box is grey ("no data"), never the clamped box-face
// density, which would paint a false hot cap.
const makeEllipsoidKdeSurface = (semi, axes, mean, kde, colormap, contrast = 1) => {
    const geometry = new THREE.SphereGeometry(1, 96, 64);
    const unit = geometry.attributes.position;
    const count = unit.count;
    const world = new Float32Array(count * 3);
    const colors = new Float32Array(count * 3);
    const values = new Float64Array(count);
    const grid = kde.grid;
    const axisCoords = kde.axisCoords;
    const step = [0, 1, 2].map((a) => (axisCoords[a][1] - axisCoords[a][0]) || 1);
    // First pass: bake world positions and sample the density at each vertex,
    // tracking the min/max that actually occur on this shell.
    let shellMin = Infinity;
    let shellMax = -Infinity;
    for (let v = 0; v < count; v += 1) {
        const p0 = semi[0] * unit.getX(v);
        const p1 = semi[1] * unit.getY(v);
        const p2 = semi[2] * unit.getZ(v);
        world[3 * v] = mean[0] + p0 * axes[0][0] + p1 * axes[1][0] + p2 * axes[2][0];
        world[3 * v + 1] = mean[1] + p0 * axes[0][1] + p1 * axes[1][1] + p2 * axes[2][1];
        world[3 * v + 2] = mean[2] + p0 * axes[0][2] + p1 * axes[1][2] + p2 * axes[2][2];
        const d = sampleFieldTrilinear(
            kde.density, grid, grid, grid,
            (p0 - axisCoords[0][0]) / step[0],
            (p1 - axisCoords[1][0]) / step[1],
            (p2 - axisCoords[2][0]) / step[2]
        );
        values[v] = d;
        if (Number.isFinite(d)) {
            if (d < shellMin) shellMin = d;
            if (d > shellMax) shellMax = d;
        }
    }
    // Second pass: stretch the shell's density range across the full colormap, then
    // apply the user contrast as a symmetric gain about the mid-tone (0.5) — >1
    // narrows the effective vmin/vmax so faint departures stand out, <1 flattens it.
    const shellRange = shellMax - shellMin || 1;
    for (let v = 0; v < count; v += 1) {
        if (!Number.isFinite(values[v])) {
            colors[3 * v] = NO_DATA_RGB[0];
            colors[3 * v + 1] = NO_DATA_RGB[1];
            colors[3 * v + 2] = NO_DATA_RGB[2];
            continue;
        }
        const t = 0.5 + ((values[v] - shellMin) / shellRange - 0.5) * contrast;
        const rgb = sampleColormap(colormap, t < 0 ? 0 : t > 1 ? 1 : t);
        colors[3 * v] = rgb[0] / 255;
        colors[3 * v + 1] = rgb[1] / 255;
        colors[3 * v + 2] = rgb[2] / 255;
    }
    geometry.setAttribute('position', new THREE.BufferAttribute(world, 3));
    geometry.setAttribute('color', new THREE.BufferAttribute(colors, 3));
    geometry.computeVertexNormals();
    const material = new THREE.MeshBasicMaterial({
        vertexColors: true,
        transparent: true,
        opacity: 0.92,
        side: THREE.FrontSide
    });
    return new THREE.Mesh(geometry, material);
};

// Colormap texture for a 2D KDE projection. density is [gridFirst][gridSecond]
// over the projection's two principal axes; the texel grid is laid out so u runs
// along the first axis and v along the second, matching the wall plane's basis.
const projectionTexture = (projection, colormap) => {
    const density = projection.density;
    const nFirst = density.length;
    const nSecond = density[0] ? density[0].length : 0;
    if (!nFirst || !nSecond) return null;
    const canvas = document.createElement('canvas');
    canvas.width = nFirst;
    canvas.height = nSecond;
    const ctx = canvas.getContext('2d');
    const image = ctx.createImageData(nFirst, nSecond);
    const lut = getLut(colormap);
    const stops = lut.length / 3 - 1;
    const vmax = projection.vmax || 1;
    for (let i = 0; i < nFirst; i += 1) {
        for (let j = 0; j < nSecond; j += 1) {
            const value = Math.max(0, Math.min(1, density[i][j] / vmax));
            const lutIndex = Math.round(value * stops) * 3;
            // CanvasTexture flips vertically on upload, so row (nSecond-1-j) maps
            // to v = j: second axis then increases along the plane's local +Y.
            const pixel = ((nSecond - 1 - j) * nFirst + i) * 4;
            image.data[pixel] = lut[lutIndex];
            image.data[pixel + 1] = lut[lutIndex + 1];
            image.data[pixel + 2] = lut[lutIndex + 2];
            image.data[pixel + 3] = 255;
        }
    }
    ctx.putImageData(image, 0, 0);
    const texture = new THREE.CanvasTexture(canvas);
    texture.colorSpace = THREE.SRGBColorSpace;
    texture.needsUpdate = true;
    return texture;
};

// In-plane coordinate range [lo, hi] of a projection's two axes: its own sampled
// extent when it carries one (the per-axis box the engine evaluated it on),
// otherwise the display box.
const projectionRange = (projection, boxHalfWidths) => {
    const [first, second] = projection.axes;
    const e = projection.extent;
    return e && e.length === 4
        ? [e[0], e[1], e[2], e[3]]
        : [-boxHalfWidths[first], boxHalfWidths[first], -boxHalfWidths[second], boxHalfWidths[second]];
};

// Build the wall for one projection on the far face of the (cubic) display box
// along the axis not spanned by the projection (Maksim Eremenko's shadow-box
// layout). first/second index the projection's axes; the plane's local X →
// axes[first], local Y → axes[second], placed at -boxHalfWidth of the remaining
// axis and offset slightly outward so it sits just past the cloud. The density
// texture covers exactly the range the projection was evaluated on -- the
// per-axis box, which resolves a thin axis -- over a face-sized backing in the
// colormap's zero colour, so the face reads as one wall. Returns the meshes.
const makeProjectionWall = (projection, axes, mean, boxHalfWidths, colormap) => {
    const [first, second] = projection.axes;
    const third = 3 - first - second;
    const texture = projectionTexture(projection, colormap);
    if (!texture) return [];

    const xAxis = new THREE.Vector3(axes[first][0], axes[first][1], axes[first][2]);
    const yAxis = new THREE.Vector3(axes[second][0], axes[second][1], axes[second][2]);
    const normal = new THREE.Vector3().crossVectors(xAxis, yAxis).normalize();
    const offset = -(boxHalfWidths[third] + 0.06 * boxHalfWidths[third]);
    const place = (mesh, u, v) => {
        const position = new THREE.Vector3(
            mean[0] + offset * axes[third][0] + u * axes[first][0] + v * axes[second][0],
            mean[1] + offset * axes[third][1] + u * axes[first][1] + v * axes[second][1],
            mean[2] + offset * axes[third][2] + u * axes[first][2] + v * axes[second][2]
        );
        mesh.applyMatrix4(new THREE.Matrix4().makeBasis(xAxis, yAxis, normal).setPosition(position));
        return mesh;
    };

    // The texture is sRGB-tagged, so the backing's colour is given in sRGB too --
    // otherwise it would be read as linear and render visibly lighter.
    const zero = sampleColormap(colormap, 0);
    const backing = place(new THREE.Mesh(
        new THREE.PlaneGeometry(2 * boxHalfWidths[first], 2 * boxHalfWidths[second]),
        new THREE.MeshBasicMaterial({
            color: new THREE.Color().setRGB(zero[0] / 255, zero[1] / 255, zero[2] / 255, THREE.SRGBColorSpace),
            side: THREE.DoubleSide,
            transparent: true,
            opacity: 0.96,
            depthWrite: false
        })
    ), 0, 0);
    backing.renderOrder = 0;

    const [u0, u1, v0, v1] = projectionRange(projection, boxHalfWidths);
    const plane = place(new THREE.Mesh(
        new THREE.PlaneGeometry(u1 - u0, v1 - v0),
        new THREE.MeshBasicMaterial({
            map: texture,
            side: THREE.DoubleSide,
            transparent: true,
            opacity: 0.96,
            depthWrite: false
        })
    ), 0.5 * (u0 + u1), 0.5 * (v0 + v1));
    // Coplanar with the backing and neither writes depth: draw order decides.
    plane.renderOrder = 1;
    return [backing, plane];
};

// Marching-squares line segments of a 2D field at one level. Each cell yields 0,
// 1, or 2 segments; endpoints come back in continuous grid coordinates (fi along
// the first axis, fj along the second).
const contourSegments = (density, level) => {
    const nFirst = density.length;
    const nSecond = density[0] ? density[0].length : 0;
    const segments = [];
    for (let i = 0; i < nFirst - 1; i += 1) {
        for (let j = 0; j < nSecond - 1; j += 1) {
            const corners = [
                { fi: i, fj: j, v: density[i][j] },
                { fi: i + 1, fj: j, v: density[i + 1][j] },
                { fi: i + 1, fj: j + 1, v: density[i + 1][j + 1] },
                { fi: i, fj: j + 1, v: density[i][j + 1] }
            ];
            const crossings = [];
            for (const [a, b] of [[0, 1], [1, 2], [2, 3], [3, 0]]) {
                const ca = corners[a];
                const cb = corners[b];
                if ((ca.v < level) !== (cb.v < level)) {
                    const t = (level - ca.v) / (cb.v - ca.v);
                    crossings.push([ca.fi + (cb.fi - ca.fi) * t, ca.fj + (cb.fj - ca.fj) * t]);
                }
            }
            if (crossings.length === 2) {
                segments.push(crossings[0], crossings[1]);
            } else if (crossings.length === 4) {
                segments.push(crossings[0], crossings[1], crossings[2], crossings[3]);
            }
        }
    }
    return segments;
};

// Contour lines for one projection, drawn just in front of its wall so they read
// on top of the colormap (like the projected contours in Maksim's Plotly figure).
const makeProjectionContours = (projection, axes, mean, boxHalfWidths, color) => {
    const density = projection.density;
    const nFirst = density.length;
    const nSecond = density[0] ? density[0].length : 0;
    const vmax = projection.vmax || 0;
    if (!nFirst || !nSecond || vmax <= 0) return null;

    const [first, second] = projection.axes;
    const third = 3 - first - second;
    const [u0, u1, v0, v1] = projectionRange(projection, boxHalfWidths);
    const stepFirst = (u1 - u0) / Math.max(nFirst - 1, 1);
    const stepSecond = (v1 - v0) / Math.max(nSecond - 1, 1);
    // Sit the lines just inside the wall (toward the box interior).
    const wallOffset = -(boxHalfWidths[third] + 0.05 * boxHalfWidths[third]);

    const points = [];
    [0.1, 0.25, 0.4, 0.55, 0.7, 0.85].forEach((fraction) => {
        contourSegments(density, fraction * vmax).forEach(([fi, fj]) => {
            const pFirst = u0 + fi * stepFirst;
            const pSecond = v0 + fj * stepSecond;
            points.push(new THREE.Vector3(
                mean[0] + pFirst * axes[first][0] + pSecond * axes[second][0] + wallOffset * axes[third][0],
                mean[1] + pFirst * axes[first][1] + pSecond * axes[second][1] + wallOffset * axes[third][1],
                mean[2] + pFirst * axes[first][2] + pSecond * axes[second][2] + wallOffset * axes[third][2]
            ));
        });
    });
    if (!points.length) return null;
    const geometry = new THREE.BufferGeometry().setFromPoints(points);
    const material = new THREE.LineBasicMaterial({ color, transparent: true, opacity: 0.55, depthWrite: false });
    const lines = new THREE.LineSegments(geometry, material);
    // The contour lines and their wall are transparent and nearly coplanar, so a
    // plain distance sort makes the wall randomly draw over the lines and hide
    // them. renderOrder forces the lines to paint after the walls; depthTest stays
    // on, so the central isosurface/ellipsoid still occlude them correctly.
    lines.renderOrder = 2;
    return lines;
};

// Wireframe box around the sampling volume (±halfWidths in the PCA frame), so
// the wall projections read as the faces of a shadow box.
const makeBoundingBox = (axes, mean, halfWidths, color) => {
    const corners = [];
    for (const sx of [-1, 1]) {
        for (const sy of [-1, 1]) {
            for (const sz of [-1, 1]) {
                const p = [sx * halfWidths[0], sy * halfWidths[1], sz * halfWidths[2]];
                corners.push(new THREE.Vector3(
                    mean[0] + p[0] * axes[0][0] + p[1] * axes[1][0] + p[2] * axes[2][0],
                    mean[1] + p[0] * axes[0][1] + p[1] * axes[1][1] + p[2] * axes[2][1],
                    mean[2] + p[0] * axes[0][2] + p[1] * axes[1][2] + p[2] * axes[2][2]
                ));
            }
        }
    }
    // Corner index = ((sx>0)<<2) | ((sy>0)<<1) | (sz>0); connect Hamming-1 pairs.
    const edges = [];
    for (let a = 0; a < 8; a += 1) {
        for (let b = a + 1; b < 8; b += 1) {
            const diff = a ^ b;
            if (diff === 1 || diff === 2 || diff === 4) edges.push(corners[a], corners[b]);
        }
    }
    const geometry = new THREE.BufferGeometry().setFromPoints(edges);
    return new THREE.LineSegments(geometry, new THREE.LineBasicMaterial({ color, transparent: true, opacity: 0.35 }));
};

// Wireframe color for the p% thermal-ellipsoid reference cage, chosen from the
// controls bar. The cage is always drawn transparent, so whatever color is picked
// it never crowds the KDE shell / isosurface it wraps. The value feeds the 3D
// material and the viewport legend swatch.
const ELLIPSOID_COLOR_OPTIONS = [
    { value: '#b892ff', label: 'Violet' },
    { value: '#ff7a1a', label: 'Amber' },
    { value: '#ffffff', label: 'White' },
    { value: '#111111', label: 'Black' },
    { value: '#c3d4e6', label: 'Silver' },
    { value: '#8fd4ef', label: 'Cyan' }
];
// Violet reads well against the default (viridis) KDE shell.
const ELLIPSOID_COLOR = ELLIPSOID_COLOR_OPTIONS[0].value;
const ELLIPSOID_OPACITY = 0.4;

// Orthonormal display frame from the unit cell (Gram–Schmidt): e0 along a, e1 in the
// a–b plane, e2 = e0×e1. For an orthogonal cell this is exactly (â, b̂, ĉ); for an
// oblique cell it is a rectangular frame aligned to a, used ONLY to draw the crystal
// shadow-box and its wall projections (the a/b/c rods and the look-down-a/b/c camera
// use the true cell edges). Rows are the frame axes, matching the `axes` convention.
const orthonormalCrystalFrame = (unitCell) => {
    const norm = (v) => { const n = Math.hypot(v[0], v[1], v[2]) || 1; return [v[0] / n, v[1] / n, v[2] / n]; };
    const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
    const e0 = norm(unitCell[0]);
    const bDot = dot(unitCell[1], e0);
    const e1 = norm([unitCell[1][0] - bDot * e0[0], unitCell[1][1] - bDot * e0[1], unitCell[1][2] - bDot * e0[2]]);
    const e2 = norm(cross(e0, e1));
    return [e0, e1, e2];
};

const PROJECTION_META = [
    { key: 'pc12', label: 'PC1 – PC2' },
    { key: 'pc13', label: 'PC1 – PC3' },
    { key: 'pc23', label: 'PC2 – PC3' }
];

// Vertical field of view (deg) of the perspective camera. The orthographic
// camera's frustum is sized from it so switching projection preserves framing.
const CAMERA_FOV = 45;

// Size an orthographic camera so its view at `distance` matches a perspective
// camera of CAMERA_FOV at the same distance (same on-screen scale of the box).
const setOrthoFrustum = (camera, distance, aspect) => {
    const halfHeight = distance * Math.tan((CAMERA_FOV * Math.PI) / 360);
    const halfWidth = halfHeight * aspect;
    camera.left = -halfWidth;
    camera.right = halfWidth;
    camera.top = halfHeight;
    camera.bottom = -halfHeight;
};

// Place the main camera at `radius` along `dir` from the cloud mean, looking
// back at it, with `up` as the screen-up axis. Handles perspective and
// orthographic cameras alike (the latter gets a matched frustum + reset zoom).
const placeMainCamera = (camera, controls, kde, dir, up, aspect) => {
    const meanVec = new THREE.Vector3(kde.mean[0], kde.mean[1], kde.mean[2]);
    const axisLength = Math.max(...kde.halfWidths);
    const radius = axisLength * 4.3 || 1;
    // OrbitControls carries a damped orbit velocity after a drag, which its own
    // update() loop normally decays to zero over ~1 s. Flush it FIRST, with a
    // damping-off update() (that both applies and then zeroes the pending delta),
    // so none of that leftover rotation gets applied to the pose we are about to
    // set. Without this, a reframe fired before the glide settles — e.g. right
    // after loading a new run — lands rotated off the intended default.
    const damping = controls.enableDamping;
    controls.enableDamping = false;
    controls.update();
    // Now place the camera on the requested framing and commit it with zero velocity.
    controls.target.copy(meanVec);
    camera.up.set(up[0], up[1], up[2]);
    camera.position.copy(meanVec).addScaledVector(dir, radius);
    camera.near = radius / 100;
    camera.far = radius * 100;
    if (camera.isOrthographicCamera) {
        camera.zoom = 1;
        setOrthoFrustum(camera, radius, aspect);
    }
    camera.updateProjectionMatrix();
    controls.update();
    controls.enableDamping = damping;
};

// Point the main camera down the box body diagonal at a comfortable distance, so
// the three min-corner walls sit symmetrically at the back and the whole cube fits
// corner-on. `frameAxes` (rows) is the frame the shadow box is drawn in — the PCA
// axes in PC mode, the orthonormal crystal frame in crystal mode — so the default
// view adapts to whichever box is shown. Applied on a new site and by "Reset view".
const frameMainCamera = (camera, controls, kde, frameAxes, aspect = 1) => {
    const axes = frameAxes || kde.axes;
    const dir = new THREE.Vector3(
        axes[0][0] + axes[1][0] + axes[2][0],
        axes[0][1] + axes[1][1] + axes[2][1],
        axes[0][2] + axes[1][2] + axes[2][2]
    ).normalize();
    placeMainCamera(camera, controls, kde, dir, axes[2], aspect);
};

// Screen-up axis when looking straight down each principal axis: along PC1 or
// PC2, PC3 points up; along PC3, PC2 points up.
const VIEW_UP_AXIS = [2, 2, 1];

// Look straight down principal axis `axisIndex`, so its conjugate PC-plane faces
// the camera (the projection wall for that pair fills the frame).
const frameAlongAxis = (camera, controls, kde, axisIndex, aspect = 1) => {
    const axes = kde.axes;
    const dir = new THREE.Vector3(
        axes[axisIndex][0], axes[axisIndex][1], axes[axisIndex][2]
    ).normalize();
    placeMainCamera(camera, controls, kde, dir, axes[VIEW_UP_AXIS[axisIndex]], aspect);
};

// Screen-up choice when looking down each crystallographic axis (a→c up, b→c up,
// c→b up), mirroring VIEW_UP_AXIS for the PC frame.
const CELL_VIEW_UP_AXIS = [2, 2, 1];

// Look straight down crystallographic axis `axisIndex` (a/b/c). The up vector is a
// neighbouring cell edge with its component along the view direction removed, so an
// oblique (non-orthogonal) cell still gives a stable, non-degenerate framing.
const frameAlongCellAxis = (camera, controls, kde, unitCell, axisIndex, aspect = 1) => {
    const dir = new THREE.Vector3(
        unitCell[axisIndex][0], unitCell[axisIndex][1], unitCell[axisIndex][2]
    ).normalize();
    const upIndex = CELL_VIEW_UP_AXIS[axisIndex];
    const up = new THREE.Vector3(unitCell[upIndex][0], unitCell[upIndex][1], unitCell[upIndex][2]);
    up.addScaledVector(dir, -up.dot(dir));   // Gram–Schmidt against the view direction
    if (up.lengthSq() < 1e-10) {
        up.set(0, 1, 0);
        if (Math.abs(up.dot(dir)) > 0.99) up.set(1, 0, 0);
        up.addScaledVector(dir, -up.dot(dir));
    }
    up.normalize();
    placeMainCamera(camera, controls, kde, dir, [up.x, up.y, up.z], aspect);
};

export default function PcaKdePage({ directory, localRun, modelSave, saveNotice, onSitesChange, dataEpoch = 0 }) {
    const [volume, setVolume] = useState(null);
    const [kdeError, setKdeError] = useState(null);
    const [loadingKde, setLoadingKde] = useState(false);

    const [grid, setGrid] = useState(DEFAULTS.grid);
    const [bw, setBw] = useState(DEFAULTS.bw);
    const [extent, setExtent] = useState(DEFAULTS.extent);
    // Fold-and-cluster distance (Å) used only when the loaded file has no reference-
    // site/cell columns and its sites must be reconstructed (see the PCA worker).
    const [clusterThreshold, setClusterThreshold] = useState(DEFAULTS.clusterThreshold);
    const [probability, setProbability] = useState(DEFAULTS.probability);
    const [isoPercent, setIsoPercent] = useState(DEFAULTS.isoPercent);
    const [colormap, setColormap] = useState(DEFAULTS.colormap);
    // The KDE shell has its own colormap so it can be read independently of the
    // wall projections / isosurface (which use `colormap`).
    const [shellColormap, setShellColormap] = useState(DEFAULTS.shellColormap);
    // Contrast gain for the shell colormap: a single knob that tightens (>1) or
    // loosens (<1) the effective vmin/vmax around the shell's mid-tone.
    const [shellContrast, setShellContrast] = useState(DEFAULTS.shellContrast);
    const [ellipsoidColor, setEllipsoidColor] = useState(ELLIPSOID_COLOR);
    const [showEllipsoid, setShowEllipsoid] = useState(true);
    // The KDE shell is the default density view; it and the isosurface are mutually
    // exclusive (the shell shows the same density from the outside), so the
    // isosurface starts off.
    const [showSurface, setShowSurface] = useState(false);
    const [showProjections, setShowProjections] = useState(true);
    const [showEllipsoidKde, setShowEllipsoidKde] = useState(true);
    // The reference frame for the main viewport: 'pc' (principal axes) or 'crystal'
    // (unit-cell a/b/c). One switch drives the triad, the shadow-box wall projections,
    // and the camera-snap axes together. Defaults to PC — the native analysis frame.
    const [axisFrame, setAxisFrame] = useState('pc');
    const [perspective, setPerspective] = useState(true);
    // Which axis the camera is snapped to look down: { frame: 'pc' | 'cell', index }
    // or null (free / the default diagonal view). Drives the view-button highlight.
    const [snappedView, setSnappedView] = useState(null);

    const pageRef = useRef(null);
    const mountRef = useRef(null);
    const sceneRef = useRef(null);
    const view = useSceneRenderer(sceneRef);
    const { build, open, close, restoreCamera, forgetCamera, assertDrawn } = view;
    const framedRefRef = useRef(null);
    const framedDatasetRef = useRef(null);

    const staticMode = isStaticMode();

    // Shared site-cloud plumbing (text loading, worker/API routing, per-site
    // ellipsoid table, selected site) — the same hook the Orientation page uses.
    const {
        sites,
        sitesError,
        modelChanged,
        loadingSites,
        selectedRef,
        setSelectedRef,
        selectedEllipsoid,
        requestPca,
        localFile,
        rmc6fText,
        ready,
        unitCell,
        datasetKey
    } = useSiteCloud({ directory, localRun, modelSave, probability, clusterThreshold, dataEpoch, pageRef });

    const mismatch = !matchesSave(sites?.modelSave ?? modelSave, volume);
    const kde = mismatch ? null : volume;

    // --- Load the KDE volume for the selected site. ---------------------------
    useEffect(() => {
        // Not ready (the static build with no run open): nothing to ask.
        // eslint-disable-next-line react-hooks/set-state-in-effect
        if (selectedRef == null || !ready) { setVolume(null); setKdeError(null); return undefined; }
        if (localFile && !rmc6fText) return undefined;
        setLoadingKde(true);
        setKdeError(null);
        // cubicBox keeps all three axes on one scale, so the wall
        // projections come out the same size (Maksim's cubic layout).
        const params = { referenceNumber: selectedRef, grid, bw, extent, probability, clusterThreshold, cubicBox: true, projections: true };
        return readServer(() => requestPca('kde', params).then(usable('kde')), {
            pageRef,
            onAnswer: (data) => {
                // Silent view reset on a genuinely new run: null the framing marker
                // right before storing THIS fresh volume, so the rebuild effect
                // reframes to the default against it — never a stale one — even when
                // the new run's first site shares a reference number with the old.
                // Site and slider changes keep datasetKey (and a Live Data refresh
                // reuses the same runId), so those never trigger this reset.
                if (framedDatasetRef.current !== datasetKey) {
                    framedDatasetRef.current = datasetKey;
                    framedRefRef.current = null;
                }
                setVolume(data);
                setKdeError(null);
                setLoadingKde(false);
            },
            onFailure: (error) => {
                setLoadingKde(false);
                // Changing the cluster distance re-clusters and re-numbers the sites, so
                // the KDE effect can momentarily request a reference number the new
                // clustering dropped. That self-heals when the reloaded sites re-pick a
                // valid site, so keep the current volume and don't surface the transient.
                if (/Unknown reference number/i.test(error.message || '')) return;
                setVolume(null);
                setKdeError(error.message);
            }
        });
    }, [requestPca, ready, localFile, rmc6fText, selectedRef, grid, bw, extent, probability, clusterThreshold, datasetKey]);

    const elementColors = useMemo(
        () => buildElementColors(sites?.elements ?? [], speciesCounts(sites?.sites)),
        [sites]
    );

    // Where each principal axis points in the crystal: its angle to a, b, c and the
    // crystallographic direction [u v w] it runs along. Both the PCA axes and the
    // cell vectors are already in the shared Cartesian frame, so this is exact.
    // null when the file carries no lattice metadata — the column is then dropped.
    const crystalOrientation = useMemo(
        () => (selectedEllipsoid && unitCell
            ? crystalOrientationRows(selectedEllipsoid.axes, unitCell)
            : null),
        [selectedEllipsoid, unitCell]
    );

    // The p% shell pokes out of the sampled KDE box when a semi-axis k(p)·σ_a exceeds
    // the box half-width along that axis; those vertices are painted grey (no data).
    // Report the Box (in the slider's σ units, rounded up to its 0.5 step) that
    // would contain it, so the grey is explained rather than mistaken for density.
    const shellBoxNeeded = useMemo(() => {
        if (!kde || !selectedEllipsoid?.semiAxes || !showEllipsoidKde) return null;
        const ratio = Math.max(...selectedEllipsoid.semiAxes.map(
            (semi, a) => semi / (kde.halfWidths[a] || Number.POSITIVE_INFINITY)
        ));
        if (!(ratio > 1 + 1e-9)) return null;
        return Math.ceil(kde.extent * ratio * 2) / 2;
    }, [kde, selectedEllipsoid, showEllipsoidKde]);

    // Crystal-frame shadow box + wall projections: an orthonormal frame from the unit
    // cell and the marginals of the current KDE volume on its three planes (line
    // integrals through the volume, projectVolumeOntoFrame). The frame is always
    // available (the camera framing needs it); the walls are computed only while the
    // viewport is in crystal mode.
    const crystalDisplay = useMemo(() => {
        if (!kde || !unitCell) return null;
        const frame = orthonormalCrystalFrame(unitCell);
        const half = Math.max(...kde.halfWidths);
        const projections = axisFrame === 'crystal' ? projectVolumeOntoFrame(kde, frame, half, kde.grid) : null;
        return { frame, halfWidths: [half, half, half], projections };
    }, [kde, unitCell, axisFrame]);

    // Current aspect ratio of the main canvas, needed to size the orthographic
    // frustum when (re)framing.
    const mainAspect = () => {
        const mount = mountRef.current;
        return mount && mount.clientHeight ? mount.clientWidth / mount.clientHeight : 1;
    };

    // Re-apply the default (diagonal) framing to the main panel on demand (the
    // user may have orbited/zoomed away). No-op until a volume is loaded.
    const resetMainView = useCallback(() => {
        const handle = sceneRef.current;
        if (handle && kde) {
            const frameAxes = axisFrame === 'crystal' && crystalDisplay ? crystalDisplay.frame : kde.axes;
            frameMainCamera(handle.camera, handle.controls, kde, frameAxes, mainAspect());
            setSnappedView(null);
        }
    }, [kde, axisFrame, crystalDisplay]);

    // Snap the camera to look straight down a principal axis (PC1/PC2/PC3).
    const lookAlong = useCallback((axisIndex) => {
        const handle = sceneRef.current;
        if (!handle || !kde) return;
        frameAlongAxis(handle.camera, handle.controls, kde, axisIndex, mainAspect());
        setSnappedView({ frame: 'pc', index: axisIndex });
    }, [kde]);

    // Snap the camera to look straight down a crystallographic axis (a/b/c).
    const lookAlongCell = useCallback((axisIndex) => {
        const handle = sceneRef.current;
        if (!handle || !kde || !unitCell) return;
        frameAlongCellAxis(handle.camera, handle.controls, kde, unitCell, axisIndex, mainAspect());
        setSnappedView({ frame: 'cell', index: axisIndex });
    }, [kde, unitCell]);

    // Switch the viewport reference frame (PC ↔ crystal). Reframe to that frame's
    // default view (its box corner-on) so the newly-oriented box is always well
    // framed, and clear any snapped axis view.
    const selectFrame = useCallback((frame) => {
        setAxisFrame(frame);
        setSnappedView(null);
        const handle = sceneRef.current;
        if (handle && kde) {
            const frameAxes = frame === 'crystal' && crystalDisplay ? crystalDisplay.frame : kde.axes;
            frameMainCamera(handle.camera, handle.controls, kde, frameAxes, mainAspect());
        }
    }, [kde, crystalDisplay]);

    // --- The AI Copilot's handle on the density viewport (viewer3d.js). The
    // scene is in the crystal's Cartesian frame (the PC/crystal switch changes
    // the walls and triad, not the coordinates); a turn keeps the framed
    // distance and pivots on the cloud mean.
    useCopilotViewer('pca-density', {
        orbit: {
            getHandle: () => sceneRef.current,
            getCell: () => unitCell,
            onReset: () => resetMainView()
        },
        ready: () => Boolean(kde && sceneRef.current) && !loadingKde,
        settled: (ref) => Boolean(kde) && !loadingKde
            && (kde.referenceNumber ?? selectedRef) === ref && framedRefRef.current === ref,
        pcaAxes: () => selectedEllipsoid?.axes || kde?.axes || null,
        describe: (orbit) => ({ ...(orbit.describe() || {}), site: selectedRef }),
        lookAlong: (direction, up, orbit) => {
            const done = orbit.lookAlong(direction, up);
            if (done) setSnappedView(null);
            return done;
        },
        sites: () => (sites?.sites || []).map((site) => ({ ref: site.referenceNumber, element: site.element })),
        selectSite: (ref) => {
            if (!sites?.sites.some((site) => site.referenceNumber === ref)) return false;
            setSelectedRef(ref);
            return true;
        }
    });

    // Toggle the main viewport between perspective and orthographic projection,
    // preserving the current orientation (the scene handle swaps the camera).
    const applyPerspective = useCallback((value) => {
        setPerspective(value);
        sceneRef.current?.setProjection?.(value);
    }, []);

    // Export the current main-panel figure as PNG. Standard reads the live canvas
    // (preserveDrawingBuffer keeps it readable); high quality re-renders the same
    // frame at 3× pixel ratio, captures, then restores.
    const saveMainView = useCallback(async (format) => {
        const handle = sceneRef.current;
        // A save that cannot happen says so (SaveMenu lists it), never passes as done.
        assertDrawn();
        if (!handle) throw new Error('Nothing to save yet: the view has not been drawn');
        const { renderer, scene, camera } = handle;
        const name = selectedEllipsoid
            ? `PCA_Ellipsoid_${selectedEllipsoid.element}_site${selectedEllipsoid.referenceNumber}`
            : 'PCA_Ellipsoid';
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

    // Publish the per-site ellipsoid table upward (App → AI Copilot), so the
    // assistant can reason about the thermal displacements once this page has
    // computed them. Follows the current dataset, and clears on error/reset.
    useEffect(() => {
        onSitesChange?.(sites);
    }, [sites, onSitesChange]);

    // --- Three.js scene: build once, keep a handle for updates. ---------------
    useEffect(() => {
        const mount = mountRef.current;
        if (!mount) return undefined;
        const width = mount.clientWidth || 640;
        const height = mount.clientHeight || 520;

        const scene = new THREE.Scene();
        // Two cameras share the scene: a perspective one (default) and an
        // orthographic one (parallel projection, no foreshortening — useful for
        // comparing the KDE isosurface against the harmonic ellipsoid). The
        // projection toggle swaps which is active; `camera`/`controls` are `let`
        // so the animate loop and handle always read the live pair.
        const perspectiveCamera = new THREE.PerspectiveCamera(CAMERA_FOV, width / height, 0.001, 1000);
        perspectiveCamera.position.set(0.6, 0.5, 0.9);
        const orthographicCamera = new THREE.OrthographicCamera(-1, 1, 1, -1, 0.001, 1000);
        let camera = perspectiveCamera;
        // preserveDrawingBuffer keeps the rendered frame readable so the figure
        // can be captured for PNG export at any time.
        const renderer = open({ antialias: true, alpha: true, preserveDrawingBuffer: true });
        if (!renderer) return undefined;
        renderer.setPixelRatio(window.devicePixelRatio || 1);
        renderer.setSize(width, height);
        mount.appendChild(renderer.domElement);

        let controls = new OrbitControls(camera, renderer.domElement);
        controls.enableDamping = true;
        controls.dampingFactor = 0.12;

        scene.add(new THREE.AmbientLight(0xffffff, 0.65));
        const key = new THREE.DirectionalLight(0xffffff, 0.8);
        key.position.set(1, 1, 1);
        scene.add(key);
        const fill = new THREE.DirectionalLight(0xffffff, 0.35);
        fill.position.set(-1, -0.5, -1);
        scene.add(fill);

        const surfaceGroup = new THREE.Group();
        const ellipsoidGroup = new THREE.Group();
        const axesGroup = new THREE.Group();
        const crystalAxesGroup = new THREE.Group();
        const wallsGroup = new THREE.Group();
        scene.add(wallsGroup, surfaceGroup, ellipsoidGroup, axesGroup, crystalAxesGroup);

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

        const handleResize = () => {
            const w = mount.clientWidth || width;
            const h = mount.clientHeight || height;
            if (w === 0 || h === 0) return;
            const aspect = w / h;
            perspectiveCamera.aspect = aspect;
            perspectiveCamera.updateProjectionMatrix();
            // Keep the ortho camera's vertical extent; recompute the horizontal
            // half-width from the new aspect so a resize doesn't stretch the view.
            const halfHeight = orthographicCamera.top || 1;
            orthographicCamera.left = -halfHeight * aspect;
            orthographicCamera.right = halfHeight * aspect;
            orthographicCamera.updateProjectionMatrix();
            renderer.setSize(w, h);
        };
        window.addEventListener('resize', handleResize);
        // Track the mount itself so the canvas follows the panel's aspect-ratio
        // box and the responsive column layout, not just window resizes.
        const resizeObserver = new ResizeObserver(handleResize);
        resizeObserver.observe(mount);

        const handle = { scene, camera, renderer, controls, surfaceGroup, ellipsoidGroup, axesGroup, crystalAxesGroup, wallsGroup };

        // Swap the active camera between perspective and orthographic while keeping
        // the current orientation, distance, and pivot, so the toggle looks like a
        // pure projection change. Rebuilds OrbitControls on the new camera so its
        // up-vector bookkeeping is correct for the swapped type.
        handle.setProjection = (usePerspective) => {
            const next = usePerspective ? perspectiveCamera : orthographicCamera;
            if (next === camera) return;
            const target = controls.target.clone();
            const distance = camera.position.distanceTo(target);
            const w = mount.clientWidth || width;
            const h = mount.clientHeight || height;
            const aspect = h ? w / h : 1;
            next.up.copy(camera.up);
            next.position.copy(camera.position);
            next.near = camera.near;
            next.far = camera.far;
            if (next.isOrthographicCamera) {
                next.zoom = 1;
                setOrthoFrustum(next, distance, aspect);
            } else {
                next.aspect = aspect;
            }
            next.updateProjectionMatrix();
            next.lookAt(target);
            const previousControls = controls;
            const nextControls = new OrbitControls(next, renderer.domElement);
            nextControls.enableDamping = true;
            nextControls.dampingFactor = 0.12;
            nextControls.target.copy(target);
            previousControls.dispose();
            nextControls.update();
            camera = next;
            controls = nextControls;
            handle.camera = camera;
            handle.controls = controls;
        };

        sceneRef.current = handle;

        return () => {
            cancelAnimationFrame(animationId);
            window.removeEventListener('resize', handleResize);
            resizeObserver.disconnect();
            controls.dispose();
            close(renderer);
            sceneRef.current = null;
        };
    }, [build, open, close]);

    // --- Rebuild the isosurface, ellipsoid, and axis triad when data changes. --
    useEffect(() => {
        const handle = sceneRef.current;
        if (!handle) return;
        const { surfaceGroup, ellipsoidGroup, axesGroup, crystalAxesGroup, wallsGroup, camera, controls } = handle;

        const dispose = (group) => {
            while (group.children.length) {
                const child = group.children.pop();
                child.geometry?.dispose();
                // Wall planes and axis-label sprites carry a CanvasTexture to release.
                child.material?.map?.dispose();
                child.material?.dispose();
                group.remove(child);
            }
        };
        dispose(surfaceGroup);
        dispose(ellipsoidGroup);
        dispose(axesGroup);
        dispose(crystalAxesGroup);
        dispose(wallsGroup);
        // No volume (a failed request, e.g. a zero-spread site, or no site): leave the
        // scene empty rather than keep drawing the previous site's density.
        if (!kde) return;

        const axes = kde.axes;
        const mean = kde.mean;
        const axisCoords = kde.axisCoords;
        const gridN = kde.grid;
        const halfWidths = kde.halfWidths;

        // Density projections on the far walls + a wireframe cage (Maksim Eremenko's
        // shadow-box layout). In crystal mode the box + walls switch to the orthonormal
        // crystal frame, with the density re-binned onto the a/b/c planes; in PC mode
        // they stay in the principal-axis frame the volume was computed in.
        // The display box is a cube (kde.boxHalfWidths) while the volume and its PC
        // walls were sampled on the per-axis box (kde.halfWidths), which resolves
        // a thin axis; each wall texture covers its own sampled range on the face.
        const useCrystalBox = axisFrame === 'crystal' && crystalDisplay;
        const boxAxes = useCrystalBox ? crystalDisplay.frame : axes;
        const cube = Math.max(...halfWidths);
        const boxHalfWidths = useCrystalBox
            ? crystalDisplay.halfWidths
            : (kde.boxHalfWidths ?? [cube, cube, cube]);
        const boxProjections = useCrystalBox ? crystalDisplay.projections : kde.projections;
        if (showProjections && boxProjections) {
            wallsGroup.add(makeBoundingBox(boxAxes, mean, boxHalfWidths, 0x8a97a8));
            PROJECTION_META.forEach(({ key }) => {
                const projection = boxProjections[key];
                if (!projection) return;
                makeProjectionWall(projection, boxAxes, mean, boxHalfWidths, colormap)
                    .forEach((mesh) => wallsGroup.add(mesh));
                const contours = makeProjectionContours(projection, boxAxes, mean, boxHalfWidths, 0xeef3f8);
                if (contours) wallsGroup.add(contours);
            });
        }

        // Isosurface at the enclosed-mass threshold from the slider.
        const massLevel = kde.massLevels?.[isoPercent]?.level ?? (kde.vmax * (1 - isoPercent / 100));
        if (showSurface && massLevel > 0) {
            const field = kde.density instanceof Float64Array || Array.isArray(kde.density)
                ? kde.density
                : Float64Array.from(kde.density);
            const surface = marchingCubes(field, gridN, gridN, gridN, massLevel);
            if (surface.count > 0) {
                const cartesian = new Float32Array(surface.positions.length);
                const tmp = [0, 0, 0];
                for (let v = 0; v < surface.count; v += 1) {
                    pcaVertexToCartesian(
                        surface.positions[3 * v], surface.positions[3 * v + 1], surface.positions[3 * v + 2],
                        axisCoords, axes, mean, tmp
                    );
                    cartesian[3 * v] = tmp[0];
                    cartesian[3 * v + 1] = tmp[1];
                    cartesian[3 * v + 2] = tmp[2];
                }
                const geometry = new THREE.BufferGeometry();
                geometry.setAttribute('position', new THREE.BufferAttribute(cartesian, 3));
                geometry.computeVertexNormals();
                const rgb = sampleColormap(colormap, 0.72);
                const material = new THREE.MeshPhongMaterial({
                    color: new THREE.Color(rgb[0] / 255, rgb[1] / 255, rgb[2] / 255),
                    transparent: true,
                    opacity: 0.55,
                    side: THREE.DoubleSide,
                    shininess: 40
                });
                surfaceGroup.add(new THREE.Mesh(geometry, material));
            }
        }

        // Optional: paint the KDE density onto the p% ellipsoid surface. Drawn
        // before the wireframe so, when both are on, the cage sits on top.
        if (showEllipsoidKde && selectedEllipsoid) {
            ellipsoidGroup.add(
                makeEllipsoidKdeSurface(selectedEllipsoid.semiAxes, axes, mean, kde, shellColormap, shellContrast)
            );
        }

        // p% thermal ellipsoid: unit sphere scaled by the semi-axes, oriented by
        // the principal axes. This is the harmonic reference the KDE isosurface
        // is compared against -- where they differ, the motion is anharmonic.
        if (showEllipsoid && selectedEllipsoid) {
            const semi = selectedEllipsoid.semiAxes;
            const sphere = new THREE.SphereGeometry(1, 48, 32);
            const orientation = new THREE.Matrix4().set(
                axes[0][0], axes[1][0], axes[2][0], 0,
                axes[0][1], axes[1][1], axes[2][1], 0,
                axes[0][2], axes[1][2], axes[2][2], 0,
                0, 0, 0, 1
            );
            const scaleMatrix = new THREE.Matrix4().makeScale(semi[0], semi[1], semi[2]);
            const model = orientation.multiply(scaleMatrix);
            model.setPosition(mean[0], mean[1], mean[2]);
            // Always a translucent cage, so it never crowds the KDE shell / isosurface.
            const material = new THREE.MeshBasicMaterial({
                color: new THREE.Color(ellipsoidColor),
                wireframe: true,
                transparent: true,
                opacity: ELLIPSOID_OPACITY
            });
            const mesh = new THREE.Mesh(sphere, material);
            mesh.applyMatrix4(model);
            ellipsoidGroup.add(mesh);
        }

        // Axis triad for the active frame: the principal axes (PC1 red, PC2 green,
        // PC3 blue) or the crystallographic a/b/c edges, from the centre out to the
        // box faces. Thin rods so they read without dominating.
        const axisLength = Math.max(...kde.halfWidths);
        const meanVec = new THREE.Vector3(mean[0], mean[1], mean[2]);
        if (axisFrame === 'crystal' && unitCell) {
            buildCrystalAxes(meanVec, unitCell, axisLength, axisLength * 0.01)
                .forEach((obj) => crystalAxesGroup.add(obj));
        } else {
            buildAxisTriad(meanVec, axes, axisLength, axisLength * 0.012)
                .forEach((rod) => axesGroup.add(rod));
        }

        // Reframe to the default view only when the displayed volume is for a new
        // site or a new run, so sweeping a slider or toggling a layer doesn't yank
        // the view. framedRefRef tracks the site the camera is framed for; loadKde
        // resets it to null on a new run so this fires there too, even when the new
        // run's first site shares a reference number with the old one. frameMainCamera
        // is deterministic (it neutralizes orbit momentum), so it lands cleanly even
        // when this runs while the panel is off-screen after a load.
        const kdeRef = kde.referenceNumber ?? selectedRef;
        if (framedRefRef.current !== kdeRef) {
            const m = mountRef.current;
            const frameAxes = axisFrame === 'crystal' && crystalDisplay ? crystalDisplay.frame : kde.axes;
            frameMainCamera(camera, controls, kde, frameAxes, m && m.clientHeight ? m.clientWidth / m.clientHeight : 1);
            framedRefRef.current = kdeRef;
            forgetCamera();
            // A fresh diagonal framing supersedes any snapped axis view.
            // eslint-disable-next-line react-hooks/set-state-in-effect
            setSnappedView(null);
        } else {
            // Same site: keep the pivot and clip planes synced to the current volume
            // without moving the user's camera.
            const radius = axisLength * 4.3 || 1;
            controls.target.copy(meanVec);
            camera.near = radius / 100;
            camera.far = radius * 100;
            camera.updateProjectionMatrix();
            controls.update();
        }
    }, [kde, isoPercent, colormap, shellColormap, shellContrast, ellipsoidColor, showEllipsoid, showSurface, showProjections, showEllipsoidKde, axisFrame, crystalDisplay, unitCell, selectedEllipsoid, selectedRef, build, forgetCamera]);

    // "Draw again" after a lost context: the camera of before, last of all. A
    // new scene starts in perspective.
    useEffect(() => {
        restoreCamera((handle) => handle.setProjection(perspective));
    }, [build, restoreCamera, perspective]);

    const isoMassLevel = kde?.massLevels?.[isoPercent]?.level;
    // For a reconstructed site, compare its member count against the one-per-cell
    // expectation: an exact match is a clean crystallographic site, a larger count
    // means atoms that don't separate at this distance (close/merged sites or an
    // orientationally-disordered shell), and a smaller one means it fragmented.
    const siteTag = selectedEllipsoid?.copiesPerCell
        ? {
            count: selectedEllipsoid.count,
            per: selectedEllipsoid.copiesPerCell,
            clean: selectedEllipsoid.count === selectedEllipsoid.copiesPerCell,
            status: selectedEllipsoid.count === selectedEllipsoid.copiesPerCell
                ? 'clean site'
                : selectedEllipsoid.count > selectedEllipsoid.copiesPerCell
                    ? 'merged / disordered'
                    : 'fragmented — raise the distance'
        }
        : null;
    const noRun = staticMode && !localFile;

    // Which principal axes are resolved from their neighbours (eigenvalue gap above
    // three standard errors). Older payloads without the flag count as resolved.
    const axisResolved = [0, 1, 2].map((i) => selectedEllipsoid?.axisResolved?.[i] ?? true);

    // The page's Problems section: a site table that failed, atoms the parser
    // skipped (the sites are built from the rest), a 3D volume that failed (its
    // card keeps the badge too).
    useIssue('sites', sitesError, { source: 'Sites' });
    useIssue('sites-atoms-skipped', sitesError ? null : sites?.parseWarning, { severity: 'warning', source: 'Atoms skipped' });
    useLabelIssues('sites-labels', sitesError ? null : sites, kde);
    useIssue('kde', kdeError, { source: '3D view' });

    return (
        <Page as="div" column ref={pageRef}>
            <PageIssues />
            {(modelChanged || (sites && mismatch && !loadingSites && !loadingKde)) && saveNotice}
            <ControlsBar>
                {/* Site & KDE sampling */}
                <ControlGroup label="Site and sampling">
                    <Control
                        label={(
                            <>
                                Site
                                <InfoBadge label="About the site picker">
                                    <p>
                                        Each reference site (an RMCProfile reference number) is one
                                        crystallographic position. Its cloud of per-atom displacements about
                                        the average structure is analysed by PCA to give the thermal ellipsoid.
                                    </p>
                                </InfoBadge>
                            </>
                        )}
                    >
                        <select className="ui-select"
                            value={selectedRef ?? ''}
                            onChange={(event) => setSelectedRef(Number(event.target.value))}
                            disabled={!sites}
                            aria-label="Site"
                        >
                            {sites?.sites.map((site) => (
                                <option key={site.referenceNumber} value={site.referenceNumber}>
                                    {`#${site.referenceNumber} ${siteLabel(site)} — U=${numberFormat(site.uIso, 4)} Å²`}
                                    {site.copiesPerCell ? ` (${site.count}/${site.copiesPerCell})` : ''}
                                </option>
                            ))}
                        </select>
                    </Control>
                    <Control label="Grid">
                        <select className="ui-select" value={grid} onChange={(event) => setGrid(Number(event.target.value))} aria-label="Grid size">
                            {GRID_OPTIONS.map((value) => <option key={value} value={value}>{`${value}³`}</option>)}
                        </select>
                    </Control>
                    <Control label="Bandwidth">
                        <select className="ui-select" value={bw} onChange={(event) => setBw(event.target.value)} aria-label="Bandwidth rule">
                            {BW_OPTIONS.map((option) => <option key={option.value} value={option.value}>{option.label}</option>)}
                        </select>
                    </Control>
                    <Control label="Box" value={<>{extent.toFixed(1)}σ</>}>
                        <input
                            className="ui-range"
                            type="range" min="2" max="5" step="0.5"
                            value={extent} onChange={(event) => setExtent(Number(event.target.value))}
                            aria-label="Box half-width in sigma"
                        />
                    </Control>
                    <Switch
                        label="Projections"
                        checked={showProjections}
                        onChange={(event) => setShowProjections(event.target.checked)}
                        inputProps={{ 'aria-label': 'Show wall projections' }}
                    />
                    {sites?.reconstructed && (
                        <Control
                            label={(
                                <>
                                    Cluster
                                    <InfoBadge label="About site clustering">
                                        <p>
                                            This file carries no reference-site or cell columns, so sites are
                                            rebuilt by folding every atom into one unit cell and grouping atoms
                                            of the same element within this distance. Each site should gather one
                                            copy per supercell image; the count beside a site (e.g. 27/27) is its
                                            members against that expected number. Raise the distance to merge
                                            over-split sites, lower it to separate ones that ran together.
                                        </p>
                                    </InfoBadge>
                                </>
                            )}
                            value={<>{clusterThreshold.toFixed(1)} Å</>}
                        >
                            <input
                                className="ui-range"
                                type="range" min="0.4" max="2.5" step="0.1"
                                value={clusterThreshold} onChange={(event) => setClusterThreshold(Number(event.target.value))}
                                aria-label="Site clustering distance in Angstrom"
                            />
                        </Control>
                    )}
                </ControlGroup>

                {/* Ellipsoid — the wireframe reference and the KDE density painted on it
                    (two aspects of the same surface, so they share one control group). */}
                <ControlGroup label="Ellipsoid and density shell">
                    <Switch
                        label="Wireframe"
                        checked={showEllipsoid}
                        onChange={(event) => setShowEllipsoid(event.target.checked)}
                        inputProps={{ 'aria-label': 'Show ellipsoid wireframe' }}
                    />
                    <Control label="Color">
                        <i className="ui-color-dot" style={{ background: ellipsoidColor }} aria-hidden="true" />
                        <select className="ui-select"
                            value={ellipsoidColor}
                            onChange={(event) => setEllipsoidColor(event.target.value)}
                            aria-label="Ellipsoid wireframe color"
                        >
                            {ELLIPSOID_COLOR_OPTIONS.map((option) => (
                                <option key={option.value} value={option.value}>{option.label}</option>
                            ))}
                        </select>
                    </Control>
                    {/* The InfoBadge is a sibling of the toggle label, not inside it, so the
                        "?" never sits inside the switch's clickable area (an interactive
                        element nested in a <label> makes the toggle click ambiguous). */}
                    <Control
                        as="div"
                        label={(
                            <>
                                Shell
                                <InfoBadge label="About the KDE shell" align="end">
                                    <p>
                                        Paints the KDE density onto the ellipsoid surface. For a Gaussian
                                        site the ellipsoid is a level set of the density, so only a
                                        systematic pattern &mdash; hot or cold caps along an axis, a band
                                        &mdash; marks where the real density departs from the harmonic
                                        ellipsoid.
                                    </p>
                                    <p>
                                        The colours are stretched to the shell&rsquo;s own range, and a
                                        finite cloud (10³ copies) shows sampling-noise patches of tens of
                                        percent even when it is perfectly Gaussian: read the size of a
                                        departure from Non-Gaussianity, not from the colours. Grey marks
                                        shell outside the sampled box (no data).
                                    </p>
                                    <p>
                                        It shows the same density as the isosurface from the outside, so the
                                        two switch off each other.
                                    </p>
                                </InfoBadge>
                            </>
                        )}
                    >
                        <Switch
                            bare
                            checked={showEllipsoidKde}
                            onChange={(event) => {
                                const on = event.target.checked;
                                setShowEllipsoidKde(on);
                                if (on) setShowSurface(false);
                            }}
                            inputProps={{ 'aria-label': 'Show KDE density shell' }}
                        />
                    </Control>
                    <Control label="Colormap">
                        <select className="ui-select" value={shellColormap} onChange={(event) => setShellColormap(event.target.value)} aria-label="KDE shell colormap">
                            {COLORMAP_NAMES.map((name) => <option key={name} value={name}>{name}</option>)}
                        </select>
                    </Control>
                    <Control
                        label={(
                            <>
                                Level
                                <InfoBadge label="About the ellipsoid level">
                                    <p>
                                        The enclosed-probability level drawn as the thermal-ellipsoid
                                        wireframe. 50% is the crystallographic convention. Compare it with
                                        the isosurface only at the same level (both default to 50%).
                                    </p>
                                </InfoBadge>
                            </>
                        )}
                        value={<>{Math.round(probability * 100)}%</>}
                    >
                        <input
                            className="ui-range"
                            type="range" min="0.1" max="0.99" step="0.01"
                            value={probability} onChange={(event) => setProbability(Number(event.target.value))}
                            aria-label="Ellipsoid probability"
                        />
                    </Control>
                    <Control
                        label={(
                            <>
                                Contrast
                                <InfoBadge label="About the shell contrast" align="end">
                                    <p>
                                        Stretches the shell colormap around its mid-tone: higher values
                                        push the effective range (vmin/vmax) together so faint departures
                                        from the ellipsoid stand out, lower values flatten it.
                                    </p>
                                </InfoBadge>
                            </>
                        )}
                        value={<>{shellContrast.toFixed(1)}×</>}
                    >
                        <input
                            className="ui-range"
                            type="range" min="0.5" max="3" step="0.1"
                            value={shellContrast} onChange={(event) => setShellContrast(Number(event.target.value))}
                            aria-label="KDE shell contrast"
                        />
                    </Control>
                </ControlGroup>

                {/* Isosurface & wall projections — the volume density views (shared colormap) */}
                <ControlGroup label="Isosurface and wall projections">
                    <Control
                        as="div"
                        label={(
                            <>
                                Isosurface
                                <InfoBadge label="About the isosurface">
                                    <p>
                                        The KDE density isosurface enclosing this fraction of the cloud's
                                        mass. Compare it with the harmonic ellipsoid only at the same level
                                        (both default to 50%).
                                    </p>
                                    <p>
                                        The KDE smooths the cloud with its kernel, so even a perfectly
                                        Gaussian site gives a surface √(1+f²) outside the ellipsoid
                                        {kde && Number.isFinite(kde.factor)
                                            ? ` (×${Math.sqrt(1 + kde.factor * kde.factor).toFixed(3)} here, f = ${kde.factor.toFixed(3)})`
                                            : ''}. Only a surface that falls inside the ellipsoid, or
                                        departs from its shape, signals anharmonic motion (see
                                        Non-Gaussianity).
                                    </p>
                                </InfoBadge>
                            </>
                        )}
                    >
                        <Switch
                            bare
                            checked={showSurface}
                            onChange={(event) => {
                                const on = event.target.checked;
                                setShowSurface(on);
                                // The isosurface is a clean standalone view of the density volume:
                                // turning it on clears the ellipsoid wireframe and its KDE shell
                                // (the shell shows the same density, drawn on the surface instead).
                                if (on) { setShowEllipsoidKde(false); setShowEllipsoid(false); }
                            }}
                            inputProps={{ 'aria-label': 'Show isosurface' }}
                        />
                    </Control>
                    <Control label="Level" value={<>{isoPercent}%</>}>
                        <input
                            className="ui-range"
                            type="range" min="1" max="99" step="1"
                            value={isoPercent} onChange={(event) => setIsoPercent(Number(event.target.value))}
                            aria-label="Isosurface enclosed mass"
                        />
                    </Control>
                    <Control label="Colormap">
                        <select className="ui-select" value={colormap} onChange={(event) => setColormap(event.target.value)} aria-label="Isosurface and projections colormap">
                            {COLORMAP_NAMES.map((name) => <option key={name} value={name}>{name}</option>)}
                        </select>
                    </Control>
                </ControlGroup>

            </ControlsBar>

            {noRun && <Hint>Open a run folder with an <code>.rmc6f</code> file.</Hint>}

            <div className="pca-layout">
                <Card roundEnds className="pca-viewport" data-copilot-card="pca-density">
                    <CardHeader
                        title={selectedEllipsoid
                            ? `${siteLabel(selectedEllipsoid)} site #${selectedEllipsoid.referenceNumber}`
                            : 'PCA ellipsoid'}
                        actions={(
                            <>
                                {selectedEllipsoid && (
                                    <CardMeta>{selectedEllipsoid.count.toLocaleString()} atoms</CardMeta>
                                )}
                                {/* Reference frame: switches the triad, wall projections, and camera-snap
                                    axes together (PC1/PC2/PC3 ↔ a/b/c). */}
                                <Segmented role="group" aria-label="Reference frame">
                                    <SegmentedButton
                                        type="button"
                                        active={axisFrame === 'pc'}
                                        onClick={() => selectFrame('pc')}
                                        aria-pressed={axisFrame === 'pc'}
                                        title="Principal-axis (PC) frame"
                                    >
                                        PC
                                    </SegmentedButton>
                                    <SegmentedButton
                                        type="button"
                                        active={axisFrame === 'crystal'}
                                        onClick={() => selectFrame('crystal')}
                                        aria-pressed={axisFrame === 'crystal'}
                                        disabled={!unitCell}
                                        title={unitCell ? 'Crystallographic a/b/c frame' : 'No unit-cell metadata available'}
                                    >
                                        Crystal
                                    </SegmentedButton>
                                </Segmented>
                                <ToolButton
                                    onClick={resetMainView}
                                    disabled={!kde}
                                    title="Reset the camera to the default view"
                                >
                                    <svg width="12" height="12" viewBox="0 0 24 24" aria-hidden="true" fill="none" stroke="currentColor" strokeWidth="2.2" strokeLinecap="round" strokeLinejoin="round">
                                        <path d="M3 12a9 9 0 1 0 9-9 9.75 9.75 0 0 0-6.74 2.74L3 8" />
                                        <path d="M3 3v5h5" />
                                    </svg>
                                    Reset view
                                </ToolButton>
                                <SaveMenu
                                    onSave={saveMainView}
                                    name="3D view"
                                    options={SAVE_OPTIONS}
                                    label="Save"
                                    align="right"
                                    disabled={!kde}
                                />
                            </>
                        )}
                    />
                    <div className="ui-stage ui-stage--glow ui-stage--orbit pca-canvas" ref={mountRef}>
                        <LostView view={view} />
                        {(loadingKde || loadingSites) && <div className="ui-overlay-badge">Computing…</div>}
                        {kdeError && <div className="ui-overlay-badge is-error">{kdeError}</div>}
                        {kde && (
                            <>
                                <div className="ui-overlay-controls ui-overlay-controls--left">
                                    <Segmented variant="overlay" role="group" aria-label="Projection">
                                        <SegmentedButton
                                            overlay
                                            type="button"
                                            active={perspective}
                                            onClick={() => applyPerspective(true)}
                                            aria-pressed={perspective}
                                            title="Perspective projection"
                                        >
                                            Perspective
                                        </SegmentedButton>
                                        <SegmentedButton
                                            overlay
                                            type="button"
                                            active={!perspective}
                                            onClick={() => applyPerspective(false)}
                                            aria-pressed={!perspective}
                                            title="Orthographic (parallel) projection"
                                        >
                                            Orthographic
                                        </SegmentedButton>
                                    </Segmented>
                                </div>
                                <div className="ui-overlay-controls ui-overlay-controls--right">
                                    <Segmented variant="overlay" role="group" aria-label="Camera orientation">
                                        <span className="ui-seg__label">{axisFrame === 'crystal' ? 'Cell' : 'PC'}</span>
                                        {[0, 1, 2].map((axisIndex) => {
                                            const isCrystal = axisFrame === 'crystal';
                                            const active = snappedView?.frame === (isCrystal ? 'cell' : 'pc')
                                                && snappedView?.index === axisIndex;
                                            return (
                                                <SegmentedButton
                                                    key={axisIndex}
                                                    overlay
                                                    type="button"
                                                    warm={isCrystal}
                                                    active={active}
                                                    onClick={() => (isCrystal ? lookAlongCell(axisIndex) : lookAlong(axisIndex))}
                                                    aria-pressed={active}
                                                    title={isCrystal
                                                        ? `Look down the ${CELL_AXIS_LABELS[axisIndex]} axis`
                                                        : `Look down PC${axisIndex + 1}`}
                                                >
                                                    {isCrystal ? CELL_AXIS_LABELS[axisIndex] : axisIndex + 1}
                                                </SegmentedButton>
                                            );
                                        })}
                                    </Segmented>
                                </div>
                            </>
                        )}
                    </div>
                    <div className="ui-legend">
                        {axisFrame === 'crystal' ? (
                            <span className="ui-legend__item ui-legend__group">
                                {CELL_AXIS_LABELS.map((label, i) => (
                                    <span key={label} className="ui-legend__subitem">
                                        <i className="ui-legend__swatch" style={{ background: CELL_AXIS_CSS[i] }} /> {label}
                                    </span>
                                ))}
                                <span className="ui-legend__note">crystal axes</span>
                            </span>
                        ) : (
                            <>
                                <span className="ui-legend__item"><i className="ui-legend__swatch" style={{ background: '#d64545' }} /> PC1</span>
                                <span className="ui-legend__item"><i className="ui-legend__swatch" style={{ background: '#3fa34d' }} /> PC2</span>
                                <span className="ui-legend__item"><i className="ui-legend__swatch" style={{ background: '#3f7fd6' }} /> PC3</span>
                            </>
                        )}
                        {/* Name what is drawn: the ellipsoid (wireframe or its KDE shell), the isosurface. */}
                        {(showEllipsoid || showEllipsoidKde) && (
                            <span className="ui-legend__item"><i className="ui-legend__swatch" style={{ background: ellipsoidColor }} /> {Math.round(probability * 100)}% ellipsoid</span>
                        )}
                        {showSurface && (
                            <span className="ui-legend__item"><i className="ui-legend__swatch" style={{ background: `rgb(${sampleColormap(colormap, 0.72).join(', ')})` }} /> {isoPercent}% isosurface</span>
                        )}
                        {shellBoxNeeded && (
                            <span
                                className="ui-legend__item ui-legend__warning"
                                title={shellBoxNeeded <= 5
                                    ? `Shell outside the sampled box (grey) — Box ≥ ${shellBoxNeeded.toFixed(1)}σ covers it`
                                    : 'Shell outside the sampled box (grey) — lower the Level to cover it'}
                            >
                                <i className="ui-legend__swatch" style={{ background: 'rgb(143, 148, 158)' }} />
                                {shellBoxNeeded <= 5
                                    ? `outside sampled box — Box ≥ ${shellBoxNeeded.toFixed(1)}σ`
                                    : 'outside sampled box — lower Level'}
                            </span>
                        )}
                        <a
                            className="ui-legend__credit"
                            href="https://github.com/MaximEremenko/Utilities/tree/main/RMCProfileUtilities/PCA_KDE"
                            target="_blank"
                            rel="noreferrer"
                        >
                            Analysis after Maksim Eremenko&rsquo;s PCA_KDE
                        </a>
                    </div>
                </Card>

                <div className="pca-side">
                    <Card roundEnds className="pca-stats-panel" data-copilot-card="pca-stats">
                        <CardHeader
                            title="Displacement statistics"
                            help={(
                                <InfoBadge label="About the displacement statistics" align="start">
                                    <p>
                                        Anisotropic displacement parameters from the site's cloud
                                        covariance: U<sub>iso</sub>/B<sub>iso</sub> are the isotropic
                                        equivalents, and the columns beside give the covariance tensor,
                                        its principal axes (PCA components) with per-axis amplitudes,
                                        and where those axes point in the crystallographic frame.
                                    </p>
                                </InfoBadge>
                            )}
                            meta={kde && (
                                <CardMeta fixed>
                                    Volume {kde.grid}³ · fit {kde.fitCount.toLocaleString()}/{kde.count.toLocaleString()} · captured mass {numberFormat(kde.mass * 100, 1)}%{Number.isFinite(isoMassLevel) ? ` · iso @ ${isoPercent}% mass` : ''}{kde.browserPcaKde ? ' · browser' : ' · server'}
                                </CardMeta>
                            )}
                        />
                        <div className="pca-stats-body">
                        {selectedEllipsoid ? (
                            <div className={`pca-stats-grid${crystalOrientation ? ' has-crystal' : ''}`}>
                                <div className="pca-stats-col pca-stats-col--summary">
                                {selectedEllipsoid.mixed && selectedEllipsoid.elementCounts && (
                                    <p className="ui-tag is-flagged">
                                        <span className="ui-tag__count">mixed</span>
                                        <span>
                                            {Object.entries(selectedEllipsoid.elementCounts)
                                                .map(([name, count]) => `${name} ${count}`)
                                                .join(' · ')}
                                        </span>
                                        <InfoBadge label="About the mixed site" align="end">
                                            <p>
                                                Atoms of more than one species share this reference
                                                number (a solid solution, or RMCProfile swap moves). The
                                                site is labelled by its majority species; U, κ and the
                                                KDE describe all its atoms together, about their common
                                                mean position.
                                            </p>
                                        </InfoBadge>
                                    </p>
                                )}
                                {siteTag && (
                                    <p className={`ui-tag ${siteTag.clean ? 'is-clean' : 'is-flagged'}`}>
                                        <span className="ui-tag__count">{siteTag.count}/{siteTag.per}</span>
                                        <span>copies · {siteTag.status}</span>
                                        <InfoBadge label="About the reconstructed site" align="end">
                                            <p>
                                                Sites were rebuilt by folding + clustering because this file
                                                has no reference-site columns. The count is this site's members
                                                against the one-per-cell expectation from the supercell. A larger
                                                count means atoms that don't resolve into separate sites at the
                                                current distance — close sites, or an orientationally disordered
                                                group such as a rotor shell, whose “ellipsoid” is really a shell
                                                and is best read from the KDE rather than as a thermal ellipsoid.
                                            </p>
                                        </InfoBadge>
                                    </p>
                                )}
                                <div className="ui-table-block">
                                    <div className="ui-table-title">
                                        Summary
                                        <InfoBadge label="About the summary metrics">
                                            <p>
                                                U<sub>iso</sub>/B<sub>iso</sub> are the isotropic
                                                displacement equivalents (Å²); anisotropy is the ratio of the
                                                largest to smallest principal amplitude.
                                            </p>
                                            <p>
                                                Non-Gaussianity is Mardia&rsquo;s multivariate excess
                                                kurtosis, (b<sub>2</sub> − 15)/5: 0 for a Gaussian
                                                (harmonic) cloud and, for any elliptical distribution, the
                                                excess kurtosis along every direction. It does not depend on
                                                how the principal axes happen to be chosen. Positive means a
                                                peaked, heavy-tailed well (or a minority off-centre
                                                component); negative means flat-topped or bimodal &mdash;
                                                a symmetric split site is negative, not positive.
                                            </p>
                                        </InfoBadge>
                                    </div>
                                    <div className="ui-table-scroll">
                                        <table className="ui-table ui-table--labels">
                                            <tbody>
                                                <tr>
                                                    <th scope="row">U<sub>iso</sub> (Å²)</th>
                                                    <td>{numberFormat(selectedEllipsoid.uIso)}</td>
                                                </tr>
                                                <tr>
                                                    <th scope="row">B<sub>iso</sub> (Å²)</th>
                                                    <td>{numberFormat(selectedEllipsoid.bIso, 3)}</td>
                                                </tr>
                                                <tr>
                                                    <th scope="row">Anisotropy</th>
                                                    <td>
                                                        {/* Degenerate means λ3/λ1 < 1e-6, i.e. anisotropy ≥ 1000: the
                                                            floored ratio beyond that is round-off, not a measurement. */}
                                                        {selectedEllipsoid.zeroSpread
                                                            ? 'no displacement'
                                                            : selectedEllipsoid.degenerate
                                                                ? '≥ 1000 · degen.'
                                                                : numberFormat(selectedEllipsoid.anisotropy, 2)}
                                                    </td>
                                                </tr>
                                                <tr>
                                                    <th scope="row">Non-Gaussianity</th>
                                                    <td>{numberFormat(selectedEllipsoid.nonGaussianity ?? kde?.nonGaussianity, 2)}</td>
                                                </tr>
                                            </tbody>
                                        </table>
                                    </div>
                                </div>
                                </div>
                                <div className="pca-stats-col">
                                    <div className="ui-table-block">
                                        <div className="ui-table-title">
                                            Covariance U (Å²)
                                            <InfoBadge label="About the covariance matrix" align="end">
                                                <p>
                                                    The displacement covariance tensor in Cartesian
                                                    (x, y, z) axes — the anisotropic displacement
                                                    parameters. Its eigen-decomposition gives the
                                                    principal axes beside.
                                                </p>
                                            </InfoBadge>
                                        </div>
                                        <div className="ui-table-scroll">
                                            <table className="ui-table">
                                                <thead>
                                                    <tr>
                                                        <th aria-hidden="true" />
                                                        <th scope="col">x</th>
                                                        <th scope="col">y</th>
                                                        <th scope="col">z</th>
                                                    </tr>
                                                </thead>
                                                <tbody>
                                                    {['x', 'y', 'z'].map((label, i) => (
                                                        <tr key={label}>
                                                            <th scope="row">{label}</th>
                                                            {selectedEllipsoid.covariance[i].map((value, j) => (
                                                                <td key={j} className={i === j ? 'is-highlight' : ''}>
                                                                    {numberFormat(value, 4)}
                                                                </td>
                                                            ))}
                                                        </tr>
                                                    ))}
                                                </tbody>
                                            </table>
                                        </div>
                                    </div>
                                </div>
                                <div className="pca-stats-col pca-stats-col--axes">
                                    <div className="ui-table-block">
                                        <div className="ui-table-title">
                                            Principal axes
                                            <InfoBadge label="About the principal axes" align="end">
                                                <p>
                                                    The PCA components (eigenvectors of the
                                                    covariance), one per row: each is a unit direction
                                                    in Cartesian (x, y, z). λ is its eigenvalue
                                                    (variance, Å²), RMS the amplitude (Å), and κ the
                                                    excess kurtosis along it (0 = Gaussian).
                                                </p>
                                                <p>
                                                    κ is shown only for an axis whose eigenvalue is
                                                    separated from its neighbours&rsquo; by more than
                                                    three standard errors. Inside a (near-)degenerate
                                                    pair &mdash; a cubic site, the in-plane pair of a
                                                    uniaxial one &mdash; the axis direction is set by
                                                    sampling noise and leans toward the outliers, so its
                                                    κ (and its crystal orientation) is not a property of
                                                    the site.
                                                </p>
                                                {!selectedEllipsoid.axes && (
                                                    <p>
                                                        No displacement: every copy of this site sits at
                                                        the same position (an average or ideal
                                                        configuration), so its covariance is round-off and
                                                        has no principal axes.
                                                    </p>
                                                )}
                                            </InfoBadge>
                                        </div>
                                        <div className="ui-table-scroll">
                                            <table className="ui-table ui-table--strong-heads ui-table--abbr">
                                                <thead>
                                                    <tr>
                                                        <th aria-hidden="true" />
                                                        <th scope="col">x</th>
                                                        <th scope="col">y</th>
                                                        <th scope="col">z</th>
                                                        <th scope="col">λ (Å²)</th>
                                                        <th scope="col">RMS (Å)</th>
                                                        <th scope="col">
                                                            <abbr title="Excess kurtosis along this axis (0 = Gaussian); — when the axis is not resolved from a neighbour">κ</abbr>
                                                        </th>
                                                    </tr>
                                                </thead>
                                                <tbody>
                                                    {!selectedEllipsoid.axes && (
                                                        <tr>
                                                            <td colSpan={7} className="ui-table__note">
                                                                No displacement.
                                                            </td>
                                                        </tr>
                                                    )}
                                                    {(selectedEllipsoid.axes || []).map((axis, i) => (
                                                        <tr key={i}>
                                                            <th scope="row">
                                                                <span
                                                                    className="ui-table__dot"
                                                                    style={{ background: PC_CSS_COLORS[i] }}
                                                                    aria-hidden="true"
                                                                />
                                                                PC{i + 1}
                                                            </th>
                                                            {axis.map((value, j) => (
                                                                <td key={j}>{numberFormat(value, 3)}</td>
                                                            ))}
                                                            <td>{numberFormat(selectedEllipsoid.eigenvalues[i], 4)}</td>
                                                            <td>{numberFormat(selectedEllipsoid.rms[i], 3)}</td>
                                                            <td title={axisResolved[i] ? undefined : `PC${i + 1} is not resolved from a neighbouring axis: its direction and κ are sampling noise`}>
                                                                {axisResolved[i] ? numberFormat(selectedEllipsoid.excessKurtosis?.[i], 2) : '—'}
                                                            </td>
                                                        </tr>
                                                    ))}
                                                </tbody>
                                            </table>
                                        </div>
                                    </div>
                                </div>
                                {crystalOrientation && (
                                    <div className="pca-stats-col pca-stats-col--crystal">
                                        <div className="ui-table-block">
                                            <div className="ui-table-title">
                                                Crystal orientation
                                                <InfoBadge label="About the crystal orientation" align="end">
                                                    <p>
                                                        Where each principal axis points in the
                                                        crystal. ∠a/∠b/∠c are the angles to the
                                                        unit-cell edges — angles between Cartesian
                                                        directions, so they are well defined for
                                                        any cell, oblique or not; the shaded one is
                                                        the closest crystal axis.
                                                    </p>
                                                    <p>
                                                        [u v w] is the fractional crystallographic
                                                        direction the axis runs along (scaled so the
                                                        largest component is 1). In an oblique cell
                                                        it is <em>not</em> generally normal to the
                                                        like-indexed (h k l) plane — that is the
                                                        reciprocal lattice's job.
                                                    </p>
                                                    <p>
                                                        An eigenvector's sign is arbitrary, so a
                                                        direction and its negative are the same axis:
                                                        each row is reported as the sense that makes
                                                        the closest crystal axis acute.
                                                    </p>
                                                </InfoBadge>
                                            </div>
                                            <div className="ui-table-scroll">
                                                <table className="ui-table ui-table--strong-heads">
                                                    <thead>
                                                        <tr>
                                                            <th aria-hidden="true" />
                                                            {CELL_AXIS_LABELS.map((label, i) => (
                                                                <th key={label} scope="col">
                                                                    ∠<span style={{ color: CELL_AXIS_INKS[i] }}>{label}</span>
                                                                </th>
                                                            ))}
                                                            <th scope="col" className="ui-table__center">[u v w]</th>
                                                        </tr>
                                                    </thead>
                                                    <tbody>
                                                        {crystalOrientation.map((row, i) => (
                                                            <tr
                                                                key={i}
                                                                className={axisResolved[i] ? '' : 'is-dim'}
                                                                title={axisResolved[i] ? undefined : `PC${i + 1} is not resolved from a neighbouring axis: this direction is sampling noise`}
                                                            >
                                                                <th scope="row">
                                                                    <span
                                                                        className="ui-table__dot"
                                                                        style={{ background: PC_CSS_COLORS[i] }}
                                                                        aria-hidden="true"
                                                                    />
                                                                    PC{i + 1}
                                                                </th>
                                                                {row.anglesDeg.map((deg, j) => (
                                                                    <td
                                                                        key={j}
                                                                        className={j === row.dominant.index ? 'is-highlight' : ''}
                                                                    >
                                                                        {numberFormat(deg, 1)}°
                                                                    </td>
                                                                ))}
                                                                <td className="ui-table__center ui-table__quiet">
                                                                    [{row.crystalDirection.map(uvwFormat).join(' ')}]
                                                                </td>
                                                            </tr>
                                                        ))}
                                                    </tbody>
                                                </table>
                                            </div>
                                        </div>
                                    </div>
                                )}
                            </div>
                        ) : (
                            <p className="ui-card__caption">{loadingSites ? 'Loading sites…' : 'No site selected.'}</p>
                        )}
                        </div>
                    </Card>

                    <SiteStructurePanel
                        cardId="pca-sites"
                        sites={sites}
                        selectedRef={selectedRef}
                        onSelectSite={setSelectedRef}
                        selectedEllipsoid={selectedEllipsoid}
                        elementColors={elementColors}
                        loadingSites={loadingSites}
                    />
                </div>
            </div>

            <AppFooter tight />
        </Page>
    );
}
