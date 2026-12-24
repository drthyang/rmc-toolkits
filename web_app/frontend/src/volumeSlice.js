// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// Volume Fit, one plane of a measured and a calculated volume (pure; no HDF5
// library). Every number is a stored voxel: nothing is interpolated or smoothed.
// The volume is what readVolumeFit (volumeFit.js) returns, with voxel (h, k, l)
// at ih + nh·(ik + nk·il).

const AXES = ['h', 'k', 'l'];
// [across, up, fixed], as positions in AXES.
const PLANES = { HK: [0, 1, 2], HL: [0, 2, 1], KL: [1, 2, 0] };

/** The value of grid point `index` along axis `axis` (0, 1, 2), in r.l.u. */
const gridValue = (grid, axis, index) => grid.corner[axis] + index * grid.step[axis];

/**
 * The angle in degrees between two axes of RECIPROCAL space, which is where
 * the volume lives: for HK it is γ*, from cos γ* = (cos α cos β − cos γ) /
 * (sin α sin β). Only in a cell with right angles is it the cell's own angle.
 */
export const planeAngle = (angles, plane) => {
    const [x, y, fixed] = PLANES[plane].map((axis) => (angles[axis] * Math.PI) / 180);
    const cosine = (Math.cos(x) * Math.cos(y) - Math.cos(fixed)) / (Math.sin(x) * Math.sin(y));
    return (Math.acos(cosine) * 180) / Math.PI;
};

/**
 * The plane HK, HL or KL at `index` along the third axis. Pixel (ix, iy) is at
 * ix + nx·iy in `data`, `calculated`, `difference` (data minus calculated) and
 * `leftOut`. A voxel left out of the fit is NaN in `data` and `difference`,
 * never 0; RMCProfile calculates it all the same, so `calculated` keeps it.
 */
export const sliceVolume = (volume, plane, index) => {
    if (!Object.hasOwn(PLANES, plane)) throw new RangeError(`Unknown plane ${plane}: HK, HL or KL`);
    const [x, y, fixed] = PLANES[plane];
    const { grid } = volume;
    const { size } = grid;
    if (!Number.isInteger(index) || index < 0 || index >= size[fixed]) {
        throw new RangeError(`${AXES[fixed]} has ${size[fixed]} planes; there is no plane ${index}`);
    }
    const stride = [1, size[0], size[0] * size[1]];
    const count = size[x] * size[y];
    const data = new Float64Array(count);
    const calculated = new Float64Array(count);
    const difference = new Float64Array(count);
    const leftOut = new Uint8Array(count);
    for (let iy = 0, pixel = 0; iy < size[y]; iy += 1) {
        for (let ix = 0; ix < size[x]; ix += 1, pixel += 1) {
            const voxel = ix * stride[x] + iy * stride[y] + index * stride[fixed];
            leftOut[pixel] = volume.leftOut[voxel];
            data[pixel] = leftOut[pixel] ? NaN : volume.data[voxel];
            calculated[pixel] = volume.fitted[voxel];
            difference[pixel] = data[pixel] - calculated[pixel];
        }
    }
    const axis = (which) => ({
        axis: AXES[which],
        values: Array.from({ length: size[which] }, (_, i) => gridValue(grid, which, i))
    });
    return {
        plane,
        x: axis(x),
        y: axis(y),
        fixed: { axis: AXES[fixed], index, value: gridValue(grid, fixed, index) },
        angle: planeAngle(grid.cell.angles, plane),
        data,
        calculated,
        difference,
        leftOut
    };
};
