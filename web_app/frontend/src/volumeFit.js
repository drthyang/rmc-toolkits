// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// Volume Fit, the page's way to the reader: a worker per read, which loads the
// HDF5 library (about 4 MB) when it is first asked for and gives its memory
// back when the read is over. Slices of the result: volumeSlice.js.

import { VolumeFitError, isLogarithmicRun } from './volumeFiles.js';

const startWorker = () => new Worker(new URL('./workers/volumeFitWorker.js', import.meta.url), { type: 'module' });

/**
 * The measured volume and what RMCProfile fitted to it.
 *
 * @param {object} files `data` and `calc`, a File or Blob each; `control`, the text of
 *   the run's .dat, if known; `signal`, an AbortSignal.
 * @returns {Promise<object>} `{ grid: { corner, step, size, axes, cell: { lengths, angles } },
 *   data, fitted, leftOut, scale, offset, logarithmic, rw }`. `data`, `fitted` (scale ·
 *   calculated + offset) and `leftOut` (1 where the data is 0, so not fitted) hold voxel
 *   (h, k, l) at ih + nh·(ik + nk·il). `cell` is the configuration's. `logarithmic` is
 *   null when no control text was given. `rw` comes from the two sums RMCProfile stored,
 *   over the voxels with data. Rejects with a VolumeFitError, or an AbortError.
 */
export const readVolumeFit = ({ data, calc, control, signal }, createWorker = startWorker) => (
    new Promise((resolve, reject) => {
        signal?.throwIfAborted();
        const worker = createWorker();
        const settle = (finish, value) => {
            signal?.removeEventListener('abort', abort);
            worker.terminate();
            finish(value);
        };
        const abort = () => settle(reject, signal.reason);
        signal?.addEventListener('abort', abort);
        worker.onmessage = ({ data: { result, error } }) => {
            if (error) settle(reject, new VolumeFitError(error.code, error.message));
            else settle(resolve, { ...result, logarithmic: isLogarithmicRun(control) });
        };
        worker.onerror = () => settle(reject, new VolumeFitError('unreadable', 'The volume reader could not start. Reload the page and try again.'));
        try {
            worker.postMessage({ data, calc });
        } catch {
            settle(reject, new VolumeFitError('unreadable', 'The two files could not be handed to the volume reader.'));
        }
    })
);
