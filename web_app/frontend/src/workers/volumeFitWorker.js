// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// Volume Fit's worker: one read of one pair of files (volumeReader.js), in a
// worker because the HDF5 library reads a File in parts only there. volumeFit.js
// starts it for the read and ends it afterwards, which frees the library's memory.

import { VolumeFitError } from '../volumeFiles.js';
import { requestObject } from './requestGuards.js';
import { readVolumePair } from './volumeReader.js';

export const handleVolumeMessage = async (message) => {
    const { data, calc } = requestObject(message);
    if (!(data instanceof Blob) || !(calc instanceof Blob)) {
        throw new VolumeFitError('unreadable', 'Two files are needed: the data and the calculated volume.');
    }
    return readVolumePair({ data, calc });
};

// Guarded so the module can be imported by tests outside a worker context.
if (typeof self !== 'undefined' && typeof self.postMessage === 'function') {
    self.onmessage = async (event) => {
        try {
            const result = await handleVolumeMessage(event?.data);
            self.postMessage({ result }, [result.data.buffer, result.fitted.buffer, result.leftOut.buffer]);
        } catch (error) {
            self.postMessage({ error: { code: error.code || 'unreadable', message: error.message || 'The volume reader failed' } });
        }
    };
}
