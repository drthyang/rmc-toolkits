// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// Flask plots share one request across the chart, badge and Copilot.
// Readers of a failed log also follow later reads of the same version.
//
// The key is the file's path and its version (the Dashboard's "modified:size"
// refreshKey; for the χ² history, the version of every log the server
// concatenates). An entry holds one version per path, and a newer version
// replaces it. A refused log waits for a change. Other failures leave the
// next reader free to try again.
// An undefined version is never cached.
//
// The payload is the browser parser's form (plotDataFromText): a masked point,
// which the strict JSON provider sends as null, is NaN again.

import axios from 'axios';
import API_BASE_URL from './api';
import { plotPayloadError } from './plotDomain';

// Open reads and plots still followed can exceed this limit. Only a settled
// entry that nothing follows can be evicted.
const MAX_ENTRIES = 64;

const entries = new Map();
const readers = new Map();

const nanForNull = (values) => (Array.isArray(values) ? values.map((value) => (value === null ? NaN : value)) : values);

/**
 * A Flask plot payload as plotDataFromText gives it: null in a series' x, y
 * or sigma (an xPDF file's own σ column) is NaN, and in a χ² log's terms and
 * total (chiTerms) too.
 */
export const plotDataFromServer = (payload) => ({
    ...payload,
    series: payload.series.map((series) => ({
        ...series,
        x: nanForNull(series.x),
        y: nanForNull(series.y),
        ...(Array.isArray(series.sigma) ? { sigma: nanForNull(series.sigma) } : {})
    })),
    ...(payload.chiTerms ? {
        chiTerms: {
            ...payload.chiTerms,
            series: Array.isArray(payload.chiTerms.series) ? payload.chiTerms.series.map(nanForNull) : payload.chiTerms.series,
            total: nanForNull(payload.chiTerms.total)
        }
    } : {})
});

const failure = (message, invalidPayload = false) => Object.assign(new Error(message), { invalidPayload });

// Whether a failed request is worth another though no file changed. 400: the
// server read the file and refused it, so it has to change first.
export const mayRecover = (error) => error.response?.status !== 400;

// Paths whose latest request failed and is worth another try.
const retryable = new Set();

// Bond Geometry follows the listing itself. Its failures and retries belong
// to that page alone, outside the Dashboard's cache and retry list.
export const requestPlotData = (path) => axios.get(`${API_BASE_URL}/api/plot/data`, { params: { path } }).then(
    (response) => {
        // A body that is not valid JSON arrives as a raw string: never hand
        // that on, say what went wrong instead.
        const payloadError = plotPayloadError(response.data);
        if (payloadError) throw failure(payloadError, true);
        return response.data;
    }
);

const request = (path) => requestPlotData(path).then(plotDataFromServer, (error) => {
    if (error.invalidPayload) throw error;
    throw Object.assign(failure(error.response?.data?.error || 'Failed to load interactive plot'), { response: error.response });
});

/**
 * The plot data of the file at `path`, at `version`: a promise of the payload
 * (plotDataFromServer's form), or a rejection with the message to show
 * (`invalidPayload` set when the server's answer was not plot data).
 */
export const fetchPlotData = (path, version) => {
    const cached = entries.get(path);
    if (version != null && cached?.version === version) return cached.promise;
    const promise = request(path);
    const entry = { version, promise };
    // For versioned reads only the current entry can change the retry mark.
    const current = () => version == null || entries.get(path) === entry;
    promise.then(
        () => { if (current()) retryable.delete(path); },
        (error) => {
            if (!current()) return;
            const recoverable = mayRecover(error);
            if (recoverable) retryable.add(path);
            else retryable.delete(path);
            if (version != null && (recoverable || !path.endsWith('.log'))) entries.delete(path);
        }
    ).then(() => {
        if (entries.get(path) !== entry) return;
        entry.settled = true;
        if (entries.size <= MAX_ENTRIES) return;
        for (const [key, candidate] of entries) {
            if (candidate.settled && !readers.has(key)) {
                entries.delete(key);
                break;
            }
        }
    });
    if (version == null) return promise;
    entries.delete(path);
    entries.set(path, entry);
    readers.get(path)?.forEach((follow) => follow(version, promise));
    return promise;
};

// Follow this read and any retry by another reader. The Copilot already
// asks in batches, so it can listen without starting another request.
export const followPlotData = (path, version, { onData, onFailure, listenOnly }) => {
    const cached = entries.get(path);
    const promise = listenOnly ? (cached?.version === version && cached?.promise) : fetchPlotData(path, version);
    const listeners = readers.get(path) ?? new Set();
    const follow = (nextVersion, read) => {
        if (nextVersion !== version) return;
        read.then(
            (data) => { if (listeners.has(follow)) onData(data); },
            (error) => { if (listeners.has(follow)) onFailure?.(error); }
        );
    };
    readers.set(path, listeners);
    listeners.add(follow);
    if (promise) follow(version, promise);
    return () => {
        listeners.delete(follow);
        if (!listeners.size) readers.delete(path);
    };
};

// A log stops driving retries when its last reader leaves.
export const hasRetryablePlot = (files) => files.some((file) => retryable.has(file.path)
    && (file.plotKind !== 'r_value' || readers.has(file.path)));

/** Forget every cached payload (tests). */
export const clearPlotDataCache = () => { entries.clear(); retryable.clear(); };
