// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// Shared data plumbing for pages built on per-site RMC displacement clouds
// (PCA Ellipsoid, Orientation): reads the local `.rmc6f` text once per file,
// routes requests to the PCA worker (browser-loaded runs, both runtimes) or
// the Flask /api/pca/* endpoints (typed backend directories), loads the
// per-site ellipsoid table, and manages the selected reference site.
//
// Extracted from PcaKdePage when the Orientation view became its own page:
// the two pages are scientifically independent (the orientation histogram is
// not a PCA product) but share exactly this plumbing and the site picker.

import { useCallback, useEffect, useMemo, useState } from 'react';
import axios from 'axios';
import API_BASE_URL from './api';
import { isStaticMode } from './browserData';
import { markUnread, matchesSave } from './modelFile';
import { unitCellVectors } from './pcaCrystalFrame';
import { readServer, usable } from './serverReads';
import { analysisRoute } from './workers/requestGuards';

// One worker for the whole app, never torn down: its parse cache is keyed by
// file content (+ cluster threshold), so pages share the parsed model and
// switching between them never re-parses the configuration.
let sharedWorker = null;
let nextRequestId = 0;
const getWorker = () => {
    if (!sharedWorker) {
        sharedWorker = new Worker(new URL('./workers/pcaKdeWorker.js', import.meta.url), { type: 'module' });
    }
    return sharedWorker;
};

const abortError = () => new DOMException('Aborted', 'AbortError');

/**
 * One analysis request: the seam between the pages and the Copilot's tools and
 * the engines. Its adapters are a worker (the `.rmc6f` text of a
 * browser-loaded run is given), Flask (the run `directory`), and, outside the
 * app, pcaKdeWorker's inProcessEngine, which keeps the same interface.
 *
 * - `kind` must be a key of ANALYSIS_ROUTES (requestGuards.js). Anything else
 *   rejects with "unknown request kind" before any work, on every adapter.
 * - `params` are flat JSON scalars; null or undefined means absent. They can
 *   never override `kind`, `text`, `dir` or `id`.
 * - It resolves with the engine payload. A refusal is a rejected Error whose
 *   message names the parameter: the name is the contract, the rest of the
 *   message is not. What each kind accepts and refuses, and where the two
 *   adapters still differ, is src/__tests__/fixtures/analysis_requests.json.
 * - Cancel: an already aborted `signal` rejects with AbortError, and nothing
 *   is posted or fetched; an abort during a request rejects with AbortError on
 *   every adapter. Whether the computation stops is the adapter's: this
 *   function never terminates a worker (its owner does: useCopilotRun's engine
 *   terminates the Copilot's worker on abort, and the pages' shared worker is
 *   never given a signal), Flask cancels the HTTP request but the route
 *   computes to its end, and the in-process adapter runs to its end.
 *
 * The pages reach it through useSiteCloud's requestPca (the shared worker, no
 * signal); the AI Copilot's engine (useCopilotRun.js) passes its own `worker`
 * and a `signal`.
 */
export function requestAnalysis(kind, params, { rmc6fText, directory, worker = null, signal = null }) {
    let endpoint;
    try {
        endpoint = analysisRoute(kind);
    } catch (error) {
        return Promise.reject(error);
    }
    if (signal?.aborted) return Promise.reject(abortError());
    if (rmc6fText) {
        return new Promise((resolve, reject) => {
            const target = worker || getWorker();
            nextRequestId += 1;
            const id = nextRequestId;
            const cleanup = () => {
                target.removeEventListener('message', handler);
                signal?.removeEventListener('abort', onAbort);
            };
            function handler(event) {
                if (event.data.id !== id) return;
                cleanup();
                if (event.data.error) reject(new Error(event.data.error));
                else resolve(event.data.result);
            }
            function onAbort() {
                cleanup();
                reject(abortError());
            }
            target.addEventListener('message', handler);
            signal?.addEventListener('abort', onAbort, { once: true });
            target.postMessage({ ...params, id, kind, text: rmc6fText });
        });
    }
    return axios
        .get(`${API_BASE_URL}${endpoint}`, { params: { ...params, dir: directory || '.' }, ...(signal ? { signal } : {}) })
        .then((response) => response.data)
        .catch((error) => {
            // Surface the server's own message ("displacement cloud has zero
            // spread", a non-finite coordinate, ...) rather than axios's generic
            // "Request failed with status code 400".
            if (signal?.aborted) throw abortError();
            // It keeps the answer, whose status says whether asking again may help.
            const message = error?.response?.data?.error;
            throw message ? Object.assign(new Error(message), { response: error.response }) : error;
        });
}

// `dataEpoch` is App.jsx's Flask-mode configuration epoch: it changes when
// the run's .rmc6f changes on disk. A typed backend directory keeps the same
// `directory` across such a save, so the epoch is what tells this hook (and
// every consumer of `requestPca`) to re-read. A browser-loaded run needs no
// epoch — its new text changes `rmc6fText` instead. `pageRef` is the page's
// element: a failed request is not asked for again while it is hidden.
export default function useSiteCloud({ directory, localRun, modelSave, acceptsSave, probability = 0.5, clusterThreshold, dataEpoch = 0, pageRef = null }) {
    // The loaded .rmc6f text, tagged with the file it came from, so a
    // just-changed dataset never runs against the previous model's text.
    const [loadedText, setLoadedText] = useState({ file: null, text: null });
    const structureFile = localRun?.structureFile || null;
    // A locally-loaded run (the Demo, or a picked folder) carries its .rmc6f as
    // a browser file, parsed in the worker in BOTH runtimes; only a typed
    // backend directory goes through the Flask API.
    const localFile = structureFile?.sourceFile || null;
    // Only treat the text as current when it was read from the file in props
    // right now; on a dataset switch this is null until the new text loads.
    const rmc6fText = loadedText.file === localFile ? loadedText.text : null;
    // Stable per-dataset identity (see PcaKdePage's framing logic): changes on
    // a genuinely different dataset, not on a Live Data refresh of the same run.
    const datasetKey = localRun?.runId ?? directory ?? null;

    // A fresh identity even on A → B → A. Keep the last pick as a preference
    // but expose it only after this run has picked or confirmed it.
    const dataset = useMemo(() => ({ datasetKey }), [datasetKey]);
    const [pick, setPick] = useState(null);
    const selectedRef = pick?.dataset === dataset ? pick.ref : null;
    const setSelectedRef = useCallback((ref) => setPick({ dataset, ref }), [dataset]);
    const [table, setTable] = useState(null);
    const current = table?.dataset === dataset ? table : null;
    const sites = current?.sites ?? null;
    const sitesError = current?.error ?? null;
    const loadingSites = (Boolean(localFile) || !isStaticMode()) && (!current || current.loading || !matchesSave(modelSave, sites));

    // --- Read the raw .rmc6f text once per local file. ------------------------
    useEffect(() => {
        let cancelled = false;
        if (localFile) {
            setTable(null);
            localFile.text().then((text) => {
                if (!cancelled) setLoadedText({ file: localFile, text });
            }).catch(() => {
                markUnread(localFile);
                if (!cancelled) {
                    setLoadedText({ file: null, text: null });
                    setTable({ dataset, error: 'Could not read the structure file.', loading: false });
                }
            });
        } else {
            setLoadedText({ file: null, text: null });
        }
        return () => { cancelled = true; };
    }, [localFile, dataset]);

    // A single request path for both data sources: the shared worker when a
    // local file is loaded, otherwise the Flask API against the run directory.
    // Its identity is the configuration's identity: it changes with the
    // loaded text, the directory, or (Flask Live Data) the configuration
    // epoch, so every effect keyed on it — the site table below, the PCA
    // page's KDE volume, the orientation histogram — re-reads in place when
    // a new .rmc6f is saved, while the pages keep their picks and settings.
    const requestPca = useCallback(
        (kind, params) => requestAnalysis(kind, params, { rmc6fText, directory }),
        // dataEpoch is deliberately a dependency the body never reads: it gives
        // the callback (and so every effect keyed on it) a new identity when the
        // backend's .rmc6f changes under an unchanged directory.
        // eslint-disable-next-line react-hooks/exhaustive-deps
        [rmc6fText, directory, dataEpoch]
    );

    // --- Load the per-site ellipsoid table. -----------------------------------
    useEffect(() => {
        // Wait for a local file's text before requesting; a backend
        // directory needs no text and proceeds immediately. The static
        // build has no backend: with no run open there is nothing to ask
        // (asking /api/pca/sites there showed a false 404 error).
        if (!localFile && isStaticMode()) {
            setTable(null);
            // A run was just closed: its pick no longer names a site.
            setPick(null);
            return undefined;
        }
        if (localFile && !rmc6fText) return undefined;
        setTable((last) => ({ dataset, loading: true, sites: last?.dataset === dataset ? last.sites : null }));
        return readServer(() => requestPca('sites', { probability, clusterThreshold }).then(usable('sites')), {
            pageRef,
            onAnswer: (data) => {
                if (acceptsSave?.(data) === false) {
                    setTable({ dataset, superseded: acceptsSave, loading: false });
                    return;
                }
                const refs = data.sites.map((site) => site.referenceNumber);
                // Prefer a clean reconstructed site (members == one-per-cell) so
                // the default view is a genuine thermal site, not a disordered
                // shell. Inert for files with real site columns.
                const clean = data.sites.find((site) => site.copiesPerCell && site.count === site.copiesPerCell);
                setTable({ dataset, sites: data, loading: false });
                setPick((last) => ({
                    dataset,
                    ref: last?.ref != null && refs.includes(last.ref) ? last.ref : clean?.referenceNumber ?? refs[0] ?? null
                }));
            },
            onFailure: (error) => {
                setTable({ dataset, error: error.message, loading: false });
            }
        });
    }, [requestPca, acceptsSave, localFile, rmc6fText, probability, clusterThreshold, pageRef, dataset]);

    const selectedEllipsoid = useMemo(
        () => sites?.sites.find((site) => site.referenceNumber === selectedRef) || null,
        [sites, selectedRef]
    );

    // Unit-cell edge vectors (a, b, c) in the shared Cartesian frame; null
    // until the sites (and their lattice metadata) have loaded.
    const unitCell = useMemo(
        () => (sites?.latticeVectors && sites?.supercell
            ? unitCellVectors(sites.latticeVectors, sites.supercell)
            : null),
        [sites]
    );

    return {
        sites,
        sitesError,
        modelChanged: Boolean(acceptsSave && current?.superseded === acceptsSave),
        loadingSites,
        selectedRef,
        setSelectedRef,
        selectedEllipsoid,
        requestPca,
        localFile,
        rmc6fText,
        // True once requests can be issued: a local file's text has loaded, or
        // (Flask) a backend directory. Never in the static build without a run.
        ready: localFile ? Boolean(rmc6fText) : !isStaticMode(),
        unitCell,
        datasetKey
    };
}
