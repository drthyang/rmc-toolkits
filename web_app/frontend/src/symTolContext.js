// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { createContext, useCallback, useEffect, useMemo, useState } from 'react';
import axios from 'axios';
import API_BASE_URL from './api';
import { isIncompleteStructure } from './structureReport';

// Shared symmetry-detection tolerance so the "Detected SG" ladder selection is
// kept when switching between the Dashboard and KDE/3D pages (both keep their
// ModelSummary mounted). Value is
// [symTol, setSymTol, tolMax, setTolMax, foldCells, setFoldCells, folded], tolMax the loosest
// tolerance of the ladder, foldCells the cell repeats and folded App's fold of the open model (cellFold.js);
// null when no provider is present, so ModelSummary can fall back to local state.
export const SymTolContext = createContext(null);

/**
 * A shared tolerance of the open run, as a [value, setValue] pair (useState
 * shape; setValue also takes an updater). It starts at `initial` and returns
 * to it whenever `runKey` changes — another run opened, so a pick made for one
 * run never sets the next run's card or the AI Copilot's context — even when
 * that runKey was open before. It is kept across page switches and across a
 * Live Data save or a Load of the same run (the same runKey).
 */
export const useRunTolerance = (runKey, initial) => {
    const [picked, setPicked] = useState(() => ({ runKey, value: initial }));
    // Another run: back to the default in this render, before any page or the
    // Copilot reads the last run's pick.
    if (picked.runKey !== runKey) setPicked({ runKey, value: initial });
    const value = picked.runKey === runKey ? picked.value : initial;
    const setValue = useCallback((next) => setPicked((current) => ({
        runKey: current.runKey,
        value: typeof next === 'function' ? next(current.value) : next
    })), []);
    return useMemo(() => [value, setValue], [value, setValue]);
};

/**
 * The open model read once more with every atom in its `points`, while `wanted` (a cell repeat
 * is set: cellFold.js), by the structure worker from the run's own file or from Flask. A read
 * belongs to the `modelKey` it was made for (a run, a configuration, a Load): for any other,
 * and until it has come, this is null. A read that failed or was cut short is { failed }.
 */
export const useEveryAtom = ({ directory, localRun, modelKey, wanted }) => {
    const [read, setRead] = useState(null);
    const file = localRun?.structureFile;
    useEffect(() => {
        if (!wanted) return undefined;
        const worker = file && new Worker(new URL('./workers/localStructureWorker.js', import.meta.url), { type: 'module' });
        const reading = worker
            ? new Promise((resolve, reject) => {
                worker.onmessage = ({ data }) => (data.error ? reject(new Error(data.error)) : resolve(data.result));
                worker.onerror = () => reject(new Error('the structure parser failed'));
                worker.postMessage({ id: 1, file });
            })
            : axios.get(`${API_BASE_URL}/api/structure`, { params: { dir: directory || '.' } }).then((response) => response.data);
        const failed = (reason) => ({ failed: `every atom could not be read (${reason})` });
        reading
            .then((model) => (model?.source && !isIncompleteStructure(model) ? model : failed('the file is not complete')))
            .catch((error) => failed(error.response?.data?.error || error.message))
            .then((model) => setRead({ modelKey, model }));
        return () => worker?.terminate();
    }, [directory, file, modelKey, wanted]);
    return wanted && read?.modelKey === modelKey ? read.model : null;
};
