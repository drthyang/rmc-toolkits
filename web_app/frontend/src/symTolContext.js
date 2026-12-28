// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { createContext, useCallback, useEffect, useMemo, useState } from 'react';
import axios from 'axios';
import API_BASE_URL from './api';
import { structureFromRmc6f } from './browserData';

// Shared symmetry-detection tolerance so the "Detected SG" ladder selection is
// kept when switching between the Dashboard and KDE/3D pages (both keep their
// ModelSummary mounted). Value is
// [symTol, setSymTol, tolMax, setTolMax, foldCells, setFoldCells, everyAtom], tolMax the loosest
// tolerance of the ladder, foldCells the cell repeats (cellFold.js) and everyAtom useEveryAtom's;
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
 * The open model read once more with every atom in its `points`, while `wanted` (the cell
 * repeats are not 1 × 1 × 1: cellFold.js folds atom by atom), from the run's own file or from
 * Flask, and again whenever `modelKey` changes (another run, a saved configuration, a Load).
 * Null until a read has come; cellFold.js takes it only for the model it belongs to.
 */
export const useEveryAtom = ({ directory, localRun, modelKey, wanted }) => {
    const [read, setRead] = useState(null);
    const file = localRun?.structureFile;
    useEffect(() => {
        if (!wanted) return undefined;
        let current = true;
        const reading = file
            ? file.sourceFile.text().then((text) => structureFromRmc6f({ ...file, text }, Infinity))
            : axios.get(`${API_BASE_URL}/api/structure`, { params: { dir: directory || '.' } }).then((response) => response.data);
        reading.then((model) => current && setRead(model), () => current && setRead(null));
        return () => { current = false; };
    }, [directory, file, modelKey, wanted]);
    return wanted ? read : null;
};
