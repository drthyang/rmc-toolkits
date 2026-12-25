// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { useEffect, useMemo, useState } from 'react';
import axios from 'axios';
import API_BASE_URL from './api';
import { hasModelFile, isStaticMode, modelPartials, readAndParseLocalPlotFile } from './browserData';
import { isSameSave, serverConfiguration } from './modelFile';
import { requestPlotData } from './plotDataCache';
import { readServer, usable, watchServerFiles, whenDisplayed } from './serverReads';

const LOADING = { loading: true };
const EMPTY = { partials: null };

// A save can replace both files. Wait for the server to name the model before
// choosing its partials, then follow that choice through every folder check.
const followPartials = (directory, serverModelRef, pageRef, show) => {
    let files;
    let configuration;
    let current = null;
    let stopPlot;
    const options = { pageRef, waitForPage: true };
    const failed = (error) => show({ error: error.response?.data?.error || error.message });
    const select = (deferRead = false) => {
        const [file] = modelPartials(files, configuration.path);
        if (file === current || isSameSave(file, current)) return;
        if (file && deferRead) {
            // Keep the curve and any read in progress. Check the file afresh next time.
            current = null;
            return;
        }
        stopPlot?.();
        current = file;
        if (!file) {
            show(EMPTY);
            return;
        }
        // A file that was gone can return with its old time and size. Ask
        // afresh even if the Dashboard still has that version cached.
        const start = () => {
            if (current !== file) return;
            stopPlot = readServer(() => requestPlotData(file.path), {
                ...options, onAnswer: (partials) => show({ partials }), onFailure: failed
            });
        };
        show({ loading: true, start });
    };
    const unwatch = watchServerFiles((next) => {
        files = next;
        if (!configuration) return;
        // The Dashboard can see a save that App missed. Give App this check
        // to open the new model, then follow the page's own model as usual.
        const seen = serverConfiguration(configuration, directory, files);
        const changed = seen.saves !== configuration.saves || seen.path !== configuration.path;
        configuration = { ...seen, path: configuration.path };
        select(changed);
    });
    const ask = async () => {
        if (!files) {
            const response = await axios.get(`${API_BASE_URL}/api/files`, { params: { dir: directory || '.' } });
            // A folder check may already have brought a newer listing.
            files ??= usable('files')(response.data).files;
        }
        return serverModelRef.current.catch((error) => {
            if (hasModelFile(files)) throw error;
            return null;
        });
    };
    const cancel = readServer(ask, {
        ...options,
        onAnswer: (source) => {
            configuration = { ...serverConfiguration({}, directory, files), path: source };
            select();
        },
        onFailure: failed
    });
    return () => {
        unwatch();
        cancel();
        stopPlot?.();
    };
};

export default function useModelPartials({ directory, datasetKey, dataEpoch, localRun, serverModelRef, pageRef }) {
    const local = Boolean(localRun);
    const model = localRun?.structureFile ?? null;
    // withReadModel keeps the picked model while a log grows. A different
    // folder or model must hide the previous answer on the very first render.
    const owner = useMemo(() => ({ directory, datasetKey, dataEpoch, local, model }),
        [directory, datasetKey, dataEpoch, local, model]);
    const [answer, setAnswer] = useState(null);
    const file = useMemo(() => localRun && modelPartials(localRun.files, model?.path)[0], [localRun, model]);
    const [picked, setPicked] = useState({ owner, file });
    const result = answer?.picked === picked ? answer : LOADING;
    if (picked.owner !== owner || (picked.file !== file && (result.unread || !isSameSave(picked.file, file)))) {
        setPicked({ owner, file });
    }

    useEffect(() => {
        const show = (outcome) => setAnswer({ picked, ...outcome });
        if (!local) {
            if (isStaticMode()) return undefined;
            return followPartials(directory, serverModelRef, pageRef, show);
        }
        if (!picked.file) return undefined;
        let cancelled = false;
        const waiting = whenDisplayed(pageRef, async () => {
            try {
                const partials = picked.file.plotData ?? await readAndParseLocalPlotFile(picked.file);
                if (!cancelled) show({ partials });
            } catch {
                if (!cancelled) show({ unread: true });
            }
        });
        return () => {
            cancelled = true;
            waiting?.();
        };
    }, [picked, local, directory, serverModelRef, pageRef]);

    // App may have caught up on the same check. Start only the read that
    // still belongs to the model on screen after that render.
    useEffect(() => { result.start?.(); }, [result]);

    if (local ? !picked.file : isStaticMode()) return EMPTY;
    return result;
}
