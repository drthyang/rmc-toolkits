// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { useEffect, useMemo, useState } from 'react';
import axios from 'axios';
import API_BASE_URL from './api';
import { hasModelFile, isStaticMode, modelPartials, readAndParseLocalPlotFile } from './browserData';
import { isSameSave, serverConfiguration } from './modelFile';
import { requestPlotData } from './plotDataCache';
import { readServer, usable, watchServerFiles } from './serverReads';

const LOADING = { loading: true };
const EMPTY = { partials: null };

// A save can replace both files. Wait for the server to name the model before
// choosing its partials, then follow that choice through every folder check.
const followPartials = (directory, readStructure, pageRef, show) => {
    let files;
    let model;
    let configuration;
    let selected;
    let current;
    let stopPlot;
    const options = { pageRef, waitForPage: true };
    const failed = (error) => show({ error: error.response?.data?.error || error.message });
    const select = () => {
        if (!files || !model) return;
        if (model.error && hasModelFile(files)) {
            stopPlot?.();
            current = null;
            failed(model.error);
            return;
        }

        // A listing can see a save before App does. Give App this check to
        // open it, keeping the model the page actually has in the meantime.
        const seen = serverConfiguration(configuration ?? {}, directory, files);
        const changed = configuration && (seen.saves !== configuration.saves || seen.path !== model.path);
        configuration = { ...seen, path: model.path };
        selected = model.changed ? null : modelPartials(files, model.path)[0];
        if (isSameSave(selected, current?.file)) return;
        if (selected && changed) {
            // Forget the old save without cancelling a queued read or retry.
            if (current) current.file = null;
            return;
        }

        stopPlot?.();
        if (!selected) {
            current = null;
            show(EMPTY);
            return;
        }
        const plot = { file: selected };
        current = plot;
        const start = () => {
            if (current !== plot) return;
            stopPlot = readServer(() => {
                // Each attempt reads the save listed when it starts.
                plot.file = selected;
                return requestPlotData(selected.path);
            }, { ...options, onAnswer: (partials) => show({ partials }), onFailure: failed });
        };
        show({ loading: true, start });
    };

    const stopModel = readStructure((outcome) => {
        model = outcome;
        // A new model answer settles the choice for the latest listing.
        configuration = undefined;
        select();
    });
    const listed = (listing) => {
        files = listing;
        select();
    };
    const stopListing = readServer(async () => {
        const response = await axios.get(`${API_BASE_URL}/api/files`, { params: { dir: directory || '.' } });
        return usable('files')(response.data).files;
    }, { ...options, onAnswer: listed, onFailure: failed });
    const unwatch = watchServerFiles((next) => {
        // A folder check supersedes even a first listing still on its way.
        stopListing();
        listed(next);
    });
    return () => {
        unwatch();
        stopModel();
        stopListing();
        stopPlot?.();
    };
};

export default function useModelPartials({ directory, datasetKey, dataEpoch, localRun, readStructure, pageRef }) {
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
            return followPartials(directory, readStructure, pageRef, show);
        }
        if (!picked.file) return undefined;
        // From the first visit on, read even while hidden. A rewrite can make the picked File unreadable.
        let cancelled = false;
        const read = async () => {
            try {
                const partials = picked.file.plotData ?? await readAndParseLocalPlotFile(picked.file);
                if (!cancelled) show({ partials });
            } catch {
                if (!cancelled) show({ unread: true });
            }
        };
        read();
        return () => { cancelled = true; };
    }, [picked, local, directory, readStructure, pageRef]);

    // App may have caught up on the same check. Start only the read that
    // still belongs to the model on screen after that render.
    useEffect(() => { result.start?.(); }, [result]);

    if (local ? !picked.file : isStaticMode()) return EMPTY;
    return result;
}
