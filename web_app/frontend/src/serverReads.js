// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// The analysis pages' requests to the local server, and when one that failed is
// asked for again. A page asks through readServer(); the Dashboard, whose check
// of the open folder (Live Data's, or a Load's) finds the server answering,
// passes each listing to retryFailedReads(); while that page has failed, App
// passes those of its own check. The Dashboard's failed requests keep the same
// pace (takeCheck), so a lasting failure costs a page no more than it costs the
// Dashboard.

import axios from 'axios';
import { useEffect, useEffectEvent } from 'react';
import API_BASE_URL from './api';
import { fileSignature, hasModelFile } from './browserData';
import { isDisplayed, onceDisplayed } from './components/pageVisibility';
import { matchesSave } from './modelFile';
import { isIncompleteStructure } from './structureReport';
import { mayRecover } from './plotDataCache';

export const FIRST_RETRY = Object.freeze({ attempts: 0, pass: 0 });
// The checks to let pass between two requests for what failed: 3, 6, 12, 24 s
// apart with Live Data, then every 30 s.
const checksToPass = (attempts) => Math.min(2 ** attempts, 10) - 1;

/** One check of the folder: whether what failed is asked for again now, and the pace after it. */
export const takeCheck = ({ attempts, pass }) => (pass === 0
    ? { isDue: true, pace: { attempts: attempts + 1, pass: checksToPass(attempts + 1) } }
    : { isDue: false, pace: { attempts, pass: pass - 1 } });

const areLists = (...values) => values.every((value) => Array.isArray(value) || ArrayBuffer.isView(value));
const areNumbers = (...values) => values.every(Number.isFinite);
// The fields the pages draw of each answer without asking whether they are
// there: that they are, as lists or numbers, not what is in the lists. Every
// answer of the server (and of the browser engines) has them, an empty one too.
const HOLDS = {
    files: ({ files }) => areLists(files),
    structure: ({ source, elements, points }) => typeof source === 'string' && areLists(elements, points),
    slice: ({ density, center, thickness }) => areLists(density) && areNumbers(center, thickness),
    sites: ({ elements, sites }) => areLists(elements, sites),
    kde: ({ axes, mean, halfWidths, axisCoords, density, grid, vmax, count, fitCount }) => (
        areLists(axes, mean, halfWidths, axisCoords, density) && areNumbers(grid, vmax, count, fitCount)),
    orientation: ({ polygons, centers, counts, enhancement }) => areLists(polygons, centers, counts, enhancement),
    triplets: ({ triplet, bond12, bond23, binCenters, sinCorrected, density, binWidth, angleCount, apexCount }) => (
        areLists(triplet, bond12, bond23, binCenters, sinCorrected, density) && areNumbers(binWidth, angleCount, apexCount))
};

/** Passes on an answer with this kind's fields; one without them (a cut-off body, another reply) is a failure. */
export const usable = (kind) => (answer) => {
    if (answer && HOLDS[kind](answer)) return answer;
    throw new Error('No usable answer from the server');
};

// The open folder's newest listing, by the order in which App and the Dashboard
// asked: one answer can overtake another.
let asked = 0;
let newest = {};
/** An opening or a Load begins: no listing of the folder asked for before is used any more. */
export const beginListing = (directory) => {
    asked += 1;
    newest = { directory, number: asked, files: newest.directory === directory ? newest.files : null };
};
/** Asks for a folder's files: the newest known when the answer is there, null if none is or its asker has no use for it (`isUsed`). */
export const listFolder = async (directory, isUsed) => {
    asked += 1;
    const number = asked;
    const { files } = usable('files')((await axios.get(`${API_BASE_URL}/api/files`, { params: { dir: directory } })).data);
    if (!isUsed()) return null;
    if (newest.directory !== directory) return files;
    if (number > newest.number) newest = { directory, number, files };
    return newest.files;
};
/** Whether `files` is still the folder's newest listing: a page that failed can answer late for an old one. */
export const isNewest = (directory, files) => newest.directory !== directory
    || (newest.files !== null && fileSignature(newest.files) === fileSignature(files));

// The reads a check may still ask again, in the order the pages began them.
const reads = new Set();
const watchers = new Set();

/** Follow the checks passed to retryFailedReads(), including listings without a model. */
export const watchServerFiles = (onFiles) => {
    watchers.add(onFiles);
    return () => watchers.delete(onFiles);
};

/** Start the server request when the page shows, unless cancelled by then. */
const whenDisplayed = (pageRef, start) => {
    if (isDisplayed(pageRef?.current)) {
        start();
        return undefined;
    }
    return onceDisplayed(pageRef.current, start);
};

/**
 * Asks with `ask()` (a promise of a usable answer) and calls `onAnswer(answer)`
 * or `onFailure(error)`: once for each attempt, until an answer comes, the
 * server refuses the request (mayRecover) or the returned cancel is called,
 * after which nothing is called. The page keeps what a failure says on screen
 * until the next outcome. While the page at `pageRef` is hidden nothing is
 * asked again, and what fell due meanwhile is when it shows. With
 * waitForPage the first request waits too.
 */
export const readServer = (ask, { pageRef, onAnswer, onFailure, waitForPage = false }) => {
    let pace = FIRST_RETRY;
    let isAsking = false;
    let stopWaiting = null;
    // A Load during a request counts once if the request fails.
    let missedLoad = false;
    const send = async () => {
        stopWaiting = null;
        isAsking = true;
        let failure = null;
        try {
            const answer = await ask();
            if (reads.has(read)) onAnswer(answer);
        } catch (error) {
            failure = error;
        }
        isAsking = false;
        if (!reads.has(read)) return;
        if (!failure || !mayRecover(failure)) reads.delete(read);
        if (failure) onFailure(failure);
        if (missedLoad && reads.has(read)) {
            missedLoad = false;
            read.check(true);
        }
    };
    const read = {
        check: (isLoad) => {
            if (isAsking && isLoad) missedLoad = true;
            const { isDue, pace: next } = takeCheck(isLoad ? FIRST_RETRY : pace);
            // Due while the last request is out, or waits for the page: that one counts.
            if (isDue && (isAsking || stopWaiting)) return;
            pace = next;
            if (!isDue) return;
            stopWaiting = whenDisplayed(pageRef, send);
        }
    };
    reads.add(read);
    if (waitForPage) stopWaiting = whenDisplayed(pageRef, send);
    else send();
    return () => {
        reads.delete(read);
        stopWaiting?.();
    };
};

export const STRUCTURE_MAX_POINTS = 1000000;

// Report a mismatch once when the answers settle. A Load alone must not report it again.
export const useSaveNotice = (changed, onMismatch) => {
    const report = useEffectEvent(() => onMismatch?.());
    useEffect(() => { if (changed) report(); }, [changed]);
};

// Atomic Density and Bond Geometry keep the previous complete model during a write.
// Only the answer to the current request can supply a new model or a save notice.
export const readServerStructure = (directory, modelSave, pageRef, setRead, onModel) => {
    setRead((last) => ({ ...last, loading: true, changed: false, error: null }));
    const ask = () => axios.get(`${API_BASE_URL}/api/structure`, {
        params: { dir: directory || '.', maxPoints: STRUCTURE_MAX_POINTS }
    }).then((response) => usable('structure')(response.data));
    return readServer(ask, {
        pageRef,
        onAnswer: (structure) => {
            const changed = !matchesSave(modelSave, structure);
            setRead((last) => {
                if (last.structure?.source === structure.source && isIncompleteStructure(structure)) {
                    return { directory, modelSave, changed, stale: true, structure: last.structure };
                }
                return { directory, modelSave, changed, structure: changed ? null : structure };
            });
            onModel?.({ path: structure.source, changed });
        },
        onFailure: (error) => {
            const message = error.response?.data?.error || 'No usable answer from the server about the model structure';
            setRead((last) => {
                const stale = last.directory === directory && error.response?.status === 409;
                return { directory, modelSave, error: message, stale, structure: stale ? last.structure : null };
            });
            onModel?.({ path: null, error });
        }
    });
};

/**
 * Asks again for what failed and is due, now that the server listed the folder's
 * `files`; all of it on a Load. Without a model there the pages have nothing to
 * ask for, and a new one is a new configuration (App.jsx), which they read anyway.
 */
export const retryFailedReads = (files, isLoad = false) => {
    const pending = [...reads];
    // A changed file supersedes its old request before any retry of that request.
    watchers.forEach((onFiles) => onFiles(files));
    if (hasModelFile(files)) pending.forEach((read) => {
        if (reads.has(read)) read.check(isLoad);
    });
};
