// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// The analysis pages' requests to the local server, and when one that failed is
// asked for again. A page asks through readServer(); the Dashboard, whose check
// of the open folder (Live Data's, or a Load's) finds the server answering,
// passes each listing to retryFailedReads(). Its own failed requests keep the
// same pace (takeCheck), so a lasting failure costs a page no more than it
// costs the Dashboard.

import { hasModelFile } from './browserData';
import { isDisplayed, onceDisplayed } from './components/pageVisibility';
import { isSameSave } from './modelFile';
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

// The reads a check may still ask again, in the order the pages began them.
const reads = new Set();

/**
 * Asks with `ask()` (a promise of a usable answer) and calls `onAnswer(answer)`
 * or `onFailure(error)`: once for each attempt, until an answer comes, the
 * server refuses the request (mayRecover) or the returned cancel is called,
 * after which nothing is called. The page keeps what a failure says on screen
 * until the next outcome. A refusal of a file, named by its entry in the
 * listing as the error's `file`, holds only until that entry changes or has been
 * gone. `pageRef` is an element of the page: while that is hidden nothing is
 * asked again, and what fell due meanwhile is when it shows.
 */
export const readServer = (ask, { pageRef, onAnswer, onFailure }) => {
    let pace = FIRST_RETRY;
    let isAsking = false;
    let stopWaiting = null;
    let refusedFile = null;
    // The listing of a Load that came while the request was out.
    let missedLoad = null;
    const send = async () => {
        stopWaiting = null;
        refusedFile = null;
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
        if (failure && !mayRecover(failure)) refusedFile = failure.file ?? null;
        if (!failure || (!mayRecover(failure) && !refusedFile)) reads.delete(read);
        if (failure) onFailure(failure);
        const files = missedLoad;
        missedLoad = null;
        if (files && reads.has(read)) read.check(files, true);
    };
    const read = {
        check: (files, isLoad) => {
            if (isAsking && isLoad) missedLoad = files;
            const entry = refusedFile && files.find((file) => file.path === refusedFile.path);
            // Gone for now: whatever comes back is another file.
            if (refusedFile && !entry) refusedFile = { path: refusedFile.path };
            const isChanged = Boolean(entry) && !isSameSave(entry, refusedFile);
            if (refusedFile && !isChanged) return;
            const { isDue, pace: next } = takeCheck(isLoad || isChanged ? FIRST_RETRY : pace);
            // Due while the last request is out, or waits for the page: that one counts.
            if (isDue && (isAsking || stopWaiting)) return;
            pace = next;
            if (!isDue) return;
            if (isDisplayed(pageRef?.current)) send();
            else stopWaiting = onceDisplayed(pageRef.current, send);
        }
    };
    reads.add(read);
    send();
    return () => {
        reads.delete(read);
        stopWaiting?.();
    };
};

/**
 * Asks again for what failed and is due, now that the server listed the folder's
 * `files`; all of it on a Load. Without a model there the pages have nothing to
 * ask for, and a new one is a new configuration (App.jsx), which they read anyway.
 */
export const retryFailedReads = (files, isLoad = false) => {
    if (hasModelFile(files)) [...reads].forEach((read) => read.check(files, isLoad));
};
