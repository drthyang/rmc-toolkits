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
import { mayRecover } from './plotDataCache';

export const FIRST_RETRY = Object.freeze({ attempts: 0, pass: 0 });
// The checks to let pass between two requests for what failed: 3, 6, 12, 24 s
// apart with Live Data, then every 30 s.
const checksToPass = (attempts) => Math.min(2 ** attempts, 10) - 1;

/** One check of the folder: whether what failed is asked for again now, and the pace after it. */
export const takeCheck = ({ attempts, pass }) => (pass === 0
    ? { isDue: true, pace: { attempts: attempts + 1, pass: checksToPass(attempts + 1) } }
    : { isDue: false, pace: { attempts, pass: pass - 1 } });

/** A payload as it came, if it is one: a cut-off body arrives as a raw string. */
export const usablePayload = (payload) => {
    if (payload && typeof payload === 'object') return payload;
    throw new Error('No usable answer from the server');
};

// The reads without an answer yet, in the order the pages began them.
const reads = new Set();

/**
 * Asks with `ask()` (a promise of the payload, an object) and calls `onAnswer(payload)`
 * or `onFailure(error)`: once for each attempt, until an answer comes, the
 * server refuses the request (mayRecover) or the returned cancel is called,
 * after which nothing is called. The page keeps what a failure says on screen
 * until the next outcome. `pageRef` is an element of the page: while that is
 * hidden nothing is asked again, and what fell due meanwhile is when it shows.
 */
export const readServer = (ask, { pageRef, onAnswer, onFailure }) => {
    let pace = FIRST_RETRY;
    let isAsking = false;
    let isCancelled = false;
    let stopWaiting = null;
    const send = async () => {
        stopWaiting = null;
        isAsking = true;
        try {
            const answer = usablePayload(await ask());
            if (isCancelled) return;
            onAnswer(answer);
            reads.delete(read);
        } catch (error) {
            if (isCancelled) return;
            if (!mayRecover(error)) reads.delete(read);
            onFailure(error);
        } finally {
            isAsking = false;
        }
    };
    const read = {
        check: (isLoad) => {
            const { isDue, pace: next } = takeCheck(isLoad ? FIRST_RETRY : pace);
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
        isCancelled = true;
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
    if (hasModelFile(files)) [...reads].forEach((read) => read.check(isLoad));
};
