// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { useEffect, useRef, useState } from 'react';
import { completeChat } from '../provider/client';
import { detectServer } from '../provider/contextGuard';
import { temperatureFor } from '../provider/sampling';
import { buildWatchdogMessages, parseWatchdogReply } from '../prompts/templates';
import { settingsSettleIn } from '../settings';
import { classifyRun, significantChange, watchdogRunStats } from './heuristics';

// The Live Data poll refreshes rValueFile. The watchdog judges every chi^2
// term and their total by the same rule as the Copilot's assess_convergence
// (heuristics.js judgeConvergence). The chart draws the last column. The LLM is only
// asked to narrate, and only about a new run, at a new address or model, when
// the status flips or when enough genuinely new data arrived — never on the raw
// 3-second poll cadence. Its request runs at temperature 0, or with none for a
// model that takes none (Claude: provider/sampling.js).

const MS_PER_MINUTE = 60000;
// How long the question what kind of server it is may take.
const SERVER_KIND_MS = 2000;

// The run a chi^2 history belongs to: the folder and stem of its first log
// (`<stem>-NN.log`; several logs come joined as `r-value:<path>|<path>`), so a
// restart's new log leaves it the same.
const runOf = (path = '') => /^(?:r-value:)?(.+?)-\d{2,}\.log(?:\||$)/.exec(path)?.[1] ?? path;

// How long another run must stay charted before it is asked about.
const RUN_SETTLE_MS = 100;

const NOT_ASKED = { target: null, status: null, stats: null, at: 0 };
const INITIAL_STATE = { status: 'unknown', source: 'heuristic', note: null, lastCheckedAt: null };

// Whether the server always marks the end of a reply: Ollama and LM Studio do.
// One that does not say in time what it is counts as any other.
const marksReplyEnd = (baseUrl, signal) => Promise.race([
    detectServer(baseUrl, { signal }).then((server) => server.kind !== 'openai'),
    new Promise((resolve) => { setTimeout(resolve, SERVER_KIND_MS, false); })
]);

export const useWatchdog = ({ rValueFile, settings }) => {
    const enabled = Boolean(settings?.watchdogEnabled);
    const plotData = rValueFile?.plotData || null;
    const history = plotData?.series?.[0]?.y || null;
    // The .log column the chart draws (one fit term's chi^2, not the total),
    // and whether the verdict judged every term and their total (a log that
    // names its chi^2 columns) or that column alone.
    const column = plotData?.chiColumn || null;
    const allTerms = Array.isArray(plotData?.chiTerms?.total);
    // A rewrite can change the total while the drawn column stays flat.
    const nSteps = history?.length || 0;
    const lastValue = nSteps ? history[nSteps - 1] : null;
    const lastTotal = allTerms ? plotData.chiTerms.total.at(-1) : null;

    const [state, setState] = useState(INITIAL_STATE);
    // Latest plot data by ref (updated every render, before the analysis
    // effect below runs) so the effect can depend on cheap primitives instead
    // of the array identity, which Live Data churns every poll.
    const plotDataRef = useRef(null);
    useEffect(() => {
        plotDataRef.current = plotData;
    });
    const inFlightRef = useRef(false);
    const abortRef = useRef(null);
    // Last LLM call bookkeeping for the throttle gate.
    const lastLlmRef = useRef(NOT_ASKED);

    const { baseUrl, model, apiKey, watchdogIntervalMin = 5 } = settings || {};

    // What a note is written for, and by: neither the note nor its record
    // (lastLlmRef) counts for another run, address or model.
    const run = runOf(rValueFile?.path);
    const target = [run, baseUrl, model].join('\n');
    // The run now charted, and since when; the badge's first one counts at once.
    const chartedRef = useRef(null);
    // An unread log marks a fresh opening, even for a folder of the same name.
    // A missed save passes no file until the new history arrives.
    const opening = Boolean(rValueFile && !plotData && !rValueFile.parseError);
    // Another log may already be parsed when it becomes the charted run.
    if (state !== INITIAL_STATE && (opening || (run && state.run !== run))) setState(INITIAL_STATE);
    // After a gap, show the saved note only once the verdict has been checked.
    if (!rValueFile && state.run && !state.paused) setState({ ...state, paused: true });
    // Counts the waits for a change to settle, to look again after each.
    const [waits, setWaits] = useState(0);

    // A request belongs to its target and key: another one (or leaving the
    // page) ends it, so it never holds up the next.
    useEffect(() => () => {
        abortRef.current?.abort();
        abortRef.current = null;
        inFlightRef.current = false;
    }, [target, opening, apiKey]);

    useEffect(() => {
        if (opening) lastLlmRef.current = NOT_ASKED;
    }, [opening]);

    useEffect(() => {
        if (!enabled || nSteps < 2) return undefined;
        const status = classifyRun(plotDataRef.current);
        const stats = watchdogRunStats(plotDataRef.current);
        if (lastLlmRef.current.target !== target) lastLlmRef.current = NOT_ASKED;
        const last = lastLlmRef.current;

        // The note goes with the verdict, and with what it was written for.
        setState((current) => {
            if (current.run === run && current.status === status && (last !== NOT_ASKED || current.source === 'heuristic')) {
                return current.paused ? { ...current, paused: false } : current;
            }
            return { run, status, source: 'heuristic', note: null, lastCheckedAt: current.lastCheckedAt };
        });

        if (chartedRef.current?.run !== run) {
            chartedRef.current = { run, since: chartedRef.current ? performance.now() : -Infinity };
        }

        if (!baseUrl || !model || inFlightRef.current) return undefined;
        const statusChanged = status !== last.status;
        const intervalElapsed = Date.now() - last.at >= watchdogIntervalMin * MS_PER_MINUTE;
        if (!statusChanged && !(intervalElapsed && significantChange(last.stats, stats))) {
            return undefined;
        }
        const wait = Math.max(settingsSettleIn(), RUN_SETTLE_MS - (performance.now() - chartedRef.current.since));
        if (wait > 0) {
            const timer = setTimeout(() => setWaits((count) => count + 1), wait);
            return () => clearTimeout(timer);
        }

        inFlightRef.current = true;
        const controller = new AbortController();
        abortRef.current = controller;
        marksReplyEnd(baseUrl, controller.signal).then((marksEnd) => completeChat({
            marksEnd,
            baseUrl,
            model,
            apiKey,
            messages: buildWatchdogMessages(stats, status, last.status, column),
            temperature: temperatureFor({ baseUrl, model }, 0),
            signal: controller.signal
        })).then((reply) => {
            if (abortRef.current !== controller) return;
            const parsed = parseWatchdogReply(reply);
            setState((current) => ({
                ...current,
                source: 'llm',
                note: parsed?.note || reply.trim().slice(0, 200) || null,
                lastCheckedAt: Date.now()
            }));
        }).catch(() => {
            // Unreachable server or a malformed reply: the heuristic badge is
            // already correct, so failures are silent by design.
        }).finally(() => {
            if (abortRef.current !== controller) return;
            // Record the attempt either way so a broken server is retried on
            // the throttle schedule instead of every poll.
            lastLlmRef.current = { target, status, stats, at: Date.now() };
            inFlightRef.current = false;
        });
        return undefined;
    }, [enabled, nSteps, lastValue, lastTotal, run, target, baseUrl, model, apiKey, waits, watchdogIntervalMin, column]);

    if (!enabled || nSteps < 2 || state.paused) {
        return { status: 'off', source: 'heuristic', note: null, lastCheckedAt: null, column, allTerms };
    }
    const { status, source, note, lastCheckedAt } = state;
    return { status, source, note, lastCheckedAt, column, allTerms };
};
