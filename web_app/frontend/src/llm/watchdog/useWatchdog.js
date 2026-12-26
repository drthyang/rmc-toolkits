// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { useEffect, useMemo, useRef, useState } from 'react';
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

const NOT_ASKED = { status: null, stats: null, at: 0, note: null };

// Whether the server always marks the end of a reply: Ollama and LM Studio do.
// One that does not say in time what it is counts as any other.
const marksReplyEnd = (baseUrl, signal) => Promise.race([
    detectServer(baseUrl, { signal }).then((server) => server.kind !== 'openai'),
    new Promise((resolve) => { setTimeout(resolve, SERVER_KIND_MS, false); })
]);

export const useWatchdog = ({ rValueFile, settings }) => {
    const enabled = Boolean(settings?.watchdogEnabled);
    const plotData = rValueFile?.plotData || null;
    // The .log column the chart draws (one fit term's chi^2, not the total),
    // and whether the verdict judged every term and their total (a log that
    // names its chi^2 columns) or that column alone.
    const column = plotData?.chiColumn || null;
    const allTerms = Array.isArray(plotData?.chiTerms?.total);
    const status = useMemo(() => enabled && plotData?.series?.[0]?.y?.length >= 2 ? classifyRun(plotData) : 'off',
        [enabled, plotData]);
    const [last, setLast] = useState(NOT_ASKED);
    const pendingRef = useRef(null);

    const { baseUrl, model, apiKey, watchdogIntervalMin = 5 } = settings || {};

    // Neither a note nor its record counts for another run, address or model.
    const run = runOf(rValueFile?.path);
    const target = [run, baseUrl, model].join('\n');
    // The run now charted, and since when; the badge's first one counts at once.
    const chartedRef = useRef(null);
    // An unread log marks a fresh opening, even for a folder of the same name.
    // A missed save passes no file until the new history arrives.
    const opening = Boolean(rValueFile && !plotData && !rValueFile.parseError);
    // A flip discards the note for good, but the last request still counts.
    if (last !== NOT_ASKED && (opening || (rValueFile && last.target !== target))) setLast(NOT_ASKED);
    else if (last.note && status !== 'off' && last.status !== status) setLast({ ...last, note: null });
    // Counts the waits for a change to settle, to look again after each.
    const [waits, setWaits] = useState(0);

    // A request belongs to its target and key: another one (or leaving the
    // page) ends it, so it never holds up the next.
    useEffect(() => () => {
        pendingRef.current?.abort();
        pendingRef.current = null;
    }, [target, opening, apiKey]);

    useEffect(() => {
        if (status === 'off') return undefined;
        if (chartedRef.current?.run !== run) {
            chartedRef.current = { run, since: chartedRef.current ? performance.now() : -Infinity };
        }

        if (!baseUrl || !model || pendingRef.current) return undefined;
        const statusChanged = status !== last.status;
        const intervalElapsed = Date.now() - last.at >= watchdogIntervalMin * MS_PER_MINUTE;
        if (!statusChanged && !intervalElapsed) return undefined;
        const stats = watchdogRunStats(plotData);
        if (!statusChanged && !significantChange(last.stats, stats)) return undefined;
        const wait = Math.max(settingsSettleIn(), RUN_SETTLE_MS - (performance.now() - chartedRef.current.since));
        if (wait > 0) {
            const timer = setTimeout(() => setWaits((count) => count + 1), wait);
            return () => clearTimeout(timer);
        }

        const controller = new AbortController();
        pendingRef.current = controller;
        let note;
        marksReplyEnd(baseUrl, controller.signal).then((marksEnd) => completeChat({
            marksEnd,
            baseUrl,
            model,
            apiKey,
            messages: buildWatchdogMessages(stats, status, last.status, column),
            temperature: temperatureFor({ baseUrl, model }, 0),
            signal: controller.signal
        })).then((reply) => {
            const parsed = parseWatchdogReply(reply);
            note = parsed?.note || reply.trim().slice(0, 200) || null;
        }).catch(() => {
            // Keep any earlier note for this verdict.
        }).finally(() => {
            if (controller.signal.aborted) return;
            pendingRef.current = null;
            // Record even a failure. Settling also checks whether the verdict
            // changed during the request and needs its own note.
            const at = Date.now();
            setLast((previous) => ({
                target, status, stats, at,
                note: note === undefined ? previous.note : { text: note, at }
            }));
        });
        return undefined;
    }, [status, plotData, last, run, target, baseUrl, model, apiKey, waits, watchdogIntervalMin, column]);

    const note = status === 'off' ? null : last.note;
    return {
        status, source: note ? 'llm' : 'heuristic', note: note?.text ?? null,
        lastCheckedAt: note?.at ?? null, column, allTerms
    };
};
