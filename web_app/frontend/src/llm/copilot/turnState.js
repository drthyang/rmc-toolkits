// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// The transcript of one assistant turn, folded from the turn's events
// (turn.js, agentLoop.js). A turn is an ordered list of items — text segments
// (one per model request, with that request's reasoning) and tool steps —
// plus the final verdict. Pure: `applyTurnEvent(turn, event, now)` returns a
// new turn. A step keeps its tool_end as the loop sent it: its severity
// (`status`, or 'running' / 'stopped'), how the call ended (`resultStatus`,
// the tool contract's, tools.js; null while running and once stopped), the
// app's `note`, the user's `choice`, the tool's `effect` (effects.js) and a
// change tool's `change` record. The step cards read those, never the text
// the model read (questionReply, changeReply).

import { createReferenceStore, fillReferences } from './references';
import { collapseFilledEchoes, fillForDock } from './echoedReferences';
import { fillSeparated } from './separateReferences';
import { parseOutcome } from './verification/outcome';

// Every text segment of an ended turn with its {{r<n>.…}} references filled
// from the turn's own steps (each keeps its ref and the data it sent) and
// its {{ctx.…}} ones from the context as the model read it (the start
// event's `shown`): the answer arrives filled, but text written beside
// earlier calls, or the part a Stop leaves, would show the raw references
// otherwise.
/**
 * The references a turn's items can fill: each step's data under its ref,
 * {{ctx.…}} from the context as the model read it (`shown`). What the
 * earlier segments are filled from, and what the dock fills the text with
 * while it streams (components/referenceDisplay.js).
 */
export const turnReferences = (items, shown = null) => {
    const store = createReferenceStore({ context: shown });
    (items || []).forEach((item) => { if (item.kind === 'tool' && item.ref) store.put(item.ref, item.data); });
    return store;
};

// `once` shows a number typed before its own reference once (echoedReferences.js).
const fillTexts = (items, shown = null, { once = true } = {}) => {
    if (!items.some((item) => item.kind === 'text' && item.text?.includes('{{'))) return items;
    const store = turnReferences(items, shown);
    return items.map((item) => (item.kind === 'text' && item.text?.includes('{{')
        ? { ...item, text: (once ? fillForDock : fillSeparated)(item.text, store) }
        : item));
};

export const newAssistantTurn = (now = 0) => ({
    role: 'assistant',
    items: [],
    text: '',
    outcome: null,
    stoppedBy: null,
    toolsUnsupported: false,
    streaming: true,
    startedAt: now
});

const updateLastText = (items, patch) => {
    const index = items.map((item) => item.kind).lastIndexOf('text');
    if (index < 0) return items;
    const next = [...items];
    next[index] = { ...next[index], ...patch(next[index]) };
    return next;
};

const closeTexts = (items) => items.map((item) => (item.kind === 'text' && item.streaming ? { ...item, streaming: false } : item));

export const applyTurnEvent = (turn, event, now = 0) => {
    switch (event.type) {
        case 'start':
            // The context as the model read it, for the {{ctx.…}} the earlier
            // text segments cite (fillTexts).
            return { ...turn, shown: event.shown ?? null };
        case 'round':
            return {
                ...turn,
                items: [...closeTexts(turn.items), { kind: 'text', text: '', reasoning: '', reasoningMs: null, streaming: true, startedAt: now }]
            };
        case 'text':
            return {
                ...turn,
                items: updateLastText(turn.items, (item) => ({
                    text: item.text + event.delta,
                    // The first answer token freezes how long the model thought.
                    reasoningMs: !item.text && item.reasoning && item.reasoningMs == null ? now - item.startedAt : item.reasoningMs
                }))
            };
        case 'retract':
            // A call written as text: the text was the call, not an answer.
            return { ...turn, items: updateLastText(turn.items, () => ({ text: '' })) };
        case 'reasoning':
            return { ...turn, items: updateLastText(turn.items, (item) => ({ reasoning: item.reasoning + event.delta })) };
        case 'tool_start':
            return {
                ...turn,
                items: [...closeTexts(turn.items), {
                    kind: 'tool',
                    id: event.id,
                    name: event.name,
                    label: event.label,
                    args: event.args,
                    page: event.page,
                    interactive: Boolean(event.interactive),
                    app: Boolean(event.app),
                    reading: Boolean(event.reading),
                    effect: event.effect ?? null,
                    // Set when it ends (tool_end's `analysis`).
                    analysis: false,
                    status: 'running',
                    resultStatus: null,
                    data: null,
                    checks: [],
                    error: null,
                    note: null,
                    choice: null,
                    change: null,
                    ms: null,
                    cached: false,
                    pageParams: null
                }]
            };
        case 'tool_end':
            return {
                ...turn,
                items: turn.items.map((item) => (item.kind === 'tool' && item.id === event.id ? {
                    ...item,
                    status: event.status,
                    resultStatus: event.resultStatus ?? null,
                    args: event.args ?? item.args,
                    data: event.data,
                    checks: event.checks || [],
                    error: event.error,
                    note: event.note ?? null,
                    choice: event.choice ?? null,
                    change: event.change ?? null,
                    ms: event.ms,
                    cached: Boolean(event.cached),
                    ref: event.ref ?? null,
                    // An analysis by the verification's one definition (isAnalysis).
                    analysis: Boolean(event.analysis),
                    pageParams: event.pageParams ?? null
                } : item))
            };
        case 'compacted':
            // Earlier results of this turn were shortened to fit its budget:
            // the turn says so (never silently).
            return { ...turn, compacted: (turn.compacted || 0) + (event.count || 0) };
        case 'tools_unsupported':
            return { ...turn, toolsUnsupported: true };
        case 'gate':
            // The verification sent the answer back, for its evidence or its
            // references (id 'reference'): a 'retract' follows; the footer shows the notice.
            return { ...turn, gates: [...(turn.gates || []), { id: event.id, notice: event.notice, text: event.text ?? '' }] };
        case 'done': {
            // The verdict line is shown as the chip, not repeated in the text;
            // the answer comes filled, earlier segments are filled here.
            const filled = fillTexts(turn.items, turn.shown);
            // A number typed before its own reference is shown once
            // (echoedReferences.js; `text`, which the model reads back, keeps both).
            const raw = typeof event.rawText === 'string' ? event.rawText : '';
            const references = raw.includes('{{') ? turnReferences(turn.items, turn.shown) : null;
            // The model's sentence in the Outcome note, written the same way.
            const sentence = references && parseOutcome(fillReferences(raw, references).text)?.note;
            const outcome = sentence && event.outcome?.note
                ? { ...event.outcome, note: event.outcome.note.split(sentence).join(parseOutcome(fillForDock(raw, references))?.note ?? sentence) }
                : event.outcome;
            const items = event.outcome
                ? updateLastText(filled, () => ({
                    text: references
                        ? collapseFilledEchoes(event.outcome.body, raw, references)
                        : event.outcome.body
                }))
                : filled;
            return {
                ...turn,
                items: closeTexts(items),
                text: event.text,
                outcome,
                stoppedBy: event.stoppedBy,
                cut: Boolean(event.cut),
                reason: event.reason || null,
                audit: Array.isArray(event.audit) ? event.audit : [],
                references: event.references ?? null,
                streaming: false
            };
        }
        default:
            return turn;
    }
};

/**
 * A turn interrupted by Stop or an error: close it and mark running steps
 * stopped. Its last partial text becomes the turn's memory, marked as
 * unfinished so a later question does not read it as a complete answer.
 */
export const closeTurn = (turn, stoppedBy) => {
    const items = fillTexts(turn.items, turn.shown);
    // The partial text, or an answer the evidence gate withdrew. The model reads
    // it back, so it keeps both numbers, as a finished answer's text does.
    const partial = turn.text || [...fillTexts(turn.items, turn.shown, { once: false })].reverse().find((item) => item.kind === 'text' && item.text)?.text
        || turn.gates?.at(-1)?.text || '';
    return {
        ...turn,
        items: closeTexts(items).map((item) => (item.kind === 'tool' && item.status === 'running'
            ? { ...item, status: 'stopped' }
            : item)),
        text: partial.trim() ? `${partial.trim()}\n\n(Interrupted before the answer was finished.)` : '',
        stoppedBy,
        streaming: false
    };
};

// The results of a question that never reached the user.
const NOT_ASKED = ['error', 'skipped', 'unknown_tool'];

/**
 * How a question step stands, as its card and the screen reader say it, read
 * from the step's result (never from the text the model read): `{ state,
 * text }`.
 *   'waiting'    it runs: the card shows the options;
 *   'stopped'    Stop or a restart came before the reply: "Not answered";
 *   'not_asked'  it never reached the user (refused by the loop, malformed,
 *                nobody to ask: resultStatus 'error', 'skipped' or
 *                'unknown_tool'); `text` is the error;
 *   'skipped'    the user skipped (choice.source 'skipped'): the default
 *                stands, if there is one;
 *   'answered'   the user chose an option or typed an answer; `text` is it.
 */
export const questionReply = (step) => {
    if (step.status === 'running') return { state: 'waiting', text: '' };
    if (step.status === 'stopped') return { state: 'stopped', text: 'Not answered' };
    if (NOT_ASKED.includes(step.resultStatus)) return { state: 'not_asked', text: step.error || '' };
    const answer = step.data?.answer;
    if (step.choice?.source === 'skipped') {
        return { state: 'skipped', text: answer ? `Skipped: the Copilot uses its default, ${answer}.` : 'Skipped.' };
    }
    return { state: 'answered', text: answer == null ? '' : String(answer) };
};

/**
 * How a change step stands (a change tool's: effects.js), as its card and the
 * screen reader say it, read from the step's result and its change record
 * (never from the text the model read): `{ state, text }`.
 *   'running'     it runs: preparing the change, waiting for the user on its
 *                 card (the dock knows which) or applying it;
 *   'stopped'     Stop or a restart came first: nothing more was done;
 *   'not_applied' it could not run as asked (an error, or a call that never
 *                 ran: no run open, values the page refuses); `text` is why;
 *   'applied' | 'declined' | 'unchanged' | 'stale'
 *                 the change record's status; `text` is its line, or for a
 *                 stale change the refusal.
 */
export const changeReply = (step) => {
    if (step.status === 'running') return { state: 'running', text: '' };
    if (step.status === 'stopped') return { state: 'stopped', text: 'Stopped before the change was made.' };
    const change = step.change;
    if (step.error || !change) {
        const fail = (step.checks || []).find((check) => check.level === 'fail');
        return { state: 'not_applied', text: step.error || fail?.text || 'The change was not made.' };
    }
    if (change.status === 'stale') {
        const fail = (step.checks || []).find((check) => check.level === 'fail');
        return { state: 'stale', text: fail?.text || change.line };
    }
    return { state: change.status, text: change.line };
};

/**
 * "3 analyses · 1 warning · 1 failed" for a turn's footer, or '' without
 * analyses. It counts the steps that ended as analyses (tool_end's
 * `analysis`: the verification's isAnalysis, which the computed Outcome
 * counts too): not a clarifying question, a skill read or a view tool, nor a
 * call that never ran (an unknown tool, one skipped by the budget) or a step
 * stopped before its end.
 */
export const stepSummary = (items) => {
    const steps = items.filter((item) => item.kind === 'tool' && item.analysis);
    if (!steps.length) return '';
    const count = (status) => steps.filter((item) => item.status === status).length;
    const parts = [`${steps.length} ${steps.length === 1 ? 'analysis' : 'analyses'}`];
    const warn = count('warn');
    const failed = count('failed');
    if (warn) parts.push(`${warn} ${warn === 1 ? 'warning' : 'warnings'}`);
    if (failed) parts.push(`${failed} failed`);
    return parts.join(' · ');
};
