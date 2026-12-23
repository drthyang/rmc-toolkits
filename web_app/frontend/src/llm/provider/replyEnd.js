// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// Whether a reply arrived whole: the one place that decides it, for the agent
// loop and the watchdog's request alike, from what arrived, before anything is
// dropped or repaired. Pure.

// Letters only, so "MAX_TOKENS", "max_tokens" and "maxTokens" are one word.
const letters = (text) => text.toLowerCase().replace(/[^a-z]/g, '');

const WHOLE = new Set(['stop', 'toolcalls', 'functioncall', 'endturn', 'stopsequence', 'eos', 'tooluse']);

/**
 * What a finish reason says, in any case and with whatever follows a colon
 * ("content_filter: RECITATION"): 'whole'; how the reply was cut ('length',
 * 'content_filter', 'stopped'); or 'unknown', any other word.
 */
export const readFinishReason = (reason) => {
    const said = letters(String(reason));
    if (said.includes('filter')) return 'content_filter';
    if (/error|abort|cancel|insufficient/.test(said)) return 'stopped';
    const word = letters(String(reason).split(':')[0]);
    if (word.includes('length') || /^max.*tokens$/.test(word)) return 'length';
    return WHOLE.has(word) ? 'whole' : 'unknown';
};

const WHOLE_REPLY = Object.freeze({ cut: false, unfinished: null });
const NO_MARKER = Object.freeze({ cut: false, unfinished: 'no_marker' });

/**
 * How a reply ended: `cut` at the length limit, or `unfinished` for another
 * reason ('content_filter', 'stopped', 'no_marker': turnPolicy.js UNFINISHED);
 * neither for a whole one.
 *   finishReason   as the server wrote it, or null
 *   ending         the stream's `{ unfinished }` part (client.js, ollama.js):
 *                  'no_marker', 'unreadable', 'unmarked', or null
 *   callsWhole     () → whether every call that arrived is whole; asked only
 *                  when neither the reason nor the ending settles it: a server
 *                  that never sends a marker, or a reason that is not known
 */
export const readReplyEnd = ({ finishReason = null, ending = null, callsWhole = () => true }) => {
    const finish = finishReason ? readFinishReason(finishReason) : null;
    if (finish === 'whole') return WHOLE_REPLY;
    if (finish === 'length') return { cut: true, unfinished: null };
    if (finish && finish !== 'unknown') return { cut: false, unfinished: finish };
    // A data line that cannot be read, or a marker that had to come: cut.
    if (ending === 'no_marker' || ending === 'unreadable') return NO_MARKER;
    if (ending === 'unmarked' || finish === 'unknown') return callsWhole() ? WHOLE_REPLY : NO_MARKER;
    return WHOLE_REPLY;
};
