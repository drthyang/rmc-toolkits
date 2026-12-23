// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// A reply that did not arrive whole is never taken for a whole one: through
// the real provider (client.js, ollama.js, contextGuard.js, model.js) and the
// agent loop, over a fake fetch that serves the bytes. Per case: what the turn
// ends on, the calls that ran and the requests that went out.

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { runCopilotTurn } from '../copilot/agentLoop';
import { explainModelError } from '../copilot/robustness';
import { completeChat, streamChat } from '../provider/client';
import { forgetServers } from '../provider/contextGuard';
import { providerModel } from '../provider/model';

const NO_MARKER = 'the reply ended without the server marking it finished';
const FILTERED = 'the provider\'s content filter stopped the reply';
const UNREADABLE = 'part of the reply could not be read';
const STOPPED = 'the server stopped the reply before it was finished';
const LENGTH = 'the reply was cut at the length limit';

const SERVERS = {
    ollama: 'http://localhost:11434/v1',
    lmstudio: 'http://localhost:1234/v1',
    // LM Studio with the model not loaded: the request loads it (contextGuard.js).
    unloaded: 'http://localhost:4321/v1',
    openai: 'https://api.openai.com/v1',
    gemini: 'https://generativelanguage.googleapis.com/v1beta/openai',
    anthropic: 'https://api.anthropic.com/v1',
    other: 'http://box.test/v1',
    elsewhere: 'http://elsewhere.test/v1'
};
const MARKED = ['ollama', 'lmstudio', 'unloaded', 'openai', 'gemini', 'anthropic'];

const probe = (server, path) => {
    if (server === 'ollama' && path === '/api/version') return { version: '0.40.2' };
    if (server === 'lmstudio' && path === '/api/v0/models') return { data: [{ id: 'm', state: 'loaded', loaded_context_length: 65536 }] };
    if (server === 'unloaded' && path === '/api/v0/models') return { data: [{ id: 'm', state: 'not-loaded' }] };
    return {};
};

// One reply as its server writes it: text, calls ([name, argument text] each)
// and how it ends: a finish reason, or null for a stream that just stops.
const wire = (server, { text = '', calls = [], finish = null }) => {
    if (server === 'ollama') {
        const line = (chunk) => `${JSON.stringify(chunk)}\n`;
        return [
            text && line({ message: { content: text }, done: false }),
            ...calls.map(([name, args]) => line({ message: { tool_calls: [{ function: { name, arguments: args } }] }, done: false })),
            finish && line({ message: { content: '' }, done: true, done_reason: finish })
        ].filter(Boolean).join('');
    }
    const event = (delta, reason = null) => `data: ${JSON.stringify({ choices: [{ delta, finish_reason: reason }] })}\n\n`;
    return [
        text && event({ content: text }),
        ...calls.map(([name, args], index) => event({ tool_calls: [{ index, id: `c${index}`, function: { name, arguments: args } }] })),
        finish && `${event({}, finish)}data: [DONE]\n\n`
    ].filter(Boolean).join('');
};

const bytes = (text) => new TextEncoder().encode(text);

// A body that sends `text`, then fails with `error`, or stays open until the
// request is aborted (`hang`).
const brokenBody = (text, { error = null, signal = null } = {}) => new ReadableStream({
    start(controller) {
        controller.enqueue(bytes(text));
        signal?.addEventListener('abort', () => controller.error(new DOMException('The user aborted a request.', 'AbortError')));
    },
    pull(controller) { if (error) controller.error(error); }
}, { highWaterMark: 0 });

const ANSWER = { text: 'Final.', finish: 'stop' };

const ask = async (server, replies, { onEvent = null, signal, tools } = {}) => {
    const bodies = [];
    const queue = [...replies];
    vi.stubGlobal('fetch', vi.fn(async (url, options = {}) => {
        const { pathname } = new URL(url);
        if (!/chat/.test(pathname)) return Response.json(probe(server, pathname));
        bodies.push(JSON.parse(options.body));
        const reply = queue.shift() ?? ANSWER;
        if (reply instanceof Response) return reply;
        if (typeof reply === 'function') return reply(options);
        return new Response(typeof reply === 'string' ? reply : wire(server, reply));
    }));
    const ran = [];
    const measure = {
        name: 'measure',
        description: 'Measure.',
        parameters: { type: 'object', properties: { site: { type: 'integer' }, width: { type: 'number' } } },
        run: async (args) => { ran.push(args); return { data: { value: 1 }, checks: [] }; }
    };
    const events = [];
    let error = null;
    try {
        for await (const event of runCopilotTurn({
            model: providerModel({ baseUrl: SERVERS[server], model: 'm', temperature: 0 }),
            messages: [{ role: 'user', content: 'q' }], tools: tools ?? [measure], signal
        })) {
            events.push(event);
            onEvent?.(event);
        }
    } catch (failure) {
        error = failure;
    }
    const done = events.find((event) => event.type === 'done') ?? null;
    return { done, error, bodies, ran, events };
};

const toolMessages = (body) => body.messages.filter((message) => message.role === 'tool');

beforeEach(() => forgetServers());
afterEach(() => vi.unstubAllGlobals());

describe('an answer that was cut off', () => {
    const TEXT = 'The fit is good, but the';

    it.each(MARKED)('%s: a reply with no finish marker is partial, and says why', async (server) => {
        const { done, bodies } = await ask(server, [{ text: TEXT }]);
        expect(done).toMatchObject({ text: TEXT, stoppedBy: 'answer', cut: false, reason: NO_MARKER, outcome: { status: 'partial', reasons: [NO_MARKER] } });
        expect(bodies).toHaveLength(1);
    });

    it('a content filter and the length limit are partial too, each with its own reason', async () => {
        const filtered = await ask('openai', [{ text: TEXT, finish: 'content_filter' }]);
        expect(filtered.done).toMatchObject({ cut: false, reason: FILTERED, outcome: { status: 'partial', reasons: [FILTERED] } });
        for (const server of ['openai', 'ollama']) {
            const { done } = await ask(server, [{ text: TEXT, finish: 'length' }]);
            expect(done).toMatchObject({ cut: true, reason: null, outcome: { status: 'partial', reasons: ['the reply was cut at the length limit'] } });
        }
    });

    it('either marker is enough: a finish reason without [DONE], or [DONE] without one', async () => {
        const event = `data: ${JSON.stringify({ choices: [{ delta: { content: 'Fine.' }, finish_reason: 'stop' }] })}\n\n`;
        const bare = `data: ${JSON.stringify({ choices: [{ delta: { content: 'Fine.' } }] })}\n\ndata: [DONE]\n\n`;
        for (const reply of [event, bare]) {
            const { done } = await ask('openai', [reply]);
            expect(done).toMatchObject({ text: 'Fine.', reason: null, outcome: { status: 'achieved' } });
        }
    });

    it('a last line without its newline is read, on both dialects, a character split over two reads included', async () => {
        for (const server of ['openai', 'ollama']) {
            const { done } = await ask(server, [wire(server, { text: 'The fit is not good.', finish: 'stop' }).trimEnd()]);
            expect(done).toMatchObject({ text: 'The fit is not good.', reason: null });
        }
        const event = (content, finish) => `data: ${JSON.stringify({ choices: [{ delta: { content }, finish_reason: finish }] })}`;
        const whole = bytes(`${event('The fit is', null)}\n\n${event(' not good, 2 Å off.', 'stop')}`);
        const at = whole.indexOf(0xc3) + 1;
        const { done } = await ask('openai', [new Response(new ReadableStream({
            start(controller) { controller.enqueue(whole.slice(0, at)); controller.enqueue(whole.slice(at)); controller.close(); }
        }))]);
        expect(done).toMatchObject({ text: 'The fit is not good, 2 Å off.', reason: null });
    });
});

describe('a server that never sends a finish marker', () => {
    it('gets no notice on its answers, and its whole calls run', async () => {
        for (let turn = 0; turn < 2; turn += 1) {
            const { done, ran } = await ask('other', [{ calls: [['measure', '{"site": 3}']] }, { text: 'Fine.' }]);
            expect(done).toMatchObject({ text: 'Fine.', cut: false, reason: null, outcome: { status: 'achieved' } });
            expect(ran).toEqual([{ site: 3 }]);
        }
    });

    it('is told from one that sent a marker before in this session: there a missing one counts', async () => {
        expect((await ask('other', [{ text: 'One' }])).done.reason).toBeNull();
        await ask('other', [ANSWER]);
        expect((await ask('other', [{ text: 'One' }])).done.reason).toBe(NO_MARKER);
        // Another address starts unknown.
        expect((await ask('elsewhere', [{ text: 'One' }])).done.reason).toBeNull();
    });

    it('runs none of a reply\'s calls when one has no whole arguments', async () => {
        for (const calls of [[['measure', '']], [['measure', '{"site": 3, "wid']], [['measure', '{"site": 3}'], ['measure', '{"si']]]) {
            const { ran, bodies } = await ask('other', [{ calls }]);
            expect(ran).toEqual([]);
            expect(toolMessages(bodies[1])).toEqual([]);
        }
    });
});

describe('a call from an incomplete reply never runs', () => {
    const CALLS = {
        'its name only': [['measure', '']],
        'half its arguments': [['measure', '{"site": 3, "wid']],
        'whole arguments': [['measure', '{"site": 3}']],
        'a whole call beside a cut one': [['measure', '{"site": 3}'], ['measure', '{"si']]
    };
    const ENDS = { openai: [null, 'length', 'content_filter'], gemini: [null], anthropic: [null], lmstudio: [null, 'length'], unloaded: [null], ollama: [null, 'length'] };

    it.each(Object.keys(ENDS))('%s', async (server) => {
        for (const finish of ENDS[server]) {
            for (const [name, written] of Object.entries(CALLS)) {
                // Ollama sends each call whole: its arguments are an object.
                const calls = server === 'ollama' ? written.map(([tool]) => [tool, { site: 3 }]) : written;
                const { ran, bodies, events, done } = await ask(server, [{ calls, finish }]);
                const label = `${name}, ${finish}`;
                expect(ran, label).toEqual([]);
                expect(events.filter((event) => event.type === 'tool_start'), label).toEqual([]);
                // Asked again once, with the reminder an empty reply gets.
                expect(bodies, label).toHaveLength(2);
                expect(toolMessages(bodies[1]), label).toEqual([]);
                expect(bodies[1].messages.at(-1).content, label).toContain(finish === 'length'
                    ? 'Your last reply had no answer and no analysis call (it reached the length limit while reasoning). '
                    : 'Your last reply had no answer and no analysis call. ');
                expect(done.text, label).toBe('Final.');
            }
        }
    });

    it('with text beside it, the text is the answer, marked as incomplete', async () => {
        const { ran, bodies, done } = await ask('openai', [{ text: 'Let me measure.', calls: [['measure', '']] }]);
        expect(ran).toEqual([]);
        expect(bodies).toHaveLength(1);
        expect(done).toMatchObject({ text: 'Let me measure.', reason: NO_MARKER, outcome: { status: 'partial' } });
    });

    it('written as JSON text, it is not run and not shown as an answer', async () => {
        const text = '{"name": "measure", "arguments": {"site": 3}}';
        const { ran, done, events } = await ask('openai', [{ text }]);
        expect(ran).toEqual([]);
        expect(events.some((event) => event.type === 'retract')).toBe(true);
        expect(done.text).toBe('Final.');
        // Whole, it runs as before.
        expect((await ask('openai', [{ text, finish: 'stop' }])).ran).toEqual([{ site: 3 }]);
    });

    it('cut twice, the turn ends empty and says why', async () => {
        const cut = { calls: [['measure', '']] };
        const { ran, done } = await ask('openai', [cut, cut]);
        expect(ran).toEqual([]);
        expect(done).toMatchObject({ text: '', stoppedBy: 'empty', reason: `the model wrote no answer, even after a reminder; ${NO_MARKER}` });
    });

    it('nor when the user presses Stop, while the reply arrives or as it ends', async () => {
        const call = { text: 'Measuring.', calls: [['measure', '{"site": 3}']] };
        for (const server of MARKED) {
            const calls = server === 'ollama' ? [['measure', { site: 3 }]] : call.calls;
            // The call has arrived; the reply is still open.
            const during = new AbortController();
            const open = ({ signal }) => new Response(brokenBody(wire(server, { ...call, calls }), { signal }));
            const stopped = await ask(server, [open], {
                signal: during.signal, onEvent: (event) => { if (event.type === 'text') setTimeout(() => during.abort(), 5); }
            });
            expect(stopped.error?.name, server).toBe('AbortError');
            expect(stopped.ran, server).toEqual([]);
            // The whole reply has arrived; Stop comes before its call runs.
            const after = new AbortController();
            const late = await ask(server, [{ ...call, calls, finish: 'stop' }], {
                signal: after.signal, onEvent: (event) => { if (event.type === 'tool_start') after.abort(); }
            });
            expect(late.error?.name, server).toBe('AbortError');
            expect(late.ran, server).toEqual([]);
        }
    });
});

describe('a stream that breaks', () => {
    it.each(['openai', 'lmstudio', 'unloaded', 'ollama'])('%s: fails with what happened and what to check, and runs no call', async (server) => {
        const calls = [['measure', server === 'ollama' ? { site: 3 } : '{"site": 3}']];
        const cause = new TypeError('Error in input stream');
        const { error, ran, done } = await ask(server, [() => new Response(brokenBody(wire(server, { text: 'The fit', calls }), { error: cause }))]);
        expect(error.message).toBe('The connection closed before the reply was finished (Error in input stream).');
        expect(error.cause).toBe(cause);
        expect(explainModelError(error).hint).toBe('The connection to the model server was lost. Check that it is still running.');
        expect(ran).toEqual([]);
        expect(done).toBeNull();
    });
});

describe('an error sent as an array', () => {
    const refusal = (message, status = 400) => Response.json([{ error: { code: status, message } }], { status });

    it('keeps the server\'s reason, as an HTTP failure and mid-stream', async () => {
        const http = await ask('gemini', [refusal('API key not valid.')]);
        expect(http.error).toMatchObject({ message: 'HTTP 400: API key not valid.', status: 400 });
        const event = await ask('gemini', [`${wire('gemini', { text: 'The' })}data: ${JSON.stringify([{ error: { message: 'overloaded' } }])}\n\n`]);
        expect(event.error?.message).toBe('The server stopped the reply: overloaded');
        const empty = await ask('gemini', [Response.json([], { status: 500 })]);
        expect(empty.error.message).toBe('HTTP 500');
    });

    it('is asked again without tools only when it says the model takes none', async () => {
        const unsupported = await ask('gemini', [refusal('Function calling is not supported by this model.')]);
        expect(unsupported.events.map((event) => event.type)).toContain('tools_unsupported');
        expect(unsupported.bodies.map((body) => 'tools' in body)).toEqual([true, false]);
        for (const message of ['Invalid schema for tools[0].function.parameters: "integer" is not supported.', 'API key not valid.', 'Unknown name "tools".']) {
            const { error, bodies } = await ask('gemini', [refusal(message)]);
            expect(bodies, message).toHaveLength(1);
            expect(error.message).toBe(`HTTP 400: ${message}`);
        }
    });
});

describe('the finish reason, as servers write it', () => {
    const half = { text: '', calls: [['measure', '']] };

    it('a reason that says the reply was cut is read whatever its case and what follows it', async () => {
        const cases = [
            ['content_filter: RECITATION', FILTERED], ['function_call_filter: MALFORMED_FUNCTION_CALL', FILTERED], ['CONTENT_FILTER', FILTERED],
            ['error', STOPPED], ['abort', STOPPED], ['cancelled', STOPPED], ['insufficient_system_resource', STOPPED],
            ['SAFETY', FILTERED], ['RECITATION', FILTERED], ['refusal', FILTERED], ['MALFORMED_FUNCTION_CALL', STOPPED],
            ['model_context_window_exceeded', null], ['MAX_TOKENS', null], ['max_tokens: 8192', null], ['Length', null]
        ];
        for (const [finish, reason] of cases) {
            const { done } = await ask('gemini', [{ text: 'The fit is good, but the', finish }]);
            expect(done, finish).toMatchObject({ cut: reason === null, reason, outcome: { status: 'partial', reasons: [reason ?? LENGTH] } });
            const { ran } = await ask('gemini', [{ ...half, finish }]);
            expect(ran, finish).toEqual([]);
        }
        // Ollama's own word for it is kept too.
        expect((await ask('ollama', [{ text: 'The', finish: 'error' }])).done.reason).toBe(STOPPED);
    });

    it('a reason that says the reply is whole is read the same way', async () => {
        for (const finish of ['stop', 'STOP', 'stop: end of text', 'tool_calls', 'function_call', 'end_turn', 'stop_sequence', 'eos', 'eos_token', 'tool_use']) {
            expect((await ask('gemini', [{ text: 'Fine.', finish }])).done, finish).toMatchObject({ cut: false, reason: null, outcome: { status: 'achieved' } });
            // Marked as whole, a call without arguments is one that needs none.
            expect((await ask('gemini', [{ ...half, finish }])).ran, finish).toEqual([{}]);
        }
    });

    it('any other word: no notice, and the calls run only when each one is whole', async () => {
        for (const server of ['gemini', 'ollama']) {
            expect((await ask(server, [{ text: 'Fine.', finish: 'paused' }])).done, server).toMatchObject({ cut: false, reason: null });
        }
        expect((await ask('gemini', [{ calls: [['measure', '{"site": 3}']], finish: 'paused' }])).ran).toEqual([{ site: 3 }]);
        expect((await ask('gemini', [{ calls: [['measure', '{"site": 3}'], ['measure', '']], finish: 'paused' }])).ran).toEqual([]);
    });
});

describe('what arrived decides, before anything is dropped', () => {
    const event = (toolCall) => `data: ${JSON.stringify({ choices: [{ delta: { tool_calls: [toolCall] } }] })}\n\n`;
    const whole = event({ index: 0, id: 'c0', function: { name: 'measure', arguments: '{"site": 3}' } });

    it('a second call that has no name yet stops the first one too', async () => {
        const seconds = [
            { index: 1 }, { index: 1, id: 'c1' }, { id: 'c1' }, { index: 1, function: { arguments: '' } },
            // Its arguments whole, its name lost.
            { index: 1, id: 'c1', function: { arguments: '{"site": 4}' } }, { index: 1, function: { arguments: '{"site": 4}' } },
            // The index used again for the next call: its id is what is new.
            { index: 0, id: 'c1' }, { index: 0, id: 'c1', function: { name: 'measure', arguments: '' } }, { function: { arguments: '{"si' } }
        ];
        for (const second of seconds) {
            const { ran, done } = await ask('other', [whole + event(second)]);
            expect(ran, JSON.stringify(second)).toEqual([]);
            expect(done.text).toBe('Final.');
            forgetServers();
        }
        // The same call named again, with white space or nothing, is still that call.
        for (const again of [' ', '\n', '']) {
            for (const identity of [{ index: 0, id: 'c0' }, { id: 'c0' }, { index: 0 }]) {
                const { ran } = await ask('other', [whole + event({ ...identity, function: { name: 'measure', arguments: again } })]);
                expect(ran, JSON.stringify([identity, again])).toEqual([{ site: 3 }]);
                forgetServers();
            }
        }
        const named = ['{"si', 'te":', ' 3}'].map((piece) => event({ index: 0, id: 'c0', function: { name: 'measure', arguments: piece } }));
        expect((await ask('other', [named.join('')])).ran).toEqual([{ site: 3 }]);
        forgetServers();
        // The same call in pieces is one whole call.
        const pieces = [{ index: 0, id: 'c0', function: { name: 'measure', arguments: '' } }, { index: 0, function: { arguments: '{"site"' } }, { index: 0, function: { arguments: ': 3}' } }];
        expect((await ask('other', [pieces.map(event).join('')])).ran).toEqual([{ site: 3 }]);
    });

    it('calls written as text are read the same way', async () => {
        const good = '{"name": "measure", "arguments": {"site": 3}}';
        for (const text of [`[${good}, {"name": "measure", "arguments": "{\\"si"}]`, `[${good}, {"name": "measure"}]`, '{"name": "measure"}', '{"name": "measure", "arguments": ""}']) {
            const { ran, done, events } = await ask('other', [{ text }]);
            expect(ran, text).toEqual([]);
            expect(events.map((item) => item.type), text).toContain('retract');
            expect(done.text, text).toBe('Final.');
            forgetServers();
        }
        expect((await ask('other', [{ text: `[${good}]` }])).ran).toEqual([{ site: 3 }]);
        // From a reply marked as whole, a name alone still is a call that needs no arguments.
        expect((await ask('other', [{ text: '{"name": "measure"}', finish: 'stop' }])).ran).toEqual([{}]);
    });

    it('a data line that cannot be read proves the cut, on any server', async () => {
        const next = event({ index: 1, id: 'c1', function: { name: 'measure', arguments: '{"site": 4}' } });
        for (const rest of [next.slice(0, 40), `${next.slice(0, 40)}\n\n`, 'data:', 'da']) {
            const { ran, bodies } = await ask('other', [whole + rest]);
            expect(ran, JSON.stringify(rest)).toEqual([]);
            expect(bodies).toHaveLength(2);
            forgetServers();
        }
        const text = await ask('other', [`${wire('other', { text: 'The fit' })}${next.slice(0, 40)}`]);
        expect(text.done).toMatchObject({ text: 'The fit', reason: UNREADABLE, outcome: { status: 'partial', reasons: [UNREADABLE] } });
        // Not a data line, or after the reply was marked as whole: nothing was lost.
        for (const [reply, reason] of [[`${wire('other', { text: 'Fine.' })}: keep-alive`, null], [`${wire('openai', { text: 'Fine.', finish: 'stop' }).replace('data: [DONE]\n\n', '')}data: {"usa`, null]]) {
            forgetServers();
            expect((await ask('other', [reply])).done.reason).toBe(reason);
        }
    });

    it('a line lost in the middle is a cut whatever marker comes after it; one lost after the finish reason is not', async () => {
        const text = (content) => `data: ${JSON.stringify({ choices: [{ delta: { content } }] })}\n\n`;
        const broken = 'data: {"choices":[{"delta":{"content":" not\n\n';
        const ends = [wire('openai', { finish: 'stop' }), wire('openai', { finish: 'stop' }).replace('data: [DONE]\n\n', ''), 'data: [DONE]\n\n'];
        for (const server of ['openai', 'other']) {
            for (const end of ends) {
                const { done } = await ask(server, [text('The fit is') + broken + text(' good.') + end]);
                expect(done, end).toMatchObject({ text: 'The fit is good.', cut: false, reason: UNREADABLE, outcome: { status: 'partial', reasons: [UNREADABLE] } });
                expect((await ask(server, [whole + broken + end])).ran, end).toEqual([]);
            }
        }
        const line = (chunk) => `${JSON.stringify(chunk)}\n`;
        const call = line({ message: { tool_calls: [{ function: { name: 'measure', arguments: { site: 3 } } }] }, done: false });
        const last = line({ message: { content: '' }, done: true, done_reason: 'stop' });
        expect((await ask('ollama', [`${call}{"message":{"con\n${last}`])).ran).toEqual([]);
        expect((await ask('ollama', [`${wire('ollama', { text: 'Fine.' })}{"message":{"con\n${last}`])).done.reason).toBe(UNREADABLE);
        expect((await ask('ollama', [`${call}${last}{"mess`])).ran).toEqual([{ site: 3 }]);
        const after = `${whole}${wire('openai', { finish: 'tool_calls' }).replace('data: [DONE]\n\n', '')}${broken}data: [DONE]\n\n`;
        expect((await ask('openai', [after])).ran).toEqual([{ site: 3 }]);
    });

    it('what is left of a line after the finish reason is ignored, however it ends', async () => {
        for (const server of ['openai', 'lmstudio', 'other']) {
            const end = wire('openai', { finish: 'tool_calls' }).replace('data: [DONE]\n\n', '');
            for (const tail of ['d', 'da', 'data', 'data:', 'data: ', 'data: [DO', 'data: {"usa']) {
                const { ran, done } = await ask(server, [whole + end + tail, `${wire('openai', { text: 'Fine.', finish: 'stop' }).replace('data: [DONE]\n\n', '')}${tail}`]);
                expect(ran, `${server} ${tail}`).toEqual([{ site: 3 }]);
                expect(done, `${server} ${tail}`).toMatchObject({ text: 'Fine.', reason: null, outcome: { status: 'achieved' } });
            }
        }
    });

    it('the same keep-alive words are ignored in Ollama\'s own stream', async () => {
        const call = `${JSON.stringify({ message: { tool_calls: [{ function: { name: 'measure', arguments: { site: 3 } } }] }, done: false })}\n`;
        const last = `${JSON.stringify({ message: { content: '' }, done: true, done_reason: 'stop' })}\n`;
        for (const word of ['ping', 'PING', 'keep-alive', 'keepalive', 'heartbeat']) {
            for (const reply of [`${word}\n${call}${last}`, `${call}${word}\n${last}`, `${call}${last}${word}\n`]) {
                const { ran, done } = await ask('ollama', [reply, `${word}\n${wire('ollama', { text: 'Fine.', finish: 'stop' })}`]);
                expect(ran, word).toEqual([{ site: 3 }]);
                expect(done, word).toMatchObject({ text: 'Fine.', reason: null, outcome: { status: 'achieved' } });
            }
            // It is no finish marker either.
            expect((await ask('ollama', [`${call}${word}\n`])).ran, word).toEqual([]);
        }
        expect((await ask('ollama', [`${call}oops\n${last}`])).ran).toEqual([]);
    });

    it('a keep-alive line is no content; any other word that cannot be read is', async () => {
        for (const word of ['ping', 'PING', 'keep-alive', 'keepalive', 'heartbeat']) {
            forgetServers();
            const { ran, done } = await ask('other', [`${whole}data: ${word}\n\n`, `${wire('other', { text: 'Fine.' })}data: ${word}\n\n`]);
            expect(ran, word).toEqual([{ site: 3 }]);
            expect(done, word).toMatchObject({ text: 'Fine.', reason: null, outcome: { status: 'achieved' } });
        }
        forgetServers();
        expect((await ask('other', [`${whole}data: pi`])).ran).toEqual([]);
        forgetServers();
        expect((await ask('other', [`${whole}data: oops\n\n`])).ran).toEqual([]);
    });

    it('either marker is remembered, [DONE] alone and a finish reason alone', async () => {
        const text = `data: ${JSON.stringify({ choices: [{ delta: { content: 'Fine.' } }] })}\n\n`;
        for (const reply of [`${text}data: [DONE]\n\n`, `data: ${JSON.stringify({ choices: [{ delta: { content: 'Fine.' }, finish_reason: 'stop' }] })}\n\n`]) {
            forgetServers();
            expect((await ask('other', [reply])).done.reason).toBeNull();
            expect((await ask('other', [text])).done.reason).toBe(NO_MARKER);
        }
    });
});

describe('Stop and a cancelled request keep their own error', () => {
    const read = async (error, signal) => {
        vi.stubGlobal('fetch', vi.fn(async () => new Response(brokenBody('data: {}\n\n', { error }))));
        for await (const part of streamChat({ baseUrl: SERVERS.other, model: 'm', messages: [], signal })) expect(part).toBeNull();
    };
    it('an AbortError from a request the caller cannot see, and any error once its own signal is aborted', async () => {
        const abort = new DOMException('The user aborted a request.', 'AbortError');
        await expect(read(abort)).rejects.toBe(abort);
        const controller = new AbortController();
        controller.abort();
        const other = new TypeError('Load failed');
        await expect(read(other, controller.signal)).rejects.toBe(other);
    });
});

describe('the watchdog\'s request (completeChat)', () => {
    const complete = (finish, { server = 'openai', ...options } = {}) => {
        vi.stubGlobal('fetch', vi.fn(async () => Response.json({ choices: [{ message: { content: 'STATUS: conv' }, finish_reason: finish }] })));
        return completeChat({ baseUrl: SERVERS[server], model: 'm', messages: [], ...options });
    };

    it('refuses a reply that was cut off, so the badge keeps its own text', async () => {
        for (const finish of ['length', 'MAX_TOKENS', 'content_filter: SAFETY', 'error']) {
            await expect(complete(finish), finish).rejects.toThrow('The model\'s reply was cut off');
            await expect(complete(finish, { server: 'other' }), finish).rejects.toThrow('The model\'s reply was cut off');
        }
        for (const finish of ['stop', 'end_turn', 'paused']) expect(await complete(finish), finish).toBe('STATUS: conv');
    });

    it('refuses one without a finish marker where a marker is expected', async () => {
        for (const finish of [null, undefined]) {
            await expect(complete(finish)).rejects.toThrow('The model\'s reply was cut off');
            await expect(complete(finish, { server: 'lmstudio', marksEnd: true })).rejects.toThrow('The model\'s reply was cut off');
            forgetServers();
            expect(await complete(finish, { server: 'other' })).toBe('STATUS: conv');
            // A marker on a streamed reply says nothing about a plain one, nor the reverse.
            await ask('other', [ANSWER]);
            expect(await complete(finish, { server: 'other' })).toBe('STATUS: conv');
            forgetServers();
            await complete('stop', { server: 'other' });
            expect((await ask('other', [{ text: 'One' }])).done.reason).toBeNull();
            await expect(complete(finish, { server: 'other' })).rejects.toThrow('The model\'s reply was cut off');
        }
    });
});
