// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// A reply that did not arrive whole is never taken for a whole one: through
// the real provider (client.js, ollama.js, contextGuard.js, model.js) and the
// agent loop, over a fake fetch that serves the bytes. Per case: what the turn
// ends on, the calls that ran and the requests that went out.

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { runCopilotTurn } from '../copilot/agentLoop';
import { explainModelError } from '../copilot/robustness';
import { completeChat } from '../provider/client';
import { forgetServers } from '../provider/contextGuard';
import { providerModel } from '../provider/model';

const NO_MARKER = 'the reply ended without the server marking it finished';
const FILTERED = 'the provider\'s content filter stopped the reply';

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

describe('the watchdog\'s request (completeChat)', () => {
    const complete = (finish) => {
        vi.stubGlobal('fetch', vi.fn(async () => Response.json({ choices: [{ message: { content: 'STATUS: conv' }, finish_reason: finish }] })));
        return completeChat({ baseUrl: SERVERS.openai, model: 'm', messages: [] });
    };
    it('refuses a reply cut at the length limit or by a content filter, so the badge keeps its own text', async () => {
        await expect(complete('length')).rejects.toThrow('The model\'s reply was cut off (length)');
        await expect(complete('content_filter')).rejects.toThrow('The model\'s reply was cut off (content_filter)');
        for (const finish of ['stop', null, undefined]) expect(await complete(finish)).toBe('STATUS: conv');
    });
});
