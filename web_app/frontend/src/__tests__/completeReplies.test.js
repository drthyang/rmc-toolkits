// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// A complete reply sends and records exactly what it did before cut-off
// replies were told apart (protocol 2026-12-22.1). One scripted question (a
// tool call, then an answer) goes through the real provider, per kind of
// server, into the validation's record; no server is contacted. The digests
// were written with the code of 896df2b, before that change: every request
// body as it was sent, and the whole record, with only its clock and its
// protocol replaced. A digest that moves means that what a complete reply
// sends or records changed: write it again only when that was the intention
// (a new prompt, a new record key).

import { createHash } from 'node:crypto';
import { afterEach, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import { providerModel } from '../llm/provider/model';
import { forgetServers } from '../llm/provider/contextGuard';
import { buildCase, DEV_CASES } from '../../validation/cases';
import { runLiveCase } from '../../validation/harness';

const digest = (value) => createHash('sha256').update(JSON.stringify(value), 'utf8').digest('hex').slice(0, 16);

const ANSWER = ['The run lists its sites; nothing more was asked.\n\n', 'Outcome: the sites are listed.'];

const event = (delta, finish = null) => `data: ${JSON.stringify({ choices: [{ delta, finish_reason: finish }] })}\n\n`;
const DONE = 'data: [DONE]\n\n';
const callPart = (fields) => ({ tool_calls: [{ index: 0, ...fields }] });
const openaiReplies = () => [
    [event({ reasoning: 'First the sites.' }), event(callPart({ id: 'c1', function: { name: 'list_sites', arguments: '' } })),
        event(callPart({ function: { arguments: '{}' } })), event({}, 'tool_calls'), DONE],
    [event({ content: ANSWER[0] }), event({ content: ANSWER[1] }), event({}, 'stop'), DONE]
];
const line = (chunk) => `${JSON.stringify(chunk)}\n`;
const ollamaReplies = () => [
    [line({ message: { thinking: 'First the sites.' }, done: false }),
        line({ message: { tool_calls: [{ function: { name: 'list_sites', arguments: {} } }] }, done: false }),
        line({ message: { content: '' }, done: true, done_reason: 'stop' })],
    [line({ message: { content: ANSWER[0] }, done: false }), line({ message: { content: ANSWER[1] }, done: false }),
        line({ message: { content: '' }, done: true, done_reason: 'stop' })]
];

// The probes each kind of server answers (contextGuard.js detectServer).
const PROBES = {
    openai: () => ({}),
    lmstudio: (path) => (path === '/api/v0/models' ? { data: [{ id: 'scripted', state: 'loaded', loaded_context_length: 65536 }] } : {}),
    ollama: (path) => (path === '/api/version' ? { version: '0.40.2' } : (path === '/api/show' ? { model_info: { 'x.context_length': 262144 } } : { models: [] }))
};

const serve = (kind, replies) => {
    const bodies = [];
    vi.stubGlobal('fetch', vi.fn(async (url, options = {}) => {
        const { pathname } = new URL(url);
        if (!/chat/.test(pathname)) return Response.json(PROBES[kind](pathname));
        bodies.push(options.body);
        return new Response(replies.shift().join(''), { status: 200 });
    }));
    return bodies;
};

const BASE_URL = { openai: 'http://box.test/v1', lmstudio: 'http://localhost:1234/v1', ollama: 'http://localhost:11434/v1' };

let built;
beforeAll(() => { built = buildCase(DEV_CASES[0]); });
beforeEach(() => forgetServers());
afterEach(() => vi.unstubAllGlobals());

const live = (kind) => {
    const model = { name: 'scripted', label: 'scripted', model: 'scripted', baseUrl: BASE_URL[kind], temperature: 0 };
    return runLiveCase({ built, arm: 'C', model, port: providerModel(model), now: () => 0 });
};

describe('a complete reply', () => {
    it.each([
        ['openai', '29a715807128a9b5', '6d3172d089bf0782'],
        ['lmstudio', '29a715807128a9b5', '082c4bc438f086b0'],
        ['ollama', 'ad9054dedaaee58c', 'ec1f48cc7ba572c8']
    ])('%s: the requests and the record are what they were', async (kind, sent, recorded) => {
        const bodies = serve(kind, kind === 'ollama' ? ollamaReplies() : openaiReplies());
        const record = await live(kind);
        expect(record.error).toBeNull();
        expect(bodies).toHaveLength(2);
        expect(record.steps.map((step) => [step.name, step.status])).toEqual([['list_sites', 'ok']]);
        expect(record.final).toMatchObject({ cut: false, reason: null, stopped_by: 'answer' });
        const steps = record.steps.map((step) => ({ ...step, ms: null }));
        expect([digest(bodies), digest({ ...record, protocol: null, steps })]).toEqual([sent, recorded]);
    });
});

describe('the record of a cut-off reply', () => {
    const TEXT = event({ content: 'The run lists its sites, but the' });
    const recordOf = async (chunks, { breaks = false } = {}) => {
        serve('lmstudio', [chunks]);
        if (breaks) {
            const { fetch } = globalThis;
            vi.stubGlobal('fetch', vi.fn(async (url, options) => (/chat/.test(url)
                ? new Response(new ReadableStream({
                    start: (controller) => controller.enqueue(new TextEncoder().encode(chunks.join(''))),
                    pull: (controller) => controller.error(new TypeError('terminated'))
                }, { highWaterMark: 0 }))
                : fetch(url, options))));
        }
        const { final, error, stopped_by: stoppedBy } = await live('lmstudio');
        return { cut: final?.cut ?? null, reason: final?.reason ?? null, status: final?.outcome.status ?? null, error: error?.message ?? null, stoppedBy };
    };

    it('keeps why, so a reader can tell the four apart', async () => {
        const whole = { error: null, stoppedBy: 'answer', status: 'partial' };
        expect(await recordOf([TEXT, event({}, 'length'), DONE])).toEqual({ ...whole, cut: true, reason: null });
        expect(await recordOf([TEXT, event({}, 'content_filter'), DONE]))
            .toEqual({ ...whole, cut: false, reason: 'the provider\'s content filter stopped the reply' });
        expect(await recordOf([TEXT])).toEqual({ ...whole, cut: false, reason: 'the reply ended without the server marking it finished' });
        expect(await recordOf([TEXT], { breaks: true })).toEqual({
            cut: null, reason: null, status: null, stoppedBy: 'error', error: 'The connection closed before the reply was finished (terminated).'
        });
    });
});
