// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang
/* @vitest-environment jsdom */

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import React, { act } from 'react';
import { createRoot } from 'react-dom/client';
import CopilotView from '../components/CopilotView';
import ConnectionSettings from '../components/ConnectionSettings';
import { forgetServers } from '../provider/contextGuard';

const first = { baseUrl: 'http://localhost:1234/v1', model: 'kite', apiKey: '' };
const second = { ...first, baseUrl: 'http://localhost:5678/v1' };
const run = { runName: 'hill', plotFiles: [] };
const tools = [{
    name: 'set_range', effect: 'change', description: 'Set a range.', label: () => 'Set range',
    parameters: { type: 'object', properties: {} },
    run: async (_, { approve, signal }) => {
        const line = 'Set range';
        await approve({ line, details: ['From 1 to 2'] }, { signal });
        return { data: { declined: true }, checks: [], change: { status: 'declined', line } };
    }
}];

const models = (size) => ({
    ok: true, json: async () => ({ data: ['kite', 'finch'].map((id) => ({ id, state: 'loaded', loaded_context_length: size })) })
});

const type = (field, value) => act(() => {
    Object.getOwnPropertyDescriptor(Object.getPrototypeOf(field), 'value').set.call(field, value);
    field.dispatchEvent(new Event('input', { bubbles: true }));
});

const enter = async (field, init = {}) => {
    const event = new KeyboardEvent('keydown', { key: 'Enter', bubbles: true, cancelable: true, ...init });
    await act(async () => { field.dispatchEvent(event); });
    return event.defaultPrevented;
};

describe('the chat window', () => {
    let root;
    let box;
    let stream;
    let size;
    let probe;
    const find = (selector) => box.querySelector(selector);
    const render = (settings = first) => act(async () => {
        root.render(<CopilotView run={run} tools={tools} settings={settings} connected toolsEnabled />);
    });
    const details = () => find('.llm-meter-details').textContent;
    const composer = () => find('textarea');
    const send = async () => {
        type(composer(), 'Check this');
        await act(async () => find('.llm-send').click());
    };
    // One fragment at a time, so the user can act before the next one.
    const write = (delta, finish = null) => act(async () => {
        const chunk = { choices: [{ delta, finish_reason: finish }] };
        stream.enqueue(new TextEncoder().encode(`data: ${JSON.stringify(chunk)}\n\n`));
        if (finish) {
            stream.enqueue(new TextEncoder().encode('data: [DONE]\n\n'));
            stream.close();
        }
    });
    const finish = () => write({ content: 'Done.\n\nOutcome: achieved — done.' }, 'stop');
    const call = (name) => {
        const args = name === 'ask_user' ? { question: 'Which?', options: ['First', 'Last'] } : {};
        const fn = { name, arguments: JSON.stringify(args) };
        return write({ tool_calls: [{ index: 0, id: 'one', type: 'function', function: fn }] }, 'tool_calls');
    };

    beforeEach(() => {
        globalThis.IS_REACT_ACT_ENVIRONMENT = true;
        forgetServers();
        size = 64000;
        probe = () => models(size);
        stream = null;
        vi.stubGlobal('fetch', vi.fn(async (url) => {
            if (url.endsWith('/api/v0/models')) return probe(url);
            if (url.endsWith('/v1/models')) return models(size);
            if (url.endsWith('/chat/completions')) {
                const body = new ReadableStream({ start(controller) { stream = controller; } });
                return { ok: true, status: 200, body };
            }
            return { ok: false, status: 404 };
        }));
        box = document.createElement('div');
        document.body.appendChild(box);
        root = createRoot(box);
    });

    afterEach(() => {
        act(() => root.unmount());
        box.remove();
        vi.restoreAllMocks();
        vi.unstubAllGlobals();
    });

    const start = async () => {
        await render();
        await send();
        await write({ content: 'One. ' });
    };

    describe.each([{ isComposing: true }, { keyCode: 229 }])('Enter with %o', (ime) => {
        it('leaves the draft and Enter to the input method, then sends on plain Enter', async () => {
            await render();
            type(composer(), '春');
            expect(await enter(composer(), ime)).toBe(false);
            expect(composer().value).toBe('春');
            expect(stream).toBeNull();
            expect(await enter(composer(), { shiftKey: true })).toBe(false);
            expect(await enter(composer())).toBe(true);
            expect(find('.is-user .llm-bubble').textContent).toBe('春');
        });

        it('waits for plain Enter before testing the address', async () => {
            const test = vi.fn();
            act(() => root.render(<ConnectionSettings settings={first} connection={{}} onSave={vi.fn()} onTest={test} />));
            const url = find('#llm-base-url');
            expect(await enter(url, ime)).toBe(false);
            expect(test).not.toHaveBeenCalled();
            await enter(url);
            expect(test).toHaveBeenCalledOnce();
        });

        // jsdom does not perform the default form or button action of Enter.
        it.each(['ask_user', 'set_range'])('does not confirm %s through a native action', async (name) => {
            await start();
            await call(name);
            const field = find('.llm-ask-other-input, .llm-change-decline');
            if (field.form) type(field, '春');
            const activate = () => act(async () => {
                if (field.form) field.form.requestSubmit();
                else field.click();
            });
            expect(await enter(field, ime)).toBe(false);
            await activate();
            expect(find('.is-waiting')).not.toBeNull();
            await enter(field);
            await activate();
            expect(find('.is-waiting')).toBeNull();
        });
    });

    it('cancels a native submit from the Enter that accepted a word', async () => {
        await start();
        await call('ask_user');
        const field = find('.llm-ask-other-input');
        type(field, '春');
        await enter(field, { isComposing: true });
        const submit = new Event('submit', { bubbles: true, cancelable: true });
        act(() => { field.form.dispatchEvent(submit); });
        expect(submit.defaultPrevented).toBe(true);
        expect(find('.is-waiting')).not.toBeNull();
    });

    it.each(['keyup', 'focusout', 'pointerdown', 'click'])('allows a fresh action after composition on %s', async (action) => {
        await start();
        await call('set_range');
        const button = find('.llm-change-decline');
        await enter(button, { keyCode: 229 });
        if (action !== 'click') button.dispatchEvent(new Event(action, { bubbles: true }));
        await act(async () => {
            button.dispatchEvent(new MouseEvent('click', { bubbles: true, detail: action === 'click' ? 1 : 0 }));
        });
        expect(find('.is-waiting')).toBeNull();
    });

    it('allows the submit that follows a mouse click after accepting a word', async () => {
        await start();
        await call('ask_user');
        const field = find('.llm-ask-other-input');
        type(field, '春');
        await enter(field, { keyCode: 229 });
        await act(async () => {
            field.form.querySelector('button').dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 1 }));
        });
        expect(find('.is-waiting')).toBeNull();
    });

    it('drops a refusal when the model changes', async () => {
        size = 512;
        await render();
        await send();
        expect(details()).toMatch(/^Refused/);
        size = 96000;
        await render({ ...first, model: 'finch' });
        expect(details()).toMatch(/^[\d,]+ of 96,000 tokens/);
        expect(find('.llm-meter').dataset.level).toBe('neutral');
    });

    it('forgets the peak when the address changes even with the same model name', async () => {
        await start();
        await finish();
        expect(details()).toContain('peaked');
        size = 96000;
        await render(second);
        expect(details()).toContain('of 96,000');
        expect(details()).not.toContain('peaked');
    });

    it('shows an unknown window while the new address is being probed', async () => {
        await render();
        expect(details()).toContain('of 64,000');
        const pending = Promise.withResolvers();
        probe = () => pending.promise;
        await render(second);
        expect(details()).toContain('not known');
        await act(async () => pending.resolve(models(96000)));
        expect(details()).toContain('of 96,000');
    });

    it('leaves a running request and its eventual peak with the old model', async () => {
        await start();
        expect(details()).toContain('latest request');
        await render({ ...first, model: 'finch' });
        expect.soft(details()).not.toContain('latest request');
        await finish();
        expect(details()).not.toContain('peaked');
        expect(find('.llm-outcome')).not.toBeNull();
    });

    it('ignores a late window probe even if the old server answers after cancellation', async () => {
        const pending = Promise.withResolvers();
        probe = (url) => url.includes(':1234') ? pending.promise : models(96000);
        await render();
        await render(second);
        expect(details()).toContain('of 96,000');
        await act(async () => pending.resolve(models(32000)));
        expect(details()).toContain('of 96,000');
    });

    it('keeps the new window if the old request starts late', async () => {
        await render();
        const pending = Promise.withResolvers();
        probe = (url) => url.includes(':1234') ? pending.promise : models(96000);
        await send();
        await render(second);
        await act(async () => pending.resolve(models(32000)));
        expect(details()).toContain('of 96,000');
        expect(details()).not.toContain('latest request');
        await finish();
    });

    it('ignores a late refusal from the old address', async () => {
        await render();
        const pending = Promise.withResolvers();
        probe = (url) => url.includes(':1234') ? pending.promise : models(96000);
        await send();
        await render(second);
        expect(details()).toContain('of 96,000');
        await act(async () => pending.resolve(models(512)));
        expect(details()).toMatch(/^[\d,]+ of 96,000 tokens/);
    });
});
