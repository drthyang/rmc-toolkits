// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang
/* @vitest-environment jsdom */

// An API key is sent only to the address it was saved for, and a typed address
// is asked only once it is finished (on leaving the field, or on Test). The
// drawer and its hook run together against a fetch that records where each
// request would go, resolved against the page as a browser does, and the key
// it carries. Every key here is fake and no request leaves the test.

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import React, { act } from 'react';
import { createRoot } from 'react-dom/client';

const STORAGE_KEY = 'rmc-llm-settings-v1';
const OLLAMA = 'http://localhost:11434/v1';
const OPENAI = 'https://api.openai.com/v1';
const ANTHROPIC = 'https://api.anthropic.com/v1';
const PROXY = 'http://localhost:4000/v1';

const settle = () => act(async () => {
    for (let i = 0; i < 5; i += 1) await new Promise((resolve) => setTimeout(resolve, 0));
});

describe('the API key and the server address', () => {
    let container;
    let root;
    let requests;
    let respond;
    let settingsModule;

    // Open the drawer on what the browser has stored. The settings store reads
    // the storage once, so each test loads its own copy, as a page load does.
    const open = async (stored = null) => {
        if (stored) localStorage.setItem(STORAGE_KEY, JSON.stringify(stored));
        vi.resetModules();
        settingsModule = await import('../settings');
        const { useAssistant } = await import('../useAssistant');
        const { default: ConnectionSettings } = await import('../components/ConnectionSettings');
        const Host = () => {
            const { settings, connection, saveSettings, runTest } = useAssistant({});
            return <ConnectionSettings settings={settings} connection={connection} onSave={saveSettings} onTest={runTest} />;
        };
        root = createRoot(container);
        await act(async () => root.render(<Host />));
        await settle();
    };

    beforeEach(() => {
        globalThis.IS_REACT_ACT_ENVIRONMENT = true;
        localStorage.clear();
        requests = [];
        respond = async () => ({ ok: true, status: 200, json: async () => ({ data: [{ id: 'm' }] }) });
        vi.stubGlobal('fetch', vi.fn(async (url, { headers = {} } = {}) => {
            const request = { url: new URL(url, window.location.href).href, key: headers.Authorization?.replace('Bearer ', '') ?? null };
            requests.push(request);
            return respond(request);
        }));
        container = document.createElement('div');
        document.body.appendChild(container);
    });

    afterEach(() => {
        act(() => root?.unmount());
        root = null;
        container.remove();
        vi.unstubAllGlobals();
    });

    const field = (id) => container.querySelector(`#${id}`);
    const urlField = () => field('llm-base-url');
    const keyField = () => field('llm-api-key');
    const button = (text) => [...container.querySelectorAll('button')].find((entry) => entry.textContent.startsWith(text));
    const click = async (text) => {
        await act(async () => button(text).click());
        await settle();
    };
    const setValue = (input, value) => {
        Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set.call(input, value);
        input.dispatchEvent(new Event('input', { bubbles: true }));
    };
    // One change per character, from an emptied field, as a person types.
    const type = async (input, text) => {
        await act(async () => input.focus());
        await act(async () => setValue(input, ''));
        for (let i = 1; i <= text.length; i += 1) await act(async () => setValue(input, text.slice(0, i)));
        await settle();
    };
    const leave = async (input) => {
        await act(async () => input.blur());
        await settle();
    };
    const paste = async (input, text) => {
        await act(async () => setValue(input, text));
        await settle();
    };
    const keysByUrl = () => requests.map(({ url, key }) => [url, key]);

    it('does not send one provider\'s key to another provider or to a local server', async () => {
        await open({ baseUrl: OPENAI, apiKey: 'fake-openai' });
        expect(keysByUrl()).toEqual([[`${OPENAI}/models`, 'fake-openai']]);
        requests.length = 0;
        await click('Anthropic');
        await click('Gemini');
        await click('Ollama');
        await click('LM Studio');
        expect(requests).toHaveLength(4);
        expect(requests.filter(({ key }) => key !== null)).toEqual([]);
    });

    it('gives each address its own key back, also after a reload', async () => {
        await open({ baseUrl: OPENAI, apiKey: 'fake-openai' });
        await click('Anthropic');
        expect(keyField().value).toBe('');
        await paste(keyField(), 'fake-anthropic');
        await click('OpenAI');
        expect(keyField().value).toBe('fake-openai');
        act(() => root.unmount());
        await open();
        requests.length = 0;
        await click('Anthropic');
        await click('OpenAI');
        expect(keysByUrl()).toEqual([[`${ANTHROPIC}/models`, 'fake-anthropic'], [`${OPENAI}/models`, 'fake-openai']]);
    });

    it('moves a key saved by an earlier version to the address in use, once', async () => {
        await open({ baseUrl: PROXY, apiKey: 'fake-proxy', model: 'kept' });
        expect(keysByUrl()).toEqual([[`${PROXY}/models`, 'fake-proxy']]);
        await click('OpenAI');
        const stored = JSON.parse(localStorage.getItem(STORAGE_KEY));
        expect(stored).toMatchObject({ baseUrl: OPENAI, apiKeys: { [PROXY]: 'fake-proxy' } });
        expect(stored).not.toHaveProperty('apiKey');
        act(() => root.unmount());
        await open();
        expect(settingsModule.loadSettings().apiKey).toBe('');
    });

    it('asks a typed address once, on leaving the field, without the previous address\'s key', async () => {
        await open({ baseUrl: OPENAI, apiKey: 'fake-openai' });
        requests.length = 0;
        await type(urlField(), 'https://models.example.org/v1');
        expect(requests).toEqual([]);
        expect(settingsModule.loadSettings().baseUrl).toBe(OPENAI);
        await leave(urlField());
        expect(keysByUrl()).toEqual([['https://models.example.org/v1/models', null]]);
    });

    it('asks a typed address on Test, once, and says what failed', async () => {
        await open({ baseUrl: OPENAI, apiKey: 'fake-openai' });
        requests.length = 0;
        await type(urlField(), PROXY);
        respond = async () => { throw new TypeError('Failed to fetch'); };
        await click('Test');
        await leave(urlField());
        expect(keysByUrl()).toEqual([[`${PROXY}/models`, null]]);
        expect(container.querySelector('[role="alert"]').textContent).toContain(PROXY);
    });

    it('keeps Test usable while the automatic check runs, and shows the later result', async () => {
        const pending = [];
        await open();
        respond = () => new Promise((resolve, reject) => { pending.push({ resolve, reject }); });
        await click('LM Studio');
        const test = container.querySelector('.llm-test-btn');
        expect(test.disabled).toBe(false);
        await act(async () => test.click());
        expect(pending).toHaveLength(2);
        await act(async () => pending[1].reject(new TypeError('Failed to fetch')));
        await act(async () => pending[0].resolve({ ok: true, status: 200, json: async () => ({ data: [{ id: 'late' }] }) }));
        await settle();
        expect(container.querySelector('[role="alert"]')).not.toBeNull();
        expect(settingsModule.loadSettings().model).not.toBe('late');
    });

    it('sends nothing to the page\'s own site for an empty or unfinished address', async () => {
        for (const text of ['', 'http', 'https:', 'http:v1', 'http:/v1', 'localhost:4000/v1', '/v1']) {
            await open({ baseUrl: OPENAI, apiKey: 'fake-openai' });
            requests.length = 0;
            await type(urlField(), text);
            await leave(urlField());
            await click('Test');
            expect(requests, JSON.stringify(text)).toEqual([]);
            expect(container.querySelector('[role="alert"]').textContent).toContain('http://');
            act(() => root.unmount());
        }
    });

    it('sends nothing for such an address an earlier version saved, and drops its key', async () => {
        await open({ baseUrl: 'http', apiKey: 'fake-openai', model: 'm' });
        expect(requests).toEqual([]);
        expect(settingsModule.loadSettings().apiKey).toBe('');
        expect(keyField().disabled).toBe(true);
    });

    it('takes a key for a local proxy, and shows a key saved for a local server', async () => {
        await open();
        await type(urlField(), PROXY);
        await leave(urlField());
        await paste(keyField(), 'fake-proxy');
        requests.length = 0;
        await click('Test');
        expect(keysByUrl()).toEqual([[`${PROXY}/models`, 'fake-proxy']]);
        await click('Ollama');
        expect(keyField().value).toBe('');
        expect(requests.at(-1)).toEqual({ url: `${OLLAMA}/models`, key: null });
    });

    it('treats spellings of one address as one, and another scheme, host, port or path as another', async () => {
        await open({ baseUrl: 'https://proxy.example.org/v1', apiKey: 'fake-proxy' });
        const { saveSettings } = settingsModule;
        const keyAt = (baseUrl) => {
            act(() => { saveSettings({ baseUrl }); });
            return settingsModule.loadSettings().apiKey;
        };
        for (const same of ['https://proxy.example.org/v1/', ' https://PROXY.example.org:443/v1 ']) {
            expect(keyAt(same), same).toBe('fake-proxy');
        }
        for (const other of [
            'http://proxy.example.org/v1', 'https://proxy.example.org.evil.test/v1', 'https://proxy.example.org:8443/v1',
            'https://proxy.example.org/v2', 'https://proxy.example.org@evil.test/v1'
        ]) {
            expect(keyAt(other), other).toBe('');
        }
    });

    it('forgets a key when its field is cleared', async () => {
        await open({ baseUrl: OPENAI, apiKey: 'fake-openai' });
        await paste(keyField(), '');
        expect(localStorage.getItem(STORAGE_KEY)).not.toContain('fake-openai');
    });
});
