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
const REMOTE = 'https://new.example.org/v1';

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
        const { default: AssistantConnectionBar } = await import('../components/AssistantConnectionBar');
        const Host = () => {
            const { settings, connection, saveSettings, runTest } = useAssistant({});
            const [auto, setAuto] = React.useState(false);
            const shared = { settings, connection, onSave: saveSettings };
            return (
                <>
                    <AssistantConnectionBar {...shared} showSettings onToggleSettings={() => {}} />
                    <ConnectionSettings {...shared} onTest={runTest} autoApprove={auto} onAutoApprove={setAuto} />
                </>
            );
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
    // The browser's order for a click on another control: the press moves the
    // focus (the field is left) unless the control prevents it, then the
    // release, then the click. An edited field fires `change` before `blur`.
    const pressNow = (target, button = 0) => {
        const moves = target.dispatchEvent(new MouseEvent('mousedown', { bubbles: true, cancelable: true, button }));
        if (!moves) return;
        document.activeElement.dispatchEvent(new Event('change', { bubbles: true }));
        document.activeElement.blur();
    };
    const press = async (target, button = 0) => {
        await act(async () => pressNow(target, button));
        await settle();
    };
    const release = async (target) => {
        // One task in a browser, with the page redrawn in between: no timer runs.
        act(() => { target.dispatchEvent(new MouseEvent('mouseup', { bubbles: true })); });
        act(() => { target.click(); });
        await settle();
    };
    const pressEnter = (input, init = {}) => act(async () => {
        input.dispatchEvent(new KeyboardEvent('keydown', { key: 'Enter', bubbles: true, ...init }));
    });
    const stored = () => JSON.parse(localStorage.getItem(STORAGE_KEY));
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

    // `new URL` and `fetch` strip spaces from the ends, but not these: such an
    // address, pasted, is relative to the page unless it is trimmed first.
    it('sends the request and the key to the address inside pasted invisible spaces', async () => {
        for (const space of ['\u00a0', '\u2003', '\ufeff', ' ']) {
            await open({ baseUrl: `${space}${ANTHROPIC}${space}`, apiKey: 'fake-anthropic', model: 'm' });
            const label = `U+${space.codePointAt(0).toString(16)}`;
            expect(keysByUrl(), label).toEqual([[`${ANTHROPIC}/models`, 'fake-anthropic']]);
            expect(button('Anthropic').getAttribute('aria-pressed'), label).toBe('true');
            expect(container.querySelector('.llm-cloud-warning').textContent, label).toContain('Anthropic');
            requests.length = 0;
            await type(urlField(), `${space}${PROXY}${space}`);
            await leave(urlField());
            expect(keysByUrl(), label).toEqual([[`${PROXY}/models`, null]]);
            expect(urlField().value, label).toBe(PROXY);
            act(() => root.unmount());
            requests.length = 0;
        }
    });

    it('removes the shared key of an earlier version from the storage on load', async () => {
        await open({ baseUrl: OPENAI, apiKey: 'fake-openai', model: 'm' });
        expect(JSON.parse(localStorage.getItem(STORAGE_KEY))).toMatchObject({ baseUrl: OPENAI, model: 'm', apiKeys: { [OPENAI]: 'fake-openai' } });
        expect(JSON.parse(localStorage.getItem(STORAGE_KEY))).not.toHaveProperty('apiKey');
    });

    it('keeps the shared key when the storage cannot be written', async () => {
        const stored = { baseUrl: OPENAI, apiKey: 'fake-openai', model: 'm' };
        localStorage.setItem(STORAGE_KEY, JSON.stringify(stored));
        const write = vi.spyOn(Storage.prototype, 'setItem').mockImplementation(() => { throw new DOMException('full', 'QuotaExceededError'); });
        try {
            await open();
            expect(write).toHaveBeenCalled();
            expect(keysByUrl()).toEqual([[`${OPENAI}/models`, 'fake-openai']]);
            expect(JSON.parse(localStorage.getItem(STORAGE_KEY))).toEqual(stored);
        } finally {
            write.mockRestore();
        }
    });

    it('adds a shared key an older tab wrote beside the keys, without replacing one', async () => {
        await open({ baseUrl: PROXY, apiKey: 'older-tab', apiKeys: { [OPENAI]: 'fake-openai' } });
        expect(settingsModule.loadSettings().apiKeys).toEqual({ [OPENAI]: 'fake-openai', [PROXY]: 'older-tab' });
        act(() => root.unmount());
        await open({ baseUrl: OPENAI, apiKey: 'older-tab', apiKeys: { [OPENAI]: 'fake-openai' } });
        expect(settingsModule.loadSettings().apiKeys).toEqual({ [OPENAI]: 'fake-openai' });
    });

    // A key is saved for the address above its box, whatever events came
    // before it: a right press, a popup or a fast paste may bring no release.
    const KEY_INPUTS = {
        'a right press, its menu, then a paste': async () => {
            await press(keyField(), 2);
            await act(async () => keyField().dispatchEvent(new MouseEvent('contextmenu', { bubbles: true })));
            await paste(keyField(), 'fake-new');
        },
        'a right press without a menu event': async () => {
            await press(keyField(), 2);
            await paste(keyField(), 'fake-new');
        },
        'a press with no release at all': async () => {
            await press(keyField());
            await paste(keyField(), 'fake-new');
        },
        'a paste at once after the press': async () => {
            await act(async () => { pressNow(keyField()); setValue(keyField(), 'fake-new'); });
            await settle();
        },
        'a filled key while the address field still has the focus': () => paste(keyField(), 'fake-new'),
        'a release, then a paste': async () => {
            await press(keyField());
            await release(keyField());
            await paste(keyField(), 'fake-new');
        }
    };
    for (const [how, enterKey] of Object.entries(KEY_INPUTS)) {
        it(`saves a key for the address on screen: ${how}`, async () => {
            await open({ baseUrl: OPENAI, apiKey: 'fake-openai' });
            await type(urlField(), REMOTE);
            requests.length = 0;
            await enterKey();
            expect(stored().apiKeys).toEqual({ [OPENAI]: 'fake-openai', [REMOTE]: 'fake-new' });
            expect([stored().baseUrl, urlField().value, keyField().value]).toEqual([REMOTE, REMOTE, 'fake-new']);
            await click('Test');
            await click('OpenAI');
            for (const { url, key } of requests) {
                expect([null, url.startsWith(OPENAI) ? 'fake-openai' : 'fake-new']).toContain(key);
            }
            expect(requests.at(-1)).toEqual({ url: `${OPENAI}/models`, key: 'fake-openai' });
        });
    }

    it('shows the key of the address being typed, never the one before', async () => {
        await open({ baseUrl: OPENAI, apiKeys: { [OPENAI]: 'fake-openai', [PROXY]: 'fake-proxy' } });
        await type(urlField(), PROXY.slice(0, -1));
        expect(keyField().value).toBe('');
        await type(urlField(), PROXY);
        expect(keyField().value).toBe('fake-proxy');
        expect(keyField().placeholder).toBe('Only if this server needs one');
    });

    it('takes no key while the typed address is incomplete, and says why', async () => {
        for (const text of ['', 'http', 'new.example.org/v1']) {
            await open({ baseUrl: OPENAI, apiKeys: { [OPENAI]: 'fake-openai' } });
            await type(urlField(), text);
            expect(keyField().disabled).toBe(true);
            expect(keyField().value).toBe('');
            expect(keyField().placeholder).toBe('Enter the server URL first');
            // Should input reach the box all the same:
            await press(keyField());
            await paste(keyField(), 'fake-new');
            expect(localStorage.getItem(STORAGE_KEY)).not.toContain('fake-new');
            expect(stored()).toMatchObject({ baseUrl: text, apiKeys: { [OPENAI]: 'fake-openai' } });
            expect(keyField().placeholder).toBe('Enter the server URL first');
            act(() => root.unmount());
        }
    });

    it('saves the typed address in one patch with any other setting changed before a release', async () => {
        const changes = {
            temperature: [() => paste(field('llm-temperature'), '0.7'), 0.7],
            watchdogIntervalMin: [async () => {
                const interval = container.querySelector('[aria-label="Watchdog interval in minutes"]');
                await act(async () => interval.focus());
                await paste(interval, '9');
                await leave(interval);
            }, 9],
            copilotTools: [() => act(async () => field('llm-copilot-tools').click()), false],
            watchdogEnabled: [() => act(async () => field('llm-watchdog').click()), true]
        };
        for (const [name, [change, value]] of Object.entries(changes)) {
            await open({ baseUrl: OPENAI, apiKeys: { [OPENAI]: 'fake-openai' } });
            await type(urlField(), REMOTE);
            await press(field('llm-temperature'));
            const write = vi.spyOn(Storage.prototype, 'setItem');
            await change();
            const first = JSON.parse(write.mock.calls[0][1]);
            write.mockRestore();
            expect(first, name).toMatchObject({ baseUrl: REMOTE, [name]: value });
            expect(stored(), name).toMatchObject({ baseUrl: REMOTE, [name]: value });
            expect(stored().apiKeys, name).toEqual({ [OPENAI]: 'fake-openai' });
            act(() => root.unmount());
        }
    });

    it('saves the typed address before a model chosen in the native list, which may bring no release', async () => {
        await open({ baseUrl: OPENAI, apiKeys: { [OPENAI]: 'fake-openai' }, model: 'm' });
        respond = async ({ url }) => ({ ok: true, status: 200, json: async () => ({ data: [{ id: url.startsWith(REMOTE) ? 'new-model' : 'm' }] }) });
        await type(urlField(), REMOTE);
        requests.length = 0;
        const select = container.querySelector('.llm-model-select');
        await press(select);
        expect(stored().baseUrl).toBe(OPENAI);
        await act(async () => {
            select.value = 'm';
            select.dispatchEvent(new Event('change', { bubbles: true }));
        });
        await settle();
        expect(stored()).toMatchObject({ baseUrl: REMOTE, model: 'new-model', apiKeys: { [OPENAI]: 'fake-openai' } });
        expect(keysByUrl()).toEqual([[`${REMOTE}/models`, null]]);
    });

    it('takes every end of a press as its release', async () => {
        const ends = {
            mouseup: document, contextmenu: document, pointercancel: document, dragend: document,
            change: document, keydown: document, blur: window
        };
        for (const [name, target] of Object.entries(ends)) {
            await open({ baseUrl: OPENAI, apiKeys: { [OPENAI]: 'fake-openai' } });
            await type(urlField(), REMOTE);
            await press(field('llm-watchdog'));
            expect(stored()?.baseUrl, name).toBe(OPENAI);
            await act(async () => target.dispatchEvent(new Event(name)));
            expect(stored().baseUrl, name).toBe(REMOTE);
            act(() => root.unmount());
        }
    });

    it('changes nothing on the page between the press and the release of a click that leaves the field', async () => {
        for (const id of ['llm-copilot-tools', 'llm-watchdog']) {
            await open({ baseUrl: OLLAMA });
            const before = field(id).checked;
            await type(urlField(), 'https://models.example.org/v1');
            requests.length = 0;
            const html = container.innerHTML;
            await press(field(id));
            expect(container.innerHTML).toBe(html);
            expect(requests).toEqual([]);
            await release(field(id));
            expect(field(id).checked).toBe(!before);
            expect(container.querySelector('.llm-cloud-warning')).not.toBeNull();
            expect(keysByUrl()).toEqual([['https://models.example.org/v1/models', null]]);
            act(() => root.unmount());
        }
    });

    it('saves and asks once when that click is on Test', async () => {
        await open();
        requests.length = 0;
        await type(urlField(), PROXY);
        await press(button('Test'));
        await release(button('Test'));
        expect(keysByUrl()).toEqual([[`${PROXY}/models`, null]]);
        expect(settingsModule.loadSettings().baseUrl).toBe(PROXY);
    });

    it('drops the typed address when that click chooses a provider', async () => {
        await open();
        requests.length = 0;
        await type(urlField(), 'https://half-typed');
        await press(button('LM Studio'));
        await release(button('LM Studio'));
        expect(keysByUrl()).toEqual([['http://localhost:1234/v1/models', null]]);
        expect(urlField().value).toBe('http://localhost:1234/v1');
    });

    it('saves the typed address when that press ends as a drag', async () => {
        await open();
        requests.length = 0;
        await type(urlField(), PROXY);
        await press(field('llm-watchdog'));
        await act(async () => document.dispatchEvent(new Event('dragend', { bubbles: true })));
        await settle();
        expect(keysByUrl()).toEqual([[`${PROXY}/models`, null]]);
    });

    it('treats Enter in the address field as Test', async () => {
        await open({ baseUrl: OPENAI, apiKey: 'fake-openai' });
        requests.length = 0;
        respond = async () => { throw new TypeError('Failed to fetch'); };
        await type(urlField(), PROXY);
        await pressEnter(urlField(), { isComposing: true });
        expect(requests).toEqual([]);
        await pressEnter(urlField());
        await settle();
        await leave(urlField());
        expect(keysByUrl()).toEqual([[`${PROXY}/models`, null]]);
        expect(container.querySelector('[role="alert"]').textContent).toContain(PROXY);
    });

    it('lets a corrected address be tested while the first one still hangs', async () => {
        await open();
        respond = ({ url }) => (url.startsWith(PROXY)
            ? Promise.resolve({ ok: true, status: 200, json: async () => ({ data: [{ id: 'proxy-model' }] }) })
            : new Promise(() => {}));
        await type(urlField(), 'http://localhost:4001/v1');
        await click('Test');
        expect(container.querySelector('.llm-test-btn').disabled).toBe(true);
        await type(urlField(), PROXY);
        expect(container.querySelector('.llm-test-btn').disabled).toBe(false);
        await pressEnter(urlField());
        await settle();
        expect(container.querySelector('.llm-connection-status.is-ok')).not.toBeNull();
    });

    it('does not say that data leaves the device for an address nothing is sent to', async () => {
        await open({ baseUrl: 'http' });
        expect(container.querySelector('.llm-cloud-warning')).toBeNull();
    });

    it('forgets a key when its field is cleared', async () => {
        await open({ baseUrl: OPENAI, apiKey: 'fake-openai' });
        await paste(keyField(), '');
        expect(localStorage.getItem(STORAGE_KEY)).not.toContain('fake-openai');
    });
});
