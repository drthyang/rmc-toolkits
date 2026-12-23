// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang
/* @vitest-environment jsdom */

// The setup guide tells the user which web address a local Ollama must allow.
// Wherever the app is served from, that is the address of the open page. The
// guide is read as a user reads it, and each command in it is "run" on a fake
// Ollama that accepts one origin only, as a browser would enforce it. No
// request leaves the test.

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import React, { act } from 'react';
import { createRoot } from 'react-dom/client';
import ConnectionSettings from '../components/ConnectionSettings';
import { checkConnection } from '../provider/client';

const OLLAMA = 'http://localhost:11434/v1';
const PAGES = ['http://localhost:4173', 'https://drthyang.com', 'https://runs.example.org:8443'];

describe.each(PAGES)('the Ollama setup guide on %s', (page) => {
    let container;
    let root;
    let allowed;

    const Host = () => {
        const [connection, setConnection] = React.useState({ status: 'idle', models: [] });
        const onTest = async () => {
            const result = await checkConnection(OLLAMA);
            setConnection({ ...result, status: result.ok ? 'ok' : 'error', manual: true });
            return result;
        };
        const settings = { baseUrl: OLLAMA, apiKey: '', temperature: 0.2, watchdogIntervalMin: 5 };
        return <ConnectionSettings settings={settings} connection={connection} onSave={() => {}} onTest={onTest} />;
    };

    const pressTest = () => act(async () => container.querySelector('.llm-test-btn').click());
    const guide = () => container.querySelector('.llm-setup-guide');

    beforeEach(async () => {
        globalThis.IS_REACT_ACT_ENVIRONMENT = true;
        allowed = null;
        vi.stubGlobal('location', { origin: page, href: `${page}/rmc-toolkits/` });
        vi.stubGlobal('fetch', vi.fn(async () => {
            if (allowed !== window.location.origin) throw new TypeError('Failed to fetch');
            return { ok: true, status: 200, json: async () => ({ data: [{ id: 'm' }] }) };
        }));
        container = document.createElement('div');
        document.body.appendChild(container);
        root = createRoot(container);
        await act(async () => root.render(<Host />));
        await pressTest();
    });

    afterEach(() => {
        act(() => root.unmount());
        container.remove();
        vi.unstubAllGlobals();
    });

    it('gives commands that let this page connect, each as shown', async () => {
        expect(container.textContent).toContain('Could not reach');
        const origins = [...guide().textContent.matchAll(/OLLAMA_ORIGINS[= ]"([^"]*)"/g)].map((match) => match[1]);
        // The two ways to start Ollama, and the one in the provider's own line; "*" allows every site.
        const named = origins.filter((origin) => origin !== '*');
        expect(named).toHaveLength(3);
        for (const origin of named) {
            allowed = null;
            await pressTest();
            expect(container.textContent).not.toContain('Connected');
            allowed = origin;
            await pressTest();
            expect(container.textContent, `after allowing ${origin}`).toContain('Connected — 1 model available.');
        }
    });

    it('names no other address of the app', () => {
        const text = guide().textContent.replaceAll(page, '');
        expect(text).not.toMatch(/https:\/\/|github\.io|drthyang/);
    });
});
