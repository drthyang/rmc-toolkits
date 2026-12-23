// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { useSyncExternalStore } from 'react';
import { serverAddress } from './provider/presets';

// Assistant settings live in localStorage so they survive reloads without any
// backend. A tiny external store (subscribe + snapshot) keeps the panel and the
// dashboard watchdog badge in sync when either edits the settings.
//
// An API key belongs to the address it was saved for: `apiKeys` holds one per
// server address (presets.js serverAddress), and `apiKey` is read from it for
// the current `baseUrl`, so changing the address never carries a key along.

const STORAGE_KEY = 'rmc-llm-settings-v1';

export const DEFAULT_SETTINGS = {
    baseUrl: 'http://localhost:11434/v1',
    model: '',
    // Sent as a Bearer token to `baseUrl`. Empty for servers that need no key.
    // Derived from `apiKeys`, which is persisted in this browser only.
    apiKey: '',
    apiKeys: {},
    temperature: 0.2,
    // Let the AI Copilot run the Workbench analyses (tools). Off = it answers
    // from the run summary only, like the former chat assistant.
    copilotTools: true,
    watchdogEnabled: false,
    watchdogIntervalMin: 5
};

const withCurrentKey = (settings) => ({
    ...settings,
    apiKey: settings.apiKeys[serverAddress(settings.baseUrl)] ?? ''
});

const setKey = (apiKeys, baseUrl, apiKey) => {
    const address = serverAddress(baseUrl);
    if (!address) return apiKeys;
    const next = { ...apiKeys, [address]: apiKey };
    if (!apiKey) delete next[address];
    return next;
};

const readStorage = () => {
    try {
        const raw = window.localStorage.getItem(STORAGE_KEY);
        const parsed = raw ? JSON.parse(raw) : null;
        const settings = {
            ...DEFAULT_SETTINGS,
            ...(parsed && typeof parsed === 'object' ? parsed : {})
        };
        // Up to 0.8.1 one `apiKey` served every address: it moves to the
        // address in use.
        if (!parsed?.apiKeys) settings.apiKeys = setKey({}, settings.baseUrl, settings.apiKey);
        return withCurrentKey(settings);
    } catch {
        return { ...DEFAULT_SETTINGS };
    }
};

let snapshot = null;
const listeners = new Set();

export const loadSettings = () => {
    if (!snapshot) snapshot = readStorage();
    return snapshot;
};

/** Save a change. An `apiKey` in it is saved for the `baseUrl` in force after the change. */
export const saveSettings = (patch) => {
    const next = { ...loadSettings(), ...patch };
    if (patch.apiKey !== undefined) next.apiKeys = setKey(next.apiKeys, next.baseUrl, patch.apiKey);
    snapshot = withCurrentKey(next);
    try {
        // `apiKey` is derived: JSON leaves an undefined value out.
        window.localStorage.setItem(STORAGE_KEY, JSON.stringify({ ...snapshot, apiKey: undefined }));
    } catch {
        // Private mode or quota errors just mean settings do not persist.
    }
    listeners.forEach((listener) => listener());
    return snapshot;
};

const subscribe = (listener) => {
    listeners.add(listener);
    return () => listeners.delete(listener);
};

export const useLlmSettings = () => useSyncExternalStore(subscribe, loadSettings);
