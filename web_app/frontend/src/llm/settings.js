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

/** The key saved for an address, '' when there is none. */
export const keyFor = (settings, baseUrl) => settings.apiKeys[serverAddress(baseUrl)] ?? '';

const setKey = (apiKeys, baseUrl, apiKey) => {
    const address = serverAddress(baseUrl);
    if (!address) return apiKeys;
    const next = { ...apiKeys, [address]: apiKey };
    if (!apiKey) delete next[address];
    return next;
};

// The address in its one spelling (text that is none stays as typed), and its key.
const resolve = (settings) => {
    const address = serverAddress(settings.baseUrl);
    return {
        ...settings,
        baseUrl: address ?? String(settings.baseUrl ?? '').trim(),
        apiKey: keyFor(settings, address)
    };
};

const writeStorage = (settings) => {
    try {
        // `apiKey` is derived: JSON leaves an undefined value out.
        window.localStorage.setItem(STORAGE_KEY, JSON.stringify({ ...settings, apiKey: undefined }));
    } catch {
        // Private mode or quota errors just mean settings do not persist; what
        // was stored before stays.
    }
};

const readStorage = () => {
    try {
        const raw = window.localStorage.getItem(STORAGE_KEY);
        const parsed = raw ? JSON.parse(raw) : null;
        // Up to 0.8.1 one `apiKey` served every address: it moves to the
        // address in use, and out of the storage.
        const { apiKey: sharedKey, ...stored } = parsed && typeof parsed === 'object' ? parsed : {};
        const settings = resolve({ ...DEFAULT_SETTINGS, ...stored, apiKeys: { ...stored.apiKeys } });
        if (sharedKey === undefined) return settings;
        const moved = settings.apiKey ? settings : resolve({
            ...settings,
            apiKeys: setKey(settings.apiKeys, settings.baseUrl, sharedKey)
        });
        writeStorage(moved);
        return moved;
    } catch {
        return { ...DEFAULT_SETTINGS };
    }
};

let snapshot = null;
const listeners = new Set();

// The key field saves a key at every character, so one is taken for whole only
// after it has stayed the same for this long at the address in use. The time of
// the last change, by address; Infinity: left for another address before that.
// The keys that were there when the page opened are whole.
const KEY_SETTLE_MS = 2000;
const keyTypedAt = new Map();

/** Milliseconds until the key saved for an address counts as whole; 0 when it does. */
export const keySettlesIn = (baseUrl) => {
    const age = Date.now() - keyTypedAt.get(serverAddress(baseUrl));
    // No time of a change (NaN), or the clock was set back: whole.
    return age >= 0 && age < KEY_SETTLE_MS ? KEY_SETTLE_MS - age : 0;
};

export const loadSettings = () => {
    if (!snapshot) snapshot = readStorage();
    return snapshot;
};

/** Save a change. An `apiKey` in it is saved for the `baseUrl` in force after the change. */
export const saveSettings = (patch) => {
    const before = loadSettings();
    const next = { ...before, ...patch };
    const [left, address] = [before.baseUrl, next.baseUrl].map(serverAddress);
    if (left !== address) {
        if (keySettlesIn(left)) keyTypedAt.set(left, Infinity);
        if (keyTypedAt.get(address) === Infinity) keyTypedAt.set(address, Date.now());
    }
    if (patch.apiKey !== undefined) {
        if (patch.apiKey !== keyFor(next, address)) keyTypedAt.set(address, Date.now());
        next.apiKeys = setKey(next.apiKeys, next.baseUrl, patch.apiKey);
    }
    snapshot = resolve(next);
    writeStorage(snapshot);
    listeners.forEach((listener) => listener());
    return snapshot;
};

const subscribe = (listener) => {
    listeners.add(listener);
    return () => listeners.delete(listener);
};

export const useLlmSettings = () => useSyncExternalStore(subscribe, loadSettings);
