// @vitest-environment jsdom
// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// The app's entry point starts what tells a click from a key (inputModality.js):
// without it a clicked select wears the keyboard's ring and jumps on a phone.

import { expect, it, vi } from 'vitest';
import { act } from 'react';

vi.mock('../App.jsx', () => ({ default: () => <p>app</p> }));
globalThis.IS_REACT_ACT_ENVIRONMENT = true;

it('main.jsx marks a press on the page until the next key', async () => {
    document.body.innerHTML = '<div id="root"></div>';
    await act(async () => { await import('../main.jsx'); });
    expect(document.getElementById('root').textContent).toBe('app');
    document.body.dispatchEvent(new Event('pointerdown', { bubbles: true }));
    expect(document.documentElement.dataset.input).toBe('pointer');
    document.body.dispatchEvent(new KeyboardEvent('keydown', { key: 'Tab', bubbles: true }));
    expect(document.documentElement.dataset.input).toBeUndefined();
});
