// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { useLayoutEffect, useRef } from 'react';

// Chromium can report the input method's key as Process and keep the physical code.
const isEnter = ({ key, code }) => key === 'Enter' || (key === 'Process' && (code === 'Enter' || code === 'NumpadEnter'));

// One held key across the chat, even when a new card takes focus. A fresh
// Enter ends the old press too, in case its keyup went to another window.
let held = false;
const release = (event) => {
    if (!isEnter(event) || (event.type === 'keydown' && event.repeat)) return;
    held = false;
    window.removeEventListener('keyup', release, true);
    window.removeEventListener('keydown', release, true);
};

export const compositionEnter = (event) => {
    if (!isEnter(event)) return false;
    if (held && event.repeat) {
        event.preventDefault();
        return true;
    }
    // Safari can end composition just before the keydown that accepts the word.
    if (!event.nativeEvent.isComposing && event.nativeEvent.keyCode !== 229) return false;
    held = true;
    window.addEventListener('keyup', release, true);
    window.addEventListener('keydown', release, true);
    return true;
};

// Leave the accepting keydown alone. Its default action can be one click
// or submit in this task. If neither arrives, let the next action through.
export const useCompositionGuard = (request) => {
    const pending = useRef(null);
    const reset = () => {
        clearTimeout(pending.current);
        pending.current = null;
    };
    useLayoutEffect(() => reset, [request]);
    const guard = (event) => {
        if (pending.current === null) return;
        reset();
        if (event.detail) return;
        event.preventDefault();
        event.stopPropagation();
    };
    return {
        onKeyDownCapture: (event) => {
            reset();
            if (compositionEnter(event) && !event.defaultPrevented) pending.current = setTimeout(reset, 0);
        },
        onKeyUpCapture: reset, onBlurCapture: reset, onPointerDownCapture: reset,
        onClickCapture: guard, onSubmitCapture: guard
    };
};
