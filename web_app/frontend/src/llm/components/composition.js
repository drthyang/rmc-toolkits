// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { useRef } from 'react';

// Safari can end composition just before the keydown that accepts the word.
export const isComposing = ({ nativeEvent }) => nativeEvent.isComposing || nativeEvent.keyCode === 229;

// Leave Enter alone, but ignore a native button or form action from that key.
export const useCompositionGuard = () => {
    const accepting = useRef(false);
    const reset = () => { accepting.current = false; };
    const guard = (event) => {
        if (!accepting.current) return;
        if (event.detail) return reset();
        event.preventDefault();
        event.stopPropagation();
    };
    return {
        onKeyDownCapture: (event) => { accepting.current = event.key === 'Enter' && isComposing(event); },
        onKeyUpCapture: reset, onBlurCapture: reset, onPointerDownCapture: reset,
        onClickCapture: guard, onSubmitCapture: guard
    };
};
