// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { useCallback, useEffect, useRef, useState } from 'react';

// What ends a press. Not every press brings a mouseup: a right press opens a
// menu, a drag takes the mouse, and a key comes after an end never seen.
const RELEASES = ['mouseup', 'contextmenu', 'pointercancel', 'dragend', 'keydown'];

/**
 * The server address while it is typed: `typed` is the text not saved yet
 * (null when the field shows the saved address), `type` changes it, `leave`
 * is the field's blur, and `save(patch)` saves it.
 *
 * The rule: whatever the drawer saves goes through `save`, which puts the
 * typed address in the same patch. So a setting, an API key above all, is
 * always saved together with the address on screen, in whatever order the
 * browser's events come. A `baseUrl` in the patch (a provider) replaces it.
 *
 * Saving an address changes the drawer (the cloud warning, the connection
 * status). A click on another control leaves the field at the press, so saving
 * then would move that control away before the release, and the browser would
 * drop the click. A field left by a press is therefore saved at its release,
 * when the click has its target. This is about the click only: the rule above
 * does not depend on it.
 */
export const useTypedUrl = (onSave) => {
    const [typed, setTyped] = useState(null);
    // The same text for the handlers, which can run before the next render.
    const textRef = useRef(null);
    const pressedRef = useRef(false);
    const leftRef = useRef(false);

    const type = useCallback((text) => {
        textRef.current = text;
        leftRef.current = false;
        setTyped(text);
    }, []);
    const save = useCallback((patch = {}) => {
        const text = textRef.current;
        if (text !== null) type(null);
        onSave(text === null ? patch : { baseUrl: text, ...patch });
    }, [type, onSave]);
    const leave = useCallback(() => {
        if (textRef.current === null) return;
        if (pressedRef.current) leftRef.current = true;
        else save();
    }, [save]);

    useEffect(() => {
        const press = () => { pressedRef.current = true; };
        const release = () => {
            pressedRef.current = false;
            if (leftRef.current) save();
        };
        // A native list may end its press with a change only. The address field
        // has a change of its own, just before its blur: that one ends nothing.
        const change = () => { if (leftRef.current) release(); };
        document.addEventListener('mousedown', press, true);
        RELEASES.forEach((name) => document.addEventListener(name, release, true));
        document.addEventListener('change', change, true);
        window.addEventListener('blur', release);
        return () => {
            document.removeEventListener('mousedown', press, true);
            RELEASES.forEach((name) => document.removeEventListener(name, release, true));
            document.removeEventListener('change', change, true);
            window.removeEventListener('blur', release);
        };
    }, [save]);

    return { typed, type, save, leave };
};
