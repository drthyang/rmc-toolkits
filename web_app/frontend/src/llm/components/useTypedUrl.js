// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { useCallback, useEffect, useRef, useState } from 'react';

/**
 * The server address while it is typed: `typed` is the text not saved yet
 * (null when the field shows the saved address), `type` changes it, `save`
 * saves it, `drop` forgets it, `leave` is the field's blur.
 *
 * Saving an address changes the drawer (the cloud warning, the connection
 * status). A click on another control leaves the field at the press, so saving
 * then would move that control away before the release, and the browser would
 * drop the click. A field left by a press is therefore saved after the click.
 */
export const useTypedUrl = (onSave) => {
    const [typed, setTyped] = useState(null);
    // The same text for the handlers: a click can save it and the end of the
    // same press come before the next render.
    const textRef = useRef(null);
    const pressedRef = useRef(false);
    const leftRef = useRef(false);

    const type = useCallback((text) => {
        textRef.current = text;
        setTyped(text);
    }, []);
    const drop = useCallback(() => type(null), [type]);
    const save = useCallback(() => {
        const text = textRef.current;
        if (text === null) return;
        drop();
        onSave({ baseUrl: text });
    }, [drop, onSave]);
    const leave = useCallback(() => {
        if (pressedRef.current) leftRef.current = true;
        else save();
    }, [save]);

    useEffect(() => {
        const press = () => { pressedRef.current = true; };
        const release = () => {
            pressedRef.current = false;
            if (!leftRef.current) return;
            leftRef.current = false;
            // The click event follows the release at once; a timeout comes after it.
            setTimeout(save, 0);
        };
        document.addEventListener('mousedown', press, true);
        document.addEventListener('mouseup', release, true);
        document.addEventListener('dragend', release, true);
        return () => {
            document.removeEventListener('mousedown', press, true);
            document.removeEventListener('mouseup', release, true);
            document.removeEventListener('dragend', release, true);
        };
    }, [save]);

    return { typed, type, save, drop, leave };
};
