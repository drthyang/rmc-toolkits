// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// The WebGL renderer of one 3D view, and what happens when the browser takes
// its context away (a graphics reset, or too many 3D views open at once: a
// browser keeps about 16 and stops the oldest). A stopped view draws nothing
// and says nothing by itself, so every Three.js panel gets its renderer here
// and shows <LostView view={view} /> over its canvas.
//
//   const view = useSceneRenderer(sceneRef);   // sceneRef.current: { camera, controls, … }
//   useEffect(() => {
//       const renderer = view.open({ antialias: true });
//       if (!renderer) return undefined;       // no context to be had; LostView says so
//       …
//       return () => { …; view.close(renderer); };
//   }, [view.build]);                          // "Draw again" builds the scene anew,
//   useEffect(fillTheScene, [data, view.build]);                  // then its content,
//   useEffect(() => view.restoreCamera(), [view.build]);          // then its camera
//
// A panel that frames each new content anew calls view.forgetCamera() then, so
// a camera kept through a failed "Draw again" is not put on another run.
//
// `view.state` is 'ok', 'lost' (the browser may still give the context back,
// which clears it) or 'unavailable' (no context could be had).

import { useCallback, useMemo, useRef, useState } from 'react';
import * as THREE from 'three';
import { applyPose, readPose } from '../cameraPose';

export const LOST_SAVE_MESSAGE = 'The browser stopped this 3D view, so no picture was saved. '
    + 'Press "Draw again" in the view, then save it again';

const isLost = (renderer) => Boolean(renderer?.getContext?.()?.isContextLost?.());

export default function useSceneRenderer(sceneRef) {
    const [state, setState] = useState('ok');
    const [build, setBuild] = useState(0);
    // The renderer in use, what `state` says now (a save asks between renders),
    // and how to stop listening to its canvas.
    const current = useRef({ renderer: null, state: 'ok', unlisten: null });
    const poseRef = useRef(null);

    const report = useCallback((next) => {
        current.current.state = next;
        setState(next);
    }, []);

    /** A new renderer, or null when the browser gives no context. */
    const open = useCallback((options, { onRestored } = {}) => {
        let renderer = null;
        try {
            renderer = new THREE.WebGLRenderer(options);
        } catch {
            // three.js has logged the reason.
        }
        if (!renderer || isLost(renderer)) {
            renderer?.dispose();
            report('unavailable');
            return null;
        }
        const canvas = renderer.domElement;
        // OrbitControls takes its key listener off canvas.getRootNode(), which is
        // no longer the document once React has removed the view: the listener
        // stayed and pinned the canvas and its context, which Safari counts even
        // when released. The canvas keeps naming its document as its root.
        const root = canvas.ownerDocument;
        canvas.getRootNode = () => root;
        const onLost = () => report('lost');
        // three.js listened first: its state is set up again by now.
        const onBack = () => {
            report('ok');
            onRestored?.();
        };
        canvas.addEventListener('webglcontextlost', onLost);
        canvas.addEventListener('webglcontextrestored', onBack);
        current.current.renderer = renderer;
        current.current.unlisten = () => {
            canvas.removeEventListener('webglcontextlost', onLost);
            canvas.removeEventListener('webglcontextrestored', onBack);
        };
        report('ok');
        return renderer;
    }, [report]);

    /** Release a renderer and its context, which is not a lost view. */
    const close = useCallback((renderer) => {
        current.current.unlisten?.();
        current.current.unlisten = null;
        current.current.renderer = null;
        renderer.dispose();
        // dispose() frees GPU resources but not the WebGL context itself;
        // without this, scene rebuilds and remounts pile up contexts until the
        // browser drops the oldest ('Too many active WebGL contexts').
        renderer.forceContextLoss();
        renderer.domElement.remove();
    }, []);

    /** "Draw again": build the view anew, looking from where it looked. */
    const redraw = useCallback(() => {
        const handle = sceneRef.current;
        if (handle) poseRef.current = { ...readPose(handle.camera, handle.controls), zoom: handle.camera.zoom };
        setBuild((n) => n + 1);
    }, [sceneRef]);

    /** After the content is back: the camera of before. `prepare(handle)` runs between pose and zoom. */
    const restoreCamera = useCallback((prepare) => {
        const handle = sceneRef.current;
        if (!handle) return;
        const pose = poseRef.current;
        poseRef.current = null;
        if (pose) applyPose(handle.camera, handle.controls, pose);
        prepare?.(handle);
        if (pose) {
            handle.camera.zoom = pose.zoom;
            handle.camera.updateProjectionMatrix();
        }
    }, [sceneRef]);

    /** The view now shows other content: a camera kept from before is not for it. */
    const forgetCamera = useCallback(() => {
        poseRef.current = null;
    }, []);

    /** Throws when the canvas holds no drawing: a save must not write an empty picture. */
    const assertDrawn = useCallback(() => {
        if (current.current.state !== 'ok' || isLost(current.current.renderer)) throw new Error(LOST_SAVE_MESSAGE);
    }, []);

    return useMemo(
        () => ({ state, build, open, close, redraw, restoreCamera, forgetCamera, assertDrawn }),
        [state, build, open, close, redraw, restoreCamera, forgetCamera, assertDrawn]
    );
}
