// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// The Displacement Directions page's two engine results for the selected site
// (directionSettings.js builds both requests):
//
// - `readout`: the raw histogram at the page's analysis settings (smoothing 0),
//   what every number under the sphere is read from. It is exactly what
//   analyze_displacement_directions computes at the same settings.
// - `map`: what the sphere draws, the same request with the page's smoothing;
//   the readout itself when smoothing is 0.
//
// Both land together, so the drawn map and its readouts never come from two
// different sites or settings. A smoothing change asks only for the map: the
// last readout answers the same request, so it is reused (nothing in it
// depends on smoothing). A new `requestPca` (another run, or a new
// configuration under Flask Live Data) always asks again. A request that failed
// is asked for again, both parts together, as serverReads.js says; when the
// server refused either, neither is.

import { useEffect, useRef, useState } from 'react';
import { directionMapRequest, directionReadoutRequest } from './directionSettings';
import { mayRecover } from './plotDataCache';
import { readServer, usable } from './serverReads';

const EMPTY = Object.freeze({ readout: null, map: null, ref: null });

export default function useDirectionHistogram({ requestPca, ready, selectedRef, clusterThreshold, settings, pageRef = null }) {
    const { frequency, weight, frame, minQuantile, smoothing } = settings;
    const [loaded, setLoaded] = useState(EMPTY);
    const [loading, setLoading] = useState(false);
    const [error, setError] = useState(null);
    // The last readout, with the request it answered and the requestPca it came through.
    const lastReadout = useRef({ key: null, requestPca: null, data: null });

    useEffect(() => {
        if (!ready || selectedRef == null) {
            // eslint-disable-next-line react-hooks/set-state-in-effect -- nothing to ask: nothing to show
            setLoaded(EMPTY);
            setError(null);
            setLoading(false);
            return undefined;
        }
        setLoading(true);
        setError(null);
        const site = { referenceNumber: selectedRef, frequency, weight, frame, minQuantile, smoothing };
        // clusterThreshold rides along for the browser engine's site
        // reconstruction; geometry: the readout is drawn when smoothing is 0.
        const extra = { clusterThreshold, geometry: true };
        const readoutParams = { ...directionReadoutRequest(site), ...extra };
        const key = JSON.stringify(readoutParams);
        const ask = async () => {
            const last = lastReadout.current;
            const readoutPromise = last.key === key && last.requestPca === requestPca
                ? Promise.resolve(last.data)
                : requestPca('orientation', readoutParams);
            const mapPromise = smoothing > 0
                ? requestPca('orientation', { ...directionMapRequest(site), ...extra })
                : readoutPromise;
            // Both have ended before either is asked for again.
            const ends = await Promise.allSettled([readoutPromise, mapPromise]);
            const failures = ends.filter(({ status }) => status === 'rejected').map(({ reason }) => reason);
            // A refusal of either holds for both.
            if (failures.length) throw failures.find((failure) => !mayRecover(failure)) ?? failures[0];
            const [readout, map] = ends.map(({ value }) => usable('orientation')(value));
            return { readout, map };
        };
        return readServer(ask, {
            pageRef,
            onAnswer: ({ readout, map }) => {
                lastReadout.current = { key, requestPca, data: readout };
                setLoaded({ readout, map, ref: selectedRef });
                setError(null);
                setLoading(false);
            },
            onFailure: (requestError) => {
                setLoading(false);
                // A cluster-distance change can transiently request a re-numbered
                // site (the sites effect re-selects a valid one a moment later):
                // keep the current sphere rather than surfacing it.
                if (/Unknown reference number/i.test(requestError.message || '')) return;
                setLoaded(EMPTY);
                setError(requestError.message);
            }
        });
    }, [requestPca, ready, selectedRef, frequency, weight, frame, smoothing, minQuantile, clusterThreshold, pageRef]);

    return { readout: loaded.readout, map: loaded.map, loadedRef: loaded.ref, loading, error };
}
