// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { useEffect, useRef, useState } from 'react';

/**
 * The 3D volumes of the open run (volumeRun.js), asked for once per run, by
 * names and the control file: `{ key, settled, volumes }`. `key` stands for the
 * run as it was opened; `volumes` is null until `settled` and for a run without
 * any. A question that fails is an answer too: no volumes, and no word of it,
 * for the other pages do not need them.
 */
export default function useRunVolumes({ directory, localRun, loadRequest, enabled }) {
    const key = !enabled ? '' : localRun ? `picked|${localRun.runId}` : `server|${loadRequest}|${directory}`;
    const [found, setFound] = useState({ key: '', volumes: null });
    const runRef = useRef(localRun);
    useEffect(() => { runRef.current = localRun; }, [localRun]);

    useEffect(() => {
        if (!key) return undefined;
        const controller = new AbortController();
        const { signal } = controller;
        const picked = runRef.current;
        import('./volumeRun.js')
            .then(({ pickedRunVolumes, serverRunVolumes }) => (
                picked ? pickedRunVolumes(picked, () => runRef.current ?? picked) : serverRunVolumes(directory, signal)
            ))
            .then((run) => (run.volumes.length || run.textOnly.length ? run : null), () => null)
            .then((volumes) => { if (!signal.aborted) setFound({ key, volumes }); });
        return () => controller.abort();
    }, [key, directory]);

    const settled = !key || found.key === key;
    return { key, settled, volumes: key && settled ? found.volumes : null };
}
