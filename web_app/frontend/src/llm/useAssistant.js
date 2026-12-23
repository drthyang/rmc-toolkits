// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { useCallback, useEffect, useMemo, useRef, useState } from 'react';
import { buildRunContext } from './context/runContext';
import { checkConnection } from './provider/client';
import { loadSettings, saveSettings, useLlmSettings } from './settings';

// Connection state for the Copilot chatbox (CopilotChat): settings, the
// connection probe (+ auto-connect), the settings-drawer toggle, and the
// compact run context.
// `enabled` gates the (local-only) context build and the auto-connect so an
// inactive/collapsed host does no work; nothing leaves the machine but a GET to
// the user's own localhost model server.
export const useAssistant = ({
    runName,
    plotFiles,
    rValueFile,
    structure,
    symmetry,
    runSettings,
    pcaSites,
    liveData,
    enabled = true
} = {}) => {
    const settings = useLlmSettings();
    const [showSettings, setShowSettings] = useState(false);
    const [connection, setConnection] = useState({ status: 'idle', models: [], error: null, hint: null });
    const probedUrlRef = useRef(null);
    const lastProbeRef = useRef(0);

    const context = useMemo(() => (
        enabled
            ? buildRunContext({ runName, plotFiles, rValueFile, structure, symmetry, runSettings, pcaSites, liveData })
            : null
    ), [enabled, runName, plotFiles, rValueFile, structure, symmetry, runSettings, pcaSites, liveData]);

    // `manual` records whether the user actively pressed Test (vs. the automatic
    // on-load probe): a failed auto-probe is shown as a gentle "connect a model"
    // prompt, while a failed manual test surfaces the full error + hint.
    // The settings are read at the call, since Test saves a typed address and
    // probes it in one click; only the latest probe reports.
    const probe = useCallback(async (manual) => {
        const { baseUrl, apiKey } = loadSettings();
        probedUrlRef.current = baseUrl;
        lastProbeRef.current += 1;
        const id = lastProbeRef.current;
        setConnection({ status: 'testing', models: [], error: null, hint: null, manual });
        const result = await checkConnection(baseUrl, { apiKey });
        if (id !== lastProbeRef.current) return result;
        setConnection({
            status: result.ok ? 'ok' : 'error',
            models: result.models,
            error: result.error,
            hint: result.hint,
            manual
        });
        // Auto-pick a model when none is chosen (or the chosen one is gone).
        if (result.ok && result.models.length && !result.models.includes(loadSettings().model)) {
            saveSettings({ model: result.models[0] });
        }
        return result;
    }, []);

    const runTest = useCallback(() => probe(true), [probe]);

    // Probe the server once per base URL when active, so the status indicator
    // and model list populate without a manual click. The ref guard skips an
    // address that Test has just probed.
    useEffect(() => {
        if (!enabled) return;
        if (probedUrlRef.current === settings.baseUrl) return;
        // One-shot probe of the user's local server — an intentional sync with
        // an external system, not React-derived state.
        // eslint-disable-next-line react-hooks/set-state-in-effect
        probe(false);
    }, [enabled, settings.baseUrl, probe]);

    const connected = connection.status === 'ok' && Boolean(settings.model);

    return {
        settings,
        saveSettings,
        connection,
        connected,
        showSettings,
        setShowSettings,
        runTest,
        context
    };
};
