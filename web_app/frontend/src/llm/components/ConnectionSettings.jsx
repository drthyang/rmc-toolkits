// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import React, { useEffect, useRef, useState } from 'react';
import { compositionEnter } from './composition';
import { PROVIDER_PRESETS, isLocalUrl, providerForUrl, serverAddress } from '../provider/presets';
import { takesNoTemperature } from '../provider/sampling';
import { keyFor } from '../settings';
import { useTypedUrl } from './useTypedUrl';

// Connection + model settings drawer: provider presets (local + cloud), base
// URL (saved, and so probed, on leaving the field, on Enter or on Test, never
// while it is typed: useTypedUrl.js), an API-key field (the key of the address above it, settings.js), a
// data-leaves-your-device warning for cloud providers, connection test with
// actionable hints, temperature (greyed out
// for a model that takes none: Claude, provider/sampling.js), whether the
// Copilot may run analyses, how its changes to a page's inputs are approved
// (Ask first, the default, or Auto: `autoApprove`, the dock's, never saved, so
// a reload is back at Ask first), and the watchdog toggle. The model itself
// is picked from the toolbar.

// A press on Test or on a provider leaves the address field alone: both act on
// the typed address themselves, so it is not probed for the blur as well.
const keepFocus = (event) => event.preventDefault();

const CheckIcon = () => (
    <svg viewBox="0 0 24 24" fill="none" stroke="currentColor" strokeWidth="2.6" strokeLinecap="round" strokeLinejoin="round" aria-hidden="true">
        <path d="M5 12.5l4.5 4.5L19 6.5" />
    </svg>
);

const HelpIcon = () => (
    <svg viewBox="0 0 24 24" fill="none" stroke="currentColor" strokeWidth="1.9" strokeLinecap="round" strokeLinejoin="round" aria-hidden="true">
        <circle cx="12" cy="12" r="9.2" />
        <path d="M9.6 9.4a2.4 2.4 0 0 1 4.5 1.1c0 1.6-2.1 2-2.1 2.4" />
        <path d="M12 16.4h.01" />
    </svg>
);

const WarnIcon = () => (
    <svg viewBox="0 0 24 24" fill="none" stroke="currentColor" strokeWidth="1.9" strokeLinecap="round" strokeLinejoin="round" aria-hidden="true">
        <path d="M10.3 3.9 1.8 18a2 2 0 0 0 1.7 3h17a2 2 0 0 0 1.7-3L13.7 3.9a2 2 0 0 0-3.4 0z" />
        <path d="M12 9v4" />
        <path d="M12 17h.01" />
    </svg>
);

const hostLabel = (url) => {
    try {
        return new URL(url).host;
    } catch {
        return url;
    }
};

const APPROVAL_MODES = [
    {
        auto: false,
        label: 'Ask first',
        title: 'Every change to a page\'s inputs waits on its card for your Apply.'
    },
    {
        auto: true,
        label: 'Auto',
        title: 'Changes apply without a card; each one can still be undone. Back to Ask first on reload.'
    }
];

const ConnectionSettings = ({ settings, connection, onSave, onTest, autoApprove = false, onAutoApprove = null }) => {
    const [showGuide, setShowGuide] = useState(false);
    const [intervalDraft, setIntervalDraft] = useState(null);
    // Closing the drawer can unmount the field without a blur.
    const pendingInterval = useRef(null);
    useEffect(() => () => { pendingInterval.current?.(); }, []);
    // Every change below is saved by `url.save`, never by `onSave`: it saves the
    // address on screen in the same patch.
    const url = useTypedUrl(onSave);
    const shownUrl = url.typed ?? settings.baseUrl;
    const shownAddress = serverAddress(shownUrl);
    const shownKey = url.typed === null ? settings.apiKey : keyFor(settings, url.typed);
    const keyUrl = providerForUrl(shownUrl)?.keyUrl;
    // A test in progress blocks another one of the same address only; the
    // automatic probe blocks none.
    const testing = connection.status === 'testing' && connection.manual && url.typed === null;

    // An unreachable server's fixes (CORS origin, Safari) are in the setup
    // guide, so a failed Test opens it.
    const handleTest = async () => {
        url.save();
        const result = await onTest();
        if (result && !result.ok && result.unreachable) setShowGuide(true);
    };

    const activeProvider = providerForUrl(settings.baseUrl);
    const hasAddress = serverAddress(settings.baseUrl) !== null;
    const isCloud = hasAddress && (activeProvider ? activeProvider.cloud : !isLocalUrl(settings.baseUrl));
    const providerLabel = activeProvider?.label || 'this remote server';
    // Claude refuses a temperature: none is sent, so the field is off.
    const noTemperature = takesNoTemperature(settings);
    // This page's origin, the value a local server must allow via CORS: the only
    // place that decides it, and never a fixed address.
    const pageOrigin = globalThis.location?.origin;

    return (
        <div className="llm-settings">
            <div className="llm-settings-head">
                <span
                    className="llm-settings-title"
                    title="Local models keep run data on your device; cloud providers receive it with your key."
                >
                    Connection
                </span>
            </div>

            <div className="llm-field">
                <span className="llm-field-label">Provider</span>
                <div className="llm-preset-grid">
                    {PROVIDER_PRESETS.map((preset) => {
                        const active = settings.baseUrl === preset.baseUrl;
                        return (
                            <button
                                key={preset.id}
                                type="button"
                                className={`llm-preset${active ? ' is-active' : ''}`}
                                onMouseDown={keepFocus}
                                onClick={() => url.save({ baseUrl: preset.baseUrl })}
                                aria-pressed={active}
                            >
                                <span className="llm-preset-text">
                                    <span className="llm-preset-name">
                                        {preset.label}
                                        {preset.cloud && <span className="llm-preset-cloud">Cloud</span>}
                                    </span>
                                    <span className="llm-preset-host">{hostLabel(preset.baseUrl)}</span>
                                </span>
                                {active && <span className="llm-preset-check"><CheckIcon /></span>}
                            </button>
                        );
                    })}
                </div>
            </div>

            {isCloud && (
                <div
                    className="llm-cloud-warning"
                    role="note"
                    title="Use a local provider to keep everything on your machine."
                >
                    <WarnIcon />
                    <span>
                        Run data leaves your device — sent to <strong>{providerLabel}</strong>
                        {settings.copilotTools !== false ? ', with the results of the analyses the Copilot runs' : ''}.
                    </span>
                </div>
            )}

            <div className="llm-field">
                <label className="llm-field-label" htmlFor="llm-base-url">Server URL</label>
                <div className="llm-url-row">
                    <input
                        id="llm-base-url"
                        className="llm-input llm-url-input"
                        type="text"
                        value={shownUrl}
                        spellCheck="false"
                        onChange={(event) => url.type(event.target.value)}
                        onBlur={url.leave}
                        onKeyDown={(event) => {
                            if (!compositionEnter(event) && event.key === 'Enter' && !testing) handleTest();
                        }}
                    />
                    <button
                        type="button"
                        className="llm-primary llm-test-btn"
                        onMouseDown={keepFocus}
                        onClick={handleTest}
                        disabled={testing}
                    >
                        {testing ? 'Testing…' : 'Test'}
                    </button>
                </div>
            </div>

            <div className="llm-field">
                <label className="llm-field-label" htmlFor="llm-api-key">API key</label>
                <input
                    id="llm-api-key"
                    className="llm-input llm-key-input"
                    type="password"
                    placeholder={!shownAddress ? 'Enter the server URL first'
                        : isLocalUrl(shownAddress) ? 'Only if this server needs one' : 'Paste your API key'}
                    value={shownKey}
                    disabled={!shownAddress}
                    spellCheck="false"
                    autoComplete="off"
                    title="Stored only in this browser, and sent only to the server URL above"
                    onChange={(event) => url.save({ apiKey: event.target.value })}
                />
                {keyUrl && (
                    <span className="llm-field-hint">
                        <a href={keyUrl} target="_blank" rel="noreferrer">Get a key ↗</a>
                    </span>
                )}
            </div>

            {connection.status === 'ok' && (
                <div className="llm-connection-status is-ok" role="status">
                    Connected — {connection.models.length} model{connection.models.length === 1 ? '' : 's'} available.
                </div>
            )}
            {connection.status === 'error' && connection.manual && (
                <div className="llm-connection-status is-error" role="alert">
                    <strong>{connection.error}</strong>
                    {connection.hint && <p>{connection.hint}</p>}
                </div>
            )}

            <div className="llm-settings-divider" />

            <div className="llm-field">
                <label
                    className="llm-field-label"
                    htmlFor="llm-temperature"
                    title="Lower is more factual; 0.2 is a good default."
                >
                    Temperature
                </label>
                <div className="llm-inline-row">
                    <input
                        id="llm-temperature"
                        className="llm-input llm-num"
                        type="number"
                        min="0"
                        max="2"
                        step="0.1"
                        value={noTemperature ? '' : settings.temperature}
                        placeholder={noTemperature ? '—' : undefined}
                        disabled={noTemperature}
                        aria-describedby={noTemperature ? 'llm-temperature-note' : undefined}
                        title={noTemperature ? undefined : 'Lower is more factual; 0.2 is a good default.'}
                        onChange={(event) => url.save({ temperature: Number(event.target.value) })}
                    />
                    {noTemperature && (
                        <span id="llm-temperature-note" className="llm-field-hint">Claude uses its own sampling</span>
                    )}
                </div>
            </div>

            <div className="llm-field">
                <span className="llm-field-label">Analyses</span>
                <label
                    className="llm-check"
                    htmlFor="llm-copilot-tools"
                    title="The Copilot computes site statistics, displacement directions, bond angles, symmetry and convergence checks itself. They only compute; it changes a page's inputs only as set under Changes, and nothing on disk."
                >
                    <input
                        id="llm-copilot-tools"
                        type="checkbox"
                        checked={settings.copilotTools !== false}
                        onChange={(event) => url.save({ copilotTools: event.target.checked })}
                    />
                    <span>Let the Copilot run analyses</span>
                </label>
            </div>

            {onAutoApprove && (
                <div className="llm-field">
                    <span className="llm-field-label" id="llm-approval-label">Changes</span>
                    <div className="llm-approval" role="radiogroup" aria-labelledby="llm-approval-label">
                        {APPROVAL_MODES.map((mode) => (
                            <button
                                key={mode.label}
                                type="button"
                                role="radio"
                                aria-checked={autoApprove === mode.auto}
                                className={`llm-approval-option${autoApprove === mode.auto ? ' is-active' : ''}`}
                                title={mode.title}
                                onClick={() => onAutoApprove(mode.auto)}
                            >
                                {mode.label}
                            </button>
                        ))}
                    </div>
                </div>
            )}

            <div className="llm-field">
                <span className="llm-field-label">Watchdog</span>
                <label
                    className="llm-check"
                    htmlFor="llm-watchdog"
                    title="Shown as a badge on the Dashboard's χ² chart; judged from the last .log term only, not the total χ²."
                >
                    <input
                        id="llm-watchdog"
                        type="checkbox"
                        checked={settings.watchdogEnabled}
                        onChange={(event) => url.save({ watchdogEnabled: event.target.checked })}
                    />
                    <span>Flag stalled or diverging runs</span>
                </label>
                <div className="llm-watch-row">
                    <span className="llm-field-hint">Re-check with the model every</span>
                    <input
                        className="llm-input llm-num"
                        type="number"
                        min="1"
                        max="120"
                        step="1"
                        value={intervalDraft ?? settings.watchdogIntervalMin}
                        onChange={({ target }) => {
                            setIntervalDraft(target.value);
                            const minutes = target.valueAsNumber;
                            pendingInterval.current = Number.isInteger(minutes) && minutes >= 1
                                ? () => url.save({ watchdogIntervalMin: minutes }) : null;
                        }}
                        onBlur={() => {
                            pendingInterval.current?.();
                            pendingInterval.current = null;
                            setIntervalDraft(null);
                        }}
                        onKeyDown={(event) => { if (event.key === 'Enter') event.currentTarget.blur(); }}
                        aria-label="Watchdog interval in minutes"
                    />
                    <span className="llm-field-hint">min</span>
                </div>
            </div>

            <button
                type="button"
                className="llm-guide-toggle"
                onClick={() => setShowGuide((value) => !value)}
                aria-expanded={showGuide}
            >
                <HelpIcon />
                {showGuide ? 'Hide setup guide' : 'How to connect a model'}
            </button>
            {showGuide && (
                <div className="llm-setup-guide">
                    <p>
                        <strong>Local (private):</strong> the Copilot talks straight from your browser to an
                        OpenAI-compatible server on <strong>your own machine</strong> — run-derived summaries never
                        leave your device.
                    </p>
                    <ol>
                        <li>
                            Install <a href="https://ollama.com" target="_blank" rel="noreferrer">Ollama</a> or{' '}
                            <a href="https://lmstudio.ai" target="_blank" rel="noreferrer">LM Studio</a> and pull a
                            model (e.g. <code>ollama pull llama3.2</code>).
                        </li>
                        {PROVIDER_PRESETS.filter((preset) => !preset.cloud).map((preset) => (
                            <li key={preset.id}><strong>{preset.label}:</strong> {preset.corsHint(pageOrigin)}</li>
                        ))}
                        <li>Pick the matching provider above and press <em>Test</em>.</li>
                        <li>
                            Pick a model that can call tools (e.g. <code>qwen3</code>, <code>llama3.1</code>), or the
                            Copilot answers from the run summary only. The Copilot sets Ollama's context length for
                            its own requests; in LM Studio, load the model with a context of 16,384 tokens or more
                            (the Copilot says so when a question would not fit).
                        </li>
                    </ol>
                    <p>
                        <strong>Cloud:</strong> pick OpenAI, Gemini, or Anthropic and paste an API key — no server to
                        run, but your run context, and the results of the analyses the Copilot runs, are sent to that
                        provider. Some providers or networks may block direct
                        browser calls (CORS); if the test fails, run the app locally. The key is stored only in this
                        browser.
                    </p>
                    <p>
                        <strong>Hosted app + Ollama:</strong> Ollama must allow this page's origin
                        (<code>{pageOrigin}</code>). Quit Ollama, then start it with the origin allowed:{' '}
                        <code>OLLAMA_ORIGINS="{pageOrigin}" ollama serve</code>. On the macOS menu-bar app run{' '}
                        <code>launchctl setenv OLLAMA_ORIGINS "{pageOrigin}"</code> and reopen Ollama (this resets on
                        logout).
                    </p>
                    <p>
                        <strong>Safari</strong> blocks HTTPS pages from calling <code>http://localhost</code> — Chrome,
                        Edge, and Firefox allow it. If the test fails only in Safari, use one of those, or run the app
                        locally over http (<code>VITE_STATIC_MODE=true npm run dev</code>) so the page and the model
                        share the localhost origin.
                    </p>
                </div>
            )}
        </div>
    );
};

export default ConnectionSettings;
