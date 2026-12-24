// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// Bond Geometry page: bond-angle (triplet) distribution plus the bond-length
// and coordination statistics that fall out of the same neighbour search —
// the RMCProfile `triplets` workflow. Pick an A–B–C triplet with B central,
// bound the two bond lengths, and Compute histograms the angle at B.
//
// Layout: the controls bar is a form (Enter in any field computes); below it
// the angle distribution is the hero card, with the headline results in a KPI
// rail under its header and the partial g(r) window helper as its third tab
// (sin-corrected | density | g(r)), and the folded cell on the right. The
// cards keep their skeleton before and after Compute: the hero shows a ghost
// of the angle axis with a prompt until the first result.
// One colour system runs through the two cards: element colours for atoms,
// BOND_COLORS for the A–B / B–C bond roles, neutral grey for references.
//
// The engine runs in the shared worker for browser-loaded runs (both
// runtimes) or via /api/triplets for a typed backend directory — identical
// payloads either way (source of truth: rmc_toolkits/triplets.py; port:
// workers/triplets.js).
//
// The AI Copilot's change tool (set_bond_geometry) reaches the inputs only
// through the controller the page registers while mounted
// (bondGeometryControl.js): it reads the boxes and the result shown, and
// applies a change the user approved through the page's own setters, then
// computes as the Compute button does.

import React, { useCallback, useEffect, useMemo, useRef, useState } from 'react';
import axios from 'axios';
import API_BASE_URL from '../api';
import { plotPayloadError } from '../plotDomain';
import { hasModelFile, isStaticMode, modelPartials, readAndParseLocalPlotFile } from '../browserData';
import { buildElementColors, speciesCounts } from '../atomColors';
import { BOND_COLORS, PLOT_PALETTE } from '../plotPalette';
import {
    BondDash, Card, CardHeader, Chip, Control, ControlGroup, ControlsBar, ElementChip, Hint, Kpi,
    KpiRail, Page, PageIssues, PrimaryButton, Segmented, SegmentedButton, Switch, ToolButton, UnitField, useIssue,
} from '../ui';
import InfoBadge from '../ui/InfoBadge';
import InteractivePlot from './InteractivePlot';
import ModelSummary from './ModelSummary';
import FoldedCellPanel from './FoldedCellPanel';
import { foldedCellNetwork } from '../bondNetwork';
import useAngleHighlight from '../useAngleHighlight';
import { rangeText } from '../angleHighlight';
import useSiteCloud from '../useSiteCloud';
import { tripletInputsFromRequest, tripletRequestFromInputs } from '../workers/triplets';
import { registerBondGeometry } from '../bondGeometryControl';
import { markUnread } from '../modelFile';
import { readServer, usable } from '../serverReads';
import { BOND_GEOMETRY_LIMITS, DEFAULT_INPUTS, sameRequest } from '../bondGeometryInputs';
import { grTabForFocus } from '../bondGeometryTabs';
import { windowWarning } from '../bondWindowCheck';
import { FOCUS_ATTR } from '../llm/focus/focus';
import AppFooter from './AppFooter';
import './BondGeometryPage.css';

// Same cap as StructurePage/Dashboard: the Model information card needs the
// full counts, and parsing is worker-side anyway.
const STRUCTURE_MAX_POINTS = 1000000;

const DEGREES = '°';
const ANGSTROM = 'Å';

// The angle axis every angle plot uses (the ghost frame included, so nothing
// moves when the first result lands): 0–180° unpadded, labelled every 30°,
// minor marks every 10°, vertical grid at the labels, y from 0.
const ANGLE_AXIS = {
    xDomain: [0, 180],
    xTicks: [0, 30, 60, 90, 120, 150, 180],
    xMinorStep: 10,
    xGrid: true,
    yMin: 0
};

// The hero card's tabs (bondGeometryTabs.js): the angle distribution in its
// two normalizations, then the partial g(r) window helper.
const HERO_TABS = [
    { id: 'sin', label: 'sin-corrected' },
    { id: 'raw', label: 'density' },
    { id: 'gr', label: 'g(r)' }
];

// A shown result whose request differs from the current inputs' is stale
// ("inputs changed", Compute reads Update): sameRequest (bondGeometryInputs.js).

// The boxes' ranges (their min/max), shared with the Copilot's change tool.
const { windowMinA, windowMaxA, windowStepA, binMinDeg, binMaxDeg, binStepDeg } = BOND_GEOMETRY_LIMITS;
const windowRange = { step: String(windowStepA), min: String(windowMinA), max: String(windowMaxA) };
const binRange = { step: String(binStepDeg), min: String(binMinDeg), max: String(binMaxDeg) };

// The input a validation error names (tripletRequestFromInputs starts its
// message with the field's label), so that field can be marked and focused.
const FIELD_LABELS = {
    r12Min: 'A–B window minimum',
    r12Max: 'A–B window maximum',
    r23Min: 'B–C window minimum',
    r23Max: 'B–C window maximum',
    binWidth: 'Bin width'
};
const fieldOfError = (message) => Object.keys(FIELD_LABELS)
    .find((key) => String(message ?? '').startsWith(FIELD_LABELS[key])) ?? null;

// A typed bound as a number; a blank box is NaN (no guide), never 0.
const typedNumber = (value) => (String(value ?? '').trim() === '' ? NaN : Number(value));

const formatNumber = (value, digits = 2) =>
    Number.isFinite(value) ? value.toFixed(digits) : '—';

// Realized bin width: 1 → "1.0", 0.5 → "0.5", 180/19 → "9.474".
const formatBinWidth = (width) => {
    const rounded = Math.round(width * 1000) / 1000;
    return Number.isInteger(rounded) ? rounded.toFixed(1) : String(rounded);
};

// Bounds at the precision they were given (2–4 decimals): a B–C window
// nudged to 3.4001 must not read as the A–B window's 3.40.
const formatBound = (value) => {
    if (!Number.isFinite(value)) return '—';
    const decimals = (String(value).split('.')[1] ?? '').length;
    return value.toFixed(Math.min(4, Math.max(2, decimals)));
};
const windowLabel = (window) => `${formatBound(window[0])}–${formatBound(window[1])} ${ANGSTROM}`;

// Element chips joined by bond dashes: "(Se)–(Ta)–(Se)" with the central
// atom ringed. Reads as plain text ("Se–Ta–Se") to a screen reader.
const TripletLabel = ({ elements, central, bonds, colors }) => (
    <span className="ui-element-chain">
        {elements.map((element, index) => (
            <React.Fragment key={`${element}-${index}`}>
                {index > 0 && <BondDash color={bonds[index - 1]} />}
                <ElementChip color={colors[element]} central={index === central}>{element}</ElementChip>
            </React.Fragment>
        ))}
    </span>
);

// The bonds a triplet draws, as a chain: one pair (B)–(A) when both bonds are
// the same type, else the whole triplet with the B–C dash in its own colour.
const bondChain = ([end1, apex, end2], shared) => (
    shared || end1 === end2
        ? { elements: [apex, end1], central: 0, bonds: [BOND_COLORS.ab] }
        : { elements: [end1, apex, end2], central: 1, bonds: [BOND_COLORS.ab, BOND_COLORS.bc] }
);

// Trailing-debounced copy of a value: the helper plot's window guides follow
// typing only after a pause, so each keystroke doesn't rebuild the plot (and
// reset its zoom/hover state, which is keyed on plotData identity).
const useDebounced = (value, delay = 400) => {
    const [debounced, setDebounced] = useState(value);
    useEffect(() => {
        const timer = setTimeout(() => setDebounced(value), delay);
        return () => clearTimeout(timer);
    }, [value, delay]);
    return debounced;
};

// The g(r) tab's help (exported for the help-text test: the tab renders it
// only while it shows).
export const PartialGrHelp = () => (
    <InfoBadge label="About the partial g(r)">
        <p>
            The A{'–'}B partial pair distribution from the run's{' '}
            <code>PDFpartials.csv</code>. Set the bond window to bracket
            the first-shell peak; the dashed guides track the current
            bounds.
        </p>
        <p>
            A second partial is drawn whenever A{'–'}B and B{'–'}C are
            different pair types (Ga{'–'}Nb{'–'}Se: Ga{'–'}Nb and Nb{'–'}Se),
            whether or not <b>Distinct B{'–'}C</b> is on; a same-type
            triplet such as Se{'–'}Nb{'–'}Se has one shell and one curve.
            The switch governs the guides: off, one neutral pair covers
            both bonds; on, each window gets its own labelled pair
            (A{'–'}B, B{'–'}C), colored like its shell's curve when the
            two bonds are different types.
        </p>
    </InfoBadge>
);

// The hover highlight's own worker (useAngleHighlight).
const createAngleTripletsWorker = () => new Worker(
    new URL('../workers/angleTripletsWorker.js', import.meta.url),
    { type: 'module' }
);

export default function BondGeometryPage({ directory, localRun, dataEpoch = 0, request = null }) {
    const pageRef = useRef(null);
    const {
        sites,
        sitesError,
        loadingSites,
        requestPca,
        localFile,
        rmc6fText,
        ready,
        datasetKey
    } = useSiteCloud({ directory, localRun, dataEpoch, pageRef });

    const elements = useMemo(() => sites?.elements ?? [], [sites]);
    const elementColors = useMemo(() => buildElementColors(sites?.elements ?? [], speciesCounts(sites?.sites)), [sites]);

    // Triplet selection: A–B–C with B central. Initialized per dataset once
    // the element list arrives; RMCProfile-style, ends default to the last
    // element (commonly the anion) around the first differing central one.
    const [end1, setEnd1] = useState(DEFAULT_INPUTS.end1);
    const [apex, setApex] = useState(DEFAULT_INPUTS.apex);
    const [end2, setEnd2] = useState(DEFAULT_INPUTS.end2);
    // Seed once per *sites payload* (not per dataset key): on a dataset
    // switch the new key arrives while the previous run's sites are still in
    // state, so keying on the data itself waits for the real element list —
    // and a Live Data refresh keeps the user's picks when they still apply.
    const seededSites = useRef(null);
    useEffect(() => {
        if (!sites?.sites || sites === seededSites.current) return;
        seededSites.current = sites;
        const valid = elements.length
            && [end1, apex, end2].every((element) => elements.includes(element));
        if (valid) return;
        // Ends default to the most abundant element (in practice the anion),
        // the central atom to the next most abundant — Se–Nb–Se for GaNb4Se8.
        const totals = new Map(elements.map((element) => [element, 0]));
        sites.sites.forEach((site) => {
            totals.set(site.element, (totals.get(site.element) ?? 0) + site.count);
        });
        const ranked = [...totals.entries()].sort((a, b) => b[1] - a[1]).map(([element]) => element);
        const end = ranked[0];
        const center = ranked.find((element) => element !== end) ?? end;
        setEnd1(end);
        setApex(center);
        setEnd2(end);
    }, [sites, elements, end1, apex, end2]);

    // Bond windows (Å, inclusive). The B–C window follows A–B unless split.
    // String state: a cleared box stays empty and is an error, never 0.
    const [r12Min, setR12Min] = useState(DEFAULT_INPUTS.r12Min);
    const [r12Max, setR12Max] = useState(DEFAULT_INPUTS.r12Max);
    const [split23, setSplit23] = useState(DEFAULT_INPUTS.split23);
    const [r23Min, setR23Min] = useState(DEFAULT_INPUTS.r23Min);
    const [r23Max, setR23Max] = useState(DEFAULT_INPUTS.r23Max);
    const [binWidth, setBinWidth] = useState(DEFAULT_INPUTS.binWidth);

    const [result, setResult] = useState(null);
    // The request the shown result was computed from (stale check).
    const [resultRequest, setResultRequest] = useState(null);
    const [resultError, setResultError] = useState(null);
    // The input a validation error named: marked aria-invalid and focused.
    const [invalidField, setInvalidField] = useState(null);
    const [computing, setComputing] = useState(false);
    // Set when a new configuration of the SAME run replaced the one the
    // shown result was computed from (see below); cleared by Compute.
    const [configChanged, setConfigChanged] = useState(false);
    const [angleView, setAngleView] = useState('sin');
    // The hero card's tabs: the angle view (sin-corrected by default, or
    // density) or the partial g(r). The angle view is kept while the g(r)
    // shows, so going back returns to it.
    const [showGr, setShowGr] = useState(false);
    const heroRef = useRef(null);
    const grPanelRef = useRef(null);

    const staticMode = isStaticMode();
    const noRun = staticMode && !localFile;
    // Where Compute runs: the shared worker for a browser-loaded run, the
    // Flask API for a typed backend directory (useSiteCloud's requestPca).
    const runtime = localFile ? 'browser' : 'server';

    const fieldRefs = {
        r12Min: useRef(null),
        r12Max: useRef(null),
        r23Min: useRef(null),
        r23Max: useRef(null),
        binWidth: useRef(null)
    };

    // A dataset switch clears any previous result immediately and bumps the
    // epoch, so a compute that was in flight for the old run can never land
    // its (stale) payload on the new one.
    const runEpoch = useRef(0);
    // Whether a computed angle distribution is on screen (read by the
    // configuration-change effect below without making it a dependency).
    const hasResult = useRef(false);
    // A Copilot change waiting for the page to compute it (the controller's
    // apply, below): { request, compute, resolve }. Another run, a new
    // configuration or the page closing settles it as not computed.
    const pendingApply = useRef(null);
    const settlePending = useCallback((reason) => {
        const pending = pendingApply.current;
        pendingApply.current = null;
        pending?.resolve({ computed: false, reason });
    }, []);
    // The configuration the page last saw: the Flask Live Data epoch and a
    // browser-loaded run's .rmc6f text (null while a new file is being read).
    const seenConfig = useRef({ epoch: dataEpoch, text: null });
    useEffect(() => {
        runEpoch.current += 1;
        seenConfig.current = { ...seenConfig.current, text: null };
        hasResult.current = false;
        setResult(null);
        setResultRequest(null);
        setResultError(null);
        // The in-flight compute (if any) can no longer land, so its
        // `finally` will not clear the busy state: clear it here.
        setComputing(false);
        setConfigChanged(false);
        settlePending('another run opened');
    }, [datasetKey, settlePending]);
    // A new .rmc6f saved under the same run (Live Data) reloads the element
    // list, the Model information card and the partials in place, keeping
    // the triplet and the typed windows. The angle distribution is computed
    // on demand, so it is dropped rather than recomputed unasked: a result
    // from the previous configuration must never sit next to the new model.
    useEffect(() => {
        const seen = seenConfig.current;
        const epochChanged = dataEpoch !== seen.epoch;
        const textChanged = rmc6fText != null && seen.text != null && rmc6fText !== seen.text;
        seenConfig.current = { epoch: dataEpoch, text: rmc6fText ?? seen.text };
        if (!epochChanged && !textChanged) return;
        runEpoch.current += 1;
        if (hasResult.current) setConfigChanged(true);
        hasResult.current = false;
        setResult(null);
        setResultRequest(null);
        setResultError(null);
        setComputing(false);
        settlePending('a new configuration of the run was saved');
    }, [dataEpoch, rmc6fText, settlePending]);

    // The request the current inputs would send, or null while one is invalid.
    const currentRequest = useMemo(() => {
        try {
            return tripletRequestFromInputs({ end1, apex, end2, r12Min, r12Max, split23, r23Min, r23Max, binWidth });
        } catch {
            return null;
        }
    }, [end1, apex, end2, r12Min, r12Max, split23, r23Min, r23Max, binWidth]);
    // While a compute runs the badge says so; the stale cues wait for it.
    const stale = Boolean(result) && !computing && !sameRequest(resultRequest, currentRequest);

    // Resolves with how it went (the Copilot's change waits on it; the
    // Compute button ignores it): { ok: true, result } or { ok: false, error }.
    const compute = useCallback(async () => {
        const epoch = runEpoch.current;
        setConfigChanged(false);
        // A cleared or non-numeric box is an error naming the field — never
        // sent as Number('') = 0, which silently widened the window to 0 Å.
        let params;
        try {
            params = tripletRequestFromInputs({
                end1, apex, end2, r12Min, r12Max, split23, r23Min, r23Max, binWidth
            });
        } catch (error) {
            hasResult.current = false;
            setResult(null);
            setResultRequest(null);
            setResultError(error.message);
            const field = fieldOfError(error.message);
            setInvalidField(field);
            const box = fieldRefs[field]?.current;
            box?.focus();
            // Safari leaves a box the app focuses where it is, under the pinned
            // header of a phone too; a box already clear of it does not move.
            box?.scrollIntoView?.({ block: 'nearest' });
            return { ok: false, error: error.message };
        }
        setInvalidField(null);
        setComputing(true);
        setResultError(null);
        try {
            const data = usable('triplets')(await requestPca('triplets', params));
            if (runEpoch.current !== epoch) return { ok: false, error: 'another run or configuration opened before it finished' };
            hasResult.current = true;
            setResult(data);
            setResultRequest(params);
            return { ok: true, result: data };
        } catch (error) {
            if (runEpoch.current === epoch) {
                hasResult.current = false;
                setResult(null);
                setResultRequest(null);
                setResultError(error.message);
            }
            return { ok: false, error: error.message };
        } finally {
            if (runEpoch.current === epoch) setComputing(false);
        }
    // fieldRefs holds stable refs; listing it would re-create compute each render.
    // eslint-disable-next-line react-hooks/exhaustive-deps
    }, [requestPca, end1, apex, end2, r12Min, r12Max, split23, r23Min, r23Max, binWidth]);

    const canCompute = !computing && ready && elements.length > 0 && Boolean(end1 && apex && end2);
    const submit = (event) => {
        event.preventDefault();
        if (canCompute) compute();
    };

    // "Show in Bond Geometry" from an AI Copilot step (App.jsx `request`, a
    // new `id` per click): load its triplet and windows into the boxes, then
    // compute once the boxes hold exactly that request and the page can
    // compute — on a first visit the element list is still loading. The
    // result is the page's own, from the same engine the Copilot used.
    const pendingRequest = useRef(null);
    useEffect(() => {
        if (!request?.params) return;
        const inputs = tripletInputsFromRequest(request.params);
        setEnd1(inputs.end1);
        setApex(inputs.apex);
        setEnd2(inputs.end2);
        setR12Min(inputs.r12Min);
        setR12Max(inputs.r12Max);
        setSplit23(inputs.split23);
        setR23Min(inputs.r23Min);
        setR23Max(inputs.r23Max);
        setBinWidth(inputs.binWidth);
        setInvalidField(null);
        setResultError(null);
        try {
            pendingRequest.current = tripletRequestFromInputs(inputs);
        } catch {
            pendingRequest.current = null;
        }
    // Applied once per request (its id), never re-applied over the user's edits.
    // eslint-disable-next-line react-hooks/exhaustive-deps
    }, [request?.id]);
    useEffect(() => {
        if (!pendingRequest.current || !canCompute || !sameRequest(pendingRequest.current, currentRequest)) return;
        pendingRequest.current = null;
        compute();
    }, [canCompute, currentRequest, compute]);

    // --- The AI Copilot's change tool (bondGeometryControl.js) ---------------
    // A change the user approved (or Undo) sets the boxes through the page's
    // own setters, as typing would, then computes once the boxes hold exactly
    // those inputs and the page can, as the Compute button would. `applySeq`
    // re-runs the effect for a change that leaves the boxes as they were.
    const [applySeq, setApplySeq] = useState(0);
    useEffect(() => {
        const pending = pendingApply.current;
        if (!pending) return;
        if (!pending.compute) {
            pendingApply.current = null;
            pending.resolve({ computed: false, reason: null });
            return;
        }
        // The boxes moved on before the page could compute (the user typed).
        if (!sameRequest(pending.request, currentRequest)) {
            settlePending('the inputs changed on the page before it computed');
            return;
        }
        if (!canCompute) return;
        pendingApply.current = null;
        compute().then((outcome) => pending.resolve(outcome.ok
            ? { computed: true, result: outcome.result }
            : { computed: false, error: outcome.error }));
    }, [applySeq, canCompute, currentRequest, compute, settlePending]);
    // The page as the controller reads it, refreshed every render.
    const live = useRef(null);
    live.current = {
        noRun,
        ready: !noRun && ready && elements.length > 0 && Boolean(end1 && apex && end2),
        sitesError: sitesError || null,
        elements,
        inputs: { end1, apex, end2, r12Min, r12Max, split23, r23Min, r23Max, binWidth },
        computing,
        shown: resultRequest,
        result: result ? { angleCount: result.angleCount, apexCount: result.apexCount } : null
    };
    // The epoch is read as it stands, not as the last render saw it: a new
    // run or configuration bumps it in an effect.
    const controller = useMemo(() => ({
        state: () => ({ ...live.current, inputs: { ...live.current.inputs }, epoch: runEpoch.current }),
        stamp: () => {
            const { inputs, shown, computing: busy } = live.current;
            return JSON.stringify({ epoch: runEpoch.current, inputs, shown, computing: busy });
        },
        apply: (inputs, { compute: computeAfter = true, clear = false } = {}) => new Promise((resolve) => {
            settlePending('a newer change replaced it');
            setEnd1(inputs.end1);
            setApex(inputs.apex);
            setEnd2(inputs.end2);
            setR12Min(inputs.r12Min);
            setR12Max(inputs.r12Max);
            setSplit23(Boolean(inputs.split23));
            setR23Min(inputs.r23Min);
            setR23Max(inputs.r23Max);
            setBinWidth(inputs.binWidth);
            setInvalidField(null);
            setResultError(null);
            if (clear) {
                hasResult.current = false;
                setResult(null);
                setResultRequest(null);
                setConfigChanged(false);
            }
            let request = null;
            try {
                request = tripletRequestFromInputs(inputs);
            } catch {
                request = null;
            }
            pendingApply.current = { request, compute: computeAfter && request != null, resolve };
            setApplySeq((count) => count + 1);
        })
    }), [settlePending]);
    useEffect(() => registerBondGeometry(controller), [controller]);
    // The page closing settles a change still waiting to compute.
    useEffect(() => () => settlePending('the page closed'), [settlePending]);

    // Editing the field an error named clears the mark and the message.
    const edit = (key, setter) => (event) => {
        setter(event.target.value);
        if (invalidField === key) {
            setInvalidField(null);
            setResultError(null);
        }
    };

    // --- Structure for the Model information card. ---------------------------
    // Same source as the Dashboard and Atomic Density pages: a local run's
    // .rmc6f parses in the structure worker (both runtimes); a typed backend
    // directory asks /api/structure. ModelSummary renders the model card only
    // (showSymmetry={false}): the Detected SG card stays on the Dashboard and
    // Atomic Density pages.
    const [structure, setStructure] = useState(null);
    // Flask mode: why the server gave no structure, or no partials.
    const [structureError, setStructureError] = useState(null);
    const [partialsError, setPartialsError] = useState(null);
    // Flask mode: the path of the model the server opened, once it answers.
    const serverModelRef = useRef(null);
    const isLocalRun = Boolean(localRun);
    const localStructure = localRun?.structure ?? null;
    // The same object while the model file is unchanged, whatever else of a
    // picked folder changed (modelFile.js, withReadModel): a read under way
    // goes on, and only another model file, or one no page could read, starts
    // a new one in its place.
    const localModel = localRun?.structureFile ?? null;
    useEffect(() => {
        if (!isLocalRun) return undefined;
        setStructure(localStructure);
        setStructureError(null);
        if (localStructure || !localModel) return undefined;
        const worker = new Worker(new URL('../workers/localStructureWorker.js', import.meta.url), { type: 'module' });
        let cancelled = false;
        const settle = ({ result = null, error = null }) => {
            if (cancelled) return;
            worker.terminate();
            if (error) markUnread(localModel.sourceFile);
            setStructure(error ? null : result);
        };
        worker.onerror = () => settle({ error: 'Structure parser failed' });
        worker.addEventListener('message', (event) => settle(event.data));
        worker.postMessage({ id: 1, file: localModel, maxPoints: STRUCTURE_MAX_POINTS });
        return () => {
            cancelled = true;
            worker.terminate();
        };
    }, [isLocalRun, localStructure, localModel]);
    // Another folder's model goes at once; the same folder's stays until its new
    // save is read.
    useEffect(() => { if (!isLocalRun) setStructure(null); }, [isLocalRun, directory]);
    useEffect(() => {
        if (isLocalRun) return undefined;
        setStructureError(null);
        if (isStaticMode()) {
            setStructure(null);
            return undefined;
        }
        const ask = () => {
            const answer = axios
                .get(`${API_BASE_URL}/api/structure`, { params: { dir: directory || '.', maxPoints: STRUCTURE_MAX_POINTS } })
                .then((response) => usable('structure')(response.data));
            serverModelRef.current = answer.then((model) => model.source);
            serverModelRef.current.catch(() => {}); // told below
            return answer;
        };
        return readServer(ask, {
            pageRef,
            onAnswer: (model) => {
                setStructure(model);
                setStructureError(null);
            },
            onFailure: (error) => {
                setStructure(null);
                setStructureError(error.response?.data?.error || 'No usable answer from the server about the model structure');
            }
        });
    }, [isLocalRun, directory, datasetKey, dataEpoch]);

    // --- Partial g(r) for the window helper. ---------------------------------
    // The run's PDFpartials.csv (when present) shows where the first
    // coordination shell ends, which is how the bond windows are chosen. It is
    // the open model's own (modelPartials), never another run's.
    const [partials, setPartials] = useState(null);
    const [partialsLoading, setPartialsLoading] = useState(false);
    useEffect(() => {
        let cancelled = false;
        setPartials(null);
        setPartialsError(null);
        // Static mode with no run loaded: there is no backend to ask.
        if (!localRun && isStaticMode()) {
            setPartialsLoading(false);
            return undefined;
        }
        setPartialsLoading(true);
        const show = (parsed) => {
            if (cancelled) return;
            setPartials(parsed);
            setPartialsError(null);
            setPartialsLoading(false);
        };
        if (localRun) {
            const file = modelPartials(localRun.files, localRun.structureFile?.path)[0];
            const parsed = file && !file.plotData ? readAndParseLocalPlotFile(file) : file?.plotData;
            Promise.resolve(parsed ?? null).then(show, () => show(null));
            return () => { cancelled = true; };
        }
        // { partials }, null when the model has none; a failure when the server
        // did not say which model it opened, or did not send its partials. They
        // can be refused because the run is still writing them.
        const ask = async () => {
            const { files } = usable('files')((await axios.get(`${API_BASE_URL}/api/files`, { params: { dir: directory || '.' } })).data);
            const model = await serverModelRef.current.catch((error) => {
                if (hasModelFile(files)) throw error;
                return null;
            });
            const [file] = modelPartials(files, model);
            if (!file || cancelled) return { partials: null };
            const { data } = await axios.get(`${API_BASE_URL}/api/plot/data`, { params: { path: file.path } })
                .catch((error) => { throw Object.assign(error, { file }); });
            const unusable = plotPayloadError(data);
            if (unusable) throw new Error(unusable);
            return { partials: data };
        };
        const cancel = readServer(ask, {
            pageRef,
            onAnswer: (answer) => show(answer.partials),
            onFailure: (error) => {
                setPartials(null);
                setPartialsError(error.response?.data?.error || error.message);
                setPartialsLoading(false);
            }
        });
        return () => {
            cancelled = true;
            cancel();
        };
    }, [localRun, directory, datasetKey, dataEpoch]);

    // PDFpartials.csv labels a pair in one order only, so try both.
    const findPartial = useCallback((a, b) => {
        if (!partials || !a || !b) return null;
        return (
            partials.series?.find((series) => series.label === `${a}-${b}`) ??
            partials.series?.find((series) => series.label === `${b}-${a}`) ??
            null
        );
    }, [partials]);

    const partialSeries = useMemo(() => findPartial(end1, apex), [findPartial, end1, apex]);
    // A second curve whenever the two bonds are different types: Ga–Ta–Se has
    // a Ga-Ta and a Ta-Se shell to bracket, Se–Ta–Se only ever has the one.
    // Independent of the window split — the shells differ either way.
    const partialCurve23 = useMemo(() => {
        const found = findPartial(apex, end2);
        return found && found !== partialSeries ? found : null;
    }, [findPartial, apex, end2, partialSeries]);

    // --- Plot data (memoized: a new object identity resets plot view state). --
    // No triplet fell inside the windows: the engine's curves are all zero,
    // which would read as a measured absence of every angle. The hero keeps
    // the empty axis and says so instead.
    const noAngles = Boolean(result) && result.angleCount === 0;
    // The angle distribution as a step curve (one step per bin) with a light
    // area. No random-bonds reference is drawn: in the sin-corrected view the
    // axis label says random = 1, and against a crystal's peaks (6–22× that on
    // the demo) a line at 1 only read as a stray gridline.
    const anglePlot = useMemo(() => {
        if (!result || result.angleCount === 0) return null;
        const sin = angleView === 'sin';
        const width = result.binWidth;
        return {
            title: `${result.triplet.join('-')} bond angles`,
            xLabel: `angle at ${result.triplet[1]}, θ (${DEGREES})`,
            yLabel: sin ? 'sin-corrected (random = 1)' : 'density (deg^{-1})',
            ...ANGLE_AXIS,
            series: [
                {
                    label: sin ? 'sin-corrected' : 'density',
                    x: result.binCenters,
                    y: sin ? result.sinCorrected : result.density,
                    curve: 'step',
                    binWidth: width,
                    fill: true,
                    width: 1.75,
                    color: PLOT_PALETTE[0]
                }
            ]
        };
    }, [result, angleView]);

    // Before the first result — or after one with no angles — the hero shows
    // the same axis, empty.
    const ghostPlot = useMemo(() => {
        if (result && result.angleCount > 0) return null;
        const sin = angleView === 'sin';
        return {
            title: result
                ? `${result.triplet.join('-')} bond angles (none in the windows)`
                : 'Bond-angle distribution (not computed)',
            xLabel: `angle at ${result ? result.triplet[1] : apex || 'B'}, θ (${DEGREES})`,
            yLabel: sin ? 'sin-corrected (random = 1)' : 'density (deg^{-1})',
            ...ANGLE_AXIS,
            series: []
        };
    }, [result, angleView, apex]);

    // Guides follow the inputs after a typing pause, so the plot (whose view
    // state resets on every plotData identity change) stays stable per key.
    const guideMin = useDebounced(r12Min);
    const guideMax = useDebounced(r12Max);
    const guide23Min = useDebounced(r23Min);
    const guide23Max = useDebounced(r23Max);
    const helperPlot = useMemo(() => {
        if (!partialSeries) return null;
        // The helper is about choosing the first-shell window, so show the
        // short-range part only — beyond it nothing informs a bond window.
        // With two windows on screen the crop has to clear the further one.
        const furthest = split23
            ? Math.max(typedNumber(guideMax) || 0, typedNumber(guide23Max) || 0)
            : typedNumber(guideMax) || 0;
        const limit = Math.max(6, furthest * 2);
        const crop = (series, color) => {
            const cut = series.x.findIndex((value) => value > limit);
            const end = cut === -1 ? series.x.length : cut;
            return {
                label: series.label,
                x: series.x.slice(0, end),
                y: series.y.slice(0, end),
                color
            };
        };
        // One curve per distinct bond type; same-type triplets draw it once, or
        // the series label would be duplicated. Each curve wears its bond
        // role's colour (BOND_COLORS are the first two plot colours).
        const shells = [crop(partialSeries, BOND_COLORS.ab)];
        if (partialCurve23) shells.push(crop(partialCurve23, BOND_COLORS.bc));
        const max = shells.reduce(
            (acc, shell) => shell.y.reduce((inner, value) => Math.max(inner, value), acc),
            0
        ) || 1;
        // The windows are what the split governs: off, both bonds use the A–B
        // bounds and one pair of guides covers them. Labelled by role, not by
        // pair — with the same element at both ends the pair names would match.
        // Two windows also get the two bond-role colours: where the bonds are
        // different types each window is then the colour of the shell it
        // brackets. A lone window keeps the neutral guide stroke — there is
        // nothing to tell apart. Guides stay out of the legend: the window
        // chip in the card header names them.
        const windows = split23
            ? [
                { prefix: 'A–B ', min: guideMin, max: guideMax, color: BOND_COLORS.ab },
                { prefix: 'B–C ', min: guide23Min, max: guide23Max, color: BOND_COLORS.bc }
            ]
            : [{ prefix: '', min: guideMin, max: guideMax, color: undefined }];
        const guides = windows
            .flatMap((window) => [
                { label: `${window.prefix}rmin ${window.min}`, value: typedNumber(window.min), color: window.color },
                { label: `${window.prefix}rmax ${window.max}`, value: typedNumber(window.max), color: window.color }
            ])
            .filter((guide) => Number.isFinite(guide.value))
            .map((guide) => ({
                label: guide.label,
                x: [guide.value, guide.value],
                y: [0, max],
                role: 'guide',
                legend: false,
                color: guide.color
            }));
        return {
            title: partialCurve23
                ? `${partialSeries.label} and ${partialCurve23.label} partial g(r)`
                : `${partialSeries.label} partial g(r)`,
            xLabel: `r (${ANGSTROM})`,
            yLabel: 'g(r)',
            series: [...shells, ...guides]
        };
    }, [partialSeries, partialCurve23, split23, guideMin, guideMax, guide23Min, guide23Max]);

    // Coordination summary: mean bonds per B, the modal n and its share — the
    // engine's (coordinationSummary; null values without central atoms).
    const coordinationSummary = result?.coordinationSummary?.modal != null ? result.coordinationSummary : null;

    // The shown result's window cuts through a shell (bondWindowCheck.js). Not
    // judged while the partials or the model's density are still being read:
    // without them another rule would answer first.
    const windowCutWarning = useMemo(() => (
        partialsLoading || (partials && !structure) ? null : windowWarning(result, { partials, structure })
    ), [result, partials, partialsLoading, structure]);

    // Bond tiles show physical bonds, each once (uniqueBonds). With the end
    // element equal to the central one every bond is found from both of its
    // ends, so the B-centred count (lengths.count, which the coordination
    // averages) is twice that; the tooltip says so.
    const bondsTitle = (lengths, end) => (
        end === result?.triplet[1]
            ? `Each ${end}–${end} bond counted once. Counted from the central atoms, as the `
                + `coordination is, there are ${lengths.count.toLocaleString()}: each bond is seen from both ends.`
            : `Each ${end}–${result?.triplet[1]} bond counted once, from its central ${result?.triplet[1]} atom.`
    );

    // Detected-bond overlay for the unit-cell panel: the computed windows in
    // their bond-role colours, B–C only when it is a bond of its own.
    const bondSets = useMemo(() => {
        if (!result) return null;
        const sets = [
            { elements: [result.triplet[0], result.triplet[1]], window: result.bond12, color: BOND_COLORS.ab }
        ];
        if (!result.sharedEnds) {
            sets.push({ elements: [result.triplet[1], result.triplet[2]], window: result.bond23, color: BOND_COLORS.bc });
        }
        return sets;
    }, [result]);

    // The folded cell's bonds, and the hovered angle bin's triplets among
    // them (useAngleHighlight: a run opened in the browser only).
    const network = useMemo(() => foldedCellNetwork(structure, sites, bondSets), [structure, sites, bondSets]);
    // The angle range dragged on the plot (degrees, at bin edges); a new
    // result starts without one.
    const [angleRange, setAngleRange] = useState(null);
    const [rangeResult, setRangeResult] = useState(result);
    if (rangeResult !== result) {
        setRangeResult(result);
        setAngleRange(null);
    }
    const { highlight, onHoverX } = useAngleHighlight({
        rmc6fText, result, request: resultRequest, network, sites, range: angleRange,
        createWorker: createAngleTripletsWorker
    });

    // What the cards name: the computed triplet while a result is shown (the
    // plot and the 3D bonds are that result's), else the current picks.
    const hasTriplet = Boolean(end1 && apex && end2);
    const shownTriplet = result ? result.triplet : [end1, apex, end2];
    const [tripletA, tripletB, tripletC] = shownTriplet;
    const previewShared = end1 === end2
        && (!split23 || (Number(r12Min) === Number(r23Min) && Number(r12Max) === Number(r23Max)));
    const shownShared = result ? result.sharedEnds : previewShared;
    const tripletBonds = [BOND_COLORS.ab, shownShared ? BOND_COLORS.ab : BOND_COLORS.bc];
    const heroChain = hasTriplet || result
        ? <TripletLabel elements={shownTriplet} central={1} bonds={tripletBonds} colors={elementColors} />
        : null;
    const cellChain = hasTriplet || result ? bondChain(shownTriplet, shownShared) : null;
    // The g(r) card is a live helper: it follows the current picks.
    const pairChain = hasTriplet
        ? (partialCurve23
            ? { elements: [end1, apex, end2], central: 1, bonds: [BOND_COLORS.ab, BOND_COLORS.bc] }
            : { elements: [apex, end1], central: 0, bonds: [BOND_COLORS.ab] })
        : null;

    // Bond tiles: A–B always, B–C when it is a bond of its own. Same-pair
    // tiles (A = C with two windows) are told apart by role.
    const bondTiles = [
        { role: 'A–B', end: tripletA, lengths: result?.lengths12, window: result?.bond12, color: BOND_COLORS.ab }
    ];
    if (!shownShared) {
        bondTiles.push({ role: 'B–C', end: tripletC, lengths: result?.lengths23, window: result?.bond23, color: BOND_COLORS.bc });
    }
    const samePairTiles = bondTiles.length === 2 && tripletA === tripletC;

    // Before the first result: the central-atom count and the box, for the
    // prompt's chips.
    const apexAtoms = useMemo(() => (sites?.sites ?? [])
        .filter((site) => site.element === apex)
        .reduce((acc, site) => acc + (site.count ?? 0), 0), [sites, apex]);
    const box = sites?.supercell ? sites.supercell.join('×') : null;
    const typed = (value) => (String(value).trim() === '' ? '…' : value);
    const windowText = split23
        ? `${typed(r12Min)}–${typed(r12Max)} / ${typed(r23Min)}–${typed(r23Max)} ${ANGSTROM}`
        : `${typed(r12Min)}–${typed(r12Max)} ${ANGSTROM}`;
    // The windows a result used (resolved payload values), B–C when it differs.
    const resultWindowText = result
        ? (result.sharedEnds || windowLabel(result.bond23) === windowLabel(result.bond12)
            ? windowLabel(result.bond12)
            : `${windowLabel(result.bond12).replace(` ${ANGSTROM}`, '')} / ${windowLabel(result.bond23)}`)
        : null;

    const noHelper = !partialSeries && !partialsLoading;
    // The hero's tabs. The g(r) tab is a live helper (it follows the current
    // picks); the angle tabs show the computed result.
    const heroTab = showGr ? 'gr' : angleView;
    const selectTab = (tab) => {
        if (tab === 'gr') {
            setShowGr(true);
        } else {
            setAngleView(tab);
            setShowGr(false);
        }
    };
    // Arrow keys move along the tabs (the ARIA tabs pattern).
    const onTabKey = (event) => {
        const step = { ArrowRight: 1, ArrowLeft: -1 }[event.key];
        if (!step) return;
        event.preventDefault();
        const ids = HERO_TABS.map((tab) => tab.id);
        const next = ids[(ids.indexOf(heroTab) + step + ids.length) % ids.length];
        selectTab(next);
        event.currentTarget.parentElement?.querySelector(`#geom-tab-${next}`)?.focus();
    };

    // A Copilot highlight on 'bond-windows' (the g(r) panel) or on the card
    // ('bond-angles') brings its tab forward (bondGeometryTabs.js); the focus
    // controller then finds the panel shown and scrolls to it.
    useEffect(() => {
        const card = heroRef.current;
        const panel = grPanelRef.current;
        if (!card || !panel || typeof MutationObserver === 'undefined') return undefined;
        const follow = () => {
            const wantGr = grTabForFocus({
                card: card.getAttribute(FOCUS_ATTR),
                panel: panel.getAttribute(FOCUS_ATTR)
            });
            if (wantGr !== null) setShowGr(wantGr);
        };
        follow();
        const observer = new MutationObserver(follow);
        observer.observe(card, { attributes: true, attributeFilter: [FOCUS_ATTR] });
        observer.observe(panel, { attributes: true, attributeFilter: [FOCUS_ATTR] });
        return () => observer.disconnect();
    }, []);
    const ghost = !result;
    const dimmed = ghost || noAngles || computing;
    const showPrompt = ghost && !computing && elements.length > 0 && hasTriplet && !noRun;
    const showNoAngles = noAngles && !computing;

    // The g(r) tab's window chip and its line when there is no curve.
    // Split: one chip for both windows, each led by its bond-role dash (the
    // guides' colours), so the header keeps one row.
    const windowChip = split23
        ? (
            <Chip title="A–B window (the blue guides), B–C window (the orange guides)">
                <BondDash color={BOND_COLORS.ab} lead text="A–B " />
                {typed(guideMin)}{'–'}{typed(guideMax)}{'\u2003'}
                <BondDash color={BOND_COLORS.bc} lead text="B–C " />
                {typed(guide23Min)}{'–'}{typed(guide23Max)} {ANGSTROM}
            </Chip>
        )
        : (
            <Chip title="Bond window (the dashed guides)">
                {typed(guideMin)}{'–'}{typed(guideMax)} {ANGSTROM}
            </Chip>
        );
    const noHelperLine = noRun
        ? 'Open a run folder first.'
        : partials
            ? <>No {end1}{'–'}{apex} partial in <code>PDFpartials.csv</code>.</>
            : partialsError
                ? 'The partial g(r) could not be loaded.'
                : <>No <code>PDFpartials.csv</code> in this run.</>;

    const runButtonProps = {
        run: true,
        busy: computing,
        stale,
        disabled: !canCompute,
        'aria-busy': computing || undefined
    };

    // The page's Problems section: a site table that failed, a Compute that
    // failed (the prompt card keeps its line and focuses the field it names),
    // atoms the parser skipped. A server that fails usually fails every request
    // of the page: the first of the three that did speaks for the others.
    useIssue('sites', sitesError, { source: 'Sites' });
    useIssue('structure', sitesError ? null : structureError, { source: 'Structure' });
    useIssue('partials', sitesError || structureError ? null : partialsError, { source: 'Partial g(r)' });
    useIssue('triplets', resultError, { source: 'Compute' });
    useIssue('sites-atoms-skipped', sitesError ? null : sites?.parseWarning, { severity: 'warning', source: 'Atoms skipped' });
    useIssue('result-atoms-skipped', result?.parseWarning, { severity: 'warning', source: 'Atoms skipped' });

    return (
        <Page as="div" column ref={pageRef}>
            <PageIssues />
            {/* Model information first, as on the Dashboard; the Detected SG
                card stays on the Dashboard/Atomic Density pages only. */}
            {structure && (
                <div className="geom-model">
                    <ModelSummary structure={structure} showSymmetry={false} />
                </div>
            )}
            {/* A form, so Enter in any field computes; validation stays the
                page's own (noValidate: a cleared box is a named error). */}
            <ControlsBar as="form" className="geom-controls" onSubmit={submit} noValidate aria-label="Triplet and bond windows">
                <ControlGroup label="Triplet">
                    <Control
                        label={(
                            <>
                                A
                                <InfoBadge label="About the triplet">
                                    <p>
                                        The RMCProfile <code>triplets</code> convention: the angle is
                                        measured at the <strong>central atom B</strong> between its bond
                                        to an A atom and its bond to a C atom. A and C may name the same
                                        element (each unordered pair of bonds then counts once).
                                    </p>
                                    <p>
                                        Angles are counted over the periodic configuration exactly,
                                        periodic images included.
                                    </p>
                                </InfoBadge>
                            </>
                        )}
                    >
                        <i className="ui-color-dot" style={{ background: elementColors[end1] }} aria-hidden="true" />
                        <select className="ui-select" value={end1} onChange={(event) => setEnd1(event.target.value)} disabled={!elements.length} aria-label="End element A">
                            {elements.map((element) => <option key={element} value={element}>{element}</option>)}
                        </select>
                    </Control>
                    <Control label="B (central)">
                        <i className="ui-color-dot" style={{ background: elementColors[apex] }} aria-hidden="true" />
                        <select className="ui-select ui-select--ring" value={apex} onChange={(event) => setApex(event.target.value)} disabled={!elements.length} aria-label="Central element B">
                            {elements.map((element) => <option key={element} value={element}>{element}</option>)}
                        </select>
                    </Control>
                    <Control label="C">
                        <i className="ui-color-dot" style={{ background: elementColors[end2] }} aria-hidden="true" />
                        <select className="ui-select" value={end2} onChange={(event) => setEnd2(event.target.value)} disabled={!elements.length} aria-label="End element C">
                            {elements.map((element) => <option key={element} value={element}>{element}</option>)}
                        </select>
                    </Control>
                    {end1 && end2 && end1 !== end2 && (
                        <ToolButton
                            aria-label="Swap A and C"
                            title="Swap A and C"
                            onClick={() => { setEnd1(end2); setEnd2(end1); }}
                        >
                            ⇄
                        </ToolButton>
                    )}
                </ControlGroup>

                <ControlGroup label="Bond windows">
                    <Control
                        label={(
                            <>
                                <i className="ui-role-bar" style={{ '--role': BOND_COLORS.ab }} aria-hidden="true" />
                                A{'–'}B
                                <InfoBadge label="About the bond windows">
                                    <p>
                                        Two atoms are bonded when their distance falls inside the window
                                        (inclusive). Read the window off the first-shell peak of the
                                        partial g(r) — its g(r) tab marks the current bounds
                                        with dashed guides once a partials file is in the run folder.
                                    </p>
                                    <p>
                                        The angle count grows roughly as r_max⁶, so a wide window can
                                        exceed the per-request limit.
                                    </p>
                                </InfoBadge>
                            </>
                        )}
                    >
                        <span className="ui-pair">
                            <UnitField
                                unit={ANGSTROM}
                                invalid={invalidField === 'r12Min'}
                                inputProps={{
                                    ref: fieldRefs.r12Min, type: 'number', inputMode: 'decimal', ...windowRange,
                                    value: r12Min, onChange: edit('r12Min', setR12Min), 'aria-label': 'A-B window minimum',
                                    'aria-invalid': invalidField === 'r12Min' || undefined
                                }}
                            />
                            {'–'}
                            <UnitField
                                unit={ANGSTROM}
                                invalid={invalidField === 'r12Max'}
                                inputProps={{
                                    ref: fieldRefs.r12Max, type: 'number', inputMode: 'decimal', ...windowRange,
                                    value: r12Max, onChange: edit('r12Max', setR12Max), 'aria-label': 'A-B window maximum',
                                    'aria-invalid': invalidField === 'r12Max' || undefined
                                }}
                            />
                        </span>
                    </Control>
                    <Switch
                        label={<>Distinct B{'–'}C</>}
                        checked={split23}
                        onChange={(event) => setSplit23(event.target.checked)}
                        inputProps={{ 'aria-label': 'Use a distinct B-C window' }}
                    />
                    {split23 && (
                        <Control
                            className="ui-reveal"
                            label={(
                                <>
                                    <i className="ui-role-bar" style={{ '--role': BOND_COLORS.bc }} aria-hidden="true" />
                                    B{'–'}C
                                </>
                            )}
                        >
                            <span className="ui-pair">
                                <UnitField
                                    unit={ANGSTROM}
                                    invalid={invalidField === 'r23Min'}
                                    inputProps={{
                                        ref: fieldRefs.r23Min, type: 'number', inputMode: 'decimal', ...windowRange,
                                        value: r23Min, onChange: edit('r23Min', setR23Min), 'aria-label': 'B-C window minimum',
                                        'aria-invalid': invalidField === 'r23Min' || undefined
                                    }}
                                />
                                {'–'}
                                <UnitField
                                    unit={ANGSTROM}
                                    invalid={invalidField === 'r23Max'}
                                    inputProps={{
                                        ref: fieldRefs.r23Max, type: 'number', inputMode: 'decimal', ...windowRange,
                                        value: r23Max, onChange: edit('r23Max', setR23Max), 'aria-label': 'B-C window maximum',
                                        'aria-invalid': invalidField === 'r23Max' || undefined
                                    }}
                                />
                            </span>
                        </Control>
                    )}
                </ControlGroup>

                <ControlGroup label="Histogram">
                    <Control label="Bin width">
                        <UnitField
                            unit={DEGREES}
                            invalid={invalidField === 'binWidth'}
                            inputProps={{
                                ref: fieldRefs.binWidth, type: 'number', inputMode: 'decimal', ...binRange,
                                value: binWidth, onChange: edit('binWidth', setBinWidth), 'aria-label': 'Angle bin width in degrees',
                                'aria-invalid': invalidField === 'binWidth' || undefined
                            }}
                        />
                    </Control>
                </ControlGroup>

                <div className="ui-cluster ui-cluster--end">
                    <kbd className="ui-kbd" title="Enter in any field computes">Enter</kbd>
                    <PrimaryButton type="submit" title="Or press Enter in any field" {...runButtonProps}>
                        {stale ? 'Update' : 'Compute'}
                    </PrimaryButton>
                </div>
            </ControlsBar>

            {noRun && <Hint>Open a run folder with an <code>.rmc6f</code> file.</Hint>}

            <div className="geom-layout">
                <Card roundEnds className="geom-hero" data-copilot-card="bond-angles" ref={heroRef}>
                    <CardHeader
                        wrap
                        title={showGr
                            ? (pairChain
                                ? <><TripletLabel {...pairChain} colors={elementColors} /> <span>partial g(r)</span></>
                                : 'Partial g(r)')
                            : <>{heroChain}{heroChain && ' '}<span>{heroChain ? 'bond angles' : 'Bond-angle distribution'}</span></>}
                        help={showGr ? <PartialGrHelp /> : (
                            <InfoBadge label="About the plot and the angle count">
                                <p>
                                    <b>Angle count</b> — not an angle: how many
                                    {' '}{tripletA || 'A'}–{tripletB || 'B'}–{tripletC || 'C'} angles meet at
                                    one {tripletB || 'B'} atom, on average over <em>every</em> {tripletB || 'B'} atom
                                    of the configuration (one with fewer than two bonds in the windows
                                    counts 0). One angle per pair of bonds at {tripletB || 'B'}, one bond in
                                    each window, both bounds inclusive: with A = C each unordered pair
                                    once, n(n−1)/2 for n bonds in one window (an octahedron: 15); with
                                    A ≠ C every A-bond × C-bond pair. Bonds include every periodic image
                                    of the supercell (no minimum-image cut-off), in the one
                                    {' '}<code>.rmc6f</code> configuration loaded, not averaged over
                                    configurations.
                                </p>
                                <p>
                                    <b>Density</b> — the raw distribution: probability per degree,
                                    area 1. Note that randomly oriented bonds do <em>not</em> give a
                                    flat line here. There are simply fewer ways to form an angle near
                                    0{DEGREES} or 180{DEGREES} than near 90{DEGREES}, so the geometry
                                    alone bows the curve.
                                </p>
                                <p>
                                    <b>Sin-corrected</b> — divides that geometric factor out. Random
                                    bonds now read as a flat 1, anything above it is real structure,
                                    and a peak near 180{DEGREES} is no longer flattened.
                                </p>
                                <p>
                                    Same shape as the <code>norm/sin(theta)</code> column of
                                    RMCProfile's <code>triplets</code>, on another scale: that
                                    column is this curve × sin(w/2)/w for w-degree bins
                                    (≈ π/360 ≈ 0.00873), so compare shapes, or rescale.
                                </p>
                            </InfoBadge>
                        )}
                        actions={(
                            <>
                                {!showGr && anglePlot && angleRange && (
                                    <span className="geom-range">
                                        <strong className="ui-card__readout" title="The angle range picked on the plot: its triplets are drawn in the folded cell.">
                                            {rangeText(...angleRange)}
                                        </strong>
                                        <ToolButton onClick={() => setAngleRange(null)} aria-label="Clear the angle range">
                                            Clear
                                        </ToolButton>
                                    </span>
                                )}
                                {/* About the shown result, on every tab, as the KPI rail
                                    is. Once the inputs change, the stale cue takes its
                                    place, so the header keeps its height. */}
                                {windowCutWarning && !computing && !stale && (
                                    <span className="geom-window-cut">
                                        <Chip tone="warn">{windowCutWarning.line}</Chip>
                                        <InfoBadge label="About the bond window warning" align="end">
                                            {windowCutWarning.details.map((text) => <p key={text}>{text}</p>)}
                                        </InfoBadge>
                                    </span>
                                )}
                                {!showGr && stale && (
                                    <Chip tone="warn" title="The plot is from other inputs: Update to recompute.">
                                        inputs changed
                                    </Chip>
                                )}
                                {!showGr && configChanged && !result && (
                                    <Chip tone="warn" title="A new configuration of this run was saved.">
                                        new configuration
                                    </Chip>
                                )}
                                {showGr && !noHelper && windowChip}
                                <Segmented role="tablist" aria-label="Plot">
                                    {HERO_TABS.map((tab) => (
                                        <SegmentedButton
                                            key={tab.id}
                                            type="button"
                                            role="tab"
                                            id={`geom-tab-${tab.id}`}
                                            aria-selected={heroTab === tab.id}
                                            aria-controls={tab.id === 'gr' ? 'geom-panel-gr' : 'geom-panel-angles'}
                                            tabIndex={heroTab === tab.id ? 0 : -1}
                                            active={heroTab === tab.id}
                                            onClick={() => selectTab(tab.id)}
                                            onKeyDown={onTabKey}
                                        >
                                            {tab.label}
                                        </SegmentedButton>
                                    ))}
                                </Segmented>
                            </>
                        )}
                    />
                    {/* The headline results, in place before Compute ("—"), so
                        nothing below moves when they arrive. */}
                    <KpiRail role="status" aria-live="polite" aria-label="Triplet result">
                        {/* The mean ± std angle is on the sub line (visible to
                            keyboard and touch users), not the headline: a
                            multimodal mean is not a bond angle. Compact, so it
                            fits a four-tile rail at 1280 px: "281,846 · mean
                            89.9 ± 42.8°"; the hover spells it out. The headline
                            is a COUNT — angleCount / apexCount, the mean number
                            of angles at a B atom over every B atom — never an
                            angle; its label and hover say so, and the card's ?
                            help defines it (a ? in the tile would be clipped by
                            the rail's overflow). */}
                        <Kpi
                            label="Angle count"
                            value={result ? formatNumber(result.apexCount ? result.angleCount / result.apexCount : 0, 1) : null}
                            unit={`per ${tripletB}`}
                            sub={result && (result.meanAngle != null
                                ? `${result.angleCount.toLocaleString()} · mean ${formatNumber(result.meanAngle, 1)} ± ${formatNumber(result.stdAngle, 1)}${DEGREES}`
                                : `${result.angleCount.toLocaleString()} angles`)}
                            title={result
                                ? `Mean number of angles per ${tripletB} atom (a count, not an angle): `
                                    + `${result.angleCount.toLocaleString()} angles over ${result.apexCount.toLocaleString()} ${tripletB} atoms`
                                    + (result.meanAngle != null
                                        ? `, mean ${formatNumber(result.meanAngle, 1)}${DEGREES} ± ${formatNumber(result.stdAngle, 1)}${DEGREES} (std)`
                                        : '')
                                    + `; ${formatBinWidth(result.binWidth)}${DEGREES} bins; computed in the ${runtime}.`
                                : undefined}
                        />
                        <Kpi
                            label="Coordination"
                            value={coordinationSummary ? formatNumber(coordinationSummary.mean) : null}
                            unit={`per ${tripletB}`}
                            sub={coordinationSummary
                                && `${coordinationSummary.modal}-fold ${formatNumber(100 * coordinationSummary.modalShare, 1)}% · of ${result.apexCount.toLocaleString()}`}
                        />
                        {bondTiles.map((tile) => {
                            const mean = tile.lengths?.meanLength;
                            return (
                                <Kpi
                                    key={tile.role}
                                    label={(
                                        <>
                                            <BondDash color={tile.color} lead text="" />
                                            {tripletB && tile.end
                                                ? `${tripletB}–${tile.end} bond${samePairTiles ? ` (${tile.role})` : ''}`
                                                : 'Bond'}
                                        </>
                                    )}
                                    value={result ? (mean != null ? formatNumber(mean, 3) : '—') : null}
                                    unit={mean != null ? ANGSTROM : undefined}
                                    sub={result && tile.lengths
                                        && `${tile.lengths.uniqueBonds.toLocaleString()} bonds · ${windowLabel(tile.window)}`}
                                    title={result && tile.lengths ? bondsTitle(tile.lengths, tile.end) : undefined}
                                />
                            );
                        })}
                    </KpiRail>
                    <div
                        className="geom-plot"
                        id="geom-panel-angles"
                        role="tabpanel"
                        aria-labelledby={`geom-tab-${angleView}`}
                        hidden={showGr || undefined}
                    >
                        {!showGr && (
                            <>
                                <div className={dimmed ? 'geom-plot__frame ui-dim' : 'geom-plot__frame'} inert={dimmed || undefined}>
                                    <InteractivePlot
                                        file={{ path: `geometry:angles:${datasetKey}`, name: (anglePlot ?? ghostPlot).title }}
                                        plotData={anglePlot ?? ghostPlot}
                                        variant="fit"
                                        onHoverX={anglePlot ? onHoverX : null}
                                        range={anglePlot ? angleRange : null}
                                        onRangeChange={anglePlot ? setAngleRange : null}
                                        rangeStep={result?.binWidth}
                                    />
                                </div>
                                {computing && !result && <div className="ui-shimmer" aria-hidden="true" />}
                                {computing && (
                                    <span className="ui-overlay-badge" role="status">Computing {end1}–{apex}–{end2}…</span>
                                )}
                                {showPrompt && (
                                    <div className="ui-overlay-center">
                                        <div className="ui-prompt">
                                            <div className="ui-prompt__row">
                                                {heroChain}
                                                <Chip title="Bond window">{windowText}</Chip>
                                            </div>
                                            {resultError
                                                ? <p className="ui-prompt__error" role="alert">{resultError}</p>
                                                : <p>{configChanged ? 'New configuration — Compute again.' : 'Pick a triplet, then Compute.'}</p>}
                                            <PrimaryButton type="button" onClick={compute} {...runButtonProps}>
                                                Compute
                                            </PrimaryButton>
                                            <div className="ui-prompt__row">
                                                {apexAtoms > 0 && (
                                                    <Chip
                                                        title={`The angle at ${apex} between two bonds, over all ${apexAtoms.toLocaleString()} ${apex}`
                                                            + `${box ? ` in the ${box} box` : ''}; periodic images included, exact.`}
                                                    >
                                                        {apexAtoms.toLocaleString()} {apex}
                                                    </Chip>
                                                )}
                                                {box && <Chip title="Supercell">{box}</Chip>}
                                                <Chip title={runtime === 'browser' ? 'Runs in your browser' : 'Runs on the server'}>
                                                    {runtime}
                                                </Chip>
                                            </div>
                                        </div>
                                    </div>
                                )}
                                {showNoAngles && (
                                    <div className="ui-overlay-center">
                                        <div className="ui-prompt">
                                            <div className="ui-prompt__row">
                                                {heroChain}
                                                <Chip title="The bond windows this result used">{resultWindowText}</Chip>
                                            </div>
                                            <p>No {result.triplet.join('–')} triplets in these windows.</p>
                                        </div>
                                    </div>
                                )}
                            </>
                        )}
                    </div>
                    {/* The partial g(r) window helper. Its own Copilot card id
                        ('bond-windows'): a highlight on it brings this tab
                        forward (the observer above). */}
                    <div
                        ref={grPanelRef}
                        className="geom-plot"
                        id="geom-panel-gr"
                        role="tabpanel"
                        aria-labelledby="geom-tab-gr"
                        data-copilot-card="bond-windows"
                        hidden={!showGr || undefined}
                    >
                        {showGr && (noHelper
                            ? <p className="ui-placeholder">{noHelperLine}</p>
                            : helperPlot
                                ? (
                                    <InteractivePlot
                                        file={{ path: `geometry:partial:${datasetKey}`, name: 'partial-gr' }}
                                        plotData={helperPlot}
                                        variant="fit"
                                    />
                                )
                                : <p className="ui-placeholder">Looking for a partials file…</p>)}
                    </div>
                </Card>

                {/* The Atomic Density page's folded cell — the atom cloud, not
                    fitted ellipsoids — with the detected bonds over it. */}
                <FoldedCellPanel
                    cardId="bond-cell"
                    className="geom-cell"
                    title={cellChain
                        ? <><TripletLabel {...cellChain} colors={elementColors} /> <span>bonds</span></>
                        : 'Folded unit cell'}
                    structure={structure}
                    sites={sites}
                    elementColors={elementColors}
                    loading={loadingSites}
                    bondSets={bondSets}
                    network={network}
                    highlight={highlight}
                    legendEmphasis={hasTriplet || result ? shownTriplet : null}
                    legendExtras={bondSets
                        ? bondSets.map((set) => (
                            <span key={set.color} className="ui-legend__item">
                                <BondDash color={set.color} text="" />
                                {`${tripletB}–${set.elements[1] === tripletB ? set.elements[0] : set.elements[1]} ${windowLabel(set.window)}`}
                            </span>
                        ))
                        : elements.length > 0 && (
                            <span className="ui-legend__item is-muted">Compute to draw bonds</span>
                        )}
                />
            </div>

            <AppFooter tight />
        </Page>
    );
}
