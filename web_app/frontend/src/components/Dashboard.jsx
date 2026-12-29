// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import React, { useCallback, useEffect, useMemo, useRef, useState } from 'react';
import axios from 'axios';
import API_BASE_URL from '../api';
import {
    chartedRValueFile,
    configurationSignature,
    DASHBOARD_MAX_POINTS,
    dashboardPlotFiles,
    fileSignature,
    hasModelFile,
    isDashboardPlotFile,
    isStaticMode,
    parseDashboardPlotFile,
    plotDataVersion,
    plotMetadataFromFile,
    rValueGroupKey,
    runFoldersNotice,
    WATCH_INTERVAL_MS
} from '../browserData';
import { saveSvgFiguresAsZip } from '../figureExport';
import { sharedSite } from '../cellFold';
import { dashboardFigureNames } from '../figureNames';
import { attachFtUncertainty } from '../ftUncertaintyRun';
import { useWatchdogEnabled, WatchdogBadge } from '../llm';
import { ribbonIssues, ribbonProp, ribbonSources } from '../grRibbon';
import { isSameSave, markUnread, matchesSave } from '../modelFile';
import { fetchPlotData, followPlotData, hasRetryablePlot, mayRecover } from '../plotDataCache';
import { FIRST_RETRY, isNewest, listFolder, retryFailedReads, takeCheck } from '../serverReads';
import { RibbonNote, RibbonToggle } from './GrRibbon';
import { isIncompleteStructure } from '../structureReport';
import InteractivePlot from './InteractivePlot';
import {
    Banner, Card, CardTitle, Chip, EmptyState, IconButton, Page, PageIssues, Pill,
    useIssue, useIssueSet, useReportIssue
} from '../ui';
import InfoBadge from '../ui/InfoBadge';
import SaveMenu from '../ui/SaveMenu';
import ModelSummary from './ModelSummary';
import AppFooter from './AppFooter';
import './Dashboard.css';

const CHART_SAVE_OPTIONS = [
    { id: 'png', label: 'PNG image', hint: '.png' },
    { id: 'svg', label: 'SVG vector', hint: '.svg' },
];

const STRUCTURE_LOADING = 'Loading structure…';

// What of the listing on screen could not be had: the plot files without their
// title, and whether the structure is missing.
const NOTHING_FAILED = Object.freeze({ titles: [], structure: false });

// Structure messages that only say "there is none (yet)": with no plots the
// single empty-state line covers them. Anything else is a real failure.
const isMissingStructure = (message) => message === STRUCTURE_LOADING
    || message === 'No model structure detected'
    || /^No \.rmc6f file found/.test(message);

// The metric is present but null when Rwp is undefined for the data (an observed
// column with no finite values, or one that is entirely zero). Show a dash there:
// a number in that slot reads as a fit quality, and 0.000 reads as a perfect one.
const renderRwpChip = (meta) => {
    const value = meta?.metrics?.rwp;
    if (value === undefined) return null;
    return (
        <Chip strong>
            Rwp {Number.isFinite(value) ? Number(value).toPrecision(4) : '—'}
        </Chip>
    );
};

// `cardMarks` ({ [cardId]: [{ x, label }] }): the x positions the AI Copilot
// marks on a plot card while it points at it (highlight_cards).
const NO_MARKS = {};

// A successful listing can itself be empty.
const NO_LISTING = Object.freeze([]);
const NO_TARGETS = Object.freeze([]);
const NO_SERVER_PLOTS = Object.freeze({});
const NO_CHOICES = Object.freeze({});

// A plot file's version: what its chart's data is fetched for (InteractivePlot's refreshKey).
const plotVersion = (file) => `${file.modified ?? ''}:${file.size ?? ''}`;
// What the server reads a folder's model by (find_run_configuration() in
// parsers.py): its files' names and the .rmc6f saves, not a log that grows.
const modelVersion = (files) => [
    ...files.filter((file) => file.type === 'file').map((file) => file.path).sort(), configurationSignature(files)
].join('|');

// A server listing has no history. Share the chart's read even when collapsed,
// without adding data to the files the Dashboard publishes.
const ServerWatchdog = ({ file, version, attempt }) => {
    const enabled = useWatchdogEnabled();
    const path = file?.path;
    const run = path && rValueGroupKey(path);
    const [history, setHistory] = useState(null);

    // Keep the last good read only through saves of this run while enabled.
    if (run && history && history.run !== run) setHistory(null);
    else if (history?.plotData && !enabled && history.version !== version) setHistory({ run: history.run });

    useEffect(() => {
        if (!enabled || !path) return;
        return followPlotData(path, version, { onData: (plotData) => setHistory({ run, version, plotData }) });
    }, [enabled, path, run, version, attempt]);

    // A bare file opens a run. A missed save or model re-read keeps its note record.
    const current = file && history?.plotData ? { ...file, plotData: history.plotData } : null;
    return <WatchdogBadge rValueFile={history ? current : file} />;
};

// `wantAssistantData` (the AI Copilot has been opened) gates `onRunChange`:
// only then does the page publish its run ({ files, structure, structurePath,
// hiddenPlots }) for App's Copilot run module (useCopilotRun.js), so before
// that its parses and Live Data polls do not re-render App. In Flask mode it
// also fetches each plot file's data for that run (below), as a picked
// folder's files are parsed. `dataEpoch` is App's Flask-mode configuration
// epoch: the structure follows it (below). `loadRequest` counts App's Loads:
// one of the folder already shown looks for changes, as a Live Data poll does.
// `listing` is App's of the server folder, which a Load and an opening use; the
// page asks for its own where App has none, and for its polls.
// `onServerRead(directory, files, path)` tells App which model the server read
// for a listing. No path means a refusal and null files mean a failed listing
// on Load. The card needs every atom for cell repeats or an open comparison of
// shared sites. A change reads the model again.
const Dashboard = ({
    directory, localRun, watchFiles = false, wantAssistantData = false, onRunChange, cardMarks = NO_MARKS, dataEpoch = 0,
    loadRequest = 0, listing = null, onServerRead, everyAtom = false, acceptsSave, onMismatch
}) => {
    const [readStructure, setStructure] = useState(null);
    const options = useState(false);
    const compare = options[0] && readStructure?.totalAtoms > DASHBOARD_MAX_POINTS && readStructure.basis?.some(sharedSite);
    const maxPoints = everyAtom || compare ? undefined : DASHBOARD_MAX_POINTS;
    // A picked folder's read follows it by the effect of localRun, a server folder's by the effect of dataEpoch.
    const localMaxPoints = localRun ? maxPoints : null;
    const maxPointsRef = useRef(maxPoints);
    const [files, setFiles] = useState(NO_LISTING);
    // On a folder change the previous listing can render once before it clears.
    const [listedDirectory, setListedDirectory] = useState(null);
    const [listedRunId, setListedRunId] = useState(null);
    const [metadata, setMetadata] = useState({});
    // A picked folder's model can become another run's under Live Data. The
    // one read before is then not the open model's: no page part and no
    // Copilot prop pairs it with the new run's files, while the new one is read
    // or if it cannot be. (No .rmc6f at all, as while one is being replaced,
    // keeps the last one read, under its own path.)
    const openModelPath = localRun?.structureFile?.path ?? null;
    const structure = openModelPath && readStructure && readStructure.source !== openModelPath ? null : readStructure;
    // The read of a .rmc6f entry (path, modified, size) last made to the end: { file, maxPoints }.
    const readModelRef = useRef(null);
    // The browser read of a .rmc6f under way: { worker, file, maxPoints }. It runs on while
    // the folder changes beside that file: a large model takes longer to read
    // than a running job takes to write its next log line.
    const modelReadRef = useRef(null);
    const [structureError, setStructureError] = useState(null);
    // A read during a write keeps the previous summary, marked as stale.
    // Other failures on a new save clear it but leave the model choice stale.
    const [structureStale, setStructureStale] = useState(false);
    const structureRef = useRef(null);
    const [error, setError] = useState(null);
    const [loading, setLoading] = useState(false);
    const [showRValue, setShowRValue] = useState(false);
    const [showLoadedFiles, setShowLoadedFiles] = useState(false);
    const [hiddenPlotPaths, setHiddenPlotPaths] = useState(() => new Set());
    const [dismissedErrors, setDismissedErrors] = useState(() => new Set());
    const [savingAll, setSavingAll] = useState(false);
    // A failed "Save all figures": one line under the Loaded-files header,
    // cleared by the next save (the save menu does not await the handler).
    const [saveAllError, setSaveAllError] = useState(null);
    const pageRef = useRef(null);
    // The listing on screen; null while there is none (a folder that is still
    // loading or could not be listed), so that any listing is a new one.
    const signatureRef = useRef(null);
    const manuallyToggledPathsRef = useRef(new Set());
    const currentRunIdRef = useRef(null);
    const filesRef = useRef([]);
    // Every Flask structure request is numbered and only the latest one's
    // answer is applied: a Live Data poll and a new configuration's re-read in
    // flight together, or a request for the folder or run that was open
    // before, never overwrite a newer structure.
    const structureRequestRef = useRef(0);
    // The last dataEpoch that the structure follows.
    const epochRef = useRef(dataEpoch);
    // The modelVersion() that the structure on screen was read whole for (the save
    // on screen), or null. Nothing is left to read for it unless a read failed since.
    const modelVersionRef = useRef(null);
    // The loads of a server folder are numbered in the same way: an answer that
    // arrives after a newer load began, or after another run was opened, is dropped.
    const dashboardLoadRef = useRef(0);
    const loadRef = useRef(null);
    loadRef.current = { listing, acceptsSave, onMismatch };
    // What failed and may not the next time, and when a check asks for it again.
    const failedRef = useRef(NOTHING_FAILED);
    const retryRef = useRef(FIRST_RETRY);
    // Moved by the check that finds a failed plot request worth another: every
    // reader of plot data asks again, and only the failed ones cost a request.
    const [plotAttempt, setPlotAttempt] = useState(0);
    // The Load last acted on, and the server folder shown then.
    const loadedRef = useRef({ loadRequest, directory: null });
    // Flask mode, once the Copilot is open: the data of each plot file the
    // published run carries, `{ [path]: { plotData } | { parseError } }`, and
    // the version last asked for per path. A load of a folder starts a new
    // map, so an answer for the folder before, or for a version older than
    // the one last asked for, is dropped.
    const [serverPlots, setServerPlots] = useState(NO_SERVER_PLOTS);
    const serverPlotRequestsRef = useRef(new Map());
    // An xPDF plot's σ choice where its file carries its own σ beside the
    // propagated one ({ [path]: 'file' | 'propagated' }; the file's by default).
    const [ribbonChoices, setRibbonChoices] = useState(NO_CHOICES);
    // Flask mode: the plot data each chart fetched ({ [path]: plotData }), for
    // the ribbon's caption and the Problems section (static mode's files carry it).
    const [chartData, setChartData] = useState(NO_SERVER_PLOTS);

    useEffect(() => {
        filesRef.current = files;
    }, [files]);

    useEffect(() => {
        structureRef.current = structure;
    }, [structure]);

    // If this answer moves the pages, the Dashboard already has its read for that epoch.
    const tellApp = useCallback((path) => {
        if (!isNewest(directory || '.', filesRef.current)) return undefined;
        const isNew = onServerRead?.(directory, filesRef.current, path);
        if (isNew === true) epochRef.current += 1;
        return isNew;
    }, [directory, onServerRead]);

    // The run's structure from Flask: the Model information card, the Detected
    // SG card and its CIF (from the response's average-structure basis, as the
    // browser's structureFromRmc6f gives a picked folder) and, published below,
    // the Copilot's structure, symmetry and symmetry tools. A silent (Live
    // Data) re-read that lands mid-write keeps the previous complete model
    // instead of flashing a short count; a failed re-read of the save on screen
    // (a cell repeat, a retry) keeps it too. Both are marked and asked for again.
    const loadServerStructure = useCallback(async ({ silent = false, pointsOnly = false } = {}) => {
        const request = ++structureRequestRef.current;
        const listed = filesRef.current;
        const version = modelVersion(listed);
        const isReread = silent && modelVersionRef.current === version;
        if (!isReread) modelVersionRef.current = null;
        try {
            const structureResponse = await axios.get(`${API_BASE_URL}/api/structure`, {
                params: { dir: directory || '.', maxPoints: maxPointsRef.current }
            });
            if (request !== structureRequestRef.current) return undefined;
            // A cut-off body arrives as a raw string.
            if (!structureResponse.data?.source) throw new Error('not a structure');
            const sameSource = structureRef.current?.source === structureResponse.data.source;
            const file = listed.find((entry) => entry.path === structureResponse.data.source);
            const changed = file ? !matchesSave(file.modelSave, structureResponse.data)
                : listed.some((entry) => entry.modelSave) || loadRef.current.acceptsSave?.(structureResponse.data) === false;
            if (changed || (structureRef.current && !sameSource && (pointsOnly || isReread))) return loadRef.current.onMismatch?.();
            const isKept = silent && sameSource && isIncompleteStructure(structureResponse.data);
            failedRef.current = { ...failedRef.current, structure: isKept };
            if (!isKept) setStructure(structureResponse.data);
            setStructureStale(isKept);
            setStructureError(null);
            // Which files the server read is known only if none of another version was listed meanwhile.
            if (version !== modelVersion(filesRef.current)) return undefined;
            if (!isIncompleteStructure(structureResponse.data)) modelVersionRef.current = version;
            return tellApp(structureResponse.data.source);
        } catch (structureErr) {
            if (request !== structureRequestRef.current) return undefined;
            const writing = silent && structureErr.response?.status === 409
                && listed.some((file) => file.path === structureRef.current?.source);
            if (!isReread && !writing) setStructure(null);
            const hadModel = Boolean(structureRef.current);
            setStructureStale((stale) => silent && hasModelFile(filesRef.current) && (stale || hadModel));
            failedRef.current = { ...failedRef.current, structure: mayRecover(structureErr) && hasModelFile(filesRef.current) };
            setStructureError(structureErr.response?.data?.error
                || (structureErr.response ? 'No model structure detected' : 'No usable answer from the server about the model structure'));
            return tellApp();
        }
    }, [directory, tellApp]);

    // Every plot file's title and Rwp, or null where the request failed.
    const loadTitles = useCallback(async (plotFiles, isLatest) => {
        const failed = [];
        const entries = await Promise.all(plotFiles.map(async (file) => {
            try {
                const meta = await axios.get(`${API_BASE_URL}/api/plot/metadata`, { params: { path: file.path } });
                return [file.path, meta.data];
            } catch (failure) {
                if (mayRecover(failure)) failed.push(file);
                return [file.path, null];
            }
        }));
        if (!isLatest()) return;
        failedRef.current = { ...failedRef.current, titles: failed };
        setMetadata((current) => ({ ...current, ...Object.fromEntries(entries) }));
    }, []);

    const loadServerDashboard = useCallback(async ({ silent = false, loadedFiles: knownFiles = null } = {}) => {
        dashboardLoadRef.current += 1;
        const load = dashboardLoadRef.current;
        const isLatest = () => load === dashboardLoadRef.current;
        // A (non-silent) load of a folder: a structure or plot data still in
        // flight is the folder's before, and so is everything on screen. It goes
        // now, so a folder that cannot be listed does not show another's run.
        if (!silent) {
            structureRequestRef.current += 1;
            modelVersionRef.current = null;
            serverPlotRequestsRef.current = new Map();
            signatureRef.current = null;
            failedRef.current = NOTHING_FAILED;
            setServerPlots(NO_SERVER_PLOTS);
            setFiles(NO_LISTING);
            setHiddenPlotPaths(new Set());
            setStructure(null);
            setStructureStale(false);
            setStructureError(null);
            setLoading(true);
        }
        setError(null);
        try {
            const givenFiles = knownFiles ?? loadRef.current.listing;
            const loadedFiles = givenFiles ?? await listFolder(directory || '.', isLatest);
            // Null: a Load that began since brings the listing.
            if (!isLatest() || !loadedFiles) return;

            signatureRef.current = fileSignature(loadedFiles);
            filesRef.current = loadedFiles;
            setListedDirectory(directory);
            setFiles(loadedFiles);
            setLoading(false);
            await loadTitles(loadedFiles.filter(isDashboardPlotFile), isLatest);
            // Not for a log that only grew: a save made since the listing would show here alone.
            if (!isLatest() || (modelVersionRef.current === modelVersion(loadedFiles) && !failedRef.current.structure)) return;
            const isNew = await loadServerStructure({ silent });
            // A page that is back after a failure: its Load reaches the other pages' reads too.
            if (!givenFiles && isNew === false) retryFailedReads(loadedFiles, true);
        } catch (err) {
            if (!isLatest()) return;
            setError(err.response?.data?.error || 'Could not list the run folder');
            setLoading(false);
        }
    }, [directory, loadServerStructure, loadTitles]);

    // Flask mode: App's configuration epoch moves when the run's .rmc6f changes
    // on disk (seen by a Load of the same folder or a Live Data poll) or another
    // one is the open model, and the structure is re-read in place, as the
    // analysis pages re-read theirs. So the model card, the Detected SG card and
    // the basis the Copilot's symmetry tools read are the configuration the
    // analysis pages and the Copilot's Flask analyses read. The plots follow the
    // same Loads and polls (checkFolder below).
    useEffect(() => {
        const sameEpoch = epochRef.current === dataEpoch;
        if (sameEpoch && maxPointsRef.current === maxPoints) return;
        epochRef.current = dataEpoch;
        maxPointsRef.current = maxPoints;
        if (localRun || isStaticMode()) return;
        // Read for App's listing, which this page may not have yet.
        if (!loadRef.current.listing && signatureRef.current === null) return;
        filesRef.current = loadRef.current.listing ?? filesRef.current;
        loadServerStructure({ silent: true, pointsOnly: sameEpoch });
    }, [dataEpoch, maxPoints, localRun, loadServerStructure]);

    const stopModelRead = useCallback(() => {
        modelReadRef.current?.worker.terminate();
        modelReadRef.current = null;
    }, []);
    useEffect(() => stopModelRead, [stopModelRead]);

    useEffect(() => {
        if (localRun) {
            let cancelled = false;
            // A server listing or structure still in flight belongs to the folder before.
            setListedDirectory(null);
            setListedRunId(localRun.runId);
            dashboardLoadRef.current += 1;
            structureRequestRef.current += 1;
            const loadedFiles = localRun.files || [];
            const plotFiles = loadedFiles.filter(isDashboardPlotFile);
            // Live Data sends a new localRun (same runId) when files change. Refresh the existing
            // view in place instead of tearing it down, mirroring the Flask silent poll.
            const sameRun = localRun.runId != null && localRun.runId === currentRunIdRef.current;
            currentRunIdRef.current = localRun.runId ?? null;
            const prevByPath = new Map(filesRef.current.map((file) => [file.path, file]));
            signatureRef.current = fileSignature(loadedFiles);

            if (!sameRun) {
                readModelRef.current = null;
                setFiles(loadedFiles);
                setHiddenPlotPaths(new Set());
                setMetadata(Object.fromEntries(
                    plotFiles
                        .map((file) => [file.path, plotMetadataFromFile(file)])
                ));
                setStructure(null);
                setStructureStale(false);
                setStructureError(STRUCTURE_LOADING);
                setError(null);
                setLoading(true);
            }

            const parsePlots = async () => {
                const parsedEntries = await Promise.all(plotFiles.map(async (file) => {
                    const prev = prevByPath.get(file.path);
                    // Reuse already-parsed data for files that did not change between polls.
                    if (sameRun && prev?.plotData && prev.modified === file.modified && prev.size === file.size) {
                        return [file.path, { ...file, plotData: prev.plotData }];
                    }
                    return [file.path, await parseDashboardPlotFile(file)];
                }));
                if (cancelled) return;
                const parsedByPath = Object.fromEntries(parsedEntries);
                // Each xPDF transform's error ribbon, from the run's files
                // (ftUncertaintyRun.js; Flask sends the same in /api/plot/data).
                const nextFiles = await attachFtUncertainty(
                    loadedFiles.map((file) => parsedByPath[file.path] || file),
                    localRun.allFiles || loadedFiles
                );
                if (cancelled) return;
                signatureRef.current = fileSignature(nextFiles);
                setFiles(nextFiles);
                setMetadata(Object.fromEntries(
                    nextFiles
                        .filter(isDashboardPlotFile)
                        .map((file) => [file.path, plotMetadataFromFile(file)])
                ));
                setLoading(false);
            };

            parsePlots();

            // On a live update re-parse the structure only if the open .rmc6f is not the one last
            // read (another run's, a new save, or a failed read), and keep the current summary
            // of the same model visible until the new one is ready (no flash to empty).
            const openModel = localRun.structureFile;
            const isRead = (read) => isSameSave(read?.file, openModel) && read.maxPoints === localMaxPoints;
            if (!sameRun || !isRead(modelReadRef.current)) stopModelRead();
            if (!openModel) {
                // Gone, or being replaced: the last one read stays, marked as such.
                setStructureStale(true);
                setStructureError(localRun.structureError || 'No model structure detected');
            } else if (isRead(readModelRef.current)) {
                setStructureStale(false);
                setStructureError(null);
            } else if (!modelReadRef.current) {
                if (sameRun && readModelRef.current?.file.path !== openModel.path) {
                    setStructureStale(false);
                    setStructureError(STRUCTURE_LOADING);
                }
                const worker = new Worker(new URL('../workers/localStructureWorker.js', import.meta.url), {
                    type: 'module'
                });
                const read = { worker, file: openModel, maxPoints: localMaxPoints };
                modelReadRef.current = read;
                // One answer per read, unless a newer one took its place. A model of
                // this run already on screen stays when the new read is no better,
                // marked as the previous one.
                const settle = (result, failure) => {
                    if (modelReadRef.current !== read) return;
                    stopModelRead();
                    if (failure) markUnread(openModel.sourceFile);
                    // Caught mid-write: not a short composition over a complete one.
                    const isKept = Boolean(failure || (structureRef.current && isIncompleteStructure(result)));
                    setStructureStale(isKept);
                    setStructureError(failure || null);
                    if (isKept) return;
                    readModelRef.current = read;
                    setStructure(result);
                };
                worker.onmessage = (event) => settle(event.data.result, event.data.error);
                worker.onerror = () => settle(null, 'Structure parser failed');
                worker.postMessage({ id: 1, file: openModel, maxPoints: localMaxPoints });
            }

            return () => { cancelled = true; };
        }

        stopModelRead();
        // Static mode has no Flask backend; the dashboard is driven entirely by localRun.
        if (!isStaticMode()) {
            loadServerDashboard();
            return undefined;
        }

        // No run loaded in static mode (e.g. the demo was toggled off): clear everything.
        currentRunIdRef.current = null;
        signatureRef.current = null;
        setFiles(NO_LISTING);
        setMetadata({});
        setStructure(null);
        setStructureStale(false);
        setStructureError(null);
        setError(null);
        setSaveAllError(null);
        setLoading(false);
        setHiddenPlotPaths(new Set());
        return undefined;
    }, [directory, loadServerDashboard, localRun, localMaxPoints, stopModelRead]);

    useEffect(() => {
        // Reset view state only when the folder changes, not on each Live Data refresh
        // (directory stays constant across live updates of the same run).
        setShowLoadedFiles(false);
        manuallyToggledPathsRef.current = new Set();
        setDismissedErrors(new Set());
        setRibbonChoices(NO_CHOICES);
        setChartData(NO_SERVER_PLOTS);
        // A failed "Save all figures" belongs to the previous run's figures.
        setSaveAllError(null);
    }, [directory]);

    useEffect(() => {
        // Server-side file watching is Flask-only; static mode watches via App-level handle polling.
        // A Load of the folder already shown looks once, Live Data every few seconds.
        const loaded = loadedRef.current;
        const isServerFolder = !localRun && !isStaticMode();
        loadedRef.current = { loadRequest, directory: isServerFolder ? directory : null };
        if (!isServerFolder) return undefined;

        let cancelled = false;
        let inFlight = false;
        const checkFolder = async (isLoad = false) => {
            if (inFlight) return;
            inFlight = true;
            try {
                const loadedFiles = (isLoad ? loadRef.current.listing : null) ?? await listFolder(directory || '.', () => !cancelled);
                if (cancelled || !loadedFiles) return;
                // Else App hears of it with the structure answer.
                if (modelVersionRef.current === modelVersion(loadedFiles)) onServerRead?.(directory, loadedFiles, structureRef.current?.source);
                // What failed is asked for again though no file changed, and only that:
                // the analysis pages' requests, then this page's own.
                retryFailedReads(loadedFiles, isLoad);
                const plotFailed = hasRetryablePlot(loadedFiles);
                const { titles, structure: structureFailed } = failedRef.current;
                const hasFailed = plotFailed || structureFailed || titles.length > 0;
                const { isDue, pace } = hasFailed ? takeCheck(retryRef.current) : { isDue: false, pace: FIRST_RETRY };
                retryRef.current = pace;
                if (isDue && plotFailed) setPlotAttempt((count) => count + 1);
                if (fileSignature(loadedFiles) !== signatureRef.current) {
                    await loadServerDashboard({ silent: true, loadedFiles });
                    return;
                }
                setError(null);
                if (!isDue) return;
                const load = dashboardLoadRef.current;
                if (titles.length) await loadTitles(titles, () => load === dashboardLoadRef.current);
                if (structureFailed && load === dashboardLoadRef.current) await loadServerStructure({ silent: true });
            } catch (err) {
                if (cancelled) return;
                if (isLoad && onServerRead?.(directory, null)) filesRef.current = NO_LISTING;
                setError(err.response?.data?.error || 'Failed to monitor dashboard files');
                setLoading(false);
            } finally {
                inFlight = false;
            }
        };

        if (loaded.loadRequest !== loadRequest) {
            retryRef.current = FIRST_RETRY;
            if (loaded.directory === directory) checkFolder(true);
        }
        const interval = watchFiles ? window.setInterval(() => checkFolder(), WATCH_INTERVAL_MS) : null;
        return () => {
            cancelled = true;
            window.clearInterval(interval);
        };
    }, [directory, loadRequest, loadServerDashboard, loadServerStructure, loadTitles, localRun, onServerRead, watchFiles]);

    // Every plot file in the Dashboard's order, hidden ones included (browserData:
    // the Copilot's run module reads the same list).
    const allPlotFiles = useMemo(() => dashboardPlotFiles(files), [files]);
    const figureNames = useMemo(() => dashboardFigureNames(allPlotFiles, metadata), [allPlotFiles, metadata]);

    const plotFiles = useMemo(() => {
        return allPlotFiles.filter((file) => !hiddenPlotPaths.has(file.path));
    }, [allPlotFiles, hiddenPlotPaths]);

    // The run the Model card describes picks which log group is charted.
    const structurePath = openModelPath ?? structure?.source;
    const rValueFile = useMemo(
        () => chartedRValueFile(allPlotFiles, hiddenPlotPaths, structurePath),
        [allPlotFiles, hiddenPlotPaths, structurePath]
    );
    const gridFiles = useMemo(
        () => plotFiles.filter((file) => file.plotKind !== 'r_value'),
        [plotFiles]
    );

    // Flask mode: the χ² chart's data is the server's concatenation of every
    // log of the charted run (related_r_value_logs, hidden logs included), so
    // its version is all of theirs: a later log a running job appends to
    // changes it, not only the first log's time and size.
    const serverHistory = useMemo(() => {
        if (!rValueFile || localRun || isStaticMode()) return null;
        const run = rValueGroupKey(rValueFile.path);
        const logs = allPlotFiles.filter((file) => file.plotKind === 'r_value' && rValueGroupKey(file.path) === run);
        return { version: fileSignature(logs), names: logs.map((file) => file.name) };
    }, [rValueFile, allPlotFiles, localRun]);
    const rValueVersion = serverHistory?.version ?? null;

    // Flask mode, once the Copilot is open: what the published run fetches,
    // so the run module gets the plot data a picked folder's parsed files
    // carry. Every Dashboard plot file, hidden ones included (a picked folder
    // parses them all), at its own version; and the charted χ² log, whose
    // data is its run's whole history, at the run's version. Not the other
    // logs: each would bring the same whole history, which the run module
    // would concatenate again.
    const serverPlotTargets = useMemo(() => {
        if (!wantAssistantData || localRun || isStaticMode()) return NO_TARGETS;
        const targets = allPlotFiles
            .filter((file) => file.plotKind !== 'r_value')
            .map((file) => ({ file, version: plotDataVersion(file, files) }));
        if (rValueFile) targets.push({ file: rValueFile, version: rValueVersion });
        return targets;
    }, [wantAssistantData, localRun, allPlotFiles, files, rValueFile, rValueVersion]);

    // Flask mode: each xPDF chart's data (its own request, plotDataCache), for
    // its error ribbon, caption and Problems row. A chart that cannot load
    // lists that failure itself (InteractivePlot's plot-load issue).
    const xpdfTargets = useMemo(() => {
        if (localRun || isStaticMode()) return NO_TARGETS;
        return allPlotFiles
            .filter((file) => file.plotKind === 'xpdf')
            .map((file) => ({ file, version: plotDataVersion(file, files) }));
    }, [localRun, allPlotFiles, files]);

    // The ribbon follows the shared read as its chart does, also a later one
    // by another reader. InteractivePlot lists a failure under the file's name;
    // an answer that is no plot takes the chart away, and its ribbon with it.
    useEffect(() => {
        const stops = xpdfTargets.map(({ file, version }) => followPlotData(file.path, version, {
            onData: (plotData) => setChartData((current) => (
                current[file.path] === plotData ? current : { ...current, [file.path]: plotData }
            )),
            onFailure: (failure) => {
                if (failure.invalidPayload) setChartData((current) => ({ ...current, [file.path]: null }));
            },
        }));
        return () => stops.forEach((stop) => stop());
    }, [xpdfTargets, plotAttempt]);

    // The file an xPDF card's ribbon reads: with its data (a browser-loaded
    // run's own; in Flask mode the chart's latest answer), else null.
    const ribbonFile = useCallback((file) => {
        if (file.plotKind !== 'xpdf') return null;
        if (file.plotData) return file;
        const plotData = chartData[file.path];
        return plotData ? { ...file, plotData } : null;
    }, [chartData]);

    // Each target shares the charts' request for its version. A Live Data
    // poll asks again for changed files and failures due for a retry.
    // The answers of one round land together, as a picked folder's parses do.
    useEffect(() => {
        const requested = serverPlotRequestsRef.current;
        const asked = serverPlotTargets.filter(({ file, version }) => requested.get(file.path) !== version);
        if (!asked.length) return;
        asked.forEach(({ file, version }) => requested.set(file.path, version));
        Promise.all(asked.map(({ file, version }) => fetchPlotData(file.path, version).then(
            (plotData) => ({ path: file.path, version, entry: { plotData } }),
            (failure) => ({ path: file.path, version, entry: { parseError: failure.message || 'Could not load the plot data' } })
        ))).then((answers) => {
            const current = answers.filter(({ path, version }) => (
                requested === serverPlotRequestsRef.current && requested.get(path) === version
            ));
            if (!current.length) return;
            current.forEach(({ path, entry }) => { if (entry.parseError) requested.delete(path); });
            setServerPlots((plots) => ({
                ...plots,
                ...Object.fromEntries(current.map(({ path, entry }) => [path, entry]))
            }));
        });
    }, [serverPlotTargets, plotAttempt]);

    // A chart or badge can recover a failed plot between the Copilot's rounds.
    const failedPlots = useMemo(
        () => serverPlotTargets.filter(({ file }) => serverPlots[file.path]?.parseError),
        [serverPlotTargets, serverPlots]
    );
    useEffect(() => {
        const stops = failedPlots.map(({ file: { path }, version }) => followPlotData(path, version, {
            listenOnly: true,
            onData(plotData) {
                // A request in the current batch still lands with that batch.
                if (serverPlotRequestsRef.current.has(path)) return;
                serverPlotRequestsRef.current.set(path, version);
                setServerPlots((plots) => ({ ...plots, [path]: { plotData } }));
            }
        }));
        return () => stops.forEach((stop) => stop());
    }, [failedPlots]);

    // The files as the Copilot's run gets them: a target carries its latest
    // answer (the one before stays until a newer version's lands, as a picked
    // folder keeps a file's parse until its re-parse is done).
    const copilotFiles = useMemo(() => {
        if (!serverPlotTargets.length) return files;
        const targets = new Set(serverPlotTargets.map(({ file }) => file.path));
        return files.map((file) => {
            const entry = targets.has(file.path) ? serverPlots[file.path] : null;
            return entry ? { ...file, ...entry } : file;
        });
    }, [files, serverPlots, serverPlotTargets]);

    // Every problem on this page is listed in its Problems section: the run
    // folder, a structure that failed to load, and each plot file or χ² log
    // that failed to parse (their cards keep their own line too).
    useIssue('run-folder', error, { source: 'Run folder' });
    useIssue('structure', structureError && !isMissingStructure(structureError) ? structureError : null, { source: 'Structure' });
    // A picked folder with several run folders: one model, every folder's charts.
    // (A server folder is listed without its subfolders.)
    const foldersNotice = useMemo(() => runFoldersNotice(localRun), [localRun]);
    useIssue('run-folders', foldersNotice?.message, { severity: 'warning', source: foldersNotice?.source });
    const fileIssues = useMemo(() => {
        const items = allPlotFiles
            .filter((file) => file.parseError && file.plotKind !== 'r_value')
            .map((file) => ({ key: file.path, message: file.parseError, source: file.name }));
        if (rValueFile?.parseErrors?.length) {
            rValueFile.parseErrors.forEach(({ name, message }) => items.push({ key: `log:${name}`, message, source: name }));
        } else if (rValueFile?.parseError) {
            items.push({ key: `log:${rValueFile.path}`, message: rValueFile.parseError, source: rValueFile.name });
        }
        return items;
    }, [allPlotFiles, rValueFile]);
    useIssueSet('files', fileIssues);
    // Flask mode: a file whose data the Copilot's run could not get, hidden
    // or collapsed charts included (a chart on screen lists the same failure
    // under the same file name, and the section shows it once).
    const serverPlotIssues = useMemo(() => serverPlotTargets
        .filter(({ file }) => serverPlots[file.path]?.parseError)
        .map(({ file }) => ({ key: file.path, message: serverPlots[file.path].parseError, source: file.name })),
    [serverPlotTargets, serverPlots]);
    useIssueSet('plot-data', serverPlotIssues);
    // An xPDF plot whose error ribbon failed (a reproduction test, a check or
    // a read): the caption says why, and so does the Problems section. A ribbon
    // that is merely not possible (no σ, a missing file) is the caption's alone.
    const ribbonProblemRows = useMemo(
        () => ribbonIssues(allPlotFiles.map(ribbonFile).filter(Boolean)),
        [allPlotFiles, ribbonFile]
    );
    useIssueSet('ribbon', ribbonProblemRows);
    const reportIssue = useReportIssue();

    // Publish the run as this page holds it for App's Copilot run module
    // (useCopilotRun.js), which turns it into what the AI Copilot is handed:
    // the symmetry at the shared tolerance with its ladder, the χ² history,
    // the parsed .dat. Only once the Copilot has been opened, so Dashboard- or
    // KDE-only use does no extra work; the WatchdogBadge below stays on the
    // dashboard. The hidden list keeps its identity while the hidden set does.
    // In Flask mode the files carry the plot data fetched above, and no partial
    // g(r) while the folder has a model the server has not named.
    const hiddenPlots = useMemo(() => [...hiddenPlotPaths], [hiddenPlotPaths]);
    const modelUnknown = !localRun && !structure && hasModelFile(files);
    const publishedRun = useMemo(() => (wantAssistantData ? {
        files: modelUnknown ? copilotFiles.filter((file) => file.plotKind !== 'pdf_partials') : copilotFiles,
        structure,
        structurePath: structurePath ?? null,
        hiddenPlots,
    } : null), [wantAssistantData, modelUnknown, copilotFiles, structure, structurePath, hiddenPlots]);

    useEffect(() => {
        onRunChange?.(publishedRun);
    }, [publishedRun, onRunChange]);

    const handleTogglePlotVisibility = (path) => {
        manuallyToggledPathsRef.current.add(path);
        setHiddenPlotPaths((current) => {
            const next = new Set(current);
            if (next.has(path)) {
                next.delete(path);
            } else {
                next.add(path);
            }
            return next;
        });
    };

    // Rasterize every chart currently rendered in the dashboard to its own PNG.
    // We read the live SVG nodes (rather than holding refs to each plot) so the
    // R-value strip is included only when expanded, matching what the user sees.
    const handleSaveAllFigures = async (format) => {
        const root = pageRef.current;
        if (!root || savingAll) return;
        setSavingAll(true);
        setSaveAllError(null);
        try {
            const figures = [];
            let index = 0;
            root.querySelectorAll('[data-figure-card]').forEach((card) => {
                const svg = card.querySelector('.interactive-plot svg');
                if (!svg) return;
                index += 1;
                const title = card.querySelector('.ui-card__title')?.textContent?.trim();
                figures.push({ svgElement: svg, name: title || `figure-${index}` });
            });
            // Nothing drawn yet is not a successful save.
            if (!figures.length) throw new Error('No chart has been drawn yet');
            await saveSvgFiguresAsZip(figures, format, `figures-${format}.zip`);
        } catch (failure) {
            const message = failure?.message || 'Could not save the figures';
            // In a page, SaveMenu lists it in the Problems section.
            if (reportIssue) throw new Error(message);
            setSaveAllError(message);
        } finally {
            setSavingAll(false);
        }
    };

    const dismissError = (key) => {
        setDismissedErrors((current) => {
            const next = new Set(current);
            next.add(key);
            return next;
        });
    };

    // One line; `details` (optional) goes behind an "Error details" ? help.
    const renderDashboardError = (key, message, details = null) => {
        if (!message || dismissedErrors.has(key)) return null;
        return (
            <Banner tone="danger" flush role="alert" onDismiss={() => dismissError(key)}>
                {message}
                {details && (
                    <>
                        {' '}
                        <InfoBadge label="Error details" align="end">{details}</InfoBadge>
                    </>
                )}
            </Banner>
        );
    };

    const renderPlotBody = (file, variant, marks = null, refreshKey = plotVersion(file), ribbon = null, run = null) => {
        if (file.sourceFile && !file.plotData && !file.parseError) {
            return <div className="ui-loading ui-loading--sm">Parsing plot file…</div>;
        }
        if (file.sourceFile && file.parseError) {
            return null;
        }
        return (
            <InteractivePlot
                file={file}
                figureName={figureNames.get(file.path)}
                plotData={file.plotData}
                refreshKey={refreshKey}
                attempt={plotAttempt}
                variant={variant}
                marks={marks}
                ribbon={ribbon}
                run={run}
            />
        );
    };

    const renderPlotCard = (file) => {
        const meta = metadata[file.path];
        const title = meta?.title || file.name;
        // An xPDF plot's error ribbon: the file's σ, else the propagated one
        // (GrRibbon.jsx), with the toggle when both exist and its caption.
        const ribbon = file.plotKind === 'xpdf' ? ribbonSources(ribbonFile(file)) : null;
        const choice = ribbonChoices[file.path] || null;
        const chooseRibbon = (value) => setRibbonChoices((current) => ({ ...current, [file.path]: value }));
        return (
            <Card as="article" clip lift data-figure-card="" data-copilot-card={`plot:${file.name}`} key={file.path}>
                <div className="ui-card__header-flush">
                    <div className="ui-card__heading">
                        <CardTitle>{title}</CardTitle>
                        {title !== file.name && (
                            <span className="ui-card__source" title={file.path}>{file.name}</span>
                        )}
                    </div>
                    {ribbon?.fileSigma && ribbon?.propagated ? (
                        <div className="ui-card__header-actions">
                            <RibbonToggle sources={ribbon} choice={choice} onChoose={chooseRibbon} />
                            {renderRwpChip(meta)}
                        </div>
                    ) : renderRwpChip(meta)}
                </div>
                {renderPlotBody(
                    file, undefined, cardMarks[`plot:${file.name}`] || null, plotDataVersion(file, files), ribbonProp(ribbon, choice)
                )}
                {ribbon && <RibbonNote sources={ribbon} choice={choice} />}
                {renderDashboardError(`plot:${file.path}:${file.parseError}`, file.parseError)}
            </Card>
        );
    };

    const renderRValuePanel = () => {
        if (!rValueFile) return null;
        const meta = metadata[rValueFile.path];
        const title = meta?.title || rValueFile.name;
        const sourceNames = serverHistory?.names ?? (rValueFile.sourceNames?.length ? rValueFile.sourceNames : [rValueFile.name]);
        const sourceLabel = sourceNames.join(', ');
        const otherRuns = rValueFile.otherRuns || [];
        // Only a choice between visible runs needs the model. A failed first
        // read falls back to the chart, but a failed re-read waits.
        const waitingForRun = otherRuns.length > 0 && modelUnknown && (structureStale || !structureError);
        // Several failed logs: one counted line, the per-log list behind "?".
        const failedLogs = rValueFile.parseErrors || [];
        const errorLine = failedLogs.length > 1
            ? `${failedLogs.length} chi² logs could not be parsed`
            : rValueFile.parseError;
        const errorDetails = failedLogs.length > 1
            ? failedLogs.map(({ name, message }) => <p key={name}>{name}: {message}</p>)
            : null;
        const showErrorDetails = Boolean(errorDetails && errorLine
            && !dismissedErrors.has(`r-value:${rValueFile.parseError}`));
        return (
            <Card
                as="article"
                // A clipped card would hide the error-details popover; round
                // the ends instead while it is on screen.
                clip={!showErrorDetails}
                roundEnds={showErrorDetails}
                lift
                data-figure-card=""
                data-copilot-card="chi2-history"
                className={`r-value-card${showRValue ? '' : ' is-collapsed'}`}
            >
                <div className="ui-card__header-flush ui-card__header-flush--padded">
                    <div className="ui-card__heading">
                        <CardTitle>{title}</CardTitle>
                        {sourceLabel !== title && (
                            // One unit per log name, so a long list wraps between
                            // names (not at the hyphen inside one).
                            <span className="ui-card__source" title={sourceLabel}>
                                {sourceNames.map((name, index) => (
                                    <React.Fragment key={index}>
                                        {index > 0 && ', '}
                                        <span className="ui-card__source-item">{name}</span>
                                    </React.Fragment>
                                ))}
                            </span>
                        )}
                        {otherRuns.length > 0 && (
                            <Chip title={`Other runs in this folder, not charted: ${otherRuns.join(', ')}`}>
                                +{otherRuns.length} {otherRuns.length === 1 ? 'run' : 'runs'}
                            </Chip>
                        )}
                    </div>
                    <div className="ui-card__header-actions">
                        {rValueVersion == null
                            ? <WatchdogBadge rValueFile={listedRunId === localRun?.runId ? rValueFile : null} />
                            : listedDirectory === directory && (
                                <ServerWatchdog file={waitingForRun ? null : rValueFile} version={rValueVersion} attempt={plotAttempt} />
                            )}
                        {renderRwpChip(meta)}
                        <Pill
                            onClick={() => setShowRValue((value) => !value)}
                            aria-expanded={showRValue}
                        >
                            {showRValue ? 'Hide' : 'Show'}
                        </Pill>
                    </div>
                </div>
                {showRValue && renderPlotBody(
                    rValueFile, 'wide', cardMarks['chi2-history'] || null, rValueVersion ?? plotVersion(rValueFile),
                    null, rValueGroupKey(rValueFile.path)
                )}
                {renderDashboardError(`r-value:${rValueFile.parseError}`, errorLine, errorDetails)}
            </Card>
        );
    };

    const renderLoadedFilesPanel = () => {
        if (allPlotFiles.length === 0) {
            // "Not found" / loading are covered by the empty-state line; a real
            // structure failure is listed in the Problems section.
            return null;
        }

        return (
            <Card as="article" lift data-figure-card="" className={`loaded-files-card${showLoadedFiles ? '' : ' is-collapsed'}`}>
                <div className="ui-card__header-flush ui-card__header-flush--padded">
                    <div>
                        <CardTitle>
                            Loaded {allPlotFiles.length} plot {allPlotFiles.length === 1 ? 'file' : 'files'}
                        </CardTitle>
                        {structureError && <p className="ui-card__subtitle">{structureError}</p>}
                    </div>
                    <div className="ui-card__header-actions">
                        {hasFigures && (
                            <SaveMenu
                                onSave={handleSaveAllFigures}
                                options={CHART_SAVE_OPTIONS}
                                label="Save all figures"
                                name="All figures"
                                align="right"
                                busy={savingAll}
                                className="ui-save--accent"
                            />
                        )}
                        <Pill
                            onClick={() => setShowLoadedFiles((value) => !value)}
                            aria-expanded={showLoadedFiles}
                        >
                            {showLoadedFiles ? 'Hide' : 'Show'}
                        </Pill>
                    </div>
                </div>
                {saveAllError && (
                    <Banner tone="danger" sm role="alert" className="save-all-error" onDismiss={() => setSaveAllError(null)}>
                        {saveAllError}
                    </Banner>
                )}
                {showLoadedFiles && (
                    <ul className="ui-card__section loaded-files-list">
                        {allPlotFiles.map((file) => {
                            const isHidden = hiddenPlotPaths.has(file.path);
                            const kindClass = `kind-${file.plotKind}`;
                            return (
                                <li key={file.path}>
                                    <span className={`ui-file-chip ${kindClass}${isHidden ? ' is-hidden' : ''}`}>
                                        <span className="ui-file-chip__kind">{file.plotKind}</span>
                                        <span className="ui-file-chip__name">{file.name}</span>
                                        <IconButton
                                            variant="remove"
                                            onClick={() => handleTogglePlotVisibility(file.path)}
                                            aria-label={isHidden ? `Show ${file.name} chart` : `Hide ${file.name} chart`}
                                            aria-pressed={isHidden}
                                            title={isHidden ? 'Show chart' : 'Hide chart'}
                                        >
                                            &times;
                                        </IconButton>
                                    </span>
                                </li>
                            );
                        })}
                    </ul>
                )}
            </Card>
        );
    };

    const hasFigures = gridFiles.length > 0 || (rValueFile && showRValue);
    const emptyMessage = localRun || files.length ? 'No plot files in this folder.'
        : files === NO_LISTING ? 'Open a run folder.' : 'No supported RMCProfile files found in this folder.';

    return (
        <Page wide ref={pageRef}>
            <PageIssues />

            <ModelSummary structure={structure} stale={structureStale} options={options} />

            {renderLoadedFilesPanel()}

            {renderRValuePanel()}

            <div className="plot-grid">
                {gridFiles.map((file) => renderPlotCard(file))}
            </div>

            {loading && allPlotFiles.length === 0 && <EmptyState>Loading…</EmptyState>}

            {!loading && allPlotFiles.length === 0 && (
                <EmptyState>{emptyMessage}</EmptyState>
            )}

            <AppFooter />
        </Page>
    );
};

export default Dashboard;
