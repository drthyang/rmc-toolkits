// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import React, { lazy, Suspense, useCallback, useEffect, useEffectEvent, useMemo, useRef, useState } from 'react';
import axios from 'axios';
import Dashboard from './components/Dashboard';
import StructurePage from './components/StructurePage';
import PcaKdePage from './components/PcaKdePage';
import OrientationPage from './components/OrientationPage';
import BondGeometryPage from './components/BondGeometryPage';
import AutoStogPage from './components/AutoStogPage';
import FirstScreen from './components/FirstScreen';
import { CopilotChat } from './llm';
import { copilotSkills } from './copilotSkills';
import { DEFAULT_VIEW } from './copilotRun';
import useCopilotRun from './useCopilotRun';
import useRunVolumes from './useRunVolumes';
import { buildCopilotCards, COPILOT_PAGES } from './copilotCards';
import { copilotHostTools } from './copilotHostTools';
import { createChangeHistory } from './bondGeometryControl';
import API_BASE_URL from './api';
import {
  buildLocalRun,
  buildLocalRunFromHandle,
  configurationSignature,
  fileSignature,
  hasModelFile,
  isStaticMode,
  loadDemoRun,
  supportsFileSystemAccess,
  WATCH_INTERVAL_MS,
} from './browserData';
import { saveCheck, serverConfiguration, withReadModel } from './modelFile';
import { beginListing, listFolder, retryFailedReads } from './serverReads';
import { SymTolContext, useRunTolerance } from './symTolContext';
import { isFolded, NO_FOLD } from './cellFold';
import {
  Hint, Pill, IconButton, IssueScope, IssueStoreProvider, IssueWatcher, PageIssues, Segmented, SegmentedButton
} from './ui';
import { RetryBoundary } from './ui/Issues';
import InfoBadge from './ui/InfoBadge';
import './App.css';

const REPO_URL = 'https://github.com/drthyang/rmc-toolkits';
const STATUS_TIMEOUT_MS = 15000;
// Live Data on a picked folder stops when this many reads of it fail in a row:
// one can fail because a file was being replaced just then.
const MAX_FAILED_READS = 3;
// A server folder that takes longer than this to list says that it opens.
const SLOW_OPEN_MS = 300;
const OPENING_FOLDER = 'Opening the folder…';
// Auto StoG is still under development; flip to true to expose the tab again.
const SHOW_AUTO_STOG = false;

// Most runs have no 3D volume, so this page is fetched when it is first opened.
const VolumeFitPage = lazy(() => import('./components/VolumeFitPage').catch(() => ({
  default: () => <Hint>This page could not be loaded. Reload the app and try again.</Hint>
})));

// Pages whose one-off failures do not depend on the open run (Auto StoG works
// on its own uploads): opening another run keeps them listed.
const RUN_INDEPENDENT_PAGES = ['autostog'];

// The tab row scrolls sideways on a phone, and a browser leaves a tab that is
// half in view where it is: bring one that takes keyboard focus wholly in.
const showFocusedTab = ({ target }) => {
  if (target.matches(':focus-visible')) target.scrollIntoView?.({ block: 'nearest', inline: 'nearest' });
};

// Replacing the owner invalidates every callback from the failed page.
function usePublication(runKey) {
  const [{ owner, value }, set] = useState(() => ({ owner: { runKey }, value: null }));
  const clear = () => set({ owner: { runKey }, value: null });
  if (owner.runKey !== runKey) clear();
  const publish = useCallback((next) => set((last) => (
    last.owner === owner && last.value !== next ? { owner, value: next } : last
  )), [owner]);
  return [value, publish, clear];
}

function App() {
  const [activePage, setActivePage] = useState('dashboard');
  const [visitedPages, setVisitedPages] = useState({ autostog: false, dashboard: true, structure: false, ellipsoids: false, orientation: false, geometry: false });
  // The run as the Dashboard holds it ({ files, structure, structurePath,
  // hiddenPlots }), published for the AI Copilot's run module once it is open.
  const [dashboardRun, setDashboardRun, clearDashboard] = usePublication();
  // Whether the AI Copilot chatbox has been opened yet: until then the
  // Dashboard does not publish its run and the run module does none of the
  // work that only feeds the Copilot (symmetry ladder, .dat parse).
  const [copilotOpened, setCopilotOpened] = useState(false);
  // Marks the AI Copilot puts inside a plot card while it points at it
  // ({ [cardId]: [{ x, label }] }, from highlight_cards), drawn by the Dashboard.
  const [copilotMarks, setCopilotMarks] = useState({});
  // Where the Copilot sits (docked beside the pages, or a sheet under them):
  // a sheet takes height from the pages, published as --copilot-sheet-h.
  const [copilotLayout, setCopilotLayout] = useState(null);
  const [currentDirectory, setCurrentDirectory] = useState('data');
  const [draftDirectory, setDraftDirectory] = useState('data');
  // Flask mode starts in "data", which a fresh clone does not have. Until the
  // user asks for a folder (folderChosen), a missing one is no error: the
  // first screen shows. 'checking' | 'missing' | 'present'; once present it
  // was open, so a later loss is the Dashboard's to report.
  const [folderChosen, setFolderChosen] = useState(false);
  const [startFolder, setStartFolder] = useState('checking');
  // The line under the header is a message ({ kind, text, link }, until it is
  // closed, times out or the next action begins), else what goes on: one entry
  // ({ key: 'picker' | 'opening' | 'demo', text }) for each server-folder pick,
  // folder opening and Demo not finished yet, in the order they began; the
  // newest with a text shows, and each action ends only its own.
  const [browseStatus, setBrowseStatus] = useState(null);
  const [progress, setProgress] = useState([]);
  const [localRun, setLocalRun] = useState(null);
  const [localLoading, setLocalLoading] = useState(false);
  // Whether the bundled demo run is the one currently loaded (drives the header toggle).
  const [demoActive, setDemoActive] = useState(false);
  // The line about its files that could not be loaded (loadDemoRun), or null.
  const [demoNotice, setDemoNotice] = useState(null);
  const [watchFiles, setWatchFiles] = useState(false);
  // Flask-mode configuration epoch: bumped when the open folder's configuration
  // changes, a new .rmc6f save or another open model (see the effect below); the analysis pages take it as `dataEpoch` and
  // re-read their data in place when it changes, and the Dashboard its structure.
  const [configEpoch, setConfigEpoch] = useState(0);
  // Bumped by every Load / Select Folder, even of the folder already shown:
  // React skips an unchanged currentDirectory, so this is what makes loading
  // the same folder again re-check its .rmc6f (with Live Data off, the only
  // way short of a browser reload).
  const [loadRequest, setLoadRequest] = useState(0);
  const directoryInputRef = useRef(null);
  const dirHandleRef = useRef(null);
  const lastSignatureRef = useRef('');
  // The configuration the pages were last told of (serverConfiguration), and
  // the Dashboard's word on which model the server read for which listing.
  const configurationRef = useRef({ directory: null });
  const serverReadRef = useRef(null);
  // Counts the server folders and Demos opened: an answer from before the last
  // one (a folder's listing, a Demo still loading) is dropped.
  const opensRef = useRef(0);
  const runIdRef = useRef(0);
  const shellRef = useRef(null);
  const headerRef = useRef(null);
  const staticMode = isStaticMode();
  const fsAccess = staticMode && supportsFileSystemAccess();
  // No run is open: in the static build the first screen stands in for the
  // Dashboard (the other pages have their own hint); in Flask mode, for every
  // page, since each would ask the server for the missing folder.
  const noServerFolder = !staticMode && !localRun && !folderChosen && startFolder !== 'present';
  const firstScreen = noServerFolder || (staticMode && !localRun);
  // The run's 3D volumes, by name only: nothing of them is read before their
  // page is opened. Without any, the page has no tab.
  const { key: volumesKey, settled: volumesKnown, volumes: runVolumes } = useRunVolumes({
    directory: currentDirectory, localRun, loadRequest, enabled: !firstScreen
  });
  if (activePage === 'volume' && volumesKnown && !runVolumes) setActivePage('dashboard');
  // The open run's identity: another run clears its one-off problems, starts
  // the AI Copilot on a new conversation and resets the Detected SG pick.
  const runKey = `${currentDirectory}|${localRun?.runId ?? ''}`;
  const [pcaSites, setPcaSites, clearSites] = usePublication(runKey);
  // Each "Show in" request applies once, only in the run that made it.
  const [pageRequest, setPageRequest] = usePublication(runKey);
  const pageRequestIdRef = useRef(0);
  const clearPageRequest = (page) => {
    if (pageRequest?.page === page) setPageRequest(null);
  };
  // The configuration the open run shows, for the AI Copilot: a Live Data
  // save (or a Load of the same folder) that brings a new .rmc6f changes it,
  // not the run. In Flask mode it is configEpoch, bumped on exactly that; for
  // a browser-loaded run, its open model and its .rmc6f files' signature
  // (static-mode Live Data replaces localRun, keeping its runId, when the
  // picked folder changes).
  // The Copilot keeps the conversation on screen but marks its earlier
  // answers as about the previous configuration, and stops sending them to
  // the model as memory.
  const localConfiguration = useMemo(
    () => (localRun ? `${localRun.structureFile?.path ?? ''}|${configurationSignature(localRun.files)}` : null),
    [localRun]
  );
  // The run for a page that reads its model and nothing else of it: the same
  // object until the model changes.
  const modelRun = useMemo(
    () => localRun,
    // eslint-disable-next-line react-hooks/exhaustive-deps
    [localRun?.structureFile, localRun?.structureError]
  );
  const configKey = localRun ? `local|${localConfiguration}` : `epoch|${configEpoch}`;
  // The server folder's files as App last listed them, or null after a listing
  // that failed. The Dashboard opens and Loads with them, and App still checks
  // them when a failed Dashboard cannot.
  const [listing, setListing] = useState(null);
  const [modelSave, setModelSave] = useState();
  const model = useMemo(() => ({ runKey, configKey, acceptsSave: saveCheck(modelSave) }), [runKey, configKey, modelSave]);
  const modelKey = useMemo(() => ({ model, loadRequest }), [model, loadRequest]);
  const [mismatch, setMismatch] = usePublication(modelKey);
  const onMismatch = useCallback(() => setMismatch(true), [setMismatch]);
  const pageKey = useMemo(() => ({ modelKey, localRun, listing }), [modelKey, localRun, listing]);
  // The Dashboard tries again on each new pageKey: it is down while the last one it failed on is this one.
  const pageKeyRef = useRef(pageKey);
  pageKeyRef.current = pageKey;
  const failedKeyRef = useRef(null);
  // Shared "Detected SG" tolerance, the ladder's limit and the cell repeats, so all persist across
  // pages and Live Data saves; each starts at the card's default (copilotRun.js
  // DEFAULT_VIEW, cellFold.js NO_FOLD) and returns to it when another run opens (runKey).
  const symTolState = useRunTolerance(runKey, DEFAULT_VIEW.toleranceA);
  const symTolMaxState = useRunTolerance(runKey, DEFAULT_VIEW.toleranceMaxA);
  const foldCellsState = useRunTolerance(runKey, NO_FOLD);
  const symTolContext = useMemo(() => [...symTolState, ...symTolMaxState, ...foldCellsState], [symTolState, symTolMaxState, foldCellsState]);
  // The run as the AI Copilot sees it (copilotRun.js, through its browser
  // adapter useCopilotRun.js): CopilotChat's eight run props, and the
  // analyses it may run, which compute through the same engines as the pages
  // and change nothing. The view is what is on screen: the shared Detected SG
  // tolerance, the PCA table once that page has computed it, Live Data.
  const copilotSave = modelSave ?? dashboardRun?.structure?.modelSave ?? pcaSites?.modelSave;
  const pageProps = { directory: currentDirectory, localRun, dataEpoch: configEpoch, modelSave, acceptsSave: model.acceptsSave, onMismatch };
  const copilotRun = useCopilotRun({
    ...pageProps,
    modelSave: copilotSave,
    // Without a Dashboard on screen, what it last published is a closed run's.
    dashboard: firstScreen ? null : dashboardRun,
    view: { toleranceA: symTolState[0], toleranceMaxA: symTolMaxState[0], pcaSites, liveData: watchFiles },
    foldCells: foldCellsState[0],
    enabled: copilotOpened,
  });
  const { plotFiles: copilotPlotFiles, rValueFile: copilotRValueFile, symmetry: copilotSymmetry } = copilotRun.props;
  const { tools: copilotEngineTools, elements: copilotElements } = copilotRun;
  // The cards it may point at, the view tools that turn the 3D views and the
  // change tool for the Bond Geometry inputs (copilotCards.js,
  // copilotHostTools.js). current_view reads the page on screen through a
  // ref, so the tools are not rebuilt on every page switch. The change
  // history is the app's, so an Undo outlives a rebuilt tool list.
  const activePageRef = useRef(activePage);
  activePageRef.current = activePage;
  const copilotOpenPageRef = useRef(null);
  const [changeHistory] = useState(() => createChangeHistory());
  const copilotCards = useMemo(() => buildCopilotCards({
    plotFiles: copilotPlotFiles,
    rValueFile: copilotRValueFile,
    symmetry: copilotSymmetry,
  }), [copilotPlotFiles, copilotRValueFile, copilotSymmetry]);
  const copilotTools = useMemo(() => copilotHostTools({
    engineTools: copilotEngineTools,
    modelSave: copilotSave,
    elements: copilotElements,
    cards: copilotCards,
    pages: COPILOT_PAGES,
    activePage: () => activePageRef.current,
    history: changeHistory,
    openPage: (page) => copilotOpenPageRef.current?.(page, null),
  }), [copilotEngineTools, copilotSave, copilotElements, copilotCards, changeHistory]);
  // Only where the dock sits matters here (not its width), so dragging the
  // dock's edge does not re-render the pages.
  const handleCopilotLayout = useCallback((layout) => setCopilotLayout((current) => (
    current && current.mode === layout.mode && current.open === layout.open && current.sheet === layout.sheet
      && current.overlay === layout.overlay
      ? current
      : layout
  )), []);
  // An open overlay sheet (a short window) covers the pages rather than
  // taking height from them: they keep the layout they have behind the bar.
  const copilotSheetHeight = copilotLayout?.mode === 'sheet'
    ? (copilotLayout.open && !copilotLayout.overlay ? copilotLayout.sheetHeight : '2.75rem')
    : '0px';

  useEffect(() => {
    document.documentElement.dataset.theme = 'light';
    localStorage.setItem('rmc-theme', 'light');
  }, []);

  useEffect(() => {
    setVisitedPages((current) => (
      current[activePage] ? current : { ...current, [activePage]: true }
    ));
  }, [activePage]);

  // Phones and short windows scroll the whole shell and pin the header by its
  // tab row (App.css). Measure how far the header may slide up — to just above
  // the tabs, keeping its bottom padding above them too — and publish it on the
  // shell as --header-pin (the sticky offset) and --header-pinned-h (the strip
  // left on screen, which the AI Copilot's phone-size chat sheet subtracts).
  // Elsewhere the header is static and the variables are unused.
  useEffect(() => {
    const shell = shellRef.current;
    const header = headerRef.current;
    if (!shell || !header || typeof ResizeObserver === 'undefined') return undefined;
    const update = () => {
      const tabs = header.querySelector('.page-tabs');
      if (!tabs) return;
      const headerBox = header.getBoundingClientRect();
      const tabsTop = tabs.getBoundingClientRect().top - headerBox.top;
      const padding = parseFloat(window.getComputedStyle(header).paddingBottom) || 0;
      const pin = Math.max(0, Math.round(tabsTop - padding));
      shell.style.setProperty('--header-pin', `${-pin}px`);
      shell.style.setProperty('--header-pinned-h', `${Math.round(headerBox.height) - pin}px`);
    };
    update();
    const observer = new ResizeObserver(update);
    observer.observe(header);
    return () => observer.disconnect();
  }, []);

  // Keep the active tab in view when the tab row scrolls sideways (tablets
  // and phones).
  useEffect(() => {
    const tabs = headerRef.current?.querySelector('.page-tabs');
    const active = tabs?.querySelector('button.is-active');
    if (!tabs || !active || tabs.scrollWidth <= tabs.clientWidth) return;
    const tabsBox = tabs.getBoundingClientRect();
    const activeBox = active.getBoundingClientRect();
    const offset = activeBox.left - tabsBox.left - (tabsBox.width - activeBox.width) / 2;
    tabs.scrollBy?.({ left: offset, behavior: 'smooth' });
  }, [activePage]);

  const handlePageChange = (page) => {
    setVisitedPages((current) => (
      current[page] ? current : { ...current, [page]: true }
    ));
    setActivePage(page);
    // Scrolling shell (phones, short windows): open the new page at its top,
    // right under the pinned tabs, not at the previous page's scroll depth.
    const shell = shellRef.current;
    if (shell && shell.scrollTop > 0) {
      const pin = -parseFloat(shell.style.getPropertyValue('--header-pin')) || 0;
      if (shell.scrollTop > pin) shell.scrollTop = pin;
    }
  };

  useEffect(() => {
    if (!browseStatus || browseStatus.kind === 'loading') return undefined;
    const timer = window.setTimeout(() => setBrowseStatus(null), STATUS_TIMEOUT_MS);
    return () => window.clearTimeout(timer);
  }, [browseStatus]);

  // Static-mode Live Data: re-read the picked folder handle on an interval and rebuild
  // localRun only when files change, mirroring the Flask /api/files poll. Chromium only.
  // Each tick reads the folder open now (dirHandleRef): none while no folder is open (before
  // the first pick, or the Demo replaced it), and a read whose folder was replaced
  // meanwhile is dropped, so a save into a folder no longer open never replaces the run.
  useEffect(() => {
    if (!fsAccess || !watchFiles) return undefined;
    let cancelled = false;
    let inFlight = false;
    let failed = { handle: null, reads: 0 };
    const poll = async () => {
      const handle = dirHandleRef.current;
      if (inFlight || cancelled || !handle) return;
      inFlight = true;
      try {
        const nextRun = await buildLocalRunFromHandle(handle);
        failed = { handle, reads: 0 };
        const signature = fileSignature(nextRun.files);
        if (!cancelled && dirHandleRef.current === handle && signature !== lastSignatureRef.current) {
          lastSignatureRef.current = signature;
          // Same folder, updated files: keep runId so the dashboard refreshes in place.
          const runId = runIdRef.current;
          setLocalRun((current) => ({ ...withReadModel(nextRun, current), runId }));
        }
      } catch (error) {
        failed = { handle, reads: failed.handle === handle ? failed.reads + 1 : 1 };
        if (!cancelled && dirHandleRef.current === handle && failed.reads >= MAX_FAILED_READS) {
          setWatchFiles(false);
          setBrowseStatus({
            kind: 'error',
            text: error.message || 'Lost access to the run folder — re-select it to resume Live Data.',
          });
        }
      } finally {
        inFlight = false;
      }
    };
    const interval = window.setInterval(poll, WATCH_INTERVAL_MS);
    return () => {
      cancelled = true;
      window.clearInterval(interval);
    };
  }, [fsAccess, watchFiles]);

  // Flask-mode Live Data for the analysis pages. The Dashboard polls /api/files
  // itself, but the Atomic Density, Bond Geometry, PCA Ellipsoid and Displacement
  // Directions pages fetch from the backend on demand, and the backend always
  // reads the file currently on disk: after RMCProfile saves a new .rmc6f, a page
  // left alone would keep its old site table / slab points while its next request
  // (a slider move, a site click) came from the new configuration — two
  // configurations mixed in one view. So watch the configuration in the same
  // listing (checked on every Load of a folder -- the same one included, by
  // openServerFolder -- then every poll while Live Data is on): the .rmc6f saves and which of them is the
  // open model, which a new log or fit file can change too. configEpoch is bumped
  // by tellPages alone, once per change, against what the pages were last told.
  // The pages receive it as `dataEpoch`, which is in the dependencies of their
  // backend fetches, so they re-read everything from the one new file in
  // place — keeping the picks and view settings that still apply, as static
  // mode does when a picked folder's files change (docs/algorithms/notation.md
  // §3c). The Dashboard re-reads its structure on it too (the model card, the
  // Detected SG card, and the basis the Copilot's symmetry tools read); its plots
  // follow its own check of the listing. A browser-loaded run (Demo, picked
  // folder) is a snapshot and is not watched here.
  // A failed Dashboard passes no listing on to the pages' reads: App does with its
  // own (`isLoad` or not; null for the Dashboard's word), unless the pages ask for
  // everything anyway.
  const tellPages = useCallback((next, files, isLoad = null) => {
    const known = configurationRef.current;
    configurationRef.current = next;
    // Even an empty model has a save. A complete answer after truncation belongs to a later one.
    const model = files?.find((file) => next.path ? file.path === next.path : file.modelSave);
    setModelSave(model?.modelSave);
    if (known.listing !== next.listing) setListing(files);
    if (known.directory !== next.directory) return false;
    const isNew = !files || known.saves !== next.saves || known.path !== next.path;
    if (isNew) setConfigEpoch((epoch) => epoch + 1);
    else if (isLoad !== null && failedKeyRef.current === pageKeyRef.current) retryFailedReads(files, isLoad);
    return isNew;
  }, []);

  // The Dashboard settles a matching listing or supplies its own. If neither
  // listing succeeds, only a Load answering a save notice moves the pages.
  const handleServerRead = useCallback((directory, files, path) => {
    const known = configurationRef.current;
    if (!files) return known.directory === directory && known.mismatch && tellPages({ directory, listing: null }, null);
    if (path && !hasModelFile(files)) return undefined;
    const listing = fileSignature(files);
    if (path) serverReadRef.current = { listing, path };
    if (known.directory !== directory || (known.listing !== null && (!path || known.listing !== listing))) return undefined;
    return tellPages({ ...serverConfiguration(known, directory, files, serverReadRef.current), listing: known.listing }, files);
  }, [tellPages]);

  // Open a server folder (the one shown already, too); it replaces the Demo. It
  // is listed first and handed to the pages after, so that nothing they read is
  // older than what App compares with: a change in between is seen by the next
  // check. A folder that cannot be listed opens as well, and the Dashboard says
  // why. `chosen` is false for the default folder; a `picked` one says at once
  // that it opens, in place of the picker's line.
  const openServerFolder = async (directory, { chosen = true, picked = false } = {}) => {
    opensRef.current += 1;
    const open = opensRef.current;
    setBrowseStatus(null);
    // It replaces an opening or a Demo still on its way, not an open picker.
    setProgress((lines) => [...lines.filter((line) => line.key === 'picker'), { key: 'opening', text: picked ? OPENING_FOLDER : null }]);
    const slow = window.setTimeout(() => {
      if (open !== opensRef.current) return;
      setProgress((lines) => lines.map((line) => (line.key === 'opening' ? { ...line, text: OPENING_FOLDER } : line)));
    }, SLOW_OPEN_MS);
    beginListing(directory);
    let files = null;
    let failure = null;
    try {
      files = await listFolder(directory, () => open === opensRef.current);
    } catch (error) {
      failure = error?.response?.data?.error;
    }
    window.clearTimeout(slow);
    if (open !== opensRef.current) return;
    setProgress((lines) => lines.filter((line) => line.key !== 'opening'));
    const known = configurationRef.current;
    if (files) tellPages(serverConfiguration(known, directory, files, serverReadRef.current), files, true);
    else if (known.directory !== directory) tellPages({ directory, listing: null }, null);
    else {
      configurationRef.current = { ...known, listing: null, mismatch };
      setListing(null);
    }
    if (!chosen) {
      // Only the server's own words for a folder that is not there (list_files
      // in app.py), not any 404 (a missing route, a proxy).
      const next = failure === 'Directory not found' ? 'missing' : 'present';
      setStartFolder((current) => (current === 'present' ? current : next));
    }
    setLocalRun(null);
    setDemoActive(false);
    setFolderChosen(chosen);
    setCurrentDirectory(directory);
    setLoadRequest((count) => count + 1);
  };

  // A server retry must check for a new save before the Dashboard publishes.
  const opening = progress.some(({ key }) => key === 'opening' || key === 'demo');
  const dashboardFailed = () => { failedKeyRef.current = pageKey; clearDashboard(); };
  const retryDashboard = opening ? () => {} : localRun ? undefined
    : () => openServerFolder(currentDirectory, { chosen: folderChosen });

  const openDefault = useEffectEvent(() => openServerFolder('data', { chosen: false }));
  useEffect(() => {
    if (!staticMode) openDefault();
  }, [staticMode]);

  useEffect(() => {
    if (staticMode || localRun || !watchFiles) return undefined;
    let cancelled = false;
    let inFlight = false;
    const check = async () => {
      if (inFlight) return;
      inFlight = true;
      const open = opensRef.current;
      // Not once another folder is on screen or listed, nor from before a Load
      // of this one, whose listing is newer.
      const isUsed = () => !cancelled && configurationRef.current.directory === currentDirectory && open === opensRef.current;
      try {
        const files = await listFolder(currentDirectory, isUsed);
        if (!isUsed() || !files) return;
        tellPages(serverConfiguration(configurationRef.current, currentDirectory, files, serverReadRef.current), files, false);
        if (!folderChosen) setStartFolder('present');
      } catch {
        // The Dashboard's own check lists the failure.
      } finally {
        inFlight = false;
      }
    };
    check();
    const interval = window.setInterval(check, WATCH_INTERVAL_MS);
    return () => {
      cancelled = true;
      window.clearInterval(interval);
    };
  }, [staticMode, localRun, watchFiles, currentDirectory, folderChosen, tellPages]);

  const handleDirectorySubmit = (event) => {
    event.preventDefault();
    const typed = draftDirectory.trim() || '.';
    // The Demo's name in the box is no folder: Load goes back to the one before it.
    const directory = typed === currentDirectory ? configurationRef.current.directory ?? 'data' : typed;
    setDraftDirectory(directory);
    openServerFolder(directory);
  };

  // A Copilot step's "Show in <page>": switch there and hand the page what to
  // load; the Copilot stays docked beside it. Its view tools (a card it
  // points at, a 3D view it turns) switch the page through here too, with no
  // params: they change what is on screen, never what a page computes.
  const handleCopilotOpenPage = (page, params) => {
    // Already there (a card the Copilot points at on this page): stay put,
    // keeping the scroll position.
    if (page !== activePageRef.current) handlePageChange(page);
    if (params) {
      pageRequestIdRef.current += 1;
      setPageRequest({ page, params, id: pageRequestIdRef.current });
    }
  };
  // The change tool opens the Bond Geometry page through here when the turn
  // has no card focus to do it (copilotChangeTools.js).
  copilotOpenPageRef.current = handleCopilotOpenPage;

  const handleNativeBrowse = async () => {
    const picker = { key: 'picker', text: 'Opening folder picker…' };
    const closePicker = () => setProgress((lines) => lines.filter((line) => line !== picker));
    setBrowseStatus(null);
    setProgress((lines) => [...lines, picker]);
    try {
      const response = await axios.post(`${API_BASE_URL}/api/dialog/folder`, {
        dir: draftDirectory || currentDirectory || '.'
      });
      closePicker();
      setDraftDirectory(response.data.path);
      await openServerFolder(response.data.path, { picked: true });
    } catch (err) {
      closePicker();
      const message = err.response?.data?.error || 'Could not open the folder picker';
      if (message !== 'Folder selection cancelled') setBrowseStatus({ kind: 'error', text: message });
    }
  };

  const handleLocalFiles = async (event) => {
    const selectedFiles = event.target.files;
    if (!selectedFiles?.length) return;
    setLocalLoading(true);
    setBrowseStatus({ kind: 'loading', text: 'Indexing selected folder…' });
    try {
      const nextRun = await buildLocalRun(selectedFiles);
      runIdRef.current += 1;
      setLocalRun({ ...nextRun, runId: runIdRef.current });
      setDemoActive(false);
      setCurrentDirectory(nextRun.name);
      setDraftDirectory(nextRun.name);
      setBrowseStatus(null);
      setActivePage('dashboard');
    } catch (error) {
      setBrowseStatus({ kind: 'error', text: error.message || 'Could not read the selected files' });
    } finally {
      setLocalLoading(false);
      event.target.value = '';
    }
  };

  const handleSelectFolderFsAccess = async () => {
    setLocalLoading(true);
    setBrowseStatus({ kind: 'loading', text: 'Opening folder picker…' });
    try {
      const handle = await window.showDirectoryPicker();
      const nextRun = await buildLocalRunFromHandle(handle);
      // Only now: a pick that cannot be read leaves the open run open and watched.
      dirHandleRef.current = handle;
      lastSignatureRef.current = fileSignature(nextRun.files);
      runIdRef.current += 1;
      setLocalRun({ ...nextRun, runId: runIdRef.current });
      setDemoActive(false);
      setCurrentDirectory(nextRun.name);
      setDraftDirectory(nextRun.name);
      setBrowseStatus(null);
      setActivePage('dashboard');
    } catch (error) {
      if (error?.name === 'AbortError') {
        setBrowseStatus(null);
      } else {
        setBrowseStatus({ kind: 'error', text: error.message || 'Could not read the selected folder' });
      }
    } finally {
      setLocalLoading(false);
    }
  };

  const handleToggleDemo = async () => {
    // Second click: tear the demo run back down and return to the empty state.
    if (demoActive) {
      setDraftDirectory('data');
      // Pages may unmount here (first screen): keep nothing of the Demo for the
      // Copilot, and no "Show in" to apply again when a page returns.
      setPcaSites(null);
      setPageRequest(null);
      setBrowseStatus(null);
      if (!staticMode) {
        openServerFolder('data', { chosen: false });
        return;
      }
      setLocalRun(null);
      setDemoActive(false);
      setCurrentDirectory('data');
      return;
    }
    setLocalLoading(true);
    setBrowseStatus(null);
    setProgress((lines) => [...lines, { key: 'demo', text: 'Loading demo dataset…' }]);
    const opens = opensRef.current;
    try {
      const nextRun = await loadDemoRun();
      if (opens !== opensRef.current) return;
      opensRef.current += 1;
      // An opening still on its way is dropped, with its line.
      setProgress((lines) => lines.filter((line) => line.key === 'picker'));
      // The Demo replaces a picked folder: Live Data stops watching that folder.
      dirHandleRef.current = null;
      lastSignatureRef.current = '';
      runIdRef.current += 1;
      setLocalRun({ ...nextRun, runId: runIdRef.current });
      setDemoActive(true);
      setDemoNotice(nextRun.demoNotice ?? null);
      setCurrentDirectory(nextRun.name);
      setDraftDirectory(nextRun.name);
      setActivePage('dashboard');
    } catch (error) {
      setProgress((lines) => lines.filter((line) => line.key !== 'demo'));
      setBrowseStatus({ kind: 'error', text: error.message || 'Could not load the demo dataset' });
    } finally {
      setLocalLoading(false);
    }
  };

  const handleStaticLiveDataNotice = () => {
    setBrowseStatus({
      kind: 'info',
      text: 'Live Data needs Chrome, Edge, Arc or Opera — or',
      link: {
        href: REPO_URL,
        label: 'the local app'
      }
    });
  };

  const saveNotice = mismatch && !localRun && !opening && (
    <>
      <span>RMCProfile saved a new model. </span>
      <Pill tint onClick={() => openServerFolder(currentDirectory)}>Load new model</Pill>
    </>
  );

  const renderBrowseStatus = () => {
    const current = progress.filter((line) => line.text && !line.dismissed).at(-1);
    // The Demo's line stays while the Demo is open, behind any other.
    const status = browseStatus || (current ? { kind: 'loading', text: current.text }
      : demoActive && demoNotice ? { kind: 'info', text: demoNotice } : null);
    if (!status) return saveNotice && <div className="ui-status" role="status">{saveNotice}</div>;
    const close = () => {
      if (browseStatus) setBrowseStatus(null);
      else if (current?.key === 'picker') setProgress((lines) => lines.filter((line) => line !== current));
      // Dismissing an opening's message leaves the opening in progress.
      else if (current) setProgress((lines) => lines.map((line) => line === current ? { ...line, dismissed: true } : line));
      else setDemoNotice(null);
    };
    return (
      <div className={`ui-status is-${status.kind}`} role="status">
        <span>
          {status.text}
          {status.link && (
            <>
              {' '}
              <a href={status.link.href} target="_blank" rel="noreferrer">
                {status.link.label}
              </a>
            </>
          )}
        </span>
        <IconButton
          variant="close"
          onClick={close}
          aria-label="Close notification"
          title="Close"
        >
          &times;
        </IconButton>
        {saveNotice}
      </div>
    );
  };

  return (
    <IssueStoreProvider>
    {/* Every page lists its problems in one section at its top (ui/Issues.jsx);
        an uncaught error goes to the page on screen, and opening another run
        clears the last run's one-off failures. */}
    <IssueWatcher page={activePage} resetKey={runKey} keep={RUN_INDEPENDENT_PAGES} />
    <div className="app-container" style={{ '--copilot-sheet-h': copilotSheetHeight }}>
      <main className="main-content" ref={shellRef}>
        <header className="app-header" ref={headerRef}>
          <div className="header-primary">
            <div className="brand-row">
              <div className="brand-mark" aria-hidden="true">
                <svg className="brand-mark-icon" viewBox="0 0 100 100">
                  <path
                    d="M14 62 C22 62 27 24 37 24 C47 24 45 66 54 66 C62 66 61 44 69 44 C76 44 78 57 86 57"
                    transform="translate(0,5)"
                    fill="none"
                    stroke="currentColor"
                    strokeWidth="9"
                    strokeLinecap="round"
                    strokeLinejoin="round"
                  />
                </svg>
              </div>
              <div className="brand-copy">
                <h1>
                  RMCProfile
                  <span>Workbench</span>
                </h1>
              </div>
            </div>
            <Segmented as="nav" variant="nav" className="page-tabs" aria-label="Workspace pages" onFocus={showFocusedTab}>
              {SHOW_AUTO_STOG && (
                <SegmentedButton
                  active={activePage === 'autostog'}
                  aria-current={activePage === 'autostog' ? 'page' : undefined}
                  onClick={() => handlePageChange('autostog')}
                >
                  Auto StoG
                </SegmentedButton>
              )}
              <SegmentedButton
                active={activePage === 'dashboard'}
                aria-current={activePage === 'dashboard' ? 'page' : undefined}
                onClick={() => handlePageChange('dashboard')}
              >
                Dashboard
              </SegmentedButton>
              <SegmentedButton
                active={activePage === 'structure'}
                aria-current={activePage === 'structure' ? 'page' : undefined}
                onClick={() => handlePageChange('structure')}
              >
                Atomic Density
              </SegmentedButton>
              <SegmentedButton
                active={activePage === 'geometry'}
                aria-current={activePage === 'geometry' ? 'page' : undefined}
                onClick={() => handlePageChange('geometry')}
              >
                Bond Geometry
              </SegmentedButton>
              <SegmentedButton
                active={activePage === 'ellipsoids'}
                aria-current={activePage === 'ellipsoids' ? 'page' : undefined}
                onClick={() => handlePageChange('ellipsoids')}
              >
                PCA Ellipsoid
              </SegmentedButton>
              <SegmentedButton
                active={activePage === 'orientation'}
                aria-current={activePage === 'orientation' ? 'page' : undefined}
                onClick={() => handlePageChange('orientation')}
              >
                Displacement Directions
              </SegmentedButton>
              {(runVolumes || activePage === 'volume') && (
                <SegmentedButton
                  active={activePage === 'volume'}
                  aria-current={activePage === 'volume' ? 'page' : undefined}
                  onClick={() => handlePageChange('volume')}
                >
                  Volume Fit
                </SegmentedButton>
              )}
            </Segmented>
          </div>
          <div className="header-actions">
          {fsAccess ? (
            <div className="path-controls">
              <label className="ui-switch-outline">
                <input
                  type="checkbox"
                  checked={watchFiles}
                  onChange={(event) => setWatchFiles(event.target.checked)}
                />
                <span aria-hidden="true" />
                <b>Live Data</b>
              </label>
              <div className="ui-fieldbar ui-fieldbar--readonly path-bar local-file-bar">
                <label>Local run</label>
                <div className="ui-fieldbar__value" title={localRun?.name}>{localRun?.name || 'No folder selected'}</div>
                <button
                  type="button"
                  onClick={handleSelectFolderFsAccess}
                  disabled={localLoading}
                  title="Read locally — nothing is uploaded"
                >
                  {localLoading ? 'Reading' : 'Select Folder'}
                </button>
              </div>
              <InfoBadge label="Where your files go" align="end">
                <p>Files are read locally in your browser and never uploaded. The browser's own folder picker may still label its button “Upload”.</p>
              </InfoBadge>
            </div>
          ) : staticMode ? (
            <div className="path-controls">
              <button
                type="button"
                className="ui-switch-outline ui-switch-outline--button"
                onClick={handleStaticLiveDataNotice}
                aria-pressed="false"
                title="Live Data needs a Chromium browser or the local app"
              >
                <span aria-hidden="true" />
                <b>Live Data</b>
              </button>
              <div className="ui-fieldbar ui-fieldbar--readonly path-bar local-file-bar">
                <label htmlFor="local-run-files">Local run</label>
                <input
                  ref={directoryInputRef}
                  id="local-run-files"
                  className="ui-visually-hidden"
                  type="file"
                  multiple
                  webkitdirectory=""
                  onChange={handleLocalFiles}
                />
                <div className="ui-fieldbar__value" title={localRun?.name}>{localRun?.name || 'No folder selected'}</div>
                <button
                  type="button"
                  onClick={() => directoryInputRef.current?.click()}
                  disabled={localLoading}
                  title="Read locally — nothing is uploaded"
                >
                  {localLoading ? 'Reading' : 'Select Folder'}
                </button>
              </div>
              <InfoBadge label="Where your files go" align="end">
                <p>Files are read locally in your browser and never uploaded. The browser's own folder picker may still label its button “Upload”.</p>
              </InfoBadge>
            </div>
          ) : (
            <div className="path-controls">
              <label className="ui-switch-outline">
                <input
                  type="checkbox"
                  checked={watchFiles}
                  onChange={(event) => setWatchFiles(event.target.checked)}
                />
                <span aria-hidden="true" />
                <b>Live Data</b>
              </label>
              <form className="ui-fieldbar path-bar" onSubmit={handleDirectorySubmit}>
                <label htmlFor="data-path">Run folder</label>
                <input
                  id="data-path"
                  type="text"
                  value={draftDirectory}
                  onChange={(event) => setDraftDirectory(event.target.value)}
                  spellCheck="false"
                />
                <button
                  type="button"
                  className="ui-fieldbar__ghost"
                  onClick={handleNativeBrowse}
                >
                  Select Folder
                </button>
                <button type="submit">
                  Load
                </button>
              </form>
            </div>
          )}
          <button
            type="button"
            className={`ui-btn-brand demo-button${demoActive ? ' is-active' : ''}`}
            onClick={handleToggleDemo}
            disabled={localLoading}
            aria-pressed={demoActive}
            title={demoActive ? 'Clear the demo dataset' : 'Load a bundled GaTa4Se8 250 K example run'}
          >
            {localLoading ? 'Loading…' : 'Demo'}
          </button>
          </div>
          {renderBrowseStatus()}
        </header>
        <SymTolContext.Provider value={symTolContext}>
        <div className="workspace-pages">
          {SHOW_AUTO_STOG && visitedPages.autostog && (
            <div
              className={`workspace-page${activePage === 'autostog' ? ' is-active' : ' is-hidden'}`}
              aria-hidden={activePage !== 'autostog'}
            >
              {/* Auto StoG is pre-processing: page-local uploads, independent
                  of the run folder the post-processing pages share. */}
              <IssueScope page="autostog">
                {/* This page cannot place the section itself, so it sits above it. */}
                <div className="workspace-stack">
                  <PageIssues className="workspace-issues" />
                  <AutoStogPage />
                </div>
              </IssueScope>
            </div>
          )}
          {firstScreen && (
            <div
              className={`workspace-page${noServerFolder || activePage === 'dashboard' ? ' is-active' : ' is-hidden'}`}
              aria-hidden={!noServerFolder && activePage !== 'dashboard'}
            >
              <IssueScope page={noServerFolder ? activePage : 'dashboard'} resetKey={startFolder}>
                <FirstScreen staticMode={staticMode} loading={noServerFolder && startFolder === 'checking'} />
              </IssueScope>
            </div>
          )}
          {!firstScreen && visitedPages.dashboard && (
            <div
              className={`workspace-page${activePage === 'dashboard' ? ' is-active' : ' is-hidden'}`}
              aria-hidden={activePage !== 'dashboard'}
            >
              <IssueScope page="dashboard" resetKey={pageKey} onFailure={dashboardFailed} onRetry={retryDashboard}>
                <Dashboard
                  {...pageProps}
                  everyAtom={isFolded(foldCellsState[0])}
                  watchFiles={watchFiles}
                  cardMarks={copilotMarks}
                  wantAssistantData={copilotOpened}
                  onRunChange={setDashboardRun}
                  loadRequest={loadRequest}
                  listing={listing}
                  onServerRead={handleServerRead}
                />
              </IssueScope>
            </div>
          )}
          {!noServerFolder && visitedPages.structure && (
            <div
              className={`workspace-page${activePage === 'structure' ? ' is-active' : ' is-hidden'}`}
              aria-hidden={activePage !== 'structure'}
            >
              <IssueScope page="structure" resetKey={modelKey}>
                <StructurePage {...pageProps} localRun={modelRun} theme="light" />
              </IssueScope>
            </div>
          )}
          {!noServerFolder && visitedPages.ellipsoids && (
            <div
              className={`workspace-page${activePage === 'ellipsoids' ? ' is-active' : ' is-hidden'}`}
              aria-hidden={activePage !== 'ellipsoids'}
            >
              <IssueScope page="ellipsoids" resetKey={modelKey} onFailure={clearSites}>
                <PcaKdePage {...pageProps} theme="light" onSitesChange={setPcaSites} />
              </IssueScope>
            </div>
          )}
          {!noServerFolder && visitedPages.orientation && (
            <div
              className={`workspace-page${activePage === 'orientation' ? ' is-active' : ' is-hidden'}`}
              aria-hidden={activePage !== 'orientation'}
            >
              {/* Displacement-direction histogram — independent of the PCA page
                  (shares only the site picker via useSiteCloud). */}
              <IssueScope page="orientation" resetKey={modelKey} onFailure={() => clearPageRequest('orientation')}>
                <OrientationPage
                  {...pageProps}
                  request={pageRequest?.page === 'orientation' ? pageRequest : null}
                />
              </IssueScope>
            </div>
          )}
          {!noServerFolder && visitedPages.geometry && (
            <div
              className={`workspace-page${activePage === 'geometry' ? ' is-active' : ' is-hidden'}`}
              aria-hidden={activePage !== 'geometry'}
            >
              {/* Bond-angle (triplet) distribution + bond-length/coordination
                  statistics — the RMCProfile `triplets` workflow. */}
              <IssueScope page="geometry" resetKey={pageKey} onFailure={() => clearPageRequest('geometry')}>
                <BondGeometryPage
                  {...pageProps}
                  request={pageRequest?.page === 'geometry' ? pageRequest : null}
                />
              </IssueScope>
            </div>
          )}
          {runVolumes && visitedPages.volume && (
            <div
              className={`workspace-page${activePage === 'volume' ? ' is-active' : ' is-hidden'}`}
              aria-hidden={activePage !== 'volume'}
            >
              <IssueScope page="volume" resetKey={pageKey}>
                <Suspense fallback={null}>
                  <VolumeFitPage key={volumesKey} run={runVolumes} active={activePage === 'volume'} />
                </Suspense>
              </IssueScope>
            </div>
          )}
        </div>
        </SymTolContext.Provider>
      </main>
      {/* The AI Copilot docks beside the pages (a sheet under them on tablets
          and phones), in its own grid track, so it never covers a card; it
          mounts on first open and keeps its conversation while collapsed. */}
      <RetryBoundary panel onFailure={() => setCopilotLayout({ mode: 'sheet', open: false })}>
      <CopilotChat
        className="app-copilot"
        {...copilotRun.props}
        tools={copilotTools}
        pages={COPILOT_PAGES}
        onOpenPage={handleCopilotOpenPage}
        runKey={runKey}
        configKey={configKey}
        onOpenChange={(open) => { if (open) setCopilotOpened(true); }}
        cards={copilotCards}
        onMarks={setCopilotMarks}
        onLayoutChange={handleCopilotLayout}
        skills={copilotSkills}
      />
      </RetryBoundary>
    </div>
    </IssueStoreProvider>
  );
}

export default App;
