// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import React, { useCallback, useEffect, useMemo, useRef, useState } from 'react';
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
import { buildCopilotCards, COPILOT_PAGES } from './copilotCards';
import { copilotHostTools } from './copilotHostTools';
import { createChangeHistory } from './bondGeometryControl';
import API_BASE_URL from './api';
import {
  buildLocalRun,
  buildLocalRunFromHandle,
  configurationSignature,
  fileSignature,
  isStaticMode,
  loadDemoRun,
  supportsFileSystemAccess,
  WATCH_INTERVAL_MS,
} from './browserData';
import { SymTolContext, useRunTolerance } from './symTolContext';
import {
  IconButton, IssueScope, IssueStoreProvider, IssueWatcher, PageIssues, Segmented, SegmentedButton
} from './ui';
import InfoBadge from './ui/InfoBadge';
import './App.css';

const REPO_URL = 'https://github.com/drthyang/rmc-toolkits';
const STATUS_TIMEOUT_MS = 15000;
// Live Data on a picked folder stops when this many reads of it fail in a row:
// one can fail because a file was being replaced just then.
const MAX_FAILED_READS = 3;
// Auto StoG is still under development; flip to true to expose the tab again.
const SHOW_AUTO_STOG = false;

// Pages whose one-off failures do not depend on the open run (Auto StoG works
// on its own uploads): opening another run keeps them listed.
const RUN_INDEPENDENT_PAGES = ['autostog'];

// A Live Data read of the folder gives new File objects for every file. The model
// keeps the one the pages have read while it is the same save, so a log that
// grows beside it does not make them read it again.
const withReadModel = (run, current) => {
  const [next, read] = [run.structureFile, current?.structureFile];
  return next && read && fileSignature([next]) === fileSignature([read]) ? { ...run, structureFile: read } : run;
};

// The tab row scrolls sideways on a phone, and a browser leaves a tab that is
// half in view where it is: bring one that takes keyboard focus wholly in.
const showFocusedTab = ({ target }) => {
  if (target.matches(':focus-visible')) target.scrollIntoView?.({ block: 'nearest', inline: 'nearest' });
};

function App() {
  const [activePage, setActivePage] = useState('dashboard');
  const [visitedPages, setVisitedPages] = useState({ autostog: false, dashboard: true, structure: false, ellipsoids: false, orientation: false, geometry: false });
  // The run as the Dashboard holds it ({ files, structure, structurePath,
  // hiddenPlots }), published for the AI Copilot's run module once it is open.
  const [dashboardRun, setDashboardRun] = useState(null);
  // Whether the AI Copilot chatbox has been opened yet: until then the
  // Dashboard does not publish its run and the run module does none of the
  // work that only feeds the Copilot (symmetry ladder, .dat parse).
  const [copilotOpened, setCopilotOpened] = useState(false);
  // "Show in <page>" from a Copilot step: the page to load and what to load
  // there (Bond Geometry's triplet + windows, Displacement Directions' site).
  // `id` changes on every request, so the page applies each one once.
  const [pageRequest, setPageRequest] = useState(null);
  const pageRequestIdRef = useRef(0);
  // Per-site PCA ellipsoid table published by the PCA Ellipsoid page (once opened),
  // also fed to the AI Copilot so it can reason about the thermal displacements.
  const [pcaSites, setPcaSites] = useState(null);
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
  const [browseStatus, setBrowseStatus] = useState(null);
  const [localRun, setLocalRun] = useState(null);
  const [localLoading, setLocalLoading] = useState(false);
  // Whether the bundled demo run is the one currently loaded (drives the header toggle).
  const [demoActive, setDemoActive] = useState(false);
  const [watchFiles, setWatchFiles] = useState(false);
  // Flask-mode configuration epoch: bumped when the run's .rmc6f changes on disk
  // or another one becomes the open model (see the effect below); the analysis pages take it as `dataEpoch` and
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
  const configSignatureRef = useRef({ directory: null, signature: null });
  // The model the server last read for the open folder (handleServerModel).
  const serverModelRef = useRef({ directory: null, path: null });
  // Counts the server folders opened: a Demo still loading then is dropped.
  const serverOpensRef = useRef(0);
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
  // The open run's identity: another run clears its one-off problems, starts
  // the AI Copilot on a new conversation and resets the Detected SG pick.
  const runKey = `${currentDirectory}|${localRun?.runId ?? ''}`;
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
    [localRun?.runId, localRun?.structureFile, localRun?.structureError]
  );
  const configKey = localRun ? `local|${localConfiguration}` : `epoch|${configEpoch}`;
  // Shared "Detected SG" tolerance, so the ladder selection persists across
  // pages and Live Data saves; it starts at the card's default (copilotRun.js
  // DEFAULT_VIEW) and returns to it when another run opens (runKey).
  const symTolState = useRunTolerance(runKey, DEFAULT_VIEW.toleranceA);
  // The run as the AI Copilot sees it (copilotRun.js, through its browser
  // adapter useCopilotRun.js): CopilotChat's eight run props, and the
  // analyses it may run, which compute through the same engines as the pages
  // and change nothing. The view is what is on screen: the shared Detected SG
  // tolerance, the PCA table once that page has computed it, Live Data.
  const copilotRun = useCopilotRun({
    directory: currentDirectory,
    localRun,
    // Without a Dashboard on screen, what it last published is a closed run's.
    dashboard: firstScreen ? null : dashboardRun,
    view: { toleranceA: symTolState[0], pcaSites, liveData: watchFiles },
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
    elements: copilotElements,
    cards: copilotCards,
    pages: COPILOT_PAGES,
    activePage: () => activePageRef.current,
    history: changeHistory,
    openPage: (page) => copilotOpenPageRef.current?.(page, null),
  }), [copilotEngineTools, copilotElements, copilotCards, changeHistory]);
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
    let failedReads = 0;
    const poll = async () => {
      const handle = dirHandleRef.current;
      if (inFlight || cancelled || !handle) return;
      inFlight = true;
      try {
        const nextRun = await buildLocalRunFromHandle(handle);
        failedReads = 0;
        const signature = fileSignature(nextRun.files);
        if (!cancelled && dirHandleRef.current === handle && signature !== lastSignatureRef.current) {
          lastSignatureRef.current = signature;
          // Same folder, updated files: keep runId so the dashboard refreshes in place.
          const runId = runIdRef.current;
          setLocalRun((current) => ({ ...withReadModel(nextRun, current), runId }));
        }
      } catch (error) {
        failedReads += 1;
        if (!cancelled && dirHandleRef.current === handle && failedReads >= MAX_FAILED_READS) {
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
  // configurations mixed in one view. So watch the .rmc6f signature in the same
  // listing (checked on every Load of a folder -- the same one included -- then
  // every poll while Live Data is on) and bump configEpoch when it changes: the
  // pages receive it as `dataEpoch`, which is in the dependencies of their
  // backend fetches, so they re-read everything from the one new file in
  // place — keeping the picks and view settings that still apply, as static
  // mode does when a picked folder's files change (docs/algorithms/notation.md
  // §3c). The Dashboard re-reads its structure on it too (the model card, the
  // Detected SG card, and the basis the Copilot's symmetry tools read); its plots
  // follow its own check of the listing. A browser-loaded run (Demo, picked
  // folder) is a snapshot and is not watched here.
  useEffect(() => {
    if (staticMode || localRun) return undefined;
    let cancelled = false;
    let inFlight = false;
    const check = async () => {
      if (inFlight || cancelled) return;
      inFlight = true;
      try {
        const response = await axios.get(`${API_BASE_URL}/api/files`, {
          params: { dir: currentDirectory || '.' }
        });
        if (cancelled) return;
        if (!folderChosen) setStartFolder('present');
        const signature = configurationSignature(response.data.files);
        const known = configSignatureRef.current;
        if (known.directory === currentDirectory && known.signature !== null && known.signature !== signature) {
          setConfigEpoch((epoch) => epoch + 1);
        }
        configSignatureRef.current = { directory: currentDirectory, signature };
      } catch (error) {
        // Listing errors surface through the Dashboard's own poll, but for a
        // default folder that is simply not there: the server's own words
        // (list_files in app.py), not any 404 (a missing route, a proxy).
        if (cancelled || folderChosen) return;
        const next = error?.response?.data?.error === 'Directory not found' ? 'missing' : 'present';
        setStartFolder((current) => (current === 'present' ? current : next));
      } finally {
        inFlight = false;
      }
    };
    check();
    if (!watchFiles) {
      return () => { cancelled = true; };
    }
    const interval = window.setInterval(check, WATCH_INTERVAL_MS);
    return () => {
      cancelled = true;
      window.clearInterval(interval);
    };
  }, [staticMode, localRun, watchFiles, currentDirectory, loadRequest, folderChosen]);

  // Which .rmc6f is the open model also depends on the logs and fit files beside
  // it, and the server decides it. The Dashboard reads the structure after every
  // change of the listing and says which model it got: another one than before
  // for the same folder is a new configuration, though no .rmc6f changed.
  const handleServerModel = useCallback((directory, path) => {
    const known = serverModelRef.current;
    serverModelRef.current = { directory, path };
    if (known.directory === directory && known.path !== path) setConfigEpoch((epoch) => epoch + 1);
  }, []);

  // Open a server folder (the one shown already, too). It replaces the Demo.
  const openServerFolder = (directory) => {
    serverOpensRef.current += 1;
    setLocalRun(null);
    setDemoActive(false);
    setFolderChosen(true);
    setCurrentDirectory(directory);
    setLoadRequest((count) => count + 1);
  };

  const handleDirectorySubmit = (event) => {
    event.preventDefault();
    openServerFolder(draftDirectory.trim() || '.');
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
    setBrowseStatus({ kind: 'loading', text: 'Opening folder picker…' });
    try {
      const response = await axios.post(`${API_BASE_URL}/api/dialog/folder`, {
        dir: draftDirectory || currentDirectory || '.'
      });
      const nextPath = response.data.path;
      setDraftDirectory(nextPath);
      openServerFolder(nextPath);
      setBrowseStatus(null);
    } catch (err) {
      const message = err.response?.data?.error || 'Could not open the folder picker';
      if (message !== 'Folder selection cancelled') {
        setBrowseStatus({ kind: 'error', text: message });
      } else {
        setBrowseStatus(null);
      }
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
      dirHandleRef.current = null;
      lastSignatureRef.current = '';
      setLocalRun(null);
      setDemoActive(false);
      setCurrentDirectory('data');
      setDraftDirectory('data');
      setFolderChosen(false);
      // Pages may unmount here (first screen): keep nothing of the Demo for the
      // Copilot, and no "Show in" to apply again when a page returns.
      setPcaSites(null);
      setPageRequest(null);
      setBrowseStatus(null);
      return;
    }
    setLocalLoading(true);
    setBrowseStatus({ kind: 'loading', text: 'Loading demo dataset…' });
    const serverOpens = serverOpensRef.current;
    try {
      const nextRun = await loadDemoRun();
      if (serverOpens !== serverOpensRef.current) {
        setBrowseStatus(null);
        return;
      }
      // The Demo replaces a picked folder: Live Data stops watching that folder.
      dirHandleRef.current = null;
      lastSignatureRef.current = '';
      runIdRef.current += 1;
      setLocalRun({ ...nextRun, runId: runIdRef.current });
      setDemoActive(true);
      setCurrentDirectory(nextRun.name);
      setDraftDirectory(nextRun.name);
      setBrowseStatus(null);
      setActivePage('dashboard');
    } catch (error) {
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

  const renderBrowseStatus = () => {
    if (!browseStatus) return null;
    return (
      <div className={`ui-status is-${browseStatus.kind}`} role="status">
        <span>
          {browseStatus.text}
          {browseStatus.link && (
            <>
              {' '}
              <a href={browseStatus.link.href} target="_blank" rel="noreferrer">
                {browseStatus.link.label}
              </a>
            </>
          )}
        </span>
        <IconButton
          variant="close"
          onClick={() => setBrowseStatus(null)}
          aria-label="Close notification"
          title="Close"
        >
          &times;
        </IconButton>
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
        <SymTolContext.Provider value={symTolState}>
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
              <IssueScope page={noServerFolder ? activePage : 'dashboard'}>
                <FirstScreen staticMode={staticMode} loading={noServerFolder && startFolder === 'checking'} />
              </IssueScope>
            </div>
          )}
          {!firstScreen && visitedPages.dashboard && (
            <div
              className={`workspace-page${activePage === 'dashboard' ? ' is-active' : ' is-hidden'}`}
              aria-hidden={activePage !== 'dashboard'}
            >
              <IssueScope page="dashboard">
                <Dashboard
                  dataEpoch={configEpoch}
                  directory={currentDirectory}
                  localRun={localRun}
                  watchFiles={watchFiles}
                  cardMarks={copilotMarks}
                  wantAssistantData={copilotOpened}
                  onRunChange={setDashboardRun}
                  loadRequest={loadRequest}
                  onServerModel={handleServerModel}
                />
              </IssueScope>
            </div>
          )}
          {!noServerFolder && visitedPages.structure && (
            <div
              className={`workspace-page${activePage === 'structure' ? ' is-active' : ' is-hidden'}`}
              aria-hidden={activePage !== 'structure'}
            >
              <IssueScope page="structure">
                <StructurePage dataEpoch={configEpoch} directory={currentDirectory} localRun={modelRun} theme="light" />
              </IssueScope>
            </div>
          )}
          {!noServerFolder && visitedPages.ellipsoids && (
            <div
              className={`workspace-page${activePage === 'ellipsoids' ? ' is-active' : ' is-hidden'}`}
              aria-hidden={activePage !== 'ellipsoids'}
            >
              <IssueScope page="ellipsoids">
                <PcaKdePage dataEpoch={configEpoch} directory={currentDirectory} localRun={localRun} theme="light" onSitesChange={setPcaSites} />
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
              <IssueScope page="orientation">
                <OrientationPage
                  dataEpoch={configEpoch}
                  directory={currentDirectory}
                  localRun={localRun}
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
              <IssueScope page="geometry">
                <BondGeometryPage
                  dataEpoch={configEpoch}
                  directory={currentDirectory}
                  localRun={localRun}
                  request={pageRequest?.page === 'geometry' ? pageRequest : null}
                />
              </IssueScope>
            </div>
          )}
        </div>
        </SymTolContext.Provider>
      </main>
      {/* The AI Copilot docks beside the pages (a sheet under them on tablets
          and phones), in its own grid track, so it never covers a card; it
          mounts on first open and keeps its conversation while collapsed. */}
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
    </div>
    </IssueStoreProvider>
  );
}

export default App;
