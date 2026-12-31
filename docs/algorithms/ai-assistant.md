# AI Copilot — algorithm reference

> Part of the [Algorithms and Math Reference](../ALGORITHMS.md). Every step is anchored to the source; if this document and the code disagree, **the code wins**.

The page covers three things:

- what the Copilot computes from the loaded run before any model is called;
- which analyses it may run while it answers, and the deterministic checks on each result;
- exactly what data leaves the device.

How well it does on configurations with a known answer is measured separately: see the
[validation protocol](copilot-validation.md) (planted-truth cases, arms with and without the
Copilot, fixed scoring) and the [tool and skill review](copilot-review.md) that came with it.

The **AI Copilot** replaced the chat-only **AI Assistant**. The run context (Steps
1–12), the watchdog (Steps 14–15) and the transport (Step 16) are the Assistant's, unchanged. Step 13
describes the Copilot's messages and Step 17 its tool loop. Section anchors keep their old names.

## Contents

- [AI Assistant — run context construction, pair correlations, and convergence heuristics](#ai-assistant--run-context-construction-pair-correlations-and-convergence-heuristics)
  - [What this page shows](#what-this-page-shows)
  - [Data flow — precisely what leaves the device](#data-flow--precisely-what-leaves-the-device)
  - [Step 1 — Inputs, and when the context is built](#step-1--inputs-and-when-the-context-is-built)
  - [Step 2 — Cell and composition block (`context.structure`)](#step-2--cell-and-composition-block-contextstructure)
  - [Step 3 — Sampling counters (`context.configuration_optimization`)](#step-3--sampling-counters-contextconfiguration_optimization)
  - [Step 4 — Run-control settings (`context.run_settings`)](#step-4--run-control-settings-contextrun_settings)
  - [Step 5 — Symmetry and per-orbit displacement (`context.symmetry`)](#step-5--symmetry-and-per-orbit-displacement-contextsymmetry)
  - [Step 6 — Per-site PCA displacement summary (`context.pca_displacements`)](#step-6--per-site-pca-displacement-summary-contextpca_displacements)
  - [Step 7 — Average-structure nearest-neighbour distances](#step-7--average-structure-nearest-neighbour-distances)
  - [Step 8 — $g(r)$ peak extraction](#step-8--gr-peak-extraction)
  - [Step 9 — Assembling `context.pair_correlations`](#step-9--assembling-contextpair_correlations)
  - [Step 10 — Per-dataset residuals (`context.datasets`)](#step-10--per-dataset-residuals-contextdatasets)
  - [Step 11 — Convergence series (`context.convergence`)](#step-11--convergence-series-contextconvergence)
  - [Step 12 — The character budget (`contextToJson`)](#step-12--the-character-budget-contexttojson)
  - [Step 13 — Message assembly (what the request body actually contains)](#step-13--message-assembly-what-the-request-body-actually-contains)
  - [Step 14 — Convergence heuristics (the statistics)](#step-14--convergence-heuristics-the-statistics)
  - [Step 15 — Watchdog scheduling and badge semantics](#step-15--watchdog-scheduling-and-badge-semantics)
  - [Step 16 — Transport](#step-16--transport)
  - [Step 17 — The Copilot tool loop (analyses, checks, budgets, verdict)](#step-17--the-copilot-tool-loop-analyses-checks-budgets-verdict)
  - [Step 18 — Cluster distortion against a shuffle null (`analyze_clusters`)](#step-18--cluster-distortion-against-a-shuffle-null-analyze_clusters)
  - [Step 19 — Displacement modulations: order that enlarges the cell (`analyze_modulations`)](#step-19--displacement-modulations-order-that-enlarges-the-cell-analyze_modulations)
  - [Step 20 — A split site's static displacement and its sampling error (`list_sites`)](#step-20--a-split-sites-static-displacement-and-its-sampling-error-list_sites)
  - [Step 21 — Polyhedral distortion: Baur's DI, Robinson's quadratic elongation and angle variance (`polyhedral_distortion`)](#step-21--polyhedral-distortion-baurs-di-robinsons-quadratic-elongation-and-angle-variance-polyhedral_distortion)
  - [Runtime-mode differences (static vs Flask) — read this before quoting the assistant](#runtime-mode-differences-static-vs-flask--read-this-before-quoting-the-assistant)
  - [Parameters and defaults](#parameters-and-defaults)
  - [Caveats / what this is not](#caveats--what-this-is-not)

---

## AI Assistant — run context construction, pair correlations, and convergence heuristics

### What this page shows

The **AI Copilot** is a panel docked beside every page (a bottom sheet on portrait tablets and phones,
collapsed to a slim rail) that holds a conversation about the run currently loaded in the
Workbench, and points at the page while it explains (Step 17, *View tools*).
There is also an optional **convergence watchdog** chip on the Dashboard's R-value card. Neither
feature sends your run files anywhere.

The app first *computes a compact summary* of the run: a JSON object targeted at ~6,500 characters
(a best-effort budget, not a hard cap; see Step 12). It hands that summary and your question to the
OpenAI-compatible chat endpoint you configured. When the model asks for an analysis, the Copilot runs
it in the browser (or through the Flask engines in server mode) and sends back a compact result with
deterministic checks (Step 17). By default the endpoint is a server on your own machine
(`http://localhost:11434/v1`, i.e. Ollama).

Everything documented below is browser-side JavaScript in
[`web_app/frontend/src/llm/`](../../web_app/frontend/src/llm/). The module is deliberately self-contained:
it receives run data **only as React props** and imports nothing from the rest of the app (see the
import-boundary rule in [AGENTS.md](../../AGENTS.md) and [`src/llm/README.md`](../../web_app/frontend/src/llm/README.md)).
There is no Python counterpart: none of this exists in `rmc_toolkits/`. The Flask backend is never
involved in a model request. It is involved only when a Copilot analysis of a typed server folder
runs the same `/api/pca/*`, `/api/triplets`, `/api/clusters` and `/api/modulations` routes the pages
and the tools use. The host builds those tools in
[`copilotTools.js`](../../web_app/frontend/src/copilotTools.js) and passes them in as a prop.

Two things in this section are computed statistics that a scientist should be able to audit:

1. the **pair-correlation cue extraction** — first-peak positions and approximate widths of each partial
   $g(r)$, set against the nearest-neighbour distance of the same element pair in the *average*
   structure; and
2. the **convergence watchdog heuristics** — a tail least-squares slope on the $\ln\chi$ history with
   fixed thresholds, which is the *source of truth* for the badge (the model only writes the tooltip
   sentence).

---

### Data flow — precisely what leaves the device

This subsection is normative: it is derived from every `fetch()` in the module — in
[`llm/provider/client.js`](../../web_app/frontend/src/llm/provider/client.js),
[`llm/provider/contextGuard.js`](../../web_app/frontend/src/llm/provider/contextGuard.js) and
[`llm/provider/ollama.js`](../../web_app/frontend/src/llm/provider/ollama.js).

| # | When | Request | Run-derived payload |
|---|------|---------|---------------------|
| 1 | AI Copilot dock first opened (automatic, once per base URL; at load when it was left open), or **Test** pressed | `GET {baseUrl}/models` → `listModels()` | **None.** Only the API key saved for that address, if there is one. |
| 2 | You send a question | `POST {baseUrl}/chat/completions` (`stream: true`) → `postChat()` via `streamChat()` | The summarized context JSON (target ≤ ~6,500 chars, best-effort; Step 12), the system prompt, the last 8 memory messages (questions and final answers only) and your question. With analyses on, the tool definitions (names, descriptions, argument schemas). |
| 2a | The model asked for analyses (repeats ≤ 6 times per question, plus one last request) | the same `POST`, same body grown by the exchange | Row 2's body, plus the model's own tool calls echoed back and one `tool` message per call: the analysis summary and its checks. Each is ≤ 3,000 chars and ≤ 12,000 per question; older results are compacted to their checks. Step 17 lists what each analysis sends. |
| 2b | Before each Copilot request to a server on this machine or on port 11434 (once per base URL for the kind, per request for the context) | `GET {origin}/api/version`, else `GET {origin}/api/v0/models`; for Ollama `GET {origin}/api/ps` and `POST {origin}/api/show` `{model}` (`contextGuard.js`) | **None** but the model name: they read the server's kind, the model's loaded and maximum context. A cloud URL is never probed. |
| 2c | Instead of row 2 / 2a, when the server is Ollama | `POST {origin}/api/chat` (NDJSON stream) → `streamOllamaChat()` | Row 2/2a's messages and tools, plus `options.num_ctx` and `options.num_predict` sized to hold the prompt (*The context window* in Step 17). |
| 3 | Watchdog enabled *and* a model configured | `POST {baseUrl}/chat/completions` (`stream: false`) → `completeChat()` | Five numbers only: `{n_steps, first, last, min, change_last_10pct}` of the total χ² (or the charted column), the names of the terms still falling or rising, and two status words. |

**Row 1 fires without you asking.** The dock's panel (`CopilotChat.jsx`) mounts on first open (or at
load, when the dock was left open: its open state persists) and
calls `useAssistant({… enabled: true})`, and
`useAssistant.js` runs `probe(false)` from an effect guarded only by `probedUrlRef` (one probe per
change of `baseUrl`). Merely opening the Copilot therefore issues a `GET /models` to whatever
endpoint is configured — **including a cloud endpoint, with the API key saved for it attached**, before
you have typed anything. Changing the base URL requests the list again. Switching models leaves the
list alone but checks the new model's context window (Step 17). A typed base URL is saved and probed
on leaving its field, on plain Enter or on **Test**. Enter that accepts a word being composed does
none of these. On success,
if the currently configured model is not in the returned list, the app silently writes `models[0]` into
`localStorage` as your selected model (`saveSettings({ model: result.models[0] })`).

`baseUrl` comes from `settings.baseUrl`, persisted in `localStorage` under the key
`rmc-llm-settings-v1` ([`llm/settings.js`](../../web_app/frontend/src/llm/settings.js)). Default:
`http://localhost:11434/v1`. One that is not a full `http://` or `https://` address (empty, `http`) is
refused before any request (`requestUrl()` in `presets.js`, which builds the URL of every request in the
table, the row 2b probes included): the browser would resolve it against the page
and send the request to the page's own site.

**What is never transmitted.** No file is ever uploaded. The context builder reads only already-parsed
in-memory summaries; it never touches `File` objects, file text, or the filesystem. Specifically absent
from the context object built by `buildRunContext()`:

- individual atom positions from the `.rmc6f` (`structure.points`);
- the absolute path of the structure file (`structure.source` is not read) or of any plot file;
- the raw `.log`, `.csv`, `.dat`, or STOG file contents;
- the full $\chi$ history (only ≤48 rounded points survive), the full $g(r)$ curves (only ≤2 peaks per
  pair), and the full displacement clouds (only per-site scalars);
- in an analysis result (Step 17): never the engine payload itself. The KDE volume, the sphere-cell
  arrays and the raw angle list stay in the browser; only the summary the tool builds is sent.

**What *is* transmitted that identifies your work.** Be aware of these — they are file-derived strings
and numbers:

- `run` — the run folder name (static mode: the picked folder's name; Flask mode: the directory string
  you typed, which may be a relative path such as `data/5K_try1`). When it is empty, the literal string
  `"unnamed run"` is sent instead;
- `run_settings.title / material / phase / temperature` — verbatim from the run-control `.dat`;
- `run_settings.fitted_data[].file` — the `> FILENAME ::` value copied **verbatim** from the `.dat`
  (`parseRunSettings()` only `.trim()`s it; no basename is taken). It is usually a bare basename such as
  `scale_ft_rmc.fq`, but if the run-control file declares a path, that path is transmitted;
- `datasets[].title` — plot titles, several of which are derived from file names
  (`plotMetadataFromFile()` in [`browserData.js`](../../web_app/frontend/src/browserData.js) builds the
  `npdf`/`pdf_partials` title from the file-name stem);
- **representative fractional coordinates**: `symmetry.sites[].frac` carries, for each reported Wyckoff
  orbit (≤12 of them), the orbit representative's three fractional coordinates in the search cell
  at 3 s.f. These are average/circular-mean basis positions, not instantaneous atom positions, but they
  are atomic coordinates and they do leave the device (see Step 5);
- element symbols, counts, cell metrics, space group, Wyckoff labels and site symmetries, and the
  numbers listed in Steps 2–11;
- **with analyses on, more of the same kind** (Step 17), and only for the analyses the model runs:
  - per-site displacement statistics for *every* site, not ≤ 12;
  - displacement-direction peaks as Cartesian unit vectors and `[u v w]`;
  - bond-angle modes and coarse histograms;
  - `detect_symmetry` orbits with representative fractional coordinates at 4 decimals, for *every*
    orbit at any tolerance the model picks.

**Local vs cloud.** `PROVIDER_PRESETS` in
[`llm/provider/presets.js`](../../web_app/frontend/src/llm/provider/presets.js) marks Ollama
(`http://localhost:11434/v1`) and LM Studio (`http://localhost:1234/v1`) as `cloud: false`, and OpenAI,
Gemini, and Anthropic as `cloud: true`. `isLocalUrl()` classifies any base URL whose hostname is in
`{localhost, 127.0.0.1, [::1], ::1, 0.0.0.0}` as local. When the active provider is cloud, the settings
drawer renders a "Run data leaves your device — sent to *provider*, with the results of the analyses
the Copilot runs" banner (its tooltip points to a local provider). For any provider it has an API-key
field (a local proxy may need one) and the *Let the
Copilot run analyses* switch (`copilotTools`, default on; off sends no tool definitions and runs no
analysis) ([`ConnectionSettings.jsx`](../../web_app/frontend/src/llm/components/ConnectionSettings.jsx)).
Cloud use is opt-in: the user must select the preset and paste a key — but note that once a cloud preset
is active, the row-1 probe above authenticates with that key on every fresh page mount.

**No rmc-toolkits server is ever contacted.** There is no telemetry, no proxy, no relay. On GitHub Pages
(static mode) the page is served from `drthyang.com` but the model traffic goes browser →
`localhost` (or browser → the cloud provider you chose) directly. An API key belongs to the address
it was saved for (`apiKeys` in `settings.js`, one per `serverAddress()`: scheme, host, port and path); a
request to `baseUrl` carries that address's key or none. The one key that versions up to 0.8.1 kept for
every address moves to the address in use when the page loads (with an incomplete address it is deleted).
In the settings drawer a key is saved together with the address shown above it (`useTypedUrl.js`). Keys
are stored only in `localStorage` and sent only as an `Authorization: Bearer …` header, and only when non-empty
(`authHeaders()`). For `api.anthropic.com` two extra headers are added
(`anthropic-version: 2023-06-01`, `anthropic-dangerous-direct-browser-access: true`, in
`requestHeaders()`); no other provider-specific handling exists.

**You can inspect the exact payload.** There are two places to look.

- **The context, before your first message.**
  [`CopilotView.jsx`](../../web_app/frontend/src/llm/components/CopilotView.jsx) renders a
  `<details>` panel labeled *"Context sent to the model"*. It holds `contextToJson(context)`, the
  identical string that `contextBlock()` embeds in the request.
  - The panel lives in the **empty-state** branch (`hasConversation = turns.length > 0 || busy`).
    It disappears with the first question and returns only after *New conversation* or a reload.
  - It re-serializes the context *as of now*: with Live Data on, the JSON shown in the panel is not
    necessarily the JSON that accompanied an earlier answer.
  - A second panel there lists every analysis the Copilot may run, with the description the model
    reads.
- **Every analysis result, at any time.** Expanding a step card
  ([`ToolStep.jsx`](../../web_app/frontend/src/llm/components/ToolStep.jsx)) shows the arguments and
  the exact result object sent to the model (before the per-question compaction of Step 17).

---

### Step 1 — Inputs, and when the context is built

**Inputs.** `buildRunContext()` takes eight optional fields
([`llm/context/runContext.js`](../../web_app/frontend/src/llm/context/runContext.js)). One host
module builds all eight from the open run and the view on screen:
[`copilotRun.js`](../../web_app/frontend/src/copilotRun.js) (`props` of `copilotRun(loaded, view)`),
through `useCopilotRun.js` in the app and `openRunFolder.js` in the validation harness.

| Prop | Origin | Used for |
|------|--------|----------|
| `runName` | folder name / directory string | `context.run` (falls back to `'unnamed run'`) |
| `plotFiles` | `runPlotFiles(files, structurePath)`: `dashboardPlotFiles(files)` (browserData), the **unfiltered** dashboard plot list, less the partials files of other runs (`modelPartials`, Step 9) | `datasets`, `pair_correlations` |
| `rValueFile` | `chartedRValueFile()` (browserData): the combined R-value log of the **visible** logs | `convergence` |
| `structure` | parsed `.rmc6f` summary | `structure`, `configuration_optimization`, per-site displacements, average-structure distances |
| `symmetry` | `describeSymmetry()` at the view's tolerance + `toleranceLadder()` | `symmetry` |
| `runSettings` | `parseRunSettings()` of `<stem>.dat` | `run_settings` |
| `pcaSites` | PCA Ellipsoid page's site table (`view.pcaSites`) | `pca_displacements` |
| `liveData` | Live Data toggle (`view.liveData`) | `live_mode` (boolean) |

**One saved model per question.** For a server folder, App passes the selected listing entry's
`modelSave` to `useCopilotRun` ([notation.md §3c](notation.md#3c-the-two-runtime-modes)).
The Dashboard structure and the PCA table arrive independently. Each enters the context only
when it matches that save, even if a page still shows its previous complete read. Without a
listing, the structure names the save, or the table if there is no structure. The tools and
pages share the first save they read when the listing supplies none. A missing
structure also withholds its symmetry and the tools that need its basis. The identifier stays
in the app and never enters the model's context. Browser-loaded runs keep their existing snapshot.

**The visibility toggle is asymmetric.** The Dashboard and the run module share the plot list
(`dashboardPlotFiles`: every file passing `isDashboardPlotFile`, in `compareDashboardPlotFiles`
order) and the χ² history (`chartedRValueFile`: the r_value logs not in `hiddenPlotPaths`). The
Copilot gets the *unfiltered* list as `plotFiles`, so hiding a plot leaves `datasets` and
`pair_correlations` intact. The visible logs select the run for `rValueFile`, `convergence` and
the watchdog. In a picked folder or the Demo, hiding a log also removes its rows from the history.

**Flask mode: the plot data comes from `/api/plot/data`.** A picked folder's files are parsed up front
(`parseDashboardPlotFile`), so they carry `plotData`. A server folder's charts fetch their own data,
so once the Copilot is open the Dashboard fetches every plot file's payload too, hidden ones included,
and attaches `plotData` (or `parseError`) to the files it publishes. The charts, Copilot and
watchdog share each read through [`plotDataCache.js`](../../web_app/frontend/src/plotDataCache.js).
Masked points (JSON `null`) become `NaN` again. Only the charted log is requested for χ².
For that log, the server concatenates every log of its run (`related_r_value_logs`), so only
that log carries `plotData` and `chartedRValueFile` takes the one history as it is. Hidden logs are
therefore still in a server folder's `convergence`, as they are in its chart. For the same files the
run module then gives the browser path's tools and run context, and `flaskCopilotRun.test.jsx` checks
the whole context text and every tool definition. Until 2026-10-19 the published files carried no
data: the context had no dataset titles or Rwp, no `pair_correlations` and no `convergence`, and the
dock had no `assess_convergence`, `find_gr_peaks` or `compare_fit`. `runSettings` is still always
null in Flask mode: the `.dat` is read only for a picked folder.

**Gating.** `useAssistant({…, enabled})` builds the context in a `useMemo` only when `enabled` is true
([`llm/useAssistant.js`](../../web_app/frontend/src/llm/useAssistant.js)). The chatbox panel is mounted
only when the user first opens it (`copilotOpened` in
[`App.jsx`](../../web_app/frontend/src/App.jsx)); until then `Dashboard.jsx` does not publish its run
and `useCopilotRun` computes neither the symmetry finder, the tolerance ladder nor the `.dat` parse —
so a Dashboard/KDE-only session performs none of this work.

**Rounding convention.** A single helper is used throughout:

```js
roundSig = (v, digits = 3) => (Number.isFinite(v) && v !== 0 ? Number(v.toPrecision(digits)) : v)
```

i.e. round to `digits` significant figures; exact zero and non-finite values pass through unchanged.
`pairCorrelations.js` duplicates this helper verbatim to avoid a circular import. Note that
`watchdogStats()` in Step 14 does **not** use it — it calls `Number(x.toPrecision(n))` bare.

**Every section is optional.** Missing inputs simply omit their key; `buildRunContext({runName})` returns
`{run, live_mode}` and nothing else (asserted in
[`__tests__/runContext.test.js`](../../web_app/frontend/src/llm/__tests__/runContext.test.js)). The two
always-present keys are the only defaults in the builder: `run: runName || 'unnamed run'` and
`live_mode: Boolean(liveData)`.

---

### Step 2 — Cell and composition block (`context.structure`)

**Input:** `structure.latticeVectors` (3×3, rows = supercell lattice vectors $\mathbf{L}_i$ in Å),
`structure.supercell` $= (n_1,n_2,n_3)$, `structure.totalAtoms`, `structure.elementCounts`.
Returns `null` unless both `latticeVectors` and `supercell` are present.

**Math.** Conventional-cell edge lengths (Å, 4 significant figures):

$$a_i = \frac{\lVert \mathbf{L}_i \rVert}{\max(N_i,1)}, \qquad i = 1,2,3$$

The $\max(N_i,1)$ is a guard: a zero or missing supercell entry would otherwise divide by zero.

Cell angles (degrees, 4 s.f.), from the *supercell* vectors (scaling by $N_i$ does not change an angle):

$$\alpha = \angle(\mathbf{L}_2,\mathbf{L}_3),\quad \beta = \angle(\mathbf{L}_1,\mathbf{L}_3),\quad
\gamma = \angle(\mathbf{L}_1,\mathbf{L}_2), \qquad
\angle(\mathbf a,\mathbf b) = \frac{180}{\pi}\arccos\!\left(\frac{\mathbf a\cdot\mathbf b}{\max(\lVert\mathbf a\rVert\lVert\mathbf b\rVert,\,10^{-12})}\right)$$

The $\arccos$ argument is clamped to $[-1,1]$.

**Output:** `{cell_A: [a,b,c], angles_deg: [α,β,γ], supercell, total_atoms, elements}` where `elements`
is the per-element atom count of the whole supercell. Two details:

- `supercell` and `total_atoms` are **verbatim passthroughs** — no `roundSig`, no validation — as is
  `elements`, whose per-element counts are copied straight from `structure.elementCounts`. Only
  `cell_A` and `angles_deg` are rounded (4 s.f.).
- `elements` is attached only when `structure.elementCounts` exists **and** has at least one key;
  otherwise the key is absent.

**Code:** `runContext.js` → `structureContext()`, `vectorLength()`, `angleBetween()`. This math is
deliberately duplicated from `ModelSummary.jsx` to preserve the module's import boundary; both compute
the same quantities.

---

### Step 3 — Sampling counters (`context.configuration_optimization`)

**Input:** `structure.moves`, parsed from the `.rmc6f` header by `readMovesMetadata()` in
[`browserData.js`](../../web_app/frontend/src/browserData.js) in static mode, and by
`parsers.read_moves_metadata()` in Flask mode (the `/api/structure` response carries `moves` as a
keys-only dict: a counter absent from the header is simply absent). **Both runtimes** therefore produce
this block, and the same counters are also rendered on the Model information card.

**Parse gate.** Both readers scan **only the header**: the text up to the Atoms marker
(case-insensitive `/^[ \t]*atoms\b/im`, the same rule as the atom parser), or the **first 4,000
characters** when that marker is absent or at index 0.
Four regexes are applied (`Number of moves generated/tried/accepted:` and
`Accumulated time (s)…:`), and the function returns `null` unless **at least one** of them matched a
finite number. A run whose header uses different wording therefore yields no block at all rather than a
partial one.

**Outputs.** Three raw counters are emitted verbatim and **unrounded** whenever finite:
`moves_generated`, `moves_tried`, `moves_accepted`. Three derived quantities follow. With $N_{\mathrm{acc}}$
accepted, $N_{\mathrm{tried}}$ tried, $N_{\mathrm{atoms}}$ atoms, $t$ seconds:

$$\text{acceptance\_ratio} = \frac{N_{\mathrm{acc}}}{N_{\mathrm{tried}}}\ \ (\text{2 s.f.}), \qquad
\text{accepted\_moves\_per\_atom} = \frac{N_{\mathrm{acc}}}{N_{\mathrm{atoms}}}\ \ (\text{3 s.f.}), \qquad
\text{accumulated\_time\_h} = \frac{t}{3600}\ \ (\text{3 s.f.})$$

Ratios are emitted only when the denominator is $>0$; the block is dropped entirely if empty. Note the
denominator: the context's `acceptance_ratio` is accepted / **tried**, while the Model information
card's "Accepted / generated" row (`moveStats.js` → `moveRatios()`) divides by moves **generated**.

**Code:** `runContext.js` → `configurationOptimizationContext()`; `browserData.js` → `readMovesMetadata()`.

---

### Step 4 — Run-control settings (`context.run_settings`)

**Input:** the object returned by `parseRunSettings()` (in `browserData.js`) for the `.dat` file whose
stem matches the `.rmc6f` — `KEY :: value` lines with `>`-prefixed sub-lines. **Static mode only**
(Dashboard reads `localRun.settingsFile`; there is no Flask endpoint for it).

**Operations.**

- `title`, `material`, `phase`, `temperature` copied verbatim when non-empty.
- `MINIMUM_DISTANCES` (Å) and `MAXIMUM_MOVES` (Å) are number lists. They are turned into labeled maps
  when — and only when — their length matches the expected label count:
  - minimum distances use **RMCProfile's upper-triangle, row-wise element-pair order** generated by
    `pairLabels()`: for atoms $(e_1,\dots,e_m)$ the sequence is
    $e_1e_1, e_1e_2, \dots, e_1e_m, e_2e_2, \dots, e_me_m$ — i.e. $m(m+1)/2$ labels, the same order as
    the partial-PDF columns. With `ATOMS :: Ga Nb Se` and six values this yields
    `{Ga-Ga, Ga-Nb, Ga-Se, Nb-Nb, Nb-Se, Se-Se}` (pinned in `runContext.test.js`).
  - maximum moves are keyed by element (one per atom type).
  - On a length mismatch the raw array is passed through unlabeled — no guessing.
- `time_limit`, `save_period` copied as strings; `weight_optimization` becomes `true` when the key is
  present; `flags` truncated to the **first 8**.
- `fitted_data`: one entry per `*_DATA` block, `{type, file, fit}` where `type` is the block name with
  the trailing `_DATA` stripped and lower-cased (`XRAY_RECIPROCAL_SPACE_DATA` → `xray_reciprocal_space`)
  and `file` is the `> FILENAME ::` string **verbatim** (see the data-flow note above).
  `parseRunSettings()` itself caps the dataset list at 8 blocks. A block with both
  `> RECIPROCAL_SPACE_FIT` and `> REAL_SPACE_FIT` sub-lines also gets
  `fitted_in: "reciprocal and real space (one measurement: the G(r) is its Fourier transform)"`, and
  `independent_datasets` counts the blocks: an X-ray F(Q) fitted in both spaces is **one** measurement,
  which the model had been reading as two datasets (0.6.0 review).

**Code:** `runContext.js` → `runSettingsContext()`, `pairLabels()`.

---

### Step 5 — Symmetry and per-orbit displacement (`context.symmetry`)

**Input:** the `symmetry` prop = `describeSymmetry(structure, tol)` merged with
`toleranceLadder(structure, tolMax)`, both up to the card's limit (the run module, `copilotRun.js` `runSymmetry`). Requires
`structure.basis`: a browser-loaded run's (`structureFromRmc6f`) or, since plan item 4.5, a server
folder's (`/api/structure`, `structure_basis.py`). A coords-only file has none, and then the block is
absent.

**`tol` is a live, user-set control — not a fixed default.** It comes from `SymTolContext`
([`symTolContext.js`](../../web_app/frontend/src/symTolContext.js)), a `[value, setValue]` pair created in
`App.jsx` (`useRunTolerance(runKey, DEFAULT_VIEW.toleranceA)`, 0.2 Å) and shared with the "Detected SG" panel of
[`ModelSummary.jsx`](../../web_app/frontend/src/components/ModelSummary.jsx), where clicking a rung of the
*Space group vs. tolerance* ladder sets `symTol` to that rung's midpoint. **0.2 Å is only the initial
value** of each run: the pick is kept across page switches, Live Data saves and Loads of the same
run, and returns to 0.2 Å when another run opens (`runKey`), so one run's pick never sets the next
run's context. Every field of this block — `space_group`, `point_group`, `n_ops`, `max_residual_A`, and the
entire Wyckoff-orbit partition that decides which sites exist and how `mean_disp_A` is averaged — is
recomputed at whatever tolerance is currently set. Only `tolerance_A` records which one was used. Two
chat sessions on the same run can therefore legitimately receive different space groups and different
site lists. The ladder is computed up to the card's *Max. tolerance*, **1.0 Å** unless the user sets another
one; then the block names it (`ladder_max_tolerance_A`).

**Fields.**

- `space_group` — `"F-43m (No. 216)"`. The `(No. N)` suffix is appended **only** when
  `symmetry.spaceGroupNumber` is truthy, so a bare symbol such as `"F-43m"` is possible.
- `point_group` and `n_ops` give the point group and operation count.
- When verified translations resolve a lower bound, `primitive_basis_columns` gives the primitive
  axes in the input cell after any manual division. Fractions, displacements, residuals and the
  noise floor use pooled sites. A note explains this. The ladder marks these steps with
  `primitive: true`. Their counts include centring in the standard cell. The answer check leaves
  these counts out of subgroup indices and uses the last step as the ladder's parent.
  `detect_symmetry` reports the same basis and count convention on its own input.
  Both tools declare the optional three-by-three matrix (`copilotTools.js:2073, 2095`
  and `llm/copilot/runTools.js:79–83`). The latter also declares the optional
  `primitive` flag on each ladder step returned by `read_run_data`.
  If the input and pooled point groups are incomparable and no compatible retry succeeds,
  the input bound stands. The symmetry note gives the interval of each separate pooled fit
  (Dashboard Steps 12–13), even if the input bound is unchanged. The tolerance question
  names the separate fit in both the option and the user's selection. A change to a bound
  alone does not establish a loss of symmetry.
- `measure_symmetry_lowering` uses `shiftAnalysis` on the original file basis at **both**
  tolerances (`analyseSymmetry` with `inputCellOnly`). Even when the card applies *Cell
  repeats*, `copilotRun` supplies the original structure to the tool. Given only a manually
  folded model, `shiftAnalysis` declines both searches. A folded place can carry a file
  reference number even though its mean includes atoms from several sites.
  Each shift uses that site's own mean, covariance and count. For ideal SrTiO₃ doubled along c, the card can show Pm-3m on five
  pooled positions while the shifts use ≥ P4/mmm on ten input sites. If either group is a
  bound, the tool names that limitation and withholds conclusions about changes of inversion
  or polarity and any general claim that no coherent lowering occurred.
  At the exact onset of a translation, both members of a translated pair contribute to
  the parent orbit average (Dashboard Step 14). In the translation-only example in
  `symmetryRetries.test.js`, a mismatch of (0.06, 0, 0.08) Å between equally occupied
  copies gives opposite shifts of ±(0.03, 0, 0.04) Å at a parent tolerance of 0.1 Å.
- `tolerance_A` (2 s.f., Å; 3 when the user set the limit) and `max_residual_A` (2 s.f., Å).
  When the headline or ladder carries a separate pooled fit, the selected tolerance and
  ladder edges use up to ten decimal places in Å to preserve narrow intervals.
- `folded_cell` — present only when the card's *Cell repeats* are not 1 × 1 × 1 and the cell was
  folded (run-dashboard.md, Step 6b; the run folds the structure the Dashboard publishes by the card's repeats, `foldCells`, the fold the card shows). The whole block (group, ladder, sites, noise floor) is then about
  the folded cell. Before any primitive search, the orbits index the folded sites
  (`symmetry.fold.basis`; `symmetrySites` in `runContext.js`, which the sites question of
  `clarify.js` reads too). It holds `file_cell_divided_by` (the three repeats),
  `atoms_past_halfway_share` (the share of atoms farther from their place than halfway to the next
  place of their element, 2 s.f.), `sites_joined_up_to_A` (the greatest distance, Å, between average
  positions that were laid together as one place however far apart; 0 where none were) and a `note` saying that every
  atom was laid on the nearest place of its element, that a pattern between the parts counts as
  displacement or as a mixed or partly empty site, that from a share of 0.01 on places, counts and U
  are less certain, that average positions as far apart as `sites_joined_up_to_A` were laid
  together as one place, and that the other blocks and every tool, `detect_symmetry` and
  `measure_symmetry_lowering` included, use the file's cell. Above the point limit the block
  says "not analysed" and its `note` explains why the cell cannot be divided.
  A place's site number (the sites question's `site_ref`) is the file's site that most of the place's
  atoms of its main element come from: a site that holds the element, also where every site of the
  place holds mostly another one.
- `note` also explains a structure the finder did **not analyse** (over the 2000-site cap or
  the 384-operation budget): the finder's `reason`, so the model reads why instead of a bare
  "not analysed". Since 0.6.0 `space_group` carries no `(No. N)` when the card shows a crystal class
  (`4/mmm class`), a lower bound (`≥ P4/mmm`), `undetermined` or `not analysed`.
- `point_group_facts` — one line per point group of the group and its ladder
  (`describePointGroup`, `pointGroups.js`): crystal system; centrosymmetric or not (the 11
  Laue groups); a Sohncke group (proper rotations only: 1, 2, 222, 4, 422, 3, 32, 6, 622, 23,
  432, the only ones a chiral structure can have) or achiral; polar or not (1, 2, m, mm2, 4, 4mm,
  3, 3m, 6, 6mm). The demo: `-43m: cubic; no inversion centre; achiral (not a Sohncke group);
  non-polar`.
- `ladder` — a list of rungs `{sg, pg, holds_A: [from, to], n_ops}`: the space group (and its point group) the average sites
  satisfy over each Cartesian tolerance interval in Å, each an exact group, tested as its CIF is
  (run-dashboard.md, Part B Step 11), so the tolerance question offers no group whose file is refused as not closed. **Emitted only when the ladder has more than one
  rung** (`symmetry.ladder.length > 1`); a structure whose ladder collapses to a single rung gets no
  `ladder` key at all, and nothing records that it was suppressed rather than not computed.
- `noise_floor_A` (2 s.f.) and `noise_floor_note` — present when the basis carries counts and
  displacements: the tolerance below which the ladder's verdicts are sampling noise
  (`symmetryNoiseFloor()`). Each average site is the mean of $N_s$ copies with 3-D rms displacement
  $u_s$, so its position carries a 3-D standard error $u_s/\sqrt{N_s}$; two symmetry-related means
  differ by $\sqrt2$ times that from noise alone, and the finder takes the worst case over every site
  and operation, so
  $$\text{noise\_floor\_A} = 3\sqrt2\,\max_s \frac{u_s}{\sqrt{N_s}}.$$
  On the demo (1000 copies, $u \approx 0.23$ Å) it is 0.031 Å — exactly where F-43m first holds, so
  the P1 → Cm → Cmm2 → P-42₁m rungs below it are not evidence of a distortion. The folded average also
  cannot show order that enlarges the cell (the system prompt says so).
- `position_only_group` gives the position-only symbol when the filling test lowers the group and
  two sites of one name can be shown to differ (run-dashboard.md, Step 12).
- `sites` has one entry per Wyckoff orbit
  `{element, multiplicity, filling?, wyckoff?, site_sym?, frac?, mean_disp_A?, max_disp_A?}`.
  - `filling` gives pooled fractions per real element and `empty` for both missing copies and
    listed `Va` atoms. Only mixed or vacancy-bearing orbits carry it (run-dashboard.md, Step 14).
  - `multiplicity` = `orbit.size`, the number of basis sites in the orbit;
  - `wyckoff` = the naming-cell multiplicity and letter
    (`` `${orbit.wyckoffMultiplicity ?? orbit.size}${orbit.wyckoff}` ``, e.g. `"16e"`), present only
    when a letter was identified. It can differ from `multiplicity` when the group is named in a
    cell other than the given one (R3m's `3a` for the Ga of a lacunar spinel kept in its F-cubic
    cell, not `4a`);
  - `site_sym` = the site-symmetry symbol (e.g. `"3m"`), present only when determined;
  - `frac` = the orbit representative's fractional coordinate triple in the search cell, rounded
    to **3 s.f.** — this is the atomic-coordinate content of the context (see the data-flow section);
  - `mean_disp_A` / `max_disp_A` as below.

**Per-site displacement folding — the part that is arithmetic here.** For each Wyckoff orbit,
`symmetryContext()` uses `symmetrySites` to gather `dispA` from the pooled, folded or original basis over the orbit's member indices `orbit.members`
and reports

$$\text{mean\_disp\_A} = \frac{1}{|M|}\sum_{m \in M} u_m, \qquad
\text{max\_disp\_A} = \max_{m \in M} u_m$$

(both 2 s.f., Å), where $M$ is the set of basis sites in that orbit and $u_m$ is that site's rms
displacement. Non-finite entries are filtered out; if none survive, the two keys are omitted.

**Where $u_m$ comes from** (`structureFromRmc6f()` in `browserData.js` — upstream of this module, but
the number is meaningless without it). `structure.basis` holds **one entry per reference-site number**
(the circular-mean position of every atom sharing that reference number), not one entry per atom. For
reference site $s$ with $N_c$ copies (atoms), each copy's within-unit-cell fraction
$w_i = \operatorname{frac}(x_i N_i)$ is offset from the site's circular mean $\bar w_i$, wrapped to the
nearest image, and mapped to Cartesian Å through the unit-cell vectors $\mathbf a_i = \mathbf L_i / N_i$:

$$\Delta\mathbf r = \sum_{i=1}^{3} d_i\,\mathbf a_i,\qquad
u_s = \sqrt{\langle|\Delta\mathbf r|^2\rangle - |\langle\Delta\mathbf r\rangle|^2},$$

the square root of the trace of the site's Cartesian displacement covariance
($\approx\sqrt{3U_\mathrm{iso}}$ of the PCA page: `dispA` divides by $n$, the PCA covariance by $n-1$, a
factor $\sqrt{(n-1)/n}$ — 0.05 % at 1000 copies, ~1.9 % for a 3×3×3 box),
which uses the **full metric** and is the same for any setting of the same cell (run-dashboard.md, Model
summary Part A Step 5). This is a **single-snapshot** spread: it mixes static disorder with thermal
motion.

**Ordering and truncation.** Sites are sorted by `mean_disp_A` **descending** (sites with no
displacement sort last, treated as $-1$), then truncated to `MAX_SITES = 12` with `sites_omitted`
recording the remainder. Ranking first means the budget trimmer in Step 12 keeps the most distorted
sites.

**Code:** `runContext.js` → `symmetryContext()`; upstream
[`symmetryModel.js`](../../web_app/frontend/src/symmetryModel.js) → `describeSymmetry()`,
`toleranceLadder()`, and [`symmetry.js`](../../web_app/frontend/src/symmetry.js) → `siteOrbits()`.

---

### Step 6 — Per-site PCA displacement summary (`context.pca_displacements`)

**Input:** `pcaSites.sites` — the per-reference-site ellipsoid table published by the **PCA Ellipsoid**
page (`onSitesChange` in [`PcaKdePage.jsx`](../../web_app/frontend/src/components/PcaKdePage.jsx)), computed
either by the static-mode worker [`workers/pcaKde.js`](../../web_app/frontend/src/workers/pcaKde.js) or by
`/api/pca/sites` → [`rmc_toolkits/pca_kde.py`](../../rmc_toolkits/pca_kde.py). This block therefore exists
**only if the user has opened the PCA Ellipsoid page at least once** in the session.

**Fields per site** (rounded to 3 s.f. unless noted):

| Key | Meaning | Units | Always present? |
|-----|---------|-------|-----------------|
| `ref` | reference-site number from the `.rmc6f` | — | yes (verbatim `site.referenceNumber`) |
| `element` | element symbol | — | yes (verbatim) |
| `U_iso_A2` | $U_\mathrm{eq}$, mean of the three PCA eigenvalues | Å² | **no** — assigned with no finite check |
| `rms_axes_A` | principal RMS amplitudes $\sqrt{\lambda_1}\ge\sqrt{\lambda_2}\ge\sqrt{\lambda_3}$ | Å | **no** — assigned `undefined` unless `site.rms` is an array |
| `anisotropy` | $\sqrt{\lambda_1/\lambda_3}$ = rms₁/rms₃ | — | **no** — assigned with no finite check; `null` for a zero-spread site |
| `non_gaussianity` | Mardia's multivariate excess kurtosis $(b_2-15)/5$, $b_2=\langle(\mathbf u^\top S^{-1}\mathbf u)^2\rangle$ — rotation-invariant; 0 for a Gaussian, **negative** for a flat-topped or bimodal cloud (a symmetric split site) | — | only when `Number.isFinite(site.nonGaussianity)` |
| `degenerate` | present only when `true` (see below) | — | conditional |
| `zero_spread` | present only when `true`: $\lambda_1 <$ `ZERO_SPREAD_VARIANCE` $=10^{-8}$ Å² (e.g. an `*AVERAGE.rmc6f`); `anisotropy` is then `null` and `non_gaussianity` absent | — | conditional |
| `mixed`, `element_counts` | present only for a mixed-occupancy site: `element` is then the majority species only, and `element_counts` the full tally | — | conditional |

**Silent field dropping.** `U_iso_A2`, `rms_axes_A` and `anisotropy` are assigned unconditionally, and
`roundSig` passes a non-finite value through unchanged: an `undefined` source deletes the key in
`JSON.stringify`, a `NaN` is serialised as `null`, and a `null` (a zero-spread site's `anisotropy`, as
both engines send it) stays `null`. There is no `*_omitted` marker, so an incomplete PCA row can arrive
at the model as `{ref, element}` alone with nothing explaining why; only a zero-spread site says so,
through `zero_spread`. `non_gaussianity` is the only field with an explicit finite guard.

**`degenerate` means rank-deficient, not isotropic.** It is set when the *smallest* eigenvalue is
negligible against the largest:

$$\texttt{degenerate} \iff \frac{\lambda_3}{\lambda_1} < \texttt{DEGENERATE\_RATIO} = 10^{-6}$$

i.e. a flat (planar) or linear displacement cloud, for which the ellipsoid and the analytic
eigen-formulas are unreliable. It does **not** mean "the eigenvalues are nearly equal". The JS worker
(`workers/pcaKde.js`, `DEGENERATE_RATIO` and `degenerate: eigenvalues[2] / largest < DEGENERATE_RATIO`)
and the Python engine (`rmc_toolkits/pca_kde.py`, `bool(ratio[index] < DEGENERATE_RATIO)`) use the same
constant and the same test — they agree exactly.

**The site partition can be synthetic.** When the loaded configuration carries no reference-site or cell
columns, `PcaKdePage.jsx` rebuilds sites by folding every atom into one unit cell and clustering atoms of
the same element within a **user-set distance** (`clusterThreshold`, a 0.4–2.5 Å slider in 0.1 Å steps,
default **1.5 Å**), and the resulting table is flagged `sites.reconstructed`. Moving that slider
re-clusters and **re-numbers** the sites. `pcaContext()` copies `site.referenceNumber` verbatim and does
**not** copy the `reconstructed` flag or the cluster distance, so the model cannot distinguish a real
reference-site partition from a reconstructed one, and the same run can produce different `ref` numbering
in two different chat sessions.

**Ordering:** descending $|$`non_gaussianity`$|$ (a missing value counts as 0), ties broken by
descending `U_iso_A2` (missing values sort as $-\infty$), then truncated to `MAX_SITES = 12` with
`sites_omitted`. The ranking is by magnitude because a symmetric split site is *negative*: before 0.6.0
the signed ranking listed split sites last, where the cap trims first. A fixed `note` string travels
with the block defining every symbol and stating the sign convention (>0 peaked / heavy-tailed or a
minority off-centre component, <0 flat-topped or bimodal), because small models otherwise misread it;
the system prompt repeats the definition and asks the model to call out large $|$`non_gaussianity`$|$
of either sign.

**Code:** `runContext.js` → `pcaContext()`. The ellipsoid math itself is documented in the PCA
Ellipsoid section; nothing is recomputed here — this step is a projection, a sort, and a truncation.
Note that the page's `probability` (ellipsoid percentile) setting does not affect any field copied here.

---

### Step 7 — Average-structure nearest-neighbour distances

**Input:** `structure.basis` (one representative site per reference number, `{el, frac}` with `frac`
fractional in the *conventional* cell), `latticeVectors`, `supercell`. Returns `null` without a basis.

**Math.** Conventional cell matrix (rows, Å): $\mathsf A_{ij} = L_{ij}/\max(N_i,1)$. For basis sites
$p,q$ with fractional coordinates $\mathbf x_p,\mathbf x_q$ and an image offset
$\mathbf n \in \mathbb Z^3$,

$$d_{pq}(\mathbf n) = \left\lVert (\mathbf x_q + \mathbf n - \mathbf x_p)\,\mathsf A \right\rVert
\quad\text{(row-vector convention: } c_k = \textstyle\sum_m \Delta f_m\, \mathsf A_{mk}).$$

For each unordered element pair $(A,B)$ the reported distance is

$$d^{\,\mathrm{avg}}_{AB} = \min_{\substack{p\le q,\ \{e_p,e_q\}=\{A,B\} \\ \mathbf n \in \mathbb Z^3,\ d>10^{-3}\,\text{Å}}} d_{pq}(\mathbf n),$$

with the self-term ($p=q$, $\mathbf n=\mathbf 0$) skipped and any distance $\le 10^{-3}$ Å discarded so
duplicated basis entries cannot produce a spurious zero. Keys are `"El1-El2"` with the two symbols sorted
by `Array.prototype.sort()` — UTF-16 code-unit order, which coincides with alphabetical order for
chemical symbols. Test fixture: an 8 Å box with a $2\times2\times2$ supercell, Na at $(0,0,0)$ and Cl at
$(\tfrac12,0,0)$, gives Na–Cl = 2 Å and Na–Na = Cl–Cl = 4 Å.

**Self-pairs can degenerate into a lattice repeat.** Only the $\mathbf n=\mathbf 0$ image is skipped for
$p=q$. If an element occupies **exactly one basis site**, the only surviving candidates are the
non-zero lattice translations, so `avg_structure_d_A` for that A–A pair is simply the **shortest
conventional-cell lattice translation** — the cell edge in the fixture above — and not a coordination
distance at all. For a low-symmetry or supercell-derived conventional cell this number is meaningless as
a bond length, yet it is handed to the model beside a real $g(r)$ peak and the system prompt invites a
comparison. **Nothing in the context marks such entries.**

**How far the images go** (`context/cellImages.js`, `imageDistances`). The 27 images one cell either way
come first; in most cells they hold the shortest, and what they give is kept to the last digit. In a
strongly oblique cell ($a=2.5$, $b=3$, $c=10$ Å, $\beta=155°$) the nearest partner can lie two cells away.
So the images they leave out are searched next. The lattice is given its short edges: whole multiples of a
shorter edge are taken off a longer one while that shortens it, then the two shorter ones together off the
longest, which changes none of its images. Every image within the shortest distance $r$ found so far is
then visited, layer by layer and row by row: with $\mathbf b_\perp$ the part of $\mathbf b$ across
$\mathbf a$ and $\mathbf c_\perp$ the part of $\mathbf c$ across both, the layers are $|\mathbf c_\perp|$
apart and the rows in a layer $|\mathbf b_\perp|$, so each index runs only over the range that can lie
within $r$, however oblique the cell is. Where a search as far as $r$ would visit more than 27 images, the 27
around the nearest one along the short edges come first and bring $r$ down. A distance found this way counts only where it is shorter by more
than $10^{-10}$ Å (`SAME_DISTANCE_A`), and is given to $10^{-11}$ Å, without the trace its sum leaves.

Two limits keep a faulty file from holding up the page. A lattice whose shortest edge is below 1 Å
(`SHORTEST_EDGE_A`; no crystal has one, and a flat cell ends there) gets the 27 images only. And all the
searches of one structure share an allowance of $10^7$ steps (rows and images) beyond the first 20 of each
(`FREE_STEPS`, `FURTHER_STEPS`), where a crystal asks for a few to some hundred a search; past it, images
farther than one cell either way can be missing.
Thousands of sites at the same position can still slow the search for the shortest bond because
it checks every pair even though it skips zero distances.
`averageStructureBonds` (Step 9) searches the same way, for every bond of the first shell.

**Code:** [`llm/context/pairCorrelations.js`](../../web_app/frontend/src/llm/context/pairCorrelations.js) →
`nearestNeighborDistances()`, `conventionalCell()`, `pairKey()`;
[`llm/context/cellImages.js`](../../web_app/frontend/src/llm/context/cellImages.js) → `imageDistances()`.

---

### Step 8 — $g(r)$ peak extraction

This is the app's own peak finder — it is not RMCProfile output, and it is intentionally crude.

**Input:** one series `(x, y)` from the partials file: $x$ = $r$ in Å (assumed ascending), $y$ = the
partial pair-correlation value as parsed from the CSV (no normalization, no baseline model). Options:
`rMax = 6` Å, `maxPeaks = 2` by default. Since 2026-10-19 (`shells.js`, Step 9) the run's shell
reading asks for the peaks below 8 Å (`PEAK_SEARCH_MAX_A`, up to 8), whose first two are the
context's `gr_peaks_A`; `find_gr_peaks` shows the call's own (`r_max`, `max_peaks`) as `peaks_A`,
a display that does not move the shell; arm A's eye reading of the plot (validation/armA.js,
below 3.2 Å) is the third caller.

**Procedure (`extractPeaks()`).**

1. **Window.** $\mathrm{end} = \min\{i : x_i > r_\mathrm{max}\}$, or the full length if no such $i$ exists.
   If $\mathrm{end} < 5$ the function returns `[]`. Only $r \le r_\mathrm{max}$ is examined.
2. **Smoothing.** A 5-point moving average with truncated (not padded) edges — the window is clipped at
   **both** ends of the analysis window (`j >= 0 && j < end`):

   $$s_i = \frac{1}{|W_i|}\sum_{j \in W_i} y_j, \qquad W_i = \{\,j : |j-i| \le 2,\ 0 \le j < \mathrm{end}\,\}$$

   so the divisor runs 3, 4, 5, …, 5, 4, 3 across the window: 3 at $i=0$ and $i=\mathrm{end}-1$, 4 at
   $i=1$ and $i=\mathrm{end}-2$, 5 in the interior. This is a *uniform-index* filter: its support in Å is
   5 samples spanning $4\,\Delta r$ end to end, whatever the file's $r$ step is (0.08 Å on the test's
   0.02 Å grid). The right-edge samples are not inert — they are the
   $s_{i+1}, s_{i+2}$ comparands for the last candidate peak ($i = \mathrm{end}-3$), and the half-height
   walk runs out to $\mathrm{end}-1$. **A peak sitting just under the $r_\mathrm{max}$ cut is therefore accepted,
   rejected, and widened against edge-biased averages, and is the least reliable peak reported.**
3. **Floor.** $f = 0.15\,\max_i s_i$ over the window. If the window maximum is not $>0$ the function
   returns `[]` (so an all-zero or all-negative curve yields no peaks).
4. **Local maxima.** For $2 \le i \le \mathrm{end}-3$, index $i$ is a peak when $s_i \ge f$ and

   $$s_i \ge s_{i-1},\quad s_i \ge s_{i-2},\quad s_i > s_{i+1},\quad s_i > s_{i+2}$$

   The asymmetry — $\ge$ on the left, **strict** $>$ on the right — means a flat top is reported once at
   its **right-most** index: on a plateau $s_{i+1}$ equals $s_i$, so every plateau index except the last
   fails the strict test. The reported $r$ of a plateau is therefore biased to its **trailing edge**.
5. **Position.** The reported `r` is `x[i]`, the grid abscissa of the maximum of the **smoothed** array —
   not of the raw data, and with **no sub-grid interpolation**. Position resolution therefore equals the
   file's $r$ step (0.02 Å in the test fixtures), and for an asymmetric peak the 5-point average shifts
   the reported maximum toward the heavier flank.
6. **Width.** From the peak index, walk outward while the smoothed curve stays above **half the peak
   value**: `left` decreases while $s_\mathrm{left} > s_i/2$ (stopping at 0), `right` increases while
   $s_\mathrm{right} > s_i/2$ (stopping at $\mathrm{end}-1$); then

   $$\mathrm{FWHM} \approx x_{\mathrm{right}} - x_{\mathrm{left}}.$$

   There is **no baseline subtraction and no interpolation** — the half-height is measured from zero, and
   the crossing is snapped to the grid. Consequences, stated honestly: for overlapping peaks or a curve
   with a raised baseline the walk runs past the true half-height crossing and the width is an
   **overestimate**; in the limit where the curve never falls below half the peak, the reported FWHM is
   the whole window.
7. **Selection.** Peaks are already in ascending $r$; the function returns `peaks.slice(0, 2)` — the
   **first two by distance**, not the two tallest.

**Validation — what the tests actually assert.**
`__tests__/shells.test.js` feeds three Gaussians at 2, 3.5, and 7 Å on a 0.02 Å grid and
asserts that exactly two peaks are found below 6 Å, at $r \approx 2$ and $r \approx 3.5$ Å (to one
decimal place). The width assertion is only a loose bracket, $0.15 < \mathrm{fwhm} < 0.4$ Å, around the
analytic $2.355\sigma = 0.2355$ Å — a $-36\,\%/+70\,\%$ window, so the test does **not** establish
accuracy better than that. A second test adds a $0.3\sin(40r)$ ripple to a peak of height 10 and asserts
only `peaks.length >= 1` and `peaks[0].r ≈ 3` — i.e. that the first reported peak is still the real one.
It does **not** assert that the 15 % floor eliminated every ripple-induced extra peak.

---

### Step 9 — Assembling `context.pair_correlations`

**Input:** the **first** entry in `plotFiles` with `plotKind === 'pdf_partials'` and a non-empty
`plotData.series`. That kind is assigned by file name: `*PDFpartials.csv`,
or a `.csv` with `PDFpartials` in its name and no other ending RMCProfile writes
([run-dashboard.md](run-dashboard.md), Step 2)
(`detectPlotKind()` in `browserData.js`; `detect_plot_kind()` in
[`rmc_toolkits/plots.py`](../../rmc_toolkits/plots.py) implements the identical rule for this branch — see
the last bullet of [Caveats / what this is not](#caveats--what-this-is-not) for the one branch, `stog`,
where the two do diverge). `runPlotFiles` (`copilotRun.js`) hands over the open model's own partials
file only (`modelPartials` in `browserData.js`, the rule of
[bond-geometry.md](bond-geometry.md) Step 5), so another run in the picked folder is never read as this
model's shells; with none there is no `pair_correlations` and no `find_gr_peaks`. In Flask mode none
is handed over until `/api/structure` has named the folder's model.

**Per series:**

1. The series label must match `/^([A-Z][a-z]?)\s*-\s*([A-Z][a-z]?)$/` — two 1- or 2-character element
   symbols separated by a hyphen. This rejects totals columns, unparsed headers, **3-letter symbols**,
   and any labelled or indexed species (`"Fe1-Fe2"`, `"Nb-Nb total"`). Rejected series are skipped
   silently, with no counter.
2. `avg_structure_d_A` = the Step-7 distance for that pair, looked up under the **sorted** key
   `pairKey(el1, el2)`, 3 s.f., when a basis exists.
3. `gr_peaks_A` = the first two peaks of the shell reading (Step 8, below 8 Å) as
   `[{r (3 s.f.), fwhm (2 s.f.)}]`, both in Å (below 6 Å until 2026-10-19: the Demo's Ga–Ga first peak,
   at 7.33 Å, had a first shell but no peak; a FWHM the walk had cut at 6 Å now reaches its crossing).
4. The `pair` field is the **verbatim CSV column label**, in whatever order the file writes it. Because
   the distance is keyed on the sorted pair, the model can legitimately receive
   `{pair: "Se-Ga", avg_structure_d_A: …}` where the distance was stored under `"Ga-Se"`. The two orders
   describe the same unordered pair; only the string differs.
5. `first_shell` = `{mean_d_A, to_A, cn_<B>_per_<A>?}` from the shell reading (below), when a shell
   boundary is found: the shell's mean distance from $r^2 g(r)$, its outer edge, and — with the cell —
   the coordination number of B around A. A shell of two or more resolved peaks adds
   `first_peak_to_A` and `first_peak_cn`: where its first peak alone ends (the minimum between the
   first two) and what it holds (until 2026-10-19 only a split shell joined across a deep trough had
   them). `gap_g_fraction` when the shell is not separated from the next, and
   `cut_at_min_distance: {at_A, g_fraction}` when the pair's closest-approach constraint limits it.
   A joined shell's split by number is not in the context: `find_gr_peaks` gives it (below).
6. The entry is kept only if at least one of `avg_structure_d_A` / `gr_peaks_A` is present.

**The first coordination shell: one reading per pair, per run (`shells.js`, architecture candidate
#6, 2026-10-19).** `shellCatalogue(run)` reads every element-pair series of the partials file once
(both orientations: the reverse of a pair reads the same $g$ with the other density), memoised per
partials data, structure and run settings, and every reader takes the reading from it: this
context, `find_gr_peaks`, the Workbench's questions, the evidence gate, the answer checks
(`cnMatches`), `compute_bond_angles`' refusal (`windowCut`, the cut rule the Workbench asks on) and
arm A+'s cluster windows. A Shell is
frozen: `{centre, partner, label, peaks, window, peaksInShell, meanR, sdR, peakG, cn, reverseCn,
ideal, joined, troughRatio, separated, firstPeak, split, cut, constraint}`. On the 5-point moving average
$\tilde g$ of the partial (normalised to 1 at large $r$, as RMCProfile writes it), one rule per
quantity:

- **search range:** the peaks of Step 8 below 8 Å (`PEAK_SEARCH_MAX_A`, up to 8), the first at
  height $h$; the minimum that closes the shell is sought to $\max(8, r_1 + 3)$ Å
  (`BOUNDARY_REACH_A`). No caller picks the range (before, the context searched 8 Å,
  `find_gr_peaks` $\max(r_\mathrm{max}, r_1 + 3)$, the Workbench $\max(6, r_1 + 3)$);
- the **onset** is the last point before the peak where $\tilde g$ rises above $0.01\,h$; the
  window starts one grid step before it;
- the **boundary** is the first point after the peak that is either a local minimum below
  `SHELL_TROUGH_FRACTION` $= 0.2\,h$ — a shallower dip lies *inside* a split shell, as the Demo's
  two Ta–Se distances (2.52 and 2.74 Å) of one TaSe₆ octahedron — or where $\tilde g < 0.001\,h$
  (a tail decaying into an empty gap: 3.7σ out on a Gaussian shell);
- **rounding:** every window the module returns is rounded to 0.01 Å, then integrated: every CN it
  returns equals `window()`.cn of the window returned with it;
- **the CN integral** is the trapezoid of the linear interpolant of $r^2\max(g, 0)$ (raw $g$) over
  exactly the quoted window, $\mathrm{CN}_{B|A} = 4\pi\rho_B\int_{lo}^{hi} r^2 g_{AB}(r)\,dr$ with
  $\rho_B = N_B/V$ (`elementDensity()`: the element count over the supercell volume), and
  $\mathrm{CN}_{A|B} = \mathrm{CN}_{B|A}\,\rho_A/\rho_B$ (`reverseCn`). Before, the context and
  `find_gr_peaks` integrated from $r = 0$ on the grid and the Workbench over the rounded window; the
  window excludes the $g$ below the onset (~0.1–0.3 % of a shell), so a count can move in the third
  digit (the Demo's Ta–Ta 2.76 → 2.75, Ga–Ta 12.0 → 11.9). The mean distance and spread come from
  $r^2 g$ over the same window:
  $$\bar d = \frac{\int r^3 g\,dr}{\int r^2 g\,dr},\qquad
  \sigma_d^2 = \frac{\int (r-\bar d)^2 r^2 g\,dr}{\int r^2 g\,dr};$$
  the $g(r)$ peak itself sits *below* $\bar d$ for a broad or skewed shell, because $g$ divides by
  $r^2$ (Demo Ta–Ta: peak 2.93 Å, mean 3.00 Å, average-structure distance 3.02 Å — the model had read
  the peak as a 0.09 Å contraction);
- **the first peak alone** (`firstPeak: {window, cn, troughRatio, changesCn}`), only with two or
  more resolved peaks in the shell: from the shell's start to the minimum of $\tilde g$ between the
  first two (the first lowest point on a flat bottom; approved 2026-10-19). There is no fallback: a
  shell of one peak has none. It replaces $[r_1 - w, r_1 + w]$ (w the FWHM of Step 8), whose
  half-height walk reaches into the second peak when the two overlap. *Known answer*
  (`shells.test.js`): 3 + 3 partners at 2.5 and 2.75 Å, σ 0.07 Å each, so the trough between them
  stays at ~40 % of the first peak: the first peak holds 3.03, 3.03 and 2.96 on 0.005, 0.01 and
  0.02 Å grids (3 ± 0.1), $r \pm w$ 3.40, 3.45 and 4.00; at σ 0.08 Å (the trough above half the
  first peak) $r \pm w$ holds the whole shell (5.97) and the minimum still 3.04. On the Demo the
  Ta–Se first peak ends at 2.65 Å and holds 3.25 Se per Ta, against 3.86 in $r \pm w$ = 2.33–2.71 Å:
  the three short bonds of TaSe₆, with the near tail of the broad long-bond peak;
- **the cut sensitivity** (`cut: {earlier, later}`): the window's top 0.2 Å earlier and later
  (`CUT_SHIFT_A`; the earlier never below the shell's start, and an empty window holds 0), each with
  its CN and whether it changes the shell's by the Workbench's margin (`changesCn`: by ≥
  max(0.5, 15 % of the shell's CN), `cnChanges`);
- **separation:** `separated` when $\tilde g/h$ at the boundary (`troughRatio`) is ≤
  `SEPARATION_G_FRACTION` $= 0.02$; **the constraint** (`constraint: {limitA, gFraction, limited}`):
  the pair's closest-approach distance from the run settings (`labelledMinimumDistances`:
  MINIMUM_DISTANCES labelled in RMCProfile's upper-triangle pair order, matched in either order),
  the largest raw $g$ in $(d_{\min}, d_{\min} + 2.5\,\Delta r]$ over $h$, `limited` above
  `CONSTRAINT_LIMIT_FRACTION` $= 0.05$: the peak is constraint-limited, and nothing on its low-r side is
  interpreted (the user's rule, 2026-10-24: "g(r) above 5 % of the peak at the cut"; until then the
  separation's 0.02 decided both). On the Demo no reading moves: Ga–Se 8.7 % at 2.2 Å is limited under
  both fractions, Ta–Se 1.4 % under neither, the other pairs 0; the dev cases have no constraints
  (`shells.test.js`: a constructed Ga–Se cut at 3 % is not limited, at 9 % it is). `find_gr_peaks`' old clause $r - \mathrm{FWHM}/2 \le d_{\min} + 0.05$
  Å is dropped: a sharp peak on a fine grid whose half maximum lies just above the constraint, with
  $g$ at ~1 % of the peak there, is not cut (`shells.test.js`). Dropping it changed nothing the model
  sees on the Demo or the dev cases (the dev cases have no run settings);
- **a split shell cut at a deep trough** (the 2026-10-14 review's L1, approved for batch 1): when the
  two bond lengths of a distorted polyhedron are well resolved, the trough between them is deep
  (a Jahn–Teller CuF₆, 4 × 1.93 + 2 × 2.25 Å at σ 0.05 Å: $\tilde g$ falls to 12 % of the first
  peak), and the first boundary cuts the polyhedron (CN 4, the long bonds read as "the next
  shell"). With the densities, each later peak within `SPLIT_SHELL_REACH_A` $= 0.5$ Å of the first
  is closed at its own boundary (the same rule, against its own height); the furthest whose summed
  CN over the rounded window matches an ideal polyhedral count (`IDEAL_COORDINATION` = 4, 6, 8, 12)
  within half an atom (`cnMatches`, `CN_MATCH_TOLERANCE`), in either direction
  ($\mathrm{CN}_{B|A}$, or $\mathrm{CN}_{A|B}$ with the centre's density), joins the shell
  (`joined`); its first peak alone ends in the trough, and the Workbench offers it as *First peak
  only* and asks before an analysis runs in it. Bond-length splits of distorted polyhedra are
  0.1–0.4 Å; the next coordination shell lies a sizeable fraction of the bond further out, and a
  summed count that is no polyhedron (4 + 3) is never joined;
- **Known limit (F5, decided 2026-10-19): a split M₃/M₄ cluster shell does not join.** A metal
  triangle or tetrahedron whose edges a distortion splits (1 + 1, 2 + 1) sums to CN 2 or 3, and a
  join needs an ideal polyhedral count, so the shell stays cut at its first trough and reads the
  short edges only. Accepting 2 and 3 as ideal counts was tried on the Demo and every dev case and
  left out. It helps no case and breaks one: on dev-cell-wrap it joins the V–V dimer bond
  (2.245 Å) to the inter-dimer distance (2.775 Å), so the clusters read "no clusters: extended
  network" instead of rigid V dimers, and arm A+ falls from 1.00 to 0.83 there
  ([the evidence](#f5-evidence-accepting-cn-2-and-3-as-ideal-cluster-counts));
- **a joined shell's split by number** (`split: {parts, longMinusShort, longMinusShortSe,
  direction}`, plan item 4.2, approved by the manager on the user's delegation, 2026-10-19), only
  for a joined shell (null otherwise). Its parts are cut at the minimum of $\tilde g$ between each
  two successive resolved peaks in the shell (the first cut is the first peak alone's, so the first
  part is `firstPeak`'s window), the last part ending at the shell's boundary; every edge is
  rounded to 0.01 Å, as every window. Each part `{window, cn, reverseCn, share, meanR, sdR}` has its
  CN integrated over exactly its window, so the parts sum to the shell's CN and their shares to 1,
  and its mean distance and spread from $r^2 g$ over it, as the shell's (whose mean is the parts',
  weighted by their shares). `longMinusShort` is the last part's mean minus the first's;
  `longMinusShortSe` $= \sqrt{s_1^2/n_1 + s_k^2/n_k}$, $s$ a part's spread and $n$ its bonds in the
  box (the centres' count × its CN, halved for a same-element pair): the configuration's sampling
  error with the bonds taken as independent — an over-estimate where one atom's displacement
  lengthens one bond as it shortens another, as a moving octahedron centre does — and not the fit's
  uncertainty. `direction` is the count the join decided by, which `find_gr_peaks` says the parts
  in: 'forward' ($\mathrm{CN}_{B|A}$ is ideal, or there is no other) or 'reverse'
  ($\mathrm{CN}_{A|B}$). **Three or more parts (2 + 2 + 2):** every part is reported, and long −
  short is the longest minus the shortest. In the E⊗e Jahn–Teller problem an octahedron's
  distortion is a point $(\rho, \varphi)$ of the $(Q_3, Q_2)$ plane: $\varphi = 0$ is a 4 + 2
  elongation, $60°$ a 2 + 4 compression, and between them the bonds come in short, medium and long
  pairs (2 + 2 + 2, as in LaMnO₃). Long − short lies between $\rho\sqrt3/2$ (either end) and $\rho$
  (the middle), so it measures the amplitude whatever the mix, and the shares show the mix;
  "short against the rest" would read a 2 + 2 + 2 octahedron as a 2 + 4 compression with long −
  short $(m + l)/2 - s$. **Why only a joined shell:** there a deep minimum (below 20 % of the first
  peak) separates the parts, so each holds one bond group up to its tails. Peaks that overlap
  without one are cut through both groups (the Demo's Ta–Se, its trough at 48 % of the first peak:
  3.25 + 2.75 for 3 + 3), and a resolved peak can hide a group in its flank (dev-offcentre's Nb–O
  reads 0.89 + 5.11 for an off-centred centre's 1 + 4 + 1): such a shell keeps its first peak alone
  and its note, and no split. *Known answers* (`shells.test.js`): 4 × 1.93 + 2 × 2.25 Å at σ 0.05 Å
  on 0.005, 0.01 and 0.02 Å grids gives 4 + 2 (shares 2/3 and 1/3 within 0.005), each mean and long
  − short (0.32 Å) within 0.002 Å — the means are moments of $r^2 g$, not grid positions, and the
  tails cut at the minimum and below the onset lie 3σ out (~0.1 % of a part, < 0.0005 Å on a mean);
  2 + 2 + 2 at 1.95, 2.12 and 2.32 Å (σ 0.03 Å) gives three thirds and 0.37 Å; 1 + 0.5 F per Cu
  with Cu four times as dense is joined by the reverse count and said as 4 + 2 Cu per F. **The
  cut's bias:** as the parts overlap, each part's tail beyond the minimum pulls its mean toward the
  other's, the long part's more, so long − short reads high: +0.001–0.0017 Å at σ 0.07 Å (0.5 % of
  0.32 Å) and +0.006 Å (2 %) at σ 0.085 Å, where the trough reaches 20 % of the first peak, the
  most the join takes. **The sampling error:** over 300 synthetic configurations of 216 octahedra
  (independent bond lengths at σ 0.05 Å, histogrammed as the dev cases' partials are), (long −
  short − 0.32)/error has mean 0.06, sd 0.96 and 95 % coverage 0.953. At σ 0.07 Å the cut's bias
  is about half an error at 216 octahedra (coverage 0.93) and three quarters at 1,000 (0.87): there
  the error understates the total. **Noise:** a noise maximum on a peak's flank is a resolved peak
  to the peak finder (its 15 % floor has no prominence test), so it adds a part, as it moves the
  first peak alone: at σ 0.07 Å in 9 of 400 configurations of 216 octahedra, in none of 400 of
  1,000 or at σ 0.05 Å. The Demo joins no shell. dev-jahn-teller's Cu–F reads 3.98 F per Cu at
  1.929 Å + 2.01 at 2.251 Å, long − short 0.321 ± 0.0043 Å (planted 0.32; the maxima of g are
  0.31 apart);
- **`ideal`:** the ideal count $\mathrm{CN}_{B|A}$ matches (`cnMatches`), or null.

`window(centre, partner, [lo, hi])` reads a caller's window (as given, not rounded) against the
shell: its CN over exactly that window, what it `holds` ('whole', 'part', 'more' — the whole shell
and beyond its boundary — or 'apart') and its CN-margin reading, `cnMargin.cut` (`cnMarginCut`: the
window overlaps the shell and holds fewer partner atoms than the whole shell by ≥ max(0.5, 15 % of
its CN), `cnChanges`).

**One cut rule** (`windowCut(reading, counts)`; approved by the user, 2026-10-19). Whether a bond
window cuts its shell is decided once, for the Workbench's question before an analysis runs
(`clarify.js`, without counts) and for `compute_bond_angles`' refusal (with the bond-angle engine's
`coordinationSummary` for the A–B window). Where the window meets a shell with a CN, the CN margin
decides (`rule: 'cn-margin'`), whatever the counts. Only where the run reads no shell to compare the
window with — no partials file, no closed shell for the pair, no density for a CN, or a window
apart from the shell — do the counts decide, as they did for every window until then
(`countsCut`, `rule: 'counts'`: more than half the central atoms unbonded, `UNBONDED_APEX_FRACTION`,
or fewer than 60 % with the most common count, `MODAL_COORDINATION_SHARE`). A window apart from the
first shell falls back because the module reads first shells only: it cannot say whether such a
window cuts a later shell, and its counts can (the Demo's Se–Ta–Se 3.5–4.5 Å, a later shell with
43 % at the modal 4, and Se–Ga–Se 2.9–3.6 Å, 99 % unbonded, are refused). Without counts nothing
decides (`rule: null`). `whole` says whether the window's count stands for the whole shell: its CN
within the margin of the shell's either way (a window holding more than the shell by the margin is
not cut, and not the shell's count either); with no shell, not cut by the counts; never a window
apart from the first shell. *Known answers* (`shells.test.js`, `copilotTools.test.js`):
dev-offcentre's whole Nb–Nb shell (CN 5.46, 52 % at the modal 5: it runs into the next shell) is not
refused; a sub-shell first peak is refused unless the user chose it — the Demo's Ta–Se (3.25 of 6,
72 % at the modal 3) and dev-jahn-teller's four short Cu–F (3.98 of 6, 92 % at 4); the top 0.2 Å
early within the margin runs (the Demo's Ga–Ga, 11.2 of 11.9, 52 % at 12). On every natural window
of the dev cases and the Demo the Workbench asks exactly where the tool refuses;
`validation/run.js shell-cuts` tabulates them beside the counts rule
([copilot-validation.md](copilot-validation.md), protocol 2026-10-19.18): on the 149 windows of the
decision record 15 change verdict (11 no longer refused, 4 refused now).

Demo checks: Ga 3.99 Se, Ta 6.00 Se, Se 12.0 Se, and Ta 2.75 Ta (the intracluster 3 with the Ta–Ta
gap at 3.3–4.0 Å not empty). `shellReading.test.js` checks every reader against the catalogue on the
Demo and the dev cases.

**Cap:** at most `maxPairs = 10` accepted entries (the loop breaks once 10 have been pushed); the function
returns `null` if none. Nothing records how many pairs were dropped at this stage.

**Why both numbers travel together.** $d^{\,\mathrm{avg}}_{AB}$ is what the *average* structure says the
first-neighbour distance is; the $g(r)$ peak is what the *instantaneous* configuration says. A peak
displaced from — or split around — $d^{\,\mathrm{avg}}$ is exactly the short-range correlation that an
average structure cannot express, and pairing them is the whole point of this block. (Except for the
single-basis-site self-pairs of Step 7, where $d^{\,\mathrm{avg}}$ is a lattice repeat and the comparison
is meaningless.)

**Code:** `pairCorrelations.js` → `pairCorrelationsContext()`, over `shells.js` → `shellCatalogue()`.

#### F5 evidence: accepting CN 2 and 3 as ideal cluster counts

This was an experiment on main at a24dfdd and was not committed. `shells.js` was given the ideal set
{2, 3, 4, 6, 8, 12}. The shell of every cluster element was read on the Demo and the dev cases, and
arms A, A+ and D were run on dev. The test split was not run. The manager decided on the user's
delegation (2026-10-19) to leave the join as it is; the user may reopen it
(`validation/findings/decisions/2026-10-19-f5-shell-join.json`).

| Shell | Today (ideal 4, 6, 8, 12) | With 2 and 3 accepted | Is the join the cluster's edge? |
| --- | --- | --- | --- |
| dev-cell-wrap V–V | peaks 2.245 and 2.775 Å; window 2.17–2.35 Å, CN 1; clusters: V dimers, rigid (stiffer bonds) | **joins** both peaks: window 2.17–3.12 Å, CN 2, ideal 2; clusters: "no clusters: extended network" | **No.** The dimer bond is the 2.245 Å peak; 2.775 Å is the next V–V distance, between dimers. |
| dev-breathing Mo–Mo | window 2.39–3.21 Å, CN 2.00, ideal none | ideal 2; no join; window unchanged | — (it reports the same) |
| Demo Ta–Ta (Ta₄ tetrahedra) | window 2.65–3.33 Å, CN 2.75, ideal none | ideal 3; no join; window unchanged | — (it reports the same) |
| dev-jahn-teller F–F, dev-symmetry-lowering Ta–Ta | CN 4.00 and 6.00, already ideal | unchanged | — |

- **Arms on dev:** arm A and arm D are unchanged. Arm A+ changes once: dev-cell-wrap falls from 1.00
  to 0.83, losing the rigid V cluster to the extended-network join. Every other cluster window is
  identical.
- **Disclosure:** the experiment's builder saw a structure helper in the generator library that only
  a held-out case uses. That helper is sealed since #104. The table is evidence for a decision, not
  a tuned rule.

---

### Step 10 — Per-dataset residuals (`context.datasets`)

**Input:** all `plotFiles` with a truthy `plotKind` other than `r_value` (R-value logs are convergence
data, not fitted datasets — asserted in the tests). Two upstream filters decide what can ever reach here:

- **STOG files never appear.** `Dashboard.jsx` builds its file list with
  `isDashboardPlotFile = (file) => file.plotKind && file.plotKind !== 'stog'`, so `.gr`/`.sq`/`.fq`
  datasets are dropped *before* `allPlotFiles` exists. `datasetContext()` would happily accept them —
  and the unit-test fixture contains a `stog` entry — but the running app can never produce one.
- **Hidden plots still count** (Step 1): `datasets` is built from the unfiltered list, so a plot you
  hid on the Dashboard is still described to the model.

**Output per file:** `{kind, title?, rwp?}`, where `title` is included only when it differs from `kind`,
and `rwp` is `plotData.metrics.rwp` at 3 s.f.

**Which kinds actually carry an `rwp`.** `plotDataFromText()` in `browserData.js` computes
`metrics.rwp` **only** for `kind ∈ {xpdf, npdf, xray_sq, neutron_sq, bragg}` **and** only when the parsed
CSV has at least 3 columns. RMCProfile writes those CSVs as $(x, y^{\mathrm{calc}}, y^{\mathrm{expt}})$ —
`Q, F(Q)_RMC, F(Q)_Expt`, `r(A), X_ray-calc, X_ray_exp_renorm` — so by default column 2 is the RMC
calculation and column 3 the experiment; a header that names both roles (`/exp|obs/i` vs
`/calc|rmc|fit/i`) overrides that order (`rwpColumns()`, mirrored by `rwp_columns()` in Python). `pdf_partials`,
`exafs_q`, `exafs_r` (and `r_value`, which is excluded anyway) never have one, so in a real run most
`datasets` entries are `{kind}` or `{kind, title}` with no residual — their absence is not an error.

The metric is computed by `fitRwp()` → `rwp(x, observed = y^expt, fitted = y^calc)` in `browserData.js`;
the Python equivalent is `fit_rwp()` → `rwp()` in [`rmc_toolkits/parsers.py`](../../rmc_toolkits/parsers.py).
**Both compute the same unweighted quantity over the rows finite in both columns, normalized by the
experiment:**

$$R = \sqrt{\frac{\sum_i (y^{\mathrm{calc}}_i - y^{\mathrm{expt}}_i)^2}{\sum_i (y^{\mathrm{expt}}_i)^2}}$$

with no weights $w_i$ — despite the name `rwp`; the system prompt says so ("an unweighted R-factor for
one dataset, normalized by the experimental data"). Treat it as a relative goodness indicator between datasets of the same run, not as a
Rietveld $R_{wp}$. **Undefined cases:** when no row is finite in both columns, or
$\sum_i (y^{\mathrm{expt}}_i)^2 = 0$, both implementations return the unavailable sentinel
`None`/`null` (never `0`, which would read as a perfect fit). `datasetContext()` keeps `rwp` only when it
is finite, so such a dataset reaches the model as `{kind, title?}` with **no `rwp` key** — an `rwp: 0`
entry cannot be produced by an undefined metric.

A file named `<stem>_FT_XFQ<n>.csv` (`xpdf`) is RMCProfile's Fourier transform of the X-ray F(Q)
it fits, and carries `same_measurement_as: "XFQ<n> (its Fourier transform)"`.

**Partial weights (`context.partial_weights`).** For each radiation the run fits — X-ray when a
`.dat` block name contains `XRAY` or an `xpdf` / `xray_sq` file exists, neutron for `NEUTRON` or
`npdf` / `neutron_sq` / `bragg` — the Faber–Ziman weight of every partial in the total,

$$w_{ab} = (2-\delta_{ab})\,\frac{c_a c_b f_a f_b}{\left(\sum_i c_i f_i\right)^2},\qquad
\sum_{a\le b} w_{ab} = 1,$$

with $c$ the atom fractions from the element counts, $f = Z$ for X-rays (the $Q\to0$ limit) and
$f = b_\mathrm{coh}$ for neutrons (`COHERENT_B_FM`, the same NIST table as
`rmc_toolkits/scattering.py`; real part for B, Cd, Dy, Eu, Gd, In, Sm), sorted by $|w|$, 2 s.f.
(`scatteringWeights.js` → `partialWeights()`). GaTa₄Se₈ under X-rays: Ta–Se 0.45, Ta–Ta 0.24,
Se–Se 0.21, Ga–Ta 0.051, Ga–Se 0.048, Ga–Ga 0.0027 — anything the run says about Ga rests on ~5 % of
the signal. An element without a tabulated amplitude drops that radiation's block.

**Code:** `runContext.js` → `datasetContext()`, `partialWeightsContext()`; `browserData.js` →
`plotDataFromText()`, `rwpColumns()`, `fitRwp()`, `rwp()`.

---

### Step 11 — Convergence series (`context.convergence`)

**Input:** `rValueFile.plotData.series[0].y` (the charted last column), and `rValueFile.plotData.chiTerms`
— every χ² term of the logs and their total (run-dashboard.md, Step 4d) — for the verdict.

**What the values are.** RMCProfile's `<stem>-NN.log` files are read by `readChi()` in
`browserData.js` (mirroring `read_chi_log()` in Python): skip the first 2 lines, keep only data rows with
exactly as many tokens as line 1 names, drop an unterminated final line (a row RMCProfile is still
writing), and take the **last column** of each row — a row with a non-finite χ² (`NaN`, `Inf`, Fortran
`****`) is **kept as `NaN`**, never dropped (run-dashboard.md, Parsing Step 4d). The dashboard then stores
$y_k = \ln\!\left(\max(\chi_k, 10^{-12})\right)$ — the natural log, with a hard floor of $10^{-12}$ on the
raw $\chi$ before the log, so a $\chi$ of exactly 0 maps to $\ln(10^{-12}) \approx -27.63$ rather than
$-\infty$ — and $y_k = $ `NaN` for a non-finite $\chi_k$.

**How the logs are combined.** `combineRValueFiles()` in
[`browserData.js`](../../web_app/frontend/src/browserData.js) (called by `Dashboard.jsx`) **concatenates**
the log-transformed series of the visible R-value logs **of one run** — the logs sharing the folder and
stem of the structure file (else the first stem), as Flask's `related_r_value_logs()` does — and
re-indexes $x$ as $0,1,2,\dots$; `final_chi_r` is taken from the *last* parsed file of that run. Logs of
other runs in the folder are never spliced in (they used to be, in static mode, which fed the model
another run's `final_chi_squared` and tail slope). The order is `comparePlotFiles`: first by `plotOrder` index of `plotKind`, then — for
names matching `/^(.+)-(\d{2,})\.log$/` — by lower-cased stem and then by the **numeric log sequence
number**, and otherwise by a numeric-aware `localeCompare` of the file name.

Three early-return branches make the concatenation conditional. `combineRValueFiles()` returns
`rValueFiles[0]` **unchanged** when

1. there is only one R-value file, **or**
2. no file has any of `sourceFile` / `plotData` / `parseError`, **or**
3. **any** file has a `sourceFile` but neither `plotData` nor `parseError` — i.e. it is still being
   parsed, which is routine during a Live Data refresh.

So while a sibling log is mid-parse, the assistant's `convergence` block reflects **only the first log**,
not the concatenation, and it silently switches back to the full concatenation on the next poll. If no
file parses at all, the result carries a `parseError`, `seriesStats()` returns `null`, and the
`convergence` block is absent entirely.

So "step" = one log line (one save/print period), across restarts — it is **not** an RMCProfile move
count, and the concatenation assumes the logs are in chronological order.

**Statistics on the full series** (before any downsampling — this is deliberate):

$$\mathrm{nSteps} = N,\quad \mathrm{first} = y_0,\quad \mathrm{last} = y_{N-1},\quad
\min_k y_k,\quad \max_k y_k$$

of the charted column. `first`/`last` are the raw end values (a non-finite latest value serializes as
`null` — visible, not hidden); `min` and `max` use only the finite values, in one pass (no argument
spread). When any value is non-finite the block also carries `non_finite_steps` (the count) and a
`non_finite_note` telling the model those rows are a blown-up run, not missing data. On output,
`n_steps` is the **exact integer point count and is never rounded**; `first`, `last`, `min`, `max` are
3 s.f.

The block also carries `watchdog_status` — the dashboard's verdict on **every χ² term and their total**
(`judgeRun()`, Step 14; the user's rule of 2026-10-24) — and `last_10pct`: `rows` (the window), and for
the `total` (when the logs name their terms) and each non-zero term under `terms` (labelled by its header,
repeats numbered: `Curvature #3`) its fitted ln χ² `change` across the window, the `noise_sd` about the
fit and the `trend` (2 s.f.; −0.1 ≈ a 10 % χ² drop), with `zero_terms` counting the terms that are 0 in
every row (constraints not in use). On the Demo: `rows` 227; F(Q)_1 −0.016 (noise 0.0015) and X_ray_(R)1
−0.12 (0.0027) falling, Curvature #3 −0.073 (0.025) and #5 −0.098 (0.05) flat, the total −0.074 (0.024)
falling, four zero terms. Without the recent change the model read the demo's still-falling 48-point
trace (−0.11 over the last tenth) as a plateau and called the run converged. Until 2026-10-24 the block
judged the charted column alone and carried `recent_slope_per_step` (the last 20 %'s slope) and
`change_over_last_10pct` (an endpoint difference) instead of `last_10pct`.

**Downsampling (`downsampleSeries`).** Uniform-stride resampling to at most `HISTORY_POINTS = 48` points
that always retains the endpoints:

$$\mathrm{step} = \frac{N-1}{P-1}, \qquad \tilde y_i = y_{\,\mathrm{round}(i\cdot\mathrm{step})},\quad i = 0,\dots,P-1$$

for $P = 48$ (or fewer, see Step 12). Series with $N \le P$ pass through at full length. Every retained
value is rounded to 3 s.f. This is *decimation, not averaging* — no local minimum between kept indices
survives, which is why the min/max/slope statistics are computed on the full series first.
(`HISTORY_POINTS` is also the default argument of the exported `downsampleSeries`.)

**Also emitted:** `quantity` — with the logs' terms, `"ln chi^2 per .log row (natural log; lower is
better). history, first, last, min, max: the last .log column 'X_ray_(R)1', one fit term (the
dashboard's chart); last_10pct: every chi^2 term and their total"`; without them (a log that names no
columns), `"ln of the chi^2 in the last .log column 'X_ray_(R)1' (natural log; lower is better) — one fit
term of the run, not a total"` (the column name comes from the log header, `plotData.chiColumn`, and is
omitted when the log has none) — `column` (that header name), and
`final_chi_squared` = `plotData.metrics.final_chi_r`, the **un-logged** last value of that column, so
$\mathrm{last} = \ln(\text{final\_chi\_squared})$ up to rounding. The series is **one term** of the
fit (in the demo run the X-ray real-space χ²; the reciprocal-space `F(Q)_1` term is not included), which
is why the context names it rather than calling it the run's goodness of fit.

> **Naming (trust the code).** Three labels attached to this data:
>
> 1. **One term, named.** Every producer labels the series $\ln(\chi^2)$ of the named log column
>    (`CHI_HISTORY_Y_LABEL = 'ln(χ²)'`, title `χ² history: X_ray_(R)1`), and the context says the same;
>    only the historical metric key `final_chi_r` keeps the old name. The column is one fit term (in the
>    demo run the X-ray real-space χ²), not the run's total χ².
> 2. **`rwp` is not weighted** (Step 10), despite its name; the system prompt says so.
> 3. **The x-axis is not a move count.** The index is one point per log row, concatenated across
>    restart logs (`combineRValueFiles()` sets `x = 0,1,2,…` and the plot label is `'Time steps'`), and
>    `SYSTEM_PROMPT` ([`llm/prompts/system.js`](../../web_app/frontend/src/llm/prompts/system.js)) tells
>    the model so ("versus log rows (one per save period)"). The move counters in
>    `configuration_optimization` (Step 3) are the only move numbers in the context.

**Code:** `runContext.js` → `convergenceContext()`, `trendContext()`, `downsampleSeries()`, `seriesStats()`;
`watchdog/heuristics.js` → `judgeRun()`;
`Dashboard.jsx` → `combineRValueFiles()`, `comparePlotFiles()`, `rValueLogParts()`.

---

### Step 12 — The character budget (`contextToJson`)

**Input:** the assembled context object and a budget, default `CONTEXT_CHAR_BUDGET = 6500` **characters**
(6000 until 2026-10-24: the convergence block's `last_10pct` added 486 characters on the Demo, 5,647 →
6,133, which the old budget would have taken from its second g(r) peaks)
(not tokens; ~1.8k tokens). Serialization is `compactJson()`: `JSON.stringify(context, null, 1)` with
every array of plain values, and then every object of plain values (and such arrays), collapsed onto
one line — about half the length of one value per line, and still valid JSON (a bracket or brace
followed by a line break never sits inside a JSON string). Both demo-like runs (GaTa₄Se₈ 250 K,
GaNb₄Se₈ 5 K) fit with no trim at ~5,000 characters.

**Trim ladder.** Each step is applied only if the current serialization still exceeds the budget:

| Order | Condition | Action | Bookkeeping |
|-------|-----------|--------|-------------|
| 1 | any pair has >1 `gr_peaks_A` | keep only the first peak per pair | **none** |
| 2 | `symmetry.ladder.length > 2` | keep first + last rung | `ladder_rungs_omitted` |
| 3 | `convergence.history.length > 24` | re-downsample to 24 points | **none** |
| 4 | `convergence.history.length > 12` | re-downsample to 12 points | **none** |
| 5 | `pca_displacements.sites.length > 6` | keep top 6 (most non-Gaussian) | `sites_omitted` (accumulated) |
| 6 | `pca_displacements.note` present | drop the explanatory note | **none** |
| 7 | `symmetry.sites.length > 8` | keep top 8 (most displaced) | `sites_omitted` (accumulated) |
| 8 | `datasets.length > 12` | keep first 12 | `datasets_omitted` |

**Only half the ladder is recorded.** The trims that discard whole *ranked entries* — ladder rungs, PCA
sites, symmetry sites, datasets — write an `*_omitted` count. Dropping a pair's second $g(r)$ peak,
re-downsampling the history (twice), and dropping the PCA `note` record **nothing**: the context simply
arrives with less evidence and no marker. (The function's own header comment claims every truncation is
recorded; the code disagrees, and the code is what runs.)

**The history re-downsample is nested.** Rows 3 and 4 call
`downsampleSeries(c.convergence.history, …)` on the array `convergenceContext()` already produced — the
48-point, already-3-s.f.-rounded trace, not the source series. The resulting 24- and 12-point traces are
therefore a decimation of a decimation: a strict subset of the 48 kept indices, generally *not* the same
indices a single uniform resample of the full $N$-point series to 24 or 12 would pick, and the values
carry the earlier rounding.

The rationale is visible in the order: the *least* essential redundancy goes first (a second $g(r)$ peak,
intermediate ladder rungs), the ranked evidence blocks are trimmed from the bottom of their own ranking
(rows 5 and 7 exploit the sorts of Steps 5–6), and the flat dataset list is the last resort. Rows 3–4
contain the function's only early return: if the budget is met before either history trim, the current
JSON is returned immediately.

**This is best-effort, not a guarantee.** Several sections are *never* trimmed — `structure`,
`configuration_optimization`, `run_settings` (including a long `min_distances_A` map for a many-element
system), the `convergence` summary statistics, and the pair list itself (only extra peaks are dropped,
never whole pairs). A pathological run can therefore exceed 6,500 characters after all eight steps. The
tests assert the budget holds for a 30-dataset, 50,000-step fixture and that a forced budget of 10
characters triggers every trim step in order, but no test asserts the budget is met unconditionally.

**Code:** `runContext.js` → `contextToJson()`.

---

### Step 13 — Message assembly (what the request body actually contains)

**Copilot** (`buildCopilotMessages()` in
[`llm/prompts/copilot.js`](../../web_app/frontend/src/llm/prompts/copilot.js)), in order:

1. `system`: `copilotSystemPrompt()` — the fixed `SYSTEM_PROMPT` from
   [`llm/prompts/system.js`](../../web_app/frontend/src/llm/prompts/system.js), then `TOOL_RULES`,
   `REFERENCE_RULES`, `EVIDENCE_RULES`,
   `ASK_RULES` (when `ask_user` is offered), the skills index (when `read_skill` is: each skill's name
   and description), `VIEW_RULES` (with the view tools; else the compute-only sentence) and the
   `OUTCOME_RULE` (Step 17). Without tools it is `COPILOT_PROMPT_NO_TOOLS` (`SYSTEM_PROMPT` and the
   Outcome rule). There is no run data in it, but it carries hard numeric interpretation rules (below).
   With the turn's method `'off'` (the validation's arm C, plan item 1.8;
   [`llm/copilot/method.js`](../../web_app/frontend/src/llm/copilot/method.js)) it holds no
   `EVIDENCE_RULES` and no skills index, `TOOL_RULES` and `ASK_RULES` lose their method sentences
   (`METHOD_SENTENCES`), and `SYSTEM_PROMPT`'s ground rules their inference parts (`GROUND_RULES`
   in `system.js`, each part a definition, an inference or conduct; the tool-free prompt too); the
   tools' descriptions and checks lose their method advice
   ([copilot-validation.md](copilot-validation.md#arm-c-the-copilot-without-the-method)).
2. `user` — `"Context for this RMC modeling run:"` followed by ```` ```json … ``` ```` containing
   `contextToJson(context)`. The fence exists so the model can distinguish data from instructions.
3. `assistant` — a fixed one-line acknowledgement.
4. the last `HISTORY_MESSAGES = 8` memory messages (`slice(-8)`: 8 *messages*, i.e. 4 exchanges).
5. `user`: the question you typed.

Then, within the question, the tool exchange (Step 17): one `assistant` message with `tool_calls` per
round, and one `tool` message per call.

**What "memory" contains.** The turns live in `useCopilot`'s state: never persisted, and cleared on
reload, on *New conversation*, and when another run opens (`runKey`). `useCopilot` hands each
turn the conversation so far as `[{ question, answer }]` (`turnHistory`), and the turn module
([`llm/copilot/turn.js`](../../web_app/frontend/src/llm/copilot/turn.js)) sends each earlier
question with its **final answer text** only, an answer over `MEMORY_ANSWER_CHARS` (2,000)
compacted to its sentences with numbers and its Outcome line.

- Tool calls, tool results and chain-of-thought (`reasoning` / `reasoningMs`) are **never re-sent**.
  The model re-runs an analysis it needs again.
- A question whose turn produced no answer (an empty or failed reply) is dropped together with it, so
  memory never holds two user messages in a row.
- A stopped turn keeps its partial text, marked "(Interrupted before the answer was finished.)".
- **A new configuration of the same run** (`configKey`: a Live Data save, or a Load of the same
  folder, that brings a new `.rmc6f`; notation.md §3c) is not a new run, so the conversation stays
  on screen. Each question remembers the configuration it was asked under; the dock draws a divider
  where that changes (*New configuration saved — earlier answers were about the previous one*,
  `configurationBreaks`), and `turnHistory` sends only the questions asked under the current
  configuration since the last change. The first question after a save is therefore sent with no
  memory, exactly as a fresh conversation's first request, and the model never reads an answer about
  the previous configuration as current. An answer still running at the save was asked about the
  previous configuration (its run was captured then): the divider follows it.

The full context is **re-sent with every request**, which is why old turns can be dropped cheaply.
The request body is `{model, messages, temperature, stream: true}`, plus `tools` and `tool_choice`
when analyses are on. `temperature` comes from settings (default **0.2**). For an Ollama server the
same messages and tools go to its native `/api/chat` instead, with `options: {temperature, num_ctx,
num_predict}` and no `tool_choice` (the native API has none). The final request of a turn that
used its analysis budget (`tool_choice: 'none'`) goes to Ollama with no tools at all (the model
port, `provider/model.js`; Step 16, Step 17 *The context window*).

#### Numeric rules the system prompt asserts (no code backs them)

These shape every answer but appear nowhere in the pipeline above, and nothing in the codebase enforces
or cites them. Quoted from `SYSTEM_PROMPT`:

| Assertion | Prompt text (abridged) | Code backing |
|---|---|---|
| Rwp acceptability band | "typical acceptable RMC fits land around 0.01-0.10, but the threshold is dataset-dependent" | **none** — no threshold exists in code; and the quantity is unweighted (Step 10) |
| `accepted_moves_per_atom` rubric | "single digits mean the configuration is lightly sampled … tens or more indicate a well-sampled run" | **none** — the value is only computed, never compared |
| Ladder → displacement heuristic | "the tolerance where a higher-symmetry group first holds approximates the mean static displacement" | **none** — an interpretive rule of thumb, not a derived relation |

Treat all three as prompt-level assertions from the app author, not as validated results. They are listed
in the parameters table below for completeness.

**Watchdog** (`buildWatchdogMessages()`): the same system prompt plus one user message containing
`JSON.stringify(stats)` (Step 14) — introduced as the ln of the total χ², the sum of every χ² term of the
.log, with the terms still moving named (`of: 'total'`, since 2026-10-24), or, for a log that names no
columns, as the ln χ² of the named fit term (`chiColumn`, e.g. `X_ray_(R)1`, "one .log column, not the
total") when the column is known — the heuristic label, the
previous label if any, and a demand for
exactly one line of the form `` `STATUS: improving|converged|stalled|diverging — <one short sentence
citing a number>` ``. **This payload is not fenced** — unlike the chat context, the stats JSON is
interpolated into the middle of an English sentence, so the data/instruction separation the chat path
argues for is not applied on the watchdog request path. (The payload is five numbers, so the risk is
small, but the asymmetry is real.) The message also discloses both the current heuristic label and the
previous one to the model. Sent non-streaming at `temperature: 0`. The reply is parsed by

```js
/STATUS:\s*(improving|converged|stalled|diverging)\s*[—–-]?\s*(.*)/i
```

returning `{status, note}` or `null`. **The parsed `status` is not used to set the badge** — only the
`note` is (see Step 15).

---

### Step 14 — Convergence heuristics (the statistics)

Source of truth: [`llm/watchdog/heuristics.js`](../../web_app/frontend/src/llm/watchdog/heuristics.js).
These are pure functions over the $\ln\chi^2$ arrays; they work with **no model connected at all**.
The watchdog badge, `assess_convergence`, the context's `watchdog_status` and `last_10pct` (Step 11) and
the answer check on "converged" (Step 17) read the one verdict.

**What is judged (the user's rule, 2026-10-24).** Every χ² term of the `.log` and their total: a run is
converged only when **no term and not the total is still falling beyond its noise over the last tenth of
the run**. `chiSeries(plotData)` takes the terms from `plotData.chiTerms` (run-dashboard.md, Step 4d),
labels repeated header names apart (`termLabels`: `Curvature #1 … #6`), and reads the row the last log
starts at from its `segments`; logs that name different terms give the total beside the charted column;
a log whose line 1 names no columns gives the charted column alone, with no total. Until 2026-10-24 the
verdict read the charted last column only, with a fixed threshold (below).

**The window.** For a series of $N$ rows, the last $m = \max(\lceil 0.1N\rceil, \min(N, 10))$ rows
(`TREND_WINDOW_FRACTION = 0.1`, `TREND_MIN_ROWS = 10`), never back past the last restart (a restart
recomputes χ², so rows across it are not one series; a window the restart cuts is the rows after it).
The Demo: $N = 2262$, $m = 227$, all in its third log.

**The trend (`seriesTrend`).** The window's finite values $y_k$ at their row indices $x_k$, fitted by
least squares, $y \approx a + bx$; the fitted change across the window
$\Delta = b\,(x_{\mathrm{last}} - x_{\mathrm{first}})$ and the scatter about the fit
$s = \sqrt{\sum_k (y_k - a - b x_k)^2/(m'-2)}$ ($m'$ the finite values; fewer than 3: `unknown`).

$$\text{trend} = \begin{cases}
\texttt{falling} & -\Delta > k\,s\\
\texttt{rising} & \Delta > k\,s\\
\texttt{flat} & \text{otherwise (and } |\Delta| < 10^{-12}\text{, round-off)}
\end{cases}\qquad k = \texttt{TREND\_NOISE\_FACTOR} = 3.$$

**Why $k = 3$, and why the change against the scatter.** For a flat series of independent noise of sd
$\sigma$ the fitted change has sd $\sigma\sqrt{12(m-1)/(m(m+1))}$: 0.99 σ at $m = 10$, 0.23 σ over the
Demo's 227 rows. So a flat series passes for falling with probability 0.12 % with σ known, 0.8 % with σ
estimated from the 10 rows of the shortest window (Student's t with 8 degrees of freedom; 0.9 % in a
seeded simulation), and never in 2000 simulated 227-row windows. The rule compares the drop with the
scatter of the points, not a t statistic that grows with the row count: a long window does not make a
negligible drift significant. Noise correlated from row to row wanders like a drift over a window not much
longer than its correlation (lag-1 ρ = 0.9: 0.25 % falsely falling over 227 rows, 8.6 % over 50,
simulated), and there the rule errs towards "still moving", never towards "converged". A noise-free
decline, however slow, falls (its scatter is zero), and a single print quantum (the log's 3 significant
digits) that steps down in mid-window can read as falling: it did fall. `heuristics.test.js` pins the
rates on seeded noise.

**The run's status (`judgeConvergence`), in this order.**

| Status | When |
|---|---|
| `unknown` | no series has three finite values in its window |
| `diverging` | a series' latest value is non-finite (a blown-up run), or the total rises beyond its noise |
| `improving` | a term or the total still falls beyond its noise |
| `diverging` | a term rises beyond its noise while none falls |
| `stalled` | every series flat, and none ever dropped by `MIN_TOTAL_DROP = 0.1` from its first value to its last |
| `converged` | every series flat after such a drop |

A term that is 0 in every row (at the clamp $\ln 10^{-12}$: a constraint not in use) is listed apart
(`zeroTerms`) and judged by no rule. `classifyConvergence(values)` judges one series alone by the same
rule (no total); `detectDivergence()` / `detectStall()` are its predicates.

**Known answers** (`__tests__/heuristics.test.js`): a flat noisy history after a drop → `converged`;
$\ln\chi^2 = 1 + 0.3\,e^{-t/1000}$ with noise 0.001 (−0.006 over its last tenth, ~6 × its noise) →
`improving`, where the old rule's window changed by −0.013 < 0.02 and read it flat; one term decaying
while a dominant flat term holds the total flat → `improving` (the charted column alone read
`converged`); a jump at a restart inside the last tenth is no trend; a noise-free slow decline →
`improving`; a rising tail → `diverging`. On the Demo: F(Q)_1 (−0.016 against 0.0015) and X_ray_(R)1
(−0.12 against 0.0027) fall, the curvature constraints in use are flat (−0.073 against 0.025, −0.098
against 0.05), the total falls (−0.074 against 0.024, 3.03 times): `improving`, as under the old rule.
dev-fit-unconverged: both terms and the total fall, 14–23 times their noise: `improving`.

**The old rule (until 2026-10-24),** on the charted column alone: the slope $m$ of the last
$\max(\min(N,5), \lceil 0.2N\rceil)$ points against their index, $\Delta_{\mathrm{win}} = m(n-1)$, and
`diverging` above 0.02, `improving` below −0.02, else `stalled`/`converged` by the total drop
(`WINDOW_DELTA_EPSILON = 0.02`, gone): no noise entered it, so a slow steady decline read flat and a
noisy flat history could read improving.

**Watchdog payload (`watchdogRunStats`).** The total's (or, without one, the charted column's)
`watchdogStats`: `{n_steps, first, last, min, change_last_10pct}`, plus `non_finite_steps` when the
history holds non-finite values, `of: 'total'` when it is the total, and `still_falling` / `rising`
naming the terms (and the total) still moving beyond their noise. `n_steps` is the exact integer point
count (never rounded); `first`, `last`, `min` are 3 s.f. and `change_last_10pct` 2 s.f., each `null`
when not finite. The full history is *never* sent to the watchdog; the prompt says the values are ln of
the total χ², the sum of every term (`buildWatchdogMessages`).

**Re-ask gate (`significantChange`).** Given the stats of the last LLM call and the current stats:

$$\mathrm{significant} \iff
(\,n_{\mathrm{steps}}^{\mathrm{new}} - n_{\mathrm{steps}}^{\mathrm{old}} \ge 200\,)
\ \vee\
\big|\,y^{\mathrm{new}}_{\mathrm{last}} - y^{\mathrm{old}}_{\mathrm{last}}\big| \ge \ln(1 + 0.02) \approx 0.0198$$

i.e. 200 new log lines, or a ≥2 % move in $\chi$. It returns `true` when there are no previous stats and
`false` when there are no current stats. **Non-finite fallback:** if either `last` is not a finite number
the $\ln(1.02)$ test is skipped entirely and the function returns the strict inequality
`prevStats.last !== nextStats.last`. Since `watchdogRunStats` sends a non-finite `last` as `null`, two
consecutive non-finite polls compare equal and do not force a model call. Unlike the rule's thresholds (`TREND_NOISE_FACTOR`, `MIN_TOTAL_DROP`: module constants), the
two re-ask thresholds are per-call options (`{relativeDelta = 0.02, stepDelta = 200}`); no caller
overrides them — `useWatchdog` calls `significantChange(prev, next)` with no third argument.

---

### Step 15 — Watchdog scheduling and badge semantics

[`llm/watchdog/useWatchdog.js`](../../web_app/frontend/src/llm/watchdog/useWatchdog.js) judges the
history when `settings.watchdogEnabled` is true (default **false**) and the history has ≥2 points.
For a server folder the enabled badge shares the chart's
`/api/plot/data` request (Step 1), even with the chart collapsed and the Copilot closed.
A picked folder and the Demo supply the parsed history directly.

- **`'off'` hides the badge.** This applies while disabled or without two points.
  `'unknown'` displays Watching when the history cannot be judged.
- **Opening a run.** A log with neither `plotData` nor `parseError` clears the note and
  record of the last request. A picked folder's files must match its `runId`.
  With only one visible server run, the badge and note stay through a failed model re-read.
  With several visible runs and a model file, the badge waits for the model to select one.
  A failed first read uses the charted run. A failed re-read of a known model hides the
  badge while the choice still depends on that file.
- **Live Data.** While enabled, the badge keeps the same run's verdict during a log save.
  After a save while disabled, it waits for the current history. The previous request
  still counts towards the interval. If any reader recovers a failed history, the other
  readers take that answer for the same path and version.
- **Rewrites.** The badge judges each history it receives, even if only inner rows changed.
  A change of verdict makes a note due. With the same verdict, the interval must have
  elapsed and the summary must pass `significantChange()` against the last attempt.
  Live Data can miss a rewrite that preserves the file's size and modification time.
- **The badge says what it judged.** With the logs' χ² terms (2026-10-24) it judges every term and
  their total (`classifyRun`, Step 14) and reads `Improving`, its tooltip "every χ² term of the .log and
  their total: converged only when none still falls beyond its noise over the last tenth"; for a log that
  names no columns it judges the last column alone and names it, `X_ray_(R)1: Improving`, its tooltip
  "χ² of X_ray_(R)1 only, not the total" (`WatchdogBadge.jsx`, `useWatchdog`'s `allTerms` and `column`).
- **The badge status is always the heuristic.** `classifyRun()` sets the verdict. The hook discards
  the LLM's parsed `status`. Only `parsed.note` (or, if the format was
  ignored, the first 200 characters of the raw reply) becomes the tooltip, with `source` flipping to
  `'llm'`. A verdict change discards the previous note. A pending reply is used only for
  its verdict. When the request settles, the hook checks the current verdict again.
- **The LLM branch needs a configured endpoint.** Beyond `watchdogEnabled`, it requires both `baseUrl`
  **and** `model` to be non-empty, plus no request already in flight.
- **Throttle.** A new run, address or model gets a first call. The first run counts at once.
  Another run must stay charted for 100 ms. A later call is due when the verdict changes,
  or when `watchdogIntervalMin` (default **5** minutes) has elapsed *and*
  `significantChange()` is true. Even a failed attempt counts towards the interval.
- **A failed note request** leaves the verdict and any note for it in place.
  Opening a run, changing the run, address, model or key, or unmounting the badge
  cancels the pending request. The hook waits
  two seconds after the last edit of the address, model, key or interval before asking.

---

### Step 16 — Transport

[`llm/provider/client.js`](../../web_app/frontend/src/llm/provider/client.js) is a hand-rolled
OpenAI-compatible client (no SDK, no SSE library).

- `listModels()` → `GET {base}/models`, returns `payload.data[].id`. `checkConnection()` wraps it and
  translates failures into `{ok: false, error, hint}` — a bare `TypeError` means "server down **or** CORS
  blocked" (indistinguishable from the page), flagged `unreachable: true`; its hint names both causes
  and points to the drawer's setup guide ("How to connect a model"), which the drawer opens after a
  failed Test and which carries the copy-ready `OLLAMA_ORIGINS` command with this page's
  `window.location.origin`, the LM Studio CORS step and the Safari note; 401/403/404/429 get specific
  messages. **One exception:** an
  `AbortError` (the caller's own abort signal) is **re-thrown**, not translated. The function's own
  comment says it "never throws"; the code disagrees, and the code is what runs.
- `streamChat()` parses the SSE body manually: split on `\n`, keep only lines starting with `data:`,
  buffer the incomplete tail across reads (chunks can split mid-line), stop at `data: [DONE]`, ignore
  unparseable lines. It yields deltas of several kinds; the reader is always cancelled in a `finally`.
  - `{content}`.
  - `{reasoning}`: reasoning models report chain-of-thought in `delta.reasoning` (Ollama) or
    `delta.reasoning_content` (DeepSeek and others). It is surfaced separately in the collapsible
    "Thinking" panel.
  - `{toolCall: {index, id, name, arguments, extraContent}}`: fragments of `delta.tool_calls`,
    assembled by `copilot/toolCalls.js`. `extraContent` is a call's `extra_content`; Gemini puts its
    `thought_signature` there and requires it back.
  - `{finishReason}`.

  `tools` / `tool_choice` join the body only when given. An HTTP failure carries its `status` and
  its parsed error `body` (`httpError`); the model port reads both to tell "tools unsupported".
- `completeChat()` is the non-streaming variant used by the watchdog.
- The Copilot's requests go through the model port, `providerModel`
  ([`llm/provider/model.js`](../../web_app/frontend/src/llm/provider/model.js)), and
  `streamCopilotChat()`
  ([`llm/provider/contextGuard.js`](../../web_app/frontend/src/llm/provider/contextGuard.js)). For a
  server on this machine or on port 11434, the port's `prepare` first reads the server's kind (`GET
  /api/version`, else `GET /api/v0/models`) and, for Ollama, the model's loaded and maximum context
  (`GET /api/ps`, `POST /api/show`) (`planCopilotChat`). `streamCopilotChat()` then sends Ollama
  requests through `streamOllamaChat()`
  ([`llm/provider/ollama.js`](../../web_app/frontend/src/llm/provider/ollama.js): `POST /api/chat`,
  newline-delimited JSON) and everything else through `streamChat()`. The watchdog stays on
  `completeChat()`.
- Rendering of replies is Markdown via `react-markdown` with `rehypeRaw → rehypeSanitize → rehypeKatex`;
  `<img>` is stripped from the sanitize schema so model output cannot trigger an external load
  ([`MarkdownMessage.jsx`](../../web_app/frontend/src/llm/components/MarkdownMessage.jsx)). Analysis
  results on the step cards are shown as `JSON.stringify` text in a `<pre>`, never as HTML.

---

### Step 17 — The Copilot tool loop (analyses, checks, budgets, verdict)

**The loop** ([`llm/copilot/agentLoop.js`](../../web_app/frontend/src/llm/copilot/agentLoop.js),
`runCopilotTurn()`):

1. The model is called with the tools (`tool_choice: 'auto'`).
2. If it returns tool calls, each call is checked and run in order:
   - its arguments are parsed (`''` → `{}`, a Markdown-fenced object accepted);
   - they are validated against the tool's schema subset (`type`, `enum`, `minimum` / `maximum`,
     `required`; numeric strings coerced; unknown keys dropped with a note);
   - the tool runs and its result is fitted to the budget.
3. The answers go back as `tool` messages, and the model is called again.
4. The turn ends when the model answers without tool calls.

What the loop guarantees:

- **Message rules.**
  - The assistant message that lists the calls carries `content: null` when its text is only
    whitespace (Anthropic rejects empty text blocks).
  - Its arguments are re-serialized as valid JSON (`'{}'` when unparseable); its `extra_content` is
    echoed; there is no `index`.
  - Every listed call gets exactly one `tool` message, including calls that were skipped, unknown or
    invalid.
- **Errors become information.** An unknown tool, invalid arguments or a thrown engine error
  becomes a `tool` message `{error}` that the model reads, so it can correct itself. The step shows
  as failed.
- **Duplicate calls.** A call identical to an earlier one in the same question (same validated
  arguments, key-sorted) returns the cached result with the note "identical call … change the
  arguments or answer".
- **Budgets** (`DEFAULT_LIMITS`):

  | Limit | Value |
  |---|---|
  | rounds of tool calls | 6 |
  | calls per round | 4 (extra calls are answered "skipped") |
  | one call | 120 s |
  | no new round after | 10 min |
  | one result | 3,000 chars |
  | all results of one question | 12,000 chars |
  | questions to the user (`ask_user`) | 2 per question, 1 per round; no time limit, and the wait does not count toward the 10 min |

  - A result over 3,000 chars has its largest array halved repeatedly, each cut recorded as
    `<key>_omitted`; a hard cut flagged `truncated: true` is the last resort.
  - Over 12,000 chars per question, the oldest results are replaced by
    `{compacted: …, checks}`. The newest round is never compacted, and checks are never trimmed.
- **When the budget is used**, a user-role note says so and the last request is sent with
  `tool_choice: 'none'`. The model port puts that in each server's form: `"tool_choice": "none"`
  beside the tools on OpenAI-compatible servers, and no tools at all on Ollama, whose native API
  has no `tool_choice`. Tool calls in that reply are ignored. If it brings no text (a server that
  takes the field but does not honour it; LM Studio, Gemini and Anthropic are not verified), a
  fixed "analysis budget used" answer closes the turn with `Outcome: not achieved`.
- **Models without tool support.** The model port (`provider/model.js`) raises a
  `ToolsUnsupportedError` when the provider's response says the model cannot take tools. It reads
  Ollama's 400 `{error: "<model> does not support tools"}` and OpenAI's 400
  `{error: {param: "tools", code: "unsupported_parameter"}}` first. The fallback is a 4xx whose
  message says the model or server "does not support" (or "is not supported" for) tools, tool
  calling, tool use or function calling. On the question's first request the loop then retries
  once without tools, under `COPILOT_PROMPT_NO_TOOLS`, and the model is remembered for the session.
  The loop reacts to the type only. Any other error is shown, including a schema 400 that merely
  mentions a function.
- **Stop / timeout.** Each tool run gets its own `AbortSignal`, aborted on Stop or timeout. The
  Copilot's worker (one of its own, not the pages' shared worker) is then terminated, and a Flask
  request is cancelled. `describeSymmetry` runs synchronously and cannot be interrupted (≈ 0.1 s on
  the demo).
- **One run per conversation.** The tools and the context are captured when the question is asked.
  Opening another run (`runKey` = directory + run id) stops the turn and starts a new
  conversation. For a server folder the analysis tools check each result against the save of the
  question. If the file changed, the tool fails without passing on the new numbers. The two symmetry
  tools keep the basis captured with the question. The Bond Geometry change tool also checks the
  page's save before requesting approval. A mismatched site table ends the wait immediately.
  Both a mismatched analysis and a mismatched table report “a new configuration of the run was saved”.
  **Load new model** or a Live Data check brings the
  new configuration (`configKey`). The conversation stays on screen. A divider marks the change
  and earlier answers are no longer sent as memory (*What "memory" contains*, Step 13).

**The analyses.** Each tool returns `{data, checks}`: a summary built for the model, and verdicts
computed from the full engine result. A check is `ok`, `note`, `warn` or `fail`; `fail` means "does
not answer as asked". A tool is offered only when its inputs exist.

| Tool | Offered when | Engine | `data` (what is sent) | Checks (thresholds) |
|---|---|---|---|---|
| `read_run_data(section)` | the context has the section | `buildRunContext` | one context section as built (the builder's caps apply: ≤ 12 sites, 48 history points), before `contextToJson`'s trims | — |
| `assess_convergence()` | an R-value series exists | `chiSeries` + `judgeConvergence` (Step 14), `seriesStats` | status, n, the window's rows; the total's first / last / min / drop and every non-zero term's last, each with its fitted ln χ² change over the last tenth, its noise sd and its trend; the terms zero throughout; the charted column (until 2026-10-24: one column, its total drop and slopes over the last 10 / 25 / 50 %) | note: judged on every χ² term of the .log and their total over the last tenth (or on the charted column alone when the log names no columns); ok: converged (after which series dropped how far); note: improving (which still fall); warn: stalled; warn: diverging (why); warn: non-finite rows; warn: < 5 rows; fail: < 3 finite rows in the window |
| `find_gr_peaks(pair, r_max = 6, max_peaks = 3)` | a parsed partials file | `extractPeaks` (Step 8) for `peaks_A`; the run's shell reading (`shells.js`, Step 9) for the rest | peaks (r, FWHM) below `r_max` — a display: the shell does not depend on it; `first_shell`, the run's reading: its window (onset − one grid step to the boundary, to 0.01 Å), the peaks inside it, mean distance and sd from $r^2g$ over the window, the CN in both directions and with the top 0.2 Å earlier / later, the trough $\tilde g/h$ at the boundary, and for two or more resolved peaks `first_peak_only` (to the minimum between the first two: window, CN, trough; `first_peak_window_A`, $[r - \mathrm{FWHM}, r + \mathrm{FWHM}]$, left on 2026-10-19); for a shell joined across a deep trough, `split` (plan item 4.2, the catalogue's split, Step 9): `parts` short to long, each `{window_A, mean_d_A, sd_d_A, cn: {<counted>_per_<around>}, share}` with its CN in the direction the join decided (one key), and `long_minus_short_A` ± `long_minus_short_se_A`, the configuration's sampling error; `average_structure_d_A`, the average structure's first shell for the pair — its shortest and longest bond between the site means (`averageStructureBonds`: every site-mean distance of the pair over the periodic images, through the full cell metric, from the shortest to the join's reach beyond it, 0.5 Å; only with the basis; the coordination-shells interview, 2026-10-24); the pair's `MINIMUM_DISTANCES` value, matched order-free, and `g_at_constraint_fraction` | warn: the average structure's bonds lie outside `first_shell.window_A` by more than the shell's width, its first peak's FWHM (`averageShellCheck`; the user's rule of 2026-10-24: "flag when the two disagree by more than the shell's width"; the window runs from the 1 % onset to the closing minimum, so a bond outside it lies where the configuration has almost no pairs, one FWHM is the shell's own spread, and the window's width would pass the fifth bond of a 4 + 1 polyhedron whose shell closes before it; no Demo or dev pair disagrees: the Demo's Ta–Se 2.52–2.76 Å in 2.21–3.23 Å), with "check the window before using it" as method (left out for arm C); warn: the first shell is not separated from the next (`separated`: $\tilde g/h > 0.02$ at its boundary: distances fill the gap, the CN depends on the cut); note: the shell holds several peaks (a split shell: use its window; the first peak alone's CN of the shell's); note: a split shell joined across a deep trough (review L1), by number since plan item 4.2: each part's CN at its mean distance (`first_shell.split.parts`), the summed count, both said in the direction that is ideal, long − short ± its sampling error and the shares by path (dev-jahn-teller: "3.98 F per Cu at 1.929 Å + 2.01 at 2.251 Å (first_shell.split.parts), 6 together … Long − short 0.321 ± 0.0043 Å (first_shell.split: long_minus_short_A ± long_minus_short_se_A, the configuration's sampling error); 66 % / 34 % of the shell's count"), and where the first peak alone ends (it no longer quotes the peaks' separation, which the review saw subtracted by hand); note: no peak below `r_max`, the first shell beyond it; note: no boundary below max(8, r₁ + 3 Å); note: no shell (no peak below 8 Å); warn: the closest-approach constraint cuts the distribution — raw $g$ in $(d_{\min}, d_{\min} + 2.5\,\Delta r]$ above 5 % of the peak (`CONSTRAINT_LIMIT_FRACTION`, the user's rule of 2026-10-24; 2 % before; demo Ga–Se 9 % at 2.2 Å; the old $r - \mathrm{FWHM}/2 \le d_{\min} + 0.05$ Å clause dropped 2026-10-19): "… shapes the low-r side of the peak — constraint-limited", and as method (left out for arm C) ": interpret nothing on its low-r side; consider rerunning with the constraint loosened"; ok: peak, shell edge, mean, CNs; fail: no peak below `r_max` and no shell |
| `list_sites(element?)` | a browser-loaded run or Flask mode | worker `sites` / `/api/pca/sites` | per site: ref, label (composition if mixed), count, U_iso, rms axes, anisotropy, Mardia kurtosis; `kurtosis_axes`, the excess kurtosis along each principal axis on resolved axes only (null elsewhere; absent when none has one); `pc1_uvw`, PC1 as a direct-lattice `[u v w]` (`crystalOrientationRows`) when PC1 is resolved; on a split site, `delta_A` ± `delta_se_A`, its static displacement and sampling error (Step 20); split sites first (largest `delta_A` first), then by \|kurtosis\| and U_iso; top-3 refs by \|kurtosis\|, U_iso and anisotropy; the note defines only the fields the result holds; `facts.sites` = `[{ref, element, elements, split, flat}]`, every site's species and whether it is split (`isSplitSite`) or flat-topped (a negative Mardia kurtosis that is not split), for the disorder check (2026-10-24) | warn: parse warning; note: reconstructed sites; warn: zero-spread sites; note: the split sites by ref and label (PC1 resolved, κ₁ ≤ −0.5 and ≤ −3√(24/n): `isSplitSite`, the rule `analyze_clusters` uses); fail: no site (holding that element) |
| `analyze_displacement_directions(site_ref \| element, frequency?)` | same | worker `orientation` / `/api/pca/orientation`, `geometry: false` | used / rejected points; peak enhancement, count, expected and calibrated `peakSignificance`; peak direction as a Cartesian unit vector, as `[u v w]` (direct lattice, $M^{-T}d$ scaled to max \|component\| = 1, sign kept, since the map is not antipodally folded) and as angles to a, b, c, with the peak cell's radius `radius_deg` (the engine's `peakCellRadiusDeg`: the largest angle from the cell's centre to its corners, so the direction is named only to within it; 37.4° at ν = 1, 19.3–20.9° at ν = 2; plan item 2.5); `mapSignificance`; antipodal asymmetry, its z and flag; orientation-tensor eigenvalues, anisotropy and its Bingham significance; the principal axis `[u v w]` (`crystalOrientationRows`); `peak.tier`, the peak's tier (`directionTier`, the displacement-anisotropy interview, 2026-10-24: **finding** at ≥ 3σ unrounded, ≥ 1.2× isotropic (`DIRECTION_FINDING_ENHANCEMENT`) and held at the neighbouring resolution; **hint** at ≥ 3σ under 1.2×, at 2.5–3σ (`DIRECTION_HINT_SIGMA`), or not held; **none** below 2.5σ); `neighbour` `{frequency, significance_sigma, enhancement, radius_deg, apart_deg, holds}`, the engine's peak at the neighbouring resolution (`neighbourFrequency`: ν − 1, ν + 1 at ν = 1), asked only for a candidate (≥ 3σ, ≥ 1.2×: `directionCandidate`) at the engine's own resolution (no `frequency`, or the recommended one); a call at Auto ± 1 (the one the displacement-anisotropy skill asks for) reads the Auto ν itself as the other of the pair. The orientation tensor does not depend on ν: where the two answers' anisotropies differ (> 10⁻⁹), a model was saved between the two requests, the second is dropped and the peak is a hint (`unchecked`). Two saves that agree so closely, as when hardly an atom moved, are not told apart. The peak *holds* there when its own peak test passes (≥ 3σ, Šidák over its own cells) and the two peak directions, taken as axes, lie within the sum of the two cells' radii (`directionHolds`): every direction a cell takes lies within its radius, and an axis rather than a sense because a two-well site puts its peak on either well from one tiling to the next (dev-jahn-teller's F, 148° apart at ν = 1 and 2). ν − 1 because the engine's resolution is the finest whose cells keep ≥ 12 points each: ν + 1 would go below its own floor. At a `frequency` neither the Auto ν nor beside it a candidate is a hint (`not_auto`) | warn: < 100 vectors; ok: a finding, "Preferred direction (a finding): [u v w] ± R°, the cell radius at ν = n; … it holds: at ν = n − 1 the peak is xσ, y° from it as an axis (the two cells' radii z°)" — and, where the cell is wider than `LOW_INDEX_CONE_DEG` (15°; `directionResolved`, every cell at ν ≤ 2), "not resolved finer than R° (over 15°), so it names no <100>, <110> or <111> family"; note: a hint, "A hint of a direction, not a finding: …" with why (2.5–3σ, under 1.2×, not held, not at the engine's resolution); note: below 2.5σ, "No preferred direction: … nothing to report" (until 2026-10-24: ok at peak ≥ 3σ, note below); note: map test undefined; ok: map ≥ 3σ, said as *anisotropic* and, without a finding, "not a preferred direction, which needs a finding of the peak test" (with an unresolved finding, the peak "places the preferred direction only to within its cell") (any anisotropic Gaussian ellipsoid passes the map test: the validation's thermal-only O, peak 2.3σ, map 7.2σ; review L3); note: tied peak cells; note: significant ± asymmetry; warn: parse warning; note: an element pooled over > 1 site (each file site with a positive count of the element, including minority occupations, or every site for `all`) — where their local axes differ, as for the four vertices of a tetrahedral cluster, a per-site preference cancels, so an isotropic pooled map is not evidence against a per-site or cluster distortion |
| `compute_bond_angles(end1, apex, end2, r12_min, r12_max, r23_min?, r23_max?, bin_width = 1)` | same | worker `triplets` / `/api/triplets` (`APP_MAX_ANGLES` applies) | always read from 1° bins, so a mode or band mean is good to half a degree (`bin_width` sets the page figure's bins only): angle count, central atoms, mean ± sd; ≤ 3 modes (local maxima of a 5-bin running mean of the counts, the middle of a flat top, each with the share of angles within ± 7.5°); the distribution in 18 bins of 10°, raw and sin θ-corrected ($S_j = (N_j/N)\,/\,[(\cos\theta_j - \cos\theta_{j+1})/2]$, 1 for random directions); for an A–B–A triplet in one window that holds the whole shell (its CN the shell's within the CN margin; with no shell to compare, not cut by the counts) and a mean coordination within half an atom of 6 (`cnMatches`), the share and mean angle below and above 135° against an ideal octahedron (80 % cis at 90°, 20 % trans at 180°), of 4, the share within 15° of 109.47°; mean bond length, its sd and unique bonds per window; coordination histogram, mean, modal count, `modal_share` and `unbonded_share` (the engine's `coordinationSummary`, information since 2026-10-19); `shell_ab` (and `shell_bc` where C is another element or B–C has a window of its own), each window against the run's first shell of its pair (`window()`): the shell's `window_A` and `cn`, the window's `cn_in_window` from the partial g(r), what it `holds`, absent where the run reads no shell for the pair; `facts.coordination.whole_shell` is that whole-shell reading | fail: 0 angles ("widen the window": find_gr_peaks' first_shell.window_A); a window that cuts its shell by the one cut rule (`windowCut`, the Workbench's; approved by the user, 2026-10-19), for A–B, and for B–C where C is another element (in the A–B window unless given its own; the Workbench asks only about a window the call gives) or has a window of its own: it meets the shell and holds fewer partner atoms than the whole shell by ≥ max(0.5, 15 % of its CN), named by path ("it holds 3.75 Se per Ta (shell_ab.cn_in_window) of the shell's 6 (shell_ab.cn, in shell_ab.window_A)"), whatever the counts; only with no shell to compare (no partials, no closed shell, no density, a window apart from the first shell), the counts: > 50 % of central atoms with no A–B bond, else < 60 % with the most common A–B bond count (`countsCut`, the rule until 2026-10-19) — **refused** (fail) unless `window_confirmed`, the modes, mean, sd and histograms withheld (the coordination-shells skill's firm rule), else a warn "kept: the user chose this window"; no note for a count spread under a passing margin (on the dev windows a whole shell running into the next, or a window within 15 % of its shell's CN); note: raw counts deplete 180° (with the octahedron split); warn: parse warning; ok otherwise. Refused before running: min ≥ max, an r23 bound without its pair |
| `polyhedral_distortion(centre, ligand, r_min, r_max, window_confirmed?)` | a browser-loaded run or Flask mode | worker `distortion` / `/api/distortion` (Step 21; `rMax` ≤ 8 Å, `APP_MAX_BONDS` = 10⁶) | `pair`; `window_A`; the coordination counts, mean, modal count, `modal_share` and `unbonded_share` (the engine's `coordinationSummary`, as `compute_bond_angles`); `shell`, the window against the run's first shell of the pair (`window()`, absent where the run reads none); `measured` (the most common count n among centres with a ligand, its `shape` — octahedron, tetrahedron or "n-coordinated (no ideal polyhedron)" —, centres, polyhedra, skipped); `configuration`: `bond_length_A` (mean, sd), `distortion_index` and, for octahedra and tetrahedra, `quadratic_elongation` and `angle_variance_deg2` (mean, sd, p10, median, p90; DI and σ²θ to 3 s.f., ⟨λ⟩ to 4 decimals, spreads to 2 s.f.), and for octahedra `trans_angle_deg` (mean, sd, 0.1°); `average_structure`: `polyhedra`, the same indices as mean and sd over its polyhedra of count n, `bond_ladder_A` (their sorted bond lengths averaged position by position, 0.001 Å), or `note` (no basis, no site holding mostly the centre, no site of count n). No facts | fail: a window that cuts its shell by `compute_bond_angles`' rule (`windowCut`, its one `shellWindows` entry: the CN margin where the window meets the run's shell, else the engine's counts), **refused** unless `window_confirmed` — the counts and the shell reading kept, `measured`, `configuration` and `average_structure` withheld — else a warn "kept: the user chose this window"; ok: how many centres have n ligands and how many are left out; note: n is neither 4 nor 6 (DI alone); warn: flat polyhedra without ⟨λ⟩; warn: parse warning. Refused before running: min ≥ max. The engine's own refusals (an unknown element, no polyhedra) reach the model as the call's error |
| `detect_symmetry(tolerance_A ∈ [0.001, 1])` | the structure has a `basis` (a browser-loaded run's `structureFromRmc6f`, or a server folder's `/api/structure`, `structure_basis.py`; not a coords-only file) | `describeSymmetry` (the Detected SG card's finder), *not* changing the card | group, number (only when certain), point group and its facts (`point_group_facts`, as in the context), n ops, max residual, every orbit with `orbitLabel` Wyckoff label, site symmetry and representative fractional coordinates (4 decimals), optional `filling` per orbit including vacancies as `empty`, optional `position_only_group` when fillings lower symmetry, primitive axes when sites were pooled (Step 5) | ok: group holds; notes on mixed or partly vacant orbits and any lowering by fillings; note: the point group's facts ("take inversion, chirality and polarity from this"); note: undetermined; note: "≥" lower bound; warn: not analysed (caps); fail: no basis |
| `measure_symmetry_lowering(parent_tolerance_A = 0.2, tolerance_A = 1.25 × noise floor)` | the structure has a `basis` | `symmetryShifts` (`symmetryShift.js`): the parent group at `parent_tolerance_A` (`analyseSymmetry`), each orbit averaged over its operations (`averageOrbit`), each member's ideal position the nearest image of that average; a member's shift = its mean − its ideal position, the common part the least-squares origin leaves removed by the geometric median of all members' shifts (Weiszfeld: the parent on the majority of the atoms, the description that moves the fewest); the lower group by the same input-cell search at `tolerance_A` | the parent and lower groups (the lower with its point-group facts when neither group is a bound), the noise floor, up to 12 sites (largest first) with `shift_A`, `direction_uvw`, `nearest_low_index` (within 15°, `LOW_INDEX_CONE_DEG`), `se_A` (the mean's sampling error along the shift) and `above_noise_floor`; `facts.lowering` = `{parent, lower, shifted: [{element, shift_A, direction_uvw}]}` | ok: each element whose largest shift exceeds the noise floor ("Ta shifted 0.065 Å along [0 0 1] (3.7° off) from the Pm-3m positions … a coherent shift every copy shares"); note when fillings limit the parent group; note: the parent → lower change in inversion and polarity; ok: no site above the noise floor; note: the lower tolerance still gives the parent group; warn: not analysed (caps); fail: no basis, or no parent operation (review L4: the shift had to be worked out by hand from the orbit positions) |
| `compare_fit(dataset, n_ranges = 6)` | a fit file with a model and a measured column (`xpdf`, `npdf`, `xray_sq`, `neutron_sq`, `bragg`; repeated kinds keyed `npdf_2`, …) | `fitTool` in `runTools.js` (roles by label `/exp\|obs/` vs `/calc\|rmc\|fit/`, else column order — `rwpColumns`, duplicated) | the dataset's $R$ (Step 10) over its range; per equal-width range of r or Q: $R$ there and its share of $\sum (y^\mathrm{calc}-y^\mathrm{expt})^2$; the 5 largest local extrema of the 5-point mean residual (position, model − data, relative to the data's rms). For an X-ray G(r) (`xpdf`, RMCProfile's transform of F(Q); since 2026-10-24) its σ(r): the file's own σ column, else the one propagated from F(Q)'s σ (`plotData.uncertainty`, [run-dashboard.md, The G(r) error ribbon](run-dashboard.md#the-gr-error-ribbon-fourier-transform-error-propagation)) — each feature's `relative_to_sigma` (signed) and `above_noise` (≥ `ABOVE_NOISE_SIGMA` = 3 σ at its position; the 5-point mean of correlated points has no smaller σ than one point, so the test is conservative), and `noise`: `sigma` (`file` / `propagated`), `from` (the file), `rms_residual_over_sigma` (≈ 1 for a fit at the noise, < 1 below it), `above_noise_at`, and for the propagated σ `reproduction` (the r-space reproduction's `residual` and `tolerance`) and `correlation` (`neighbour` ρ, `effective_points`, `points`); a G(r) whose σ is known to be unavailable gets `noise: {sigma: null, why}` | ok (the card's headline): the overall $R$ and where the misfit lives — one range holding ≥ 40 % of the squared residual (`MISFIT_CONCENTRATION`), else spread; note: another range's own $R$ ≥ 3× the dataset's (`RELATIVE_MISFIT_FACTOR`) — weak signal poorly fitted, e.g. high-Q F(Q); note (a G(r) with σ(r)): "Against σ(r) propagated from scale_ft_rmc.fq's σ (RMCProfile's transform reproduces this G(r) to 1.5e-14 of its maximum, tolerance 0.000001): 1 of the 5 largest residual features is above noise (≥ 3 σ: r = 3.5 Å); the residual's rms is … σ. The r points are correlated (ρ = 0.97 between neighbours, ≈ 62 independent of 1767): adjacent points beyond σ are one feature, not several." (the file's own σ: "Against the G(r) file's own σ: …"); note (no σ(r)): "No σ(r) for this G(r) (\<why\>): whether a residual feature is above noise is not judged." — the Demo's, whose input file is not in the folder; fail: < 10 points |
| `analyze_clusters(element, r_min, r_max)` | a browser-loaded run with site/cell columns, or Flask mode | worker `clusters` / `/api/clusters` (Step 18) | the selected cluster kind (members, edges, count, templates), other sizes or, when the element shares a site, up to ten kinds, single atoms, network atoms and distances to foreign neighbours; the average cluster's sorted edges, spread, median edge sampling error and spread/SE, with `average_structure.clusters` when those numbers cover only part of the analysed kind; per statistic obs / null mean / z / change = obs/null − 1 — the shape rows (edge ladder, ladder width, shape rms; tetrahedra: E and T2 rms and T2 trigonality; the fractions of long / short gyration axes within 15° of <100>, <110>, <111>) against `shapeNull`, the size rows (breathing sd, mean edge) against independent atoms (Step 18; review L2); `split_member_sites`: the analysed kind's member sites whose PC1 is resolved and whose PC1 excess kurtosis is ≤ −0.5 (`SPLIT_SITE_KURTOSIS`: two equal wells δ = σ, the onset of bimodality) and ≤ −3√(24/n) (`SPLIT_SITE_SE`) — `isSplitSite`, the rule `list_sites` reports — from the engine's verdict (`splitMemberSites`: the engine reads its own member clouds; until 2026-10-19 the tool made a second `sites` request, and a failed one dropped the note silently); bonds outside the window, contacts between clusters per atom. `facts.cluster` = `{element, members, window, distorted, static, breathing, rigid, split, families}`, the verdict's answers, for the cluster answer check. Every check below is a finding of the engine's verdict said through `CLUSTER_SENTENCES` (Step 18, *The verdict*) | fail: extended network; fail: no clusters; warn: other sizes hold > 10 % of clusters on the site walk; note: counts by size on the atom walk; note: the average cluster is distorted or regular (5 SE baseline, adjusted for multiple groups on shared sites), or the test has partial or no coverage; ok: dimers (one edge) — the shape is the bond length, read from the size row; ok: ladder width departs from the shape null (z ≥ $z_q$, the shared bar of Step 18, or z ≤ −3, **and** \|change\| ≥ 5 %: more distorted — a correlated distortion — or less — rigid units, unless an axis family or the trigonality shows a pattern: then a distortion whose amplitude the null already holds), or matches it while the pattern does not (a correlated distortion held by the sites' own displacements), or matches it; note: breathing departs (\|z\| ≥ 3, \|change\| ≥ 5 %): more — collective breathing, a size fluctuation, not a shape distortion; less — stiffer bonds, the atoms move together; note: trigonality departs (\|z\| ≥ $z_q$, \|Δ\| ≥ 0.02); note: an axis family enhanced (z ≥ $z_q$, obs/null ≥ 1.1); note: split sites — at least half the member sites split: the null holds the amplitude, "no distortion" does not make the clusters regular; warn: > 5 % of bonds outside the window; warn: > 0.05 inter-cluster contacts per atom |
| `analyze_modulations(element?)` | same | worker `modulations` / `/api/modulations` (Step 19) | `shared_sites` reports one shuffle test per element and shared site with the pattern probability, possible names, amplitude when resolved and any limits on the assignment. The following Fourier rows cover only sites with one species. Per element, the zone-boundary points as `[q, ratio to the median, percentile, σ]` rows, the three strongest modes as `[q, ratio, percentile, σ]` (σ only at a general q); a ratio or σ below its bar never rounded onto it (F2: 2.96, not 3; `'<3'` nearer than six significant digits); each ordered point's `polarisation` row (`q`, `uvw` to two decimals, `share`, `nearest_low_index` within 15°, plan item 4.3); the supercell, wavevector count and untestable points; `facts.modulation` = `{elements, ordered: [{element, q}], general: [{element, q}], long_wave_q, long_waves, diffuse: [{element, phase, lag, correlation, sigma}]}`, the element verdicts' `decidedBy` and the diffuse verdicts that passed their bar (`antiphase` or `in_phase`; 2026-10-24). For shared sites the facts add `shared` (the outcome by element and site, for the disorder check) and `single` (Fourier site references by element). The Fourier σ and checks below come from the engine's verdict, said through `MODULATION_SENTENCES` (Step 19, *The verdict*); each element's `diffuse` row ([lag, correlation, σ], plan item 4.4); its own result budget, 4,500 characters (`MODULATION_RESULT_BUDGET`) | ok: ordered displacements at a zone-boundary point (ratio ≥ 3 and ≥ 3σ against independent cells, each cell's own correlations kept (F1), corrected over the points of every element, whichever the call names: F3), with its polarisation ("polarised along [0 0 1] (5.5° off; 100 % of the power at q)"); ok: no cell doubling (the most significant point named; "2.96σ after the correction: below the 3σ bar" where its usual rounding would read the bar); ok: correlated displacements between cells at a general q — one of the strongest modes that is neither a zone-boundary point nor a long wave, with ratio ≥ 3 and ≥ 3σ against independent cells (a complex Fourier sum, `generalModeSigma`), Šidák-corrected over the compared modes of every element — incommensurate or short-range order between cells, not a cell doubling (review L4), with its polarisation; note: a long-wavelength wave dominates (≥ 5×, every \|q_i\| ≤ 0.25); ok: short-range order between cells, an element correlated in antiphase between neighbouring cells (diffuse order, plan item 4.4); note: every element correlated in phase between neighbouring cells, in one sentence (neighbouring cells moving together (correlated motion), not order; until 2026-10-24 "not a superstructure"); note: untestable points (odd axes); fail: no displacements |

**Atom labels.** When site numbers or cells in the `.rmc6f` do not fit the positions
([pca-ellipsoid.md, Step 1](pca-ellipsoid.md#step-1--parse-rmc6f-into-per-site-displacement-clouds)), the page's
sentences are `warn` checks of every result that rests on them: `list_sites`,
`analyze_displacement_directions`, `polyhedral_distortion`, `analyze_clusters` and `analyze_modulations`
(from their payload, so they are about the file that was analysed; none for numbers from sites rebuilt by clustering),
`detect_symmetry` and `measure_symmetry_lowering` (computed from the loaded structure, so from it; none on
"Not analysed"), and `find_gr_peaks` where it gives `average_structure_d_A`, the distances between the
average sites of the loaded structure. `analyze_displacement_directions` gives the warnings of both its
reads when it asked for a second resolution. A refused window of `polyhedral_distortion` has none: only
counts of the positions are returned. Bond angles, ripples and the g(r) peaks themselves use no label.
The sentences come on top of the result's character budget and of the turn's (`unbudgeted`, a mark that
stays in the app), so no data row is dropped and no earlier result is shortened for them. The run context has them as `label_warnings`, each sentence once,
from every payload whose numbers it shows: the average structure (the symmetry block, also where only
its `noise_floor_A` is given, and `avg_structure_d_A` of a pair) and the PCA block. Without a warning there is no key and every text is as before.

**Show in \<page\>.** A tool may declare `page` and `pageParams(args)`. The loop computes the
parameters from the validated arguments (null after an error), and the step's button hands them to
the host: `onOpenPage(page, params)` → App `pageRequest` → the page's `request` prop, applied once
per click.

- `compute_bond_angles` → Bond Geometry `{end1, apex, end2, r12Min, r12Max, r23Min, r23Max,
  binWidth}`. The page fills its boxes (`tripletInputsFromRequest`) and computes when the boxes
  hold exactly that request, through the same engine, so its numbers equal the step's.
- `analyze_displacement_directions` with a `site_ref` → Displacement Directions
  `{referenceNumber, frequency}`, with frequency `'auto'` when the Copilot let the engine choose.
  The page's smoothing, weight and frame are left as the user set them: a smoothed map can differ
  (the Copilot's is unsmoothed), while every readout under it comes from the raw histogram. Since
  plan item 2.5 the page reads its readouts at smoothing 0, so at Auto its numbers are the step's,
  the direction ± the same cell radius (displacement-directions.md, view section Step 3); it opens
  at ν = 10, smoothed 4× (2026-10-24), and a Show in sets the step's resolution. Element pooling has no page view, so that step
  only opens the page.
- Other steps open their page without parameters.

The Copilot never calls this itself; only the user's click does.

**View tools.** Three tools change what is on screen and nothing else (`view: true`;
never answered from the duplicate-call cache):

- `highlight_cards(cards, marks?)` (module, `copilot/viewTools.js`) gives the host cards it names
  (`data-copilot-card`, catalog `src/copilotCards.js`) a breathing edge through the dock's focus
  controller (`focus/focus.js`): it opens the main card's page, waits ≤ 3 s for it to mount, and
  scrolls it into view; `marks` are x positions drawn on a plot card, which zooms to them
  (`markWindow`: the marks' span plus ¾ of it, ≥ 6 % of the range per side). It ends at the next
  highlight, a new question, a click outside the Copilot, or a collapse.
- `orient_3d_view(card, along?, center_site?, highlight_sites?, select_site?, reset?)` (host,
  `src/copilotViewTools.js`): `along` is read by `parseDirection` (`viewer3d.js`) and becomes the
  Cartesian line of sight $\hat d = (u\mathbf a + v\mathbf b + w\mathbf c)/\lVert\cdot\rVert$
  (a, b, c: the cell rows; PC1–3: the site's principal axes). A plane in parentheses or braces,
  "(hkl)" or "{hkl}", is viewed along its normal $h\mathbf a^* + k\mathbf b^* + l\mathbf c^* = M^{-1}(h,k,l)$
  ($M$ the cell, rows a, b, c), never read as the direction [hkl] (they differ outside cubic cells:
  30° in a hexagonal one for (100)). The camera goes to
  target + $\hat d$·distance (the direction points at the viewer), screen-up the first of c, b, a
  more than 18° from $\hat d$ with its component along $\hat d$ removed. On the sphere's PCA
  frame $\hat d$ is projected onto the PC axes. A selected site is awaited (≤ 15 s) before the
  view turns, because a new site re-frames its view.
- `current_view()` reports the page, its cards, the highlight, and each 3D view's line of sight as
  the simplest integer $[uvw]$ (|index| ≤ 4) within 2° (`nearestLowIndex`), else its components
  scaled to a largest of 1 (marked ≈).

**Skills** (`copilot/skills.js`, host `src/copilotSkills.js`). The repository's
Claude Code skills (`.claude/skills/<name>/SKILL.md`) are bundled with the app and passed as the
`skills` prop; `parseSkillFiles` reads each front matter's `name` (which must be its folder's) and
`description`, and the "## References" list (`- [label](file.md) — what it covers`, files beside
it, which must be bundled). The system prompt lists `- name: description` only (`skillsBlock`).
`read_skill(name, reference?)` returns the body (its References section replaced by a list of
names) or one reference file, with a note when the skill is a draft. The tool contract's
`resultBudget` (9,000 characters for `read_skill`) replaces the 3,000-character result budget, and
`keep: true` keeps its message out of the 12,000-character turn budget and its compaction.

**Checks on the answer** (the verification's facts catalogue, `copilot/verification/facts.js`
FACTS: one row per facts key, its producing tools, its shape and the check that reads it, in the
order below). A tool may return `facts` beside
`data` and `checks` (kept by the loop, not sent to the model): `assess_convergence` its status,
`detect_symmetry` its group with the point-group facts, its operation count unless sites were pooled, and its
tolerance (`n_ops`, `tolerance_A`, for the subgroup check, 2026-10-24), `analyze_displacement_directions`
`{subject, significant (peak ≥ 3σ), anisotropic (map ≥ 3σ), peak_sigma, map_sigma, tier, because, enhancement, frequency}` (until the 2026-10-14 review's L3, `significant` also counted the map test, which any thermal ellipsoid passes; `tier` and `because` are `directionTier`'s, 2026-10-24), `list_sites`
`[{ref, element, elements, split, flat}]` (2026-10-24), `analyze_modulations`
`{elements, ordered: [{element, q}], general: [{element, q}], long_wave_q, long_waves: [{element, q}], diffuse: [{element, phase, lag, correlation, sigma}]}`
(the engine's long-wave bound, `rules.longWaveQ` = 0.25, and the long waves among each element's three
strongest modes; the diffuse verdicts that passed their bar, `antiphase` or `in_phase`; 2026-10-24), `analyze_clusters`
`{element, members, window, distorted, static, breathing, rigid, split, families}`,
`compute_bond_angles` and `find_gr_peaks` the whole-shell or chosen-window counts
`{centre, partner, window, cn, whole_shell, confirmed}` (review L5), `compute_bond_angles` (when it
returns angles), `analyze_displacement_directions` and `analyze_clusters` (finite clusters) a
`distribution` `{kind: bond_angles | directions | cluster_shape, subject, configurations: 1}`
(2026-10-24), `measure_symmetry_lowering` `{parent, lower, shifted}` (no check reads it yet). The run context adds the watchdog's status,
every ladder group with its operations in the cell and its rank on the ladder, the box (the supercell)
and the run's elements (`contextAuditFacts`). When the model answers, the verification's reading
(`reading.js`) splits it into sentences and clauses (a new clause at `;`, `:` and before
"but", "while", "whereas", "unlike", "although", "though", "however") and looks for positive
claims. One does not count in a question; after a negation (not, no, never, neither, nor, none,
without, lack, absence, cannot, non, yet, stopped, ceased, n't); or after a word that makes it
hypothetical, conditional or a question about it (whether, if, unless, until, once, when, before,
would, could, might, to check / test / see / confirm / verify / determine, test for, check that,
look for, make sure) — each only in the stretch of the clause just before the claim, after its
last comma or "and", "so", "therefore", "thus", "hence" ("With no remaining drift in χ², the run
has converged" is a claim; "To check whether the run has converged" is not). "Converged" after
"a", "an", "any", "every" or "each" names a kind ("a converged run would…"), not a claim.

- *convergence:* "converged", "reached convergence", "at convergence" or "plateau" while the
  latest status — the verdict on every χ² term and their total since 2026-10-24 (Step 14) — is
  improving or diverging, unless the sentence itself says the run still moves (improving, diverging
  or "still falling" asserted, not "stopped improving");
- *chirality / centrosymmetry:* "chiral" (not "achiral", "non-chiral") or "centrosymmetric" (not
  "non-centrosymmetric") in a clause whose named groups (matched as whole symbols, however written)
  all lack the property; a clause that names no known group takes its sentence's, unless it names
  a symbol the checks do not know ("its subgroup P2₁2₁2 is chiral" is not about the parent);
- *inversion lost:* "lose / break / remove … inversion (centrosymmetry, centre of symmetry)" or
  "… inversion is lost" when no group it could be lost from has one: neither the groups the answer
  names nor the parent groups (`parent` in `contextAuditFacts`: the context's average group and the
  ladder's rung with the most operations, or its two ends without operation counts);
- *polar:* "polar" (not "non-polar", "nonpolar", "polar plot / coordinates / angle") in a clause
  whose named groups are all non-polar, read as for chirality (the local-symmetry skill's rule);
- *subgroup* (the user's rule, 2026-10-24, the local-symmetry interview's answer 4a; the groups row,
  after the point-group checks): a group–subgroup relation the answer asserts — "H is a (maximal)
  (t- / k-, translationengleiche / klassengleiche) subgroup of G", "G is a supergroup of H", "G has H
  as a subgroup", or a step of a lowering ("lowers G to H", "from G to H", "G → H", only a connector
  and at most a lowering verb between the two symbols, in a sentence that says lower, reduce, descend
  or break down) — that does not hold. Where the run knows both groups (the context's ladder: each
  rung's point group, operations in the cell and rank tight → loose; `detect_symmetry`'s facts: its
  point group and operations), H is a subgroup of G when it is tighter on the ladder, with fewer
  operations of the cell, which G's count divides (the ladder's rungs are nested:
  `groupsByThreshold` only adds operations as the tolerance grows); the index is $|G|/|H|$ in the
  cell; the type is t when the translations per cell (operations over the point group's order) stay,
  k when the point group stays, else neither (a general subgroup, never maximal). The Demo's
  P-42₁m in F-43m: index 96/8 = 12, the translations 4 → 1 per cell and the point group -43m → -42m
  (3 × 4): neither t nor k. Where the run knows one group or none (a published phase), only the point
  groups are read (`pointGroupOfSymbol`, the 32 groups' subgroup diagram, `isPointSubgroup`): H's
  point group must be one of G's subgroups ("F-43m → P4/mmm" is not: 4/mmm has the inversion -43m
  lacks), a k-subgroup keeps it, a t-subgroup lowers it by its index ("I-42m, t3 of F-43m" holds). The
  index and type are read beside the relation (from the first symbol to just past the second; for a
  chain "G → H (t3) → K (k2)", after each step's subgroup). A negated, hypothetical or asked relation
  claims nothing;
- *direction:* "preferred (preferential) direction (orientation, axis)" when none of the question's
  directions analyses found one: a finding of the user's tiers (2026-10-24: ≥ 3σ, ≥ 1.2× isotropic,
  held at the neighbouring resolution; `facts.direction.tier`), before 2026-10-24 any peak at ≥ 3σ (a
  significant map test alone is anisotropy: L3). A clause that calls it a hint ("a hint of a preferred
  direction", "tentatively", "not a finding") claims no finding and passes; the finding names each
  analysis's σ, enhancement and tier;
- *disorder* (the user's rule, 2026-10-24, the displacement-anisotropy interview's answer 8; the sites
  row): ordered antiphase displacements give a site the same split cloud as random two-site disorder,
  and only the correlation between cells tells them apart. A clause that asserts disorder
  ("disorder(ed)" — not a ranking, "the most / more / least disordered site", nor thermal, dynamic or
  vibrational disorder — or the gate's split-site words) about a site `list_sites` found split
  (`isSplitSite`) or flat-topped (a negative Mardia kurtosis that is not split) — named by number
  ("site 3", "sites 3 and 7"), else by an element the clause names, else one its sentence names — is
  flagged when no `analyze_modulations` of the question tested that site's element (`facts.modulation.elements`).
  Only once `list_sites` ran. On the answer corpus it raises no finding;
- *superstructure:* "cell doubling", "doubles the cell", "zone-boundary order (modulation, mode,
  distortion)" or "commensurate modulation" when no `analyze_modulations` of the question found an
  ordered zone-boundary point; "superstructure", "supercell order", "ordered … displacements at q"
  or "incommensurate order (modulation)" when none found order at a zone-boundary point or a
  general wavevector;
- *long-wave* (the user's rule, 2026-10-24; the modulation row, after the superstructure rule): a
  clause that asserts order ("order(ed/ing)" — not "in order to", not "disorder" — "superstructure",
  "modulat(ion/ed)", "incommensurate", "cell doubling", "correlated … displacements") at a box-scale
  wavevector — a q written after q, k or "wavevector" (`q = (0.1, 0, 0)`, `q=[1/8 0 0]`, `(½, 0, 0)`;
  `reading.js` `qVectorsIn`; never a bare [u v w]) whose every |q_i| is within the facts'
  `long_wave_q`, or a "long-wave(length)", "longest wave" or "box-scale / box-size" wave in words —
  whatever the mode's power: "a long wave is a correlation the finite box can't represent, so it says
  nothing about order at its own q; a point or mode that passes its own test at another q is judged on
  that test alone" (the user's words). A clause that also denies order ("a long wave, not order"), or
  says "nothing" before the order word ("says nothing about order"), claims none; a q at a zone
  boundary or a general wavevector is left to the superstructure rule. Only once an
  `analyze_modulations` ran (its facts carry the bound);
- *cell-doubling* (the user's rule, 2026-10-24, the local-symmetry interview's answer 4b; the modulation
  row, after the long-wave rule): a clause that asserts a cell doubling (the superstructure rule's words,
  or "a doubled cell", "doubles c", "the c axis is doubled", "2a × 2a × c") along the axes it names
  (along a / b / c, a ½ component of a written wavevector or bare tuple, a factor 2 in a cell) when the
  box (the context's supercell) is odd along one of them, or odd along every axis when it names none:
  a doubled cell there does not fit in the box (its ½ wavevector is not on the box's grid), so the
  configuration can neither show nor rule out the doubling — in a sentence about this run (an element of
  it, or the run itself), unless the answer says the box cannot hold it ("cannot hold / fit /
  represent", "neither confirm nor rule out"). And, once an `analyze_modulations` found ordered
  zone-boundary points, a doubling along axes none of them is ½ on ("along c" when the order is at
  (½, 0, 0)); a doubling with no ordered point at all is the superstructure rule's. The Demo's box is
  10 × 10 × 10, every dev case's even;
- *no-order*, *correlated-motion*, *no-correlation* (the user's rules, 2026-10-24, the local-order
  interview's answers 5 and 6: "only antiphase or general-q diffuse order past the bar counts as
  order; in-phase correlation is neighbouring cells moving together (correlated motion), not order,
  and never supports a 'no correlation' statement"; the modulation row, after the cell-doubling
  rule). Order found is an ordered zone-boundary point, an ordered general mode or a diffuse verdict
  in antiphase (`facts.modulation.diffuse`); a correlation found is any of them or a diffuse verdict
  in phase. *no-order*: "no order" (the gate's words: no local / short-range order, only thermal
  motion, nothing beyond the average structure) when order was found, unless the sentence itself
  names order between cells or antiphase ("no order beyond the antiphase correlation"); the finding
  names up to three ("Nb in antiphase between cells [1 0 0] apart (−0.29, 3.7σ)"). *correlated-motion*:
  order between cells ("short-range order", "order between (neighbouring) cells", "diffuse order")
  when none was found — in phase only, "neighbouring cells moving together (correlated motion), not
  order"; with nothing past its bar, unsupported. *no-correlation*: no correlation of displacements
  or cells ("no correlation between neighbouring cells", "uncorrelated" said of cells,
  displacements, sites or atoms, "move independently", "no correlated displacements") when a
  correlation was found, in phase included ("correlated motion, not order, but correlation all the
  same"). Only once an `analyze_modulations` ran. On the answer corpus they raise no finding; no dev
  case passes the diffuse test, and the Demo's three elements pass it in phase;
- *cluster* (review L5): "distorted clusters / tetrahedra / trimers / dimers / triangles /
  octahedra / polyhedra", "… are (adverb) distorted / deformed" (no negation in the adverb slot) or
  "cluster distortion"; "breathe / breathing"; "rigid", "move as (rigid) units / bodies" — checked
  against the `analyze_clusters` facts of the element the clause or sentence names (as a symbol or a
  formula, Mo or Mo₃), or of every analysis for a clause that says "cluster(s)" and names none; it
  fires only on explicit contradictions from every applicable analysis. A null answer gives no
  contradiction. When the element shares a site, an analysis supplies facts only if its analysed
  clusters account for at least half the finite clusters, excluding single atoms. A distortion
  claim needs explicit negatives for shape distortion, split sites and static distortion to
  trigger the check. Breathing and rigidity each use their own answer. A polyhedron word with neither the element
  nor "cluster" may be about another polyhedron (TaSe₆ octahedra beside Ta₄ clusters) and is left;
- *coordination* (review L5): "(n)-(fold-)coordinate(d)", "coordination (number) (of) n", "CN n",
  "tetrahedral / octahedral / square-planar / cubic coordination" (4, 6, 4, 8) for the element
  nearest the claim in its clause (the partner, when the clause names one, narrows the counts):
  it fires when every whole-shell count of that element (`find_gr_peaks`' first shell both ways,
  `compute_bond_angles` in a window whose CN is the shell's within the CN margin, `windowCut`'s
  `whole`) differs by more than half an atom
  and no window the user chose gave n. "n A per B" is B's count of A, read with that centre and
  partner (2026-10-24: "the coordination is 3.99 Se per Ga" was read as Se's, the element nearest the
  number). A clause about part of the shell — the first peak, the short bonds — is not a claim about
  the whole, nor is one stating a window in Å other than the whole shell's; one stating the whole
  shell's window (its top within 0.05 Å, starting no later than its onset: a cutoff "within 2.52 Å"
  counts the same atoms) is a claim about the shell and is checked (since 2026-10-24: before, any
  window in Å made the clause partial, and an answer that gave its window, as the window check below
  asks, was never checked);
- *window* (the user's rule, 2026-10-24, the coordination-shells interview's answer 8: "every CN or
  angle in an answer carries its window in Å"; the coordination row, after the coordination rule): a
  coordination number — "(n)-coordinated", "CN n", "n A per B", "n (A) neighbours" (a polyhedron
  named in words gives no number) — or a bond angle — degrees in a sentence about angles (angle, cis,
  trans, an A–B–C triplet), in a clause that is not about a direction (a cell radius, a cone, an
  axis, PC1–3, a [u v w] or ⟨uvw⟩, a tilt, a family) nor an ideal or reference value — asserted
  without a window in Å: neither in its sentence nor in another sentence of the answer that names no
  element or every element the quoting sentence names (a window stated once for the pair carries its
  numbers; a sentence that names no element is carried by any window). A window is a range in Å
  ("2.18–2.79 Å", "between 2.18 and 2.79 Å", a filled reference "[2.18, 2.79] Å"), a cutoff ("within
  3.2 Å", "r < 3.2 Å") or a range after the word "window", its top at least 1 Å (`reading.js`
  `windowsIn`). Only once an analysis that counts a shell or measures angles ran (`find_gr_peaks` with
  a first shell, `compute_bond_angles`: their coordination facts), whose windows the finding names.
  On the answer corpus it raises no finding (the README GIF's GaSe₄ answer states its window for the
  Ga–Se pair);
- *single-configuration* (the user's rule, 2026-10-24; the distribution row): every analysis in the app
  reads the run's one configuration, so a distribution it gives carries no spread between runs. Once a
  distribution analysis ran (its `facts.distribution`), an answer that quotes a distribution's numbers —
  a sentence with a statistic of it followed by a number (mean, average, median, sd, spread, width,
  mode, modal share, share; peaks / centred at …), a share of it ("80 % cis", "20 % of the angles
  lie …") or a coordination histogram ("3 948 of 4 000 Ga atoms having 4 …"), in a sentence that names
  a distribution (angles, distribution, histogram, neighbours, coordination counts, cluster shapes,
  edges or the edge ladder, breathing, a direction map) or gives degrees — and nowhere says they come from one configuration ("one /
  a single / this one configuration, snapshot, box or run", "single-configuration", "configuration
  alone") is flagged. A test's σ is no number of the distribution ("no preferred direction (peak
  −0.89σ)" is left), nor is a first-shell distance or CN from `find_gr_peaks` (no distribution facts:
  the user's answer 2 takes first-shell quantities as robust). On the answer corpus it fires once, on
  the README GIF's GaSe₄ answer (judged right), and never falsely.

The findings (`{rule, text}`, one per rule) reach the turn as `audit` and show under the answer,
with the `reference` and `evidence` findings below; any finding makes the computed verdict **not
verified**.

**The evidence gate** (the verification's claim catalogue, `copilot/verification/claims.js`
CLAIMS, THY-18). Each row reads a kind of conclusion with `asserts` (the answer checks' claim
reading) and names the analysis it needs in this turn (`backedBy`: `anyOf` — met when any ran, asking
for the first the turn offers (until 2026-10-24 the first listed, and a row whose first tool was not
offered was never unmet) — `firstOffered` or `allOf`), in this order:
order between cells (superstructure, cell doubling, zone-boundary order, modulation, incommensurate
order) and a split site called random disorder (split site, two-site disorder, random
off-centring or off-centring at random, a displacement of ± x Å or ± x Å along a direction — not a
± sampling error) or a split or flat-topped site called disorder(ed) in one clause, with no negation
between (since 2026-10-24, the displacement-anisotropy interview: before, the row read the split-site
words alone, and a flat-topped site called disordered passed; it is met by any `analyze_modulations`
of the turn, and the disorder check above asks for the site's own element) — `analyze_modulations`; a preferred direction —
`analyze_displacement_directions`; distorted, breathing or rigid clusters (clusters, dimers,
trimers, triangles, "cluster distortion") — `analyze_clusters`; distorted coordination polyhedra
(octahedra, tetrahedra, polyhedra; an octahedral, tetrahedral or polyhedral distortion) —
`polyhedral_distortion` where the run offers it, else `analyze_clusters`, either backing the claim (the
coordination-shells interview, 2026-10-24, answer 7: a corner-sharing polyhedron or another extended
network takes a distortion index, never the cluster null; EVIDENCE_RULES says "distorted polyhedra,
polyhedral_distortion"); a coordination number, a polyhedral coordination, a split shell or a Jahn–Teller distortion —
`find_gr_peaks` or `compute_bond_angles`; a lowering of the
average structure (symmetry lowering, lowered symmetry, a coherent shift, a polar shift, a shift
of x Å, "(coherent)"; not "coherent scattering") —
`measure_symmetry_lowering` (`detect_symmetry` when that is not offered); "no order" (no local
order, thermal motion only, nothing beyond the average structure; not the modulation tool's own
"no order that doubles the cell") — `analyze_modulations` (its diffuse verdict included), a directions map with `site_ref`,
`analyze_clusters` for every element of the clarifier's shell catalog whose own first shell holds
0.5–4.5 neighbours (`context/shells.js` `clusterElementsOf`, `CLUSTER_CN_MAX`), and, where the turn
offers it, `polyhedral_distortion` with `centre` for every centre of polyhedra no finite cluster holds
(`networkCentresOf`: no cluster element, its nearest closed first shell of another element holding 4
or 6 within the CN margin, `POLYHEDRON_COUNTS`: the Demo's Ga, a perovskite's B site, both sites of
MgO and CuBr — an extended network, or isolated polyhedra no finite cluster holds either; the
local-order interview, 2026-10-24, answer 5; pinned with and without the tool). The verdict
schema's words (`off_centre`, `cluster_distortion`, `cluster_breathing`, `rigid_cluster`,
`jahn_teller`, `symmetry_lowering`, and an empty `"features": []` anywhere in the text for "no
order") are not the app's: the validation harness adds them to its turns
(`validation/verdict.js` `VERDICT_PHRASINGS`, the verification's `phrasings`), so they read there
as before. Every rule but "no order" reads only sentences about this run: naming an element of the run (as a symbol not followed
by a lower-case letter, so Ti in TiO₆ but not in "Tiny") or the run itself (this / the run,
configuration, structure, model, box, supercell, sample, compound, crystal, material, system; the
sites, atoms, clusters, octahedra, tetrahedra, polyhedra, displacements; site n), so a definition
needs no analysis; with no element list every sentence counts. A step counts when it
answered: no error, and not refused — a refused call (the tool's own `fail` check) backs no claim,
under `anyOf`, `firstOffered` and `allOf` alike (the user's decision A5, 2026-10-24; until then a
refused bond-angle window still counted its coordination). Rules for
tools the turn does not offer are dropped. When the model answers with tools still allowed and
fewer than `maxSendBacks` (2, `DEFAULT_MAX_SEND_BACKS`; a run's `limits.maxEvidenceGates` sets it)
send-backs this turn, the first unmet rule not sent back yet is sent back: a `gate` event (carrying the withdrawn text), a `retract` of the answer's text, the
answer as an assistant message and the note "(From the app, not the user.) Your answer concludes
…, but this question has not run …". Where a refused call would have backed the claim, the note
says so instead ("…, but compute_bond_angles refused its window (it cuts the coordination shell),
and a refused call is no evidence."): for a window cut — a refusal whose data carry `refused`,
`compute_bond_angles`' and `polyhedral_distortion`'s — both fixes, "Run it again on the whole
shell, or, if the user wants that window, ask them (ask_user) and call again with
window_confirmed: true; …"; for any other refusal only "Run it so that it answers, …"; under method
`'off'` no tool, window or remedy ("…, but an analysis that refused is no evidence: this conclusion
needs its evidence from an analysis that answered in this question. …", `OFF_REFUSED_NUDGE`). The
finding and the Outcome's reason name the refusal too ("did not run or refused"). The gate reads the answer with its references filled (as the
checks will), and sends nothing back on the final round or once the turn's time is spent. On the
final round, or once the gates are spent, an unmet rule is an `evidence` finding naming what did
not run; with tools off or unsupported the findings still apply (nothing is sent back). A
withdrawn answer is not lost: if the model then writes nothing, it stands with its finding, and a
Stop keeps it as the partial answer. A step counts as run only when the tool ran (or its identical
earlier run is repeated): not a call to an unknown tool, one skipped by the per-round limit, a
refused question, or a view tool.

**Numbers by reference** (the verification, over the store in `copilot/references.js`). The
verification names each successful result the loop records `r<n>` (in the order of the turn), the
loop puts it first in the tool message (`ref`, kept through compaction), and the verification keeps
the data that message sent (the fitted result, so a reference names what the model
saw). `fillReferences` replaces every `{{r<n>.<path>}}` or `{{ctx.<path>}}` (path steps `.key`,
`.n` or `[n]`; keys may hold `<>+-`, as in `<100>`) by the value: a finite number as written in the
data, a string as is, a boolean, or a list of scalars as `[a, b, c]`; anything else in double
braces that does not start with `r<n>` or `ctx` (a LaTeX group) is left alone. A path written
from the tool message's root, `{{r<n>.data.<path>}}` (the message is `{"ref", "note", "checks",
"data"}`), names the value at `<path>` (`MESSAGE_DATA_KEY`): exact, because no tool's data has a
top-level `data` key (`toolDataShapes.test.js`), and a result that had one would be read at its own
path first. No near miss is filled. An answer whose references still name no value goes back to
the model once (the reference repair, `verification/repair.js`, allowed on any reply, the last
request too), with what each path reaches (`explain`: the object named and the values it holds,
the keys at the step that names nothing, or that no result has the ref); a reference still
unfilled after it stays and is a `reference` finding, and the dock marks it *number missing*
(`components/referenceDisplay.js`), never showing the raw braces. `{{ctx.…}}` resolves against the context as the
model read it (`shownContext`: contextToJson's trimmed copy), never a value the trim removed. An
ended or stopped turn fills the references in every text segment from its own steps (each keeps
its `ref` and the data it sent), and `{{ctx.…}}` from its `start` event's `shown` (`turnState.js`). The `done` event carries the filled `text`, the
`rawText` and `references: {written, filled, unknown}`. `analyze_clusters` asks for a
4,500-character result (`CLUSTER_RESULT_BUDGET`): at 3,000 its result with checks (~3.4k on the
demo) reached the model cut to a text fragment no path could name.

**The computed verdict** (`copilot/verification/verdict.js` `computeOutcome`; the verification's
judge computes it last, after the references, the send-back, the checks and the findings). In
order: **not verified** —
any finding (answer check, unfilled reference, missing evidence); **not achieved** — analyses ran
and every one failed; **partial** — `stoppedBy` max_rounds or no_progress, a reply cut at the
length limit or otherwise incomplete (`UNFINISHED`), a failed step with no later success of the same tool, or a step that warned;
**achieved** — otherwise. Questions to the user, skill reads, view tools and calls that never ran
are not analyses (`isAnalysis`, the one definition, which the dock's footer counts too, through
`tool_end.analysis`). The model may lower the status, never raise it: a `partial` or `not achieved` it
writes stands over a computed `achieved` or `partial` ("the model says the answer is …"). The note
lists the reasons, then the model's sentence; a status the model wrote is `claimed`, and named
("The model said 'achieved': …") when it differs.

**The Workbench's own questions** (`copilot/clarify.js`). The clarifier reads the run's shell
catalogue (`shells.js`, Step 9; `buildShellCatalog` left on 2026-10-19): per ordered pair (centre,
partner) the first shell, its window, the peaks in it, its CN, the first peak alone (to the minimum
between the first two resolved peaks; before, $[r_1 - w, r_1 + w]$ with w the FWHM) and the CN with
the window's top 0.2 Å earlier and later. A window *changes the answer* when its CN differs from
the whole shell's by ≥ max(0.5, 0.15 × CN) (`CN_CHANGE_ABS`, `CN_CHANGE_REL`: `cnChanges`, each
reading's `changesCn`). `readQuestion` reads the user's question for its intent
(bond angles; coordination, polyhedra, neighbours; directions; space group), the run's elements
(element symbols that are English words — In, As, S… — only after "around", "of", "for" or
before "atoms", "sites"), pairs and triplets, a polyhedron (octahedron 6, tetrahedron 4, trigonal
prism 6, square planar 4, cuboctahedron 12), a length or tolerance in Å, and a site number.

- `beforeTurn(question)`, in order: an angle or coordination request with one element and no pair
  or triplet → which bonded partner (shells starting within 1.4× the nearest one's start,
  `BONDED_REACH`; at most 4 options; "Every neighbour type" for coordination); not asked when only
  one partner or when the named polyhedron's CN matches exactly one partner. A named pair or
  triplet (A–B–C: the B–A and B–C shells) → which window, when `ambiguousWindows` finds a split
  shell whose first peak changes the CN (`firstPeak.changesCn`), or a shell not separated from the
  next (`separated` false: its trough above 2 % of the peak) whose 0.2 Å cuts change it; not asked when the named polyhedron's CN matches exactly one option,
  or when the question names the shell (`shellChoice`: "first … peak" → the first peak; "whole /
  entire / full / complete (first) shell" or "both peaks" → the whole shell).
  A directions question with one element and no site number asks about pooling when at least
  two file sites contain the element and an orbit containing it has noncubic site symmetry
  (cubic classes are 23, m-3, 432, -43m, m-3m). Both the question and the tool's pooling
  note count every file site with `elementCounts[element] > 0`, falling back to `el` on
  older rows without counts (`siteHasElement`). The worker selects individual atoms of that
  species. For example, six pure O sites plus a Sr site containing one O give seven sites.
  `all` counts each file site once across species.

  Orbit membership uses the symmetry basis after folding or pooling (`symmetrySites`).
  The question checks the orbit filling and its members for minority occupations. It offers
  one verified file reference per orbit named for the element. If none is available, it
  offers up to three matching file references directly, without assigning an orbit. Each
  single-site selection includes all species at that reference. Pooled positions cannot
  establish equivalence of the individual displacement clouds.
  A space-group question with no length in Å → which group, when ≥ 2 ladder rungs
  reach ≥ 1.25× the noise floor (`NOISE_FLOOR_MARGIN`, `context/runContext.js`).
- `beforeCall(tool, args, { questionText, session })`, for a tool with `shellWindows(args)`: a
  window overlapping its first shell whose CN is below the whole shell's by the margin (the one
  cut rule, `windowCut`, Step 9; `compute_bond_angles` refuses on the same rule, so a window asked
  about here is the one it would refuse) is asked about (whole shell, or keep), unless both its
  bounds appear in the question (or in an answer to an earlier Workbench question). Settled without asking (`{ settled: true, args, note }`): a window
  the user already chose for in this turn (`session.windows`, keyed by centre, partner and window
  to 0.01 Å) runs in the choice; with the question's `shellChoice`, the first peak keeps the window
  (confirmed) and the whole shell replaces it. The loop asks nothing for a call identical to one
  in its cache.
- `resolveClarification`: the chosen option's note (appended to the user's question as
  `(The Workbench asked: "…" — …)`) or the chosen window's arguments, remembered in the session; a
  skip takes the default; a typed answer is passed on verbatim, or for a window read as two
  numbers and applied to the window the question was about (`windowIndex`).

The loop asks only when tools are on, an `askUser` exists, and fewer than `maxQuestions` questions
were asked; each is an `ask_user` step with `app: true`.

**Asking the user** (`ask_user`, module, `copilot/askUser.js`). An *interactive*
tool (`interactive: true`): it is never answered from the duplicate-call cache, has no time limit,
and its wait is subtracted from the turn's clock. `normalizeAskRequest()` turns the arguments into
`{question, options: 2–4 × {label, description?}, allowOther, defaultIndex}` (plain strings read as
labels, `"label — description"` split at a spaced dash, labels deduplicated case-insensitively, the
default matched by label or by number 1–4) and throws on an empty question or fewer than two
distinct options. The tool calls `askUser(request, { signal })` from the tools' context (the
turn's ask-user port, which `useCopilot` supplies), which shows the question card and resolves with
`{answer, source: 'option' | 'other' | 'skipped', index}`; `answerResult()` turns that into the
tool's data and one check ("use exactly this choice", the typed answer verbatim, or "use your
default and say you assumed it"). A second call in the same round, or a third in the question, is
answered with an error, and its card reads *Not asked*. The turn's abort signal rejects the wait (Stop, a run
change, an unmount). `ASK_RULES` join the prompt when the tool is offered (`copilotSystemPrompt`).

In the composer, address field and both cards, Enter that accepts a word leaves the action pending.
Its repeats are ignored even if focus moves. A card suppresses at most one click or submit in the same task.

**The context window** (`provider/contextGuard.js`, `provider/ollama.js`). The model port's
`prepare` asks the guard for its plan before each Copilot request (`planCopilotChat()`): the
server kind and, below, the context it sizes or the refusal (`ContextLimitError`, before anything
is sent). The request as sent carries that plan (`sent.plan`), and `streamCopilotChat()` sends
it under it. A server is probed only when it is local or on port 11434: `GET /api/version`
answering a version is Ollama; `GET /api/v0/models` listing load states is LM Studio; anything
else is sent unchanged (`client.js`).

The dock's meter (`useCopilot.js`) checks the window on connection, on a change of model or
address and after each answer. A switch shows the next request, in tokens alone until the window
is known. The old window, refusal, running request and peak go away, even if the old server
answers later or the user switches back. The cost so far carries over.

- **The estimate** (`estimatePromptTokens`): the characters of every message's content, tool
  names and the tool schemas' JSON divided by `CHARS_PER_TOKEN` = 2.5, those of tool results and
  call arguments (JSON dense with numbers) by `JSON_CHARS_PER_TOKEN` = 1.4, plus
  `MESSAGE_OVERHEAD_TOKENS` = 8 per message. Deliberately high: the Demo's first request is 28,382
  characters → 11,386 estimated, 8,437 measured (gemma4:26b); tool JSON reads at 1.64 characters
  per token (the 2026-10-12 review), above the 1.4 assumed.
- **Ollama** (`planContext`): needed $= \text{estimate} + 8192$ (`REPLY_RESERVE_TOKENS`). Refused
  when needed exceeds the model's maximum (`/api/show` `*.context_length`). Otherwise `num_ctx`
  = the loaded context (`/api/ps`) when it holds the request, else this conversation's earlier
  value when it still does, else $\max(16384, 8192\lceil \text{needed}/8192\rceil)$, capped at the
  maximum; `num_predict` = `num_ctx` − estimate. The request goes to the native `/api/chat`
  (NDJSON; messages converted: string content, object arguments, `tool_name` on tool results; no
  `tool_choice`). After the reply, `prompt_eval_count` below 0.4 × the estimate
  (`READ_SHARE_LIMIT`) stops the turn: the server cut the prompt anyway.
- **LM Studio**: when the model is loaded with `loaded_context_length` < estimate + 4096
  (`LMSTUDIO_REPLY_MIN_TOKENS`), the turn is refused with the context length to load it with. A
  model not loaded yet (JIT) is checked at the reply's first fragment, once the request has loaded
  it: a window too small aborts the request and stops the turn before anything is shown. The
  native Ollama request carries `Authorization: Bearer` when an API key is set.
- **Why** (measured on Ollama 0.40.2): a prompt longer than `num_ctx` returns 200, after Ollama has
  dropped whole messages and cut the rest to half the window keeping its first 5 tokens
  (`truncating input prompt limit=2051 prompt=5694 keep=5` at 4,096); the model then answers
  without the rules or the run.
- A reply that stops at the length limit (`done_reason` / `finish_reason` `length`) sets `cut` on
  the turn; one a filter or an error stopped, that lost a data line, or that ended without the finish
  marker its server is known to send (`provider/replyEnd.js`), sets `reason` (`turnPolicy.js` `UNFINISHED`). The dock then shows "This answer may be
  incomplete." No call from such a reply runs (llm README, *A cut reply says so*).

**The verdict.** The prompt asks every answer to end with `Outcome: <one sentence>` — what the
evidence shows or what is missing — and tells the model not to grade itself (THY-18).
[`copilot/verification/outcome.js`](../../web_app/frontend/src/llm/copilot/verification/outcome.js) `parseOutcome()` reads
the line:

- the **last** such line wins;
- decoration is tolerated (bold or italics, inline-code backticks, a list bullet or heading
  marker, an en dash or a colon). The prompt shows the line in backticks, and some models copy
  them;
- a status word first (achieved, partial, not achieved; `not_achieved` too), as the old prompt
  asked, is read as the model's claim; any other first word stays in the sentence.

The line is removed from the answer text. The chip shows the **computed** verdict
(`computeOutcome`, above), with the model's sentence in its note; a model's status is kept as
`claimed` and never decides.

---

### Step 18 — Cluster distortion against a shuffle null (`analyze_clusters`)

**Why.** A g(r) peak cannot tell a cluster distortion from thermal spread, and a displacement-direction
map pooled over a cluster's vertices cancels it (each vertex has its own local frame). The question a
lacunar-spinel referee asks — *are the M₄ tetrahedra distorted, how, and is that more than the atoms'
own motion?* — needs the clusters themselves. Reference: `cluster_distortion()` in
[`rmc_toolkits/clusters.py`](../../rmc_toolkits/clusters.py); browser port
[`workers/clusters.js`](../../web_app/frontend/src/workers/clusters.js), parity-tested against
`clusters_fixture.json` (`tests/generate_clusters_fixture.py`; integers exact, floats to $10^{-9}$; the
demo's 4000 clusters agree to $6\times10^{-11}$ relative).

**Input.** The per-site displacement clouds of the PCA engine (`load_site_displacements` /
`siteDisplacementsFromRmc6f`), which now keep each atom's cell indices; an element; a window
$[r_\min, r_\max]$ (Å, ≤ 8 at the boundaries). A coordinates-only file (no site/cell columns) is refused.

**Templates (the requested element shares no site).** Sites whose label is the element are bonded when the distance
between site means, over unit-cell image shifts $|n_i| \le \lceil r_\max/w_i\rceil + 1$ ($w_i$ the
perpendicular widths), lies in the window (± `WINDOW_TOL`). A breadth-first walk from each unvisited site
assigns integer cell offsets; a site bonded to its own image, or reached twice at different offsets,
makes the network **extended** (chains or a net — no clusters). Each finite component is a template:
member sites in site order, their offsets, and its bonds as sorted member pairs. The site positions
are the means *not* wrapped into [0, 1) (`site_cell_fractional`, `siteCellFractional`): an atom of
the site in cell $n$ sits at $(n + \mathbf f_s)/N$, so a site at fraction 0 whose mean is a hair
negative stays at −0.0001 and its cluster takes its atoms from one cell (wrapped to 0.9999, the
template paired each atom with its partner of the next cell: the 2026-10-12 review's rigid dimer
went from z = −32.5 to −0.6). The dominant kind (members, bonds) by cluster count is analysed, ties
to the smaller kind; the other kinds are listed after it.

**Clusters (configuration).** One cluster per template per cell $c$: member $m$ is the atom of site
$s_m$ in cell $c + o_m$ (mod the supercell); a cluster with a missing atom is skipped and counted.
Each cluster is measured with its own template's bonds: templates of one kind need not list them
alike (two Mo₃ chains bonded 0–1–2 and 1–0–2).
Member positions are $\mathbf b_m + \mathbf u$, with $\mathbf b_m = (\mathbf f_{s_m} + \mathbf o_m)\,A$ the
template geometry and $\mathbf u$ the atom's displacement from its site mean — so a bond's length is
measured however far it stretches.

**Elements that share a site.** Before building templates, check just the sites that hold
the requested element. If any also holds another name, including `Va`, use the atom walk below
(`_occupied_templates`, `occupiedTemplates`). Otherwise the site walk above applies unchanged.
A missing row alone, a site of `Va` alone and sharing among other elements leave that walk intact.

1. For the requested element, take every site where it occurs, even once. For each pair of sites
   and relative cell offset, collect the cells where **both** places hold this element. Use the
   length of the mean Cartesian bond vector over just those cells, with the same inclusive window
   and $10^{-9}$ Å tolerance. Zero joint cells give no bond. Follow a bond supported by 1–7 cells,
   but only count a cluster containing it. Every internal bond needs at least 8 joint cells for analysis.

   **Image search** (`_stray_shifts`, `strayShifts`). If rows share a site and wrapped cell,
   the last row supplies the occupant for both the search and the walk. Set aside displacements longer than
   $\max(r_\max,1\,\text{Å})$ for the search only. If the largest remaining displacement is $r$
   (zero if none), the two remaining means can move a bond vector by at most $2r$. Search out
   to $r_\max+2r$ around the site means. For each wrapped offset pairing a stray with another
   atom of this element, all box images have the same $n$ joint cells. Sum the stray displacements
   at the second end minus those at the first, divide by $n$, and shift the search centre by that
   correction. The perpendicular cell widths bound the possible images along each axis. Merge
   the candidates in shift order and test the full mean vector, including every stray.
2. Walk from each unvisited atom, following bonds to present atoms of the element. Identify an
   atom by site and wrapped cell, and carry its unwrapped cell offset along the path. Reaching it
   at another offset marks the component as a network. Report an extended network if at least
   one atom belongs to such a component and together they hold at least half the visible atoms
   of the element. Otherwise analyse the finite components.
   Count single atoms separately. Keep the number of atoms in network components even when
   they form a minority.
3. A different occupant at a bonded place is a neighbour. A missing row and `Va` both mean an empty
   place (`Va` in the counts), and `Va` cannot be queried as an element here. Count a neighbour once
   per component by wrapped place, even if several bonds reach it. For each foreign element report
   the count, mean and population sd in Å of all present bond lengths to it. Three bonds to one
   neighbour give three distances. **Limits.** If the element never occupies both ends together
   at that offset, the distance to a foreign neighbour is unknown. A foreign atom on a site where
   the requested element never sits is invisible to this analysis.
   One wrong cell index can create a bond seen in just one cell and make ordinary clusters appear next to an empty place.
4. A kind has equal member and edge counts and the same multiset of neighbour names. List all
   kinds by decreasing count. Within each kind, group clusters by member sites and relative
   offsets, edges and the occupant of **each** neighbouring place relative to the first member,
   modulo the box. The walk orders atoms by site position then displacement.
   A cluster **can be tested** if every internal bond has at least 8 joint cells and at least
   one other cluster belongs to its group. A cluster alone in its group is only counted.
5. Rank kinds by the number of testable clusters. Require at least 20 and prefer a qualifying
   kind without foreign or empty neighbours. Break ties by fewer members, fewer edges, then
   the sorted list of neighbour names in lexical order. With no joint bond, return `no_clusters`
   even when the site means lie in the window. If bonds exist but no finite kind qualifies and
   the network rule does not apply, return `too_few_clusters`.
6. Only the selected kind's testable clusters enter `kind.clusters`, the templates, observed
   statistics, both shuffle nulls and outliers. Centre each member's displacements within its
   group and pool those residuals by site for the split test. The summary returns facts only
   when the analysed clusters make up at least half of **all** finite clusters, including
   those only counted. Single atoms and network atoms are outside this denominator.

The counting note subtracts the analysed clusters and combines the rest by size, calling
those of the analysed size “other”. It names the two most frequent sizes (smaller first on
ties) and a third if it is the only size left. Otherwise it totals the **clusters** of the
remaining sizes. The total says “other clusters” if it includes the analysed size and
“clusters of other sizes” otherwise. Single atoms and atoms in networks are always named when present. Without
an analysed kind the same counts follow the reason, starting with “Counted”.

The engine adds `neighbours` to the kinds and returns `singleAtoms`, `networkAtoms` and
`bondLengthsForeign` in element-name order. The summary gives `kinds` (members, edges, neighbours, count),
`single_atoms`, `network_atoms` when nonzero and `bond_lengths_foreign` (count, mean to four
decimals and sd to three). The engine retains full precision and every kind, with count
named `clusters`. The summary lists the ten most frequent kinds, replacing the tenth with
the analysed kind if it ranks lower.
Only when kinds are omitted, `more_kinds` gives their number (`kinds`) and total count (`clusters`).

**Statistics** (pooled over the templates used for the shuffles; $L_{ce}$ = length of bond $e$ in cluster $c$):

| Key | Definition |
|---|---|
| `meanEdge` | $\langle L\rangle$ over all bonds |
| `ladder` | mean over clusters of each cluster's $k$-th shortest bond |
| `ladderWidth` | $\langle \max_e L_{ce} - \min_e L_{ce}\rangle_c$ |
| `shapeRms` | $\sqrt{\langle (L_{ce} - \bar L_c)^2\rangle}$ — shape distortion |
| `breathingSd` | population sd of $\bar L_c$ — size fluctuation |
| `eRms`, `t2Rms` (4 members, 6 bonds) | with opposite pairs $(e,e')$ = (01,23), (02,13), (03,12): sums $p_k$ and differences $d_k$; $\sqrt{\langle\sum_k (p_k-\bar p)^2\rangle/2}$ (E, tetragonal-type) and $\sqrt{\langle\sum_k d_k^2\rangle/3}$ (T2) |
| `t2Trigonality` | $\langle \sum d_k^4 / (\sum d_k^2)^2\rangle$ over clusters with $\sum d_k^2 > 0$: $1/3$ when the three opposite pairs differ alike (three bonds at one vertex long or short — trigonal, C₃ᵥ), 1 when one pair alone does (one bond against its opposite); a uniformly random direction averages 3/5 |
| `longAxis`, `shortAxis` | fraction of clusters whose gyration-tensor axis of largest / smallest eigenvalue (`eigh`; the port's Jacobi `eigenDecomposition`) is within 15° (`AXIS_CONE_DEG`) of a lattice direction of the family <100> (a, b, c), <110> (a ± b, …) or <111> (a ± b ± c, 4); for a dimer the bond itself is the long axis |

**The shuffle null.** For shuffle $k = 0 … 199$ (`DEFAULT_SHUFFLES`), each member $m$ of template $t$
takes its displacement from the cluster $\pi_{k,t,m}(c)$ instead of $c$, with $\pi$ the stable argsort
of the keys $\mathrm{mix32}(h_{k,t,m} \oplus c)$, $h$ chained lowbias32 hashes of the seed (`0x5EED`),
$k+1$, $t+1$, $m+1$ — the same integers in both engines. This keeps every site's displacement
distribution (spread, anisotropy, non-Gaussianity, bimodality) and destroys only the correlation between
the atoms of one cluster. RMC moves atoms one at a time, so without data a configuration *is* this null;
a departure is a correlation the data put in. Each statistic is reported as observed, null mean, null sd
($n-1$) and $z = (\text{obs} - \text{mean})/\text{sd}$ (`null` when sd = 0, which equal shuffles give exactly), elementwise for the
ladder and the axis families. With thousands of clusters a 1 % effect reaches $z > 3$, so the Copilot's
checks also require an effect size (Step 17).

**The shape null (`shapeNull`, the 2026-10-14 review's L2, approved for batch 1).** The null above
also removes collective motion. A collective size fluctuation — breathing, every member moving out or
in together — then *lowers* the shape statistics, because the null spreads the same radial
displacements over independent atoms: the validation's breathing Mo₃ triangles (sd 4 %, shape
regular) read "28 % LESS distorted", and the gyration-axis test read breathing tetrahedra as a shape
preference (synthetic 10×10×10 Nb₄: long axes along <100> z = +6.2). So a second null keeps each
cluster's breathing. With $\mathbf r_m = \mathbf b_m - ar{\mathbf b}$ (the template about its
centroid), a cluster's breathing is its least-squares scale
$arepsilon_c = \sum_m \mathbf u_{mc}\cdot\mathbf r_m / \sum_m |\mathbf r_m|^2$, and the
breathing-free displacements are $\mathbf u'_{mc} = \mathbf u_{mc} - arepsilon_c\mathbf r_m$. The fit
takes out a share $eta_m = |\mathbf r_m|^2/\sum_k|\mathbf r_k|^2$ of each member's own radial noise:
for members of equal radial variance $v$, the residual's radial variance is $v(1-eta_m)$ whatever the
geometry, so the radial component of $\mathbf u'_{mc}$ is scaled by $1/\sqrt{1-eta_m}$ (without it the
shuffled shapes came out ~6 % too regular for independent atoms, z ≈ +2.5 with only 64 clusters). Shuffle $k$ puts
in slot $c$ the members' corrected residuals from the clusters $\pi_{k,t,m}(c)$ (the same permutations),
removes the breathing their combination happens to carry, and adds the slot's own
$arepsilon_c\mathbf r_m$: every null cluster has exactly its own size. The shape statistics
(`ladder`, `ladderWidth`, `shapeRms`, `eRms`, `t2Rms`, `t2Trigonality`, the axis families) are read
against `shapeNull`; its size statistics are no test and are left out (`SIZE_STATISTICS`:
`meanEdge`, `breathingSd`, read against the independent-atom null). Synthetic checks (10×10×10):
independent atoms — every shape statistic within 0.3 % of `shapeNull`; breathing tetrahedra (sd 4 %) —
edge spread −23 % against independent atoms (z = −24) but +0.5 % (z = 0.6) against `shapeNull`, no axis
family at |z| > 2, breathing +67 %; one vertex pushed out per cluster — the edge-spread excess goes too
(the vertex sites' own two positions hold it), the pattern stays (trigonality z = −16.5, long axes
along <111> z = +16.8). The verdict names split member sites (PC1 excess kurtosis ≤ −0.5 and
3 sampling errors below 0; Step 20): there the null holds the distortion's amplitude.

**The average cluster.** The template's own bonds $|\mathbf b_j - \mathbf b_i|$ (a *static*
distortion shows here, not in the shuffle test, which keeps the site means) with each bond's sampling
error $\sqrt{\sum_{s\in\{i,j\}} \langle (\mathbf u\cdot\hat e)^2\rangle_s / N_s}$ from the two sites'
displacement spreads along it; `ideal` gives the sorted bonds averaged over templates, the largest
spread, the median sampling error and the largest spread / error. Six independent normal bonds span
~2.5σ on average and exceed 5σ in under 1 % of cases.

When the element shares a site, test **each shuffle group of the analysed kind with at
least 8 clusters** (`_average_test`, `averageTest`). For a group of $n$ clusters use the sample
variance of each member's projected displacements, with divisor $n-1$. The squared edge
error is the sum of the two sample variances divided by $n$. Divide the group's edge
spread by its median edge error (floor $10^{-12}$ Å). For $g$ tested groups, compare each
ratio with $\sqrt{5^2 + 4\ln g}$, which is 5 for one group. The tail probability for the
range of normal edges scales approximately as $\exp(-x^2/4)$, so the correction reduces
the per-group probability by a factor of $g$.

The group with the largest ratio supplies `ideal` and the single `idealSpread` evidence
record, including the actual threshold in `bar.z`. Ties favour more clusters, then the
first group in the geometric walk. If this group contains fewer than all analysed clusters,
`ideal.clusters` gives its size and the summary copies it to `average_structure.clusters`.
The summary uses the analysed count as the denominator.

- If any group reaches the threshold, `staticDistortion` is true. When only some clusters
  belong to passing groups, its `clusters` field counts **all** of them and the sentence
  says “in at least … of the … clusters”. With all clusters passing, omit that qualifier.
  When `ideal.clusters` is present, the next sentence names that many clusters as the
  group where the distortion is clearest before giving its edge range and sampling error.
- If none passes and all analysed clusters were tested, the finding is false (regular).
  For several groups the sentence gives the number of groups and the minimum and maximum
  over every template's `idealEdges`. For one group it gives the edges and sampling error.
- If none passes and only some were tested, the finding is null (`partly_tested`).
  Its `clusters` field counts the tested clusters. The summary reports that coverage and
  the strongest group's numbers. The answer check has no static fact.
- With no tested group the finding is null (`undefined_statistic`) with no evidence.
  Omit `ideal` and the average-structure rows and report “Average shape: not tested.”

**Outliers.** `brokenEdgeFraction` — bonds of the analysed clusters whose length in the configuration
lies outside the window; `extraContacts` — pairs of the element within the window (the triplets
engine's linked-cell count over every atom of the element, positions rebuilt as
$(\mathbf f_s + \text{cell})/N + \mathbf u A^{-1}$) minus the template bonds inside it, those of
clusters missing an atom included: atoms crossing the gap between clusters; per atom, $2\times$ that
over the element's atom count. On shared sites the contact search, the bonds subtracted
and the atom count all use only the atoms in the analysed clusters.

**Synthetic checks** (`tests/test_clusters.py`, 6×6×6 cells of an Nb₄ tetrahedron, a Ga₂ dimer and a
Se): independent noise — every \|z\| < 3, against both nulls; one random vertex per cluster pushed
0.3 Å out along its 3-fold axis — average cluster regular, trigonality z ≈ −8, long axes along <111>
z ≈ 9, breathing lower than the null's binomial count of pushed vertices; the same vertex pushed
everywhere — average cluster spread ≈ 45 SE, local statistics at the null; every cluster breathing
(sd 4 %) — breathing up, shape "less distorted" against independent atoms, regular against
`shapeNull`.

**The demo (GaTa₄Se₈, 250 K, Ta 2.65–3.33 Å, 4000 clusters).** Ladder width 0.295 Å against 0.370 Å
in the shape null (−20 %, z = −50; 0.386 Å, −23 %, against independent atoms): the RMC clusters are
*more rigid* than independent atoms at their own size; breathing +27 % (z = 31); short axes along
<111> in 19 % of clusters against 14 % (z = 9.2), long axes along <111> 16 % against 14 % (z = 4.3) and
along <110> 23 % against 21 % (z = 2.4) — <111> the axis of the distortion small-box PDF fits report for this compound
([Yang et al., Phys. Rev. Research 4, 033123 (2022)](https://doi.org/10.1103/PhysRevResearch.4.033123));
average cluster 3.031–3.054 Å, 5.5 SE.

**The verdict** (`verdict`, always returned; architecture candidate 5, 2026-10-19). The engine
decides what its statistics show, so the Copilot's `analyze_clusters`, arm A+ and a script read one
answer; the tool only renders it (`CLUSTER_SENTENCES`). The rules are the ones the tool's summary
applied until then, ported rule for rule and echoed in the verdict (`CLUSTER_RULES`). Decisions use
the unrounded statistics. The tool decided on its rounded rows (z and changes to 2 s.f., the axis
fractions to 3 s.f.), so a statistic within rounding of a bar can now decide differently. None of
the Demo, the dev cases, the fixtures or 1,010 compared tool results did: the old summary and the
new renderer gave the same data and checks for every one.

- A **Finding** is `{answer, because, evidence}`. `answer` is true or false, or null where the
  question does not apply, its statistic is undefined or coverage is insufficient. `because`
  is a closed code (`CLUSTER_BECAUSE`). The evidence lists passing records first, followed by
  the rest in a fixed order. The average-shape test retains only the strongest group's record.
- An **Evidence** record is `{statistic, against, observed, null, z, change, changeKind, bar,
  clears, side?, strict?, site?}`. `against` is `shapeNull`, `independentNull`, `samplingError`,
  `siteKurtosis` or `window`; `change` = observed/null − 1 (`ratio`) or observed − null
  (`difference`). `bar` maps a field of the record (z, change, observed) to its threshold, and
  `side` says which way it is cleared: `above` ≥ bar, `below` ≤ −bar, absent |value| ≥ bar
  (`strict` makes each comparison strict). `clears` is `evidence_clears(record)`, so it is
  recomputable from the record: the tests recompute it for every record of the fixtures, in both
  engines. Every number is finite or null.

| Finding | Reads | Answer |
|---|---|---|
| `distorted` | ladder width against the shape null (above); T2 trigonality (tetrahedra; either way, \|Δ\| ≥ 0.02); every axis family (above: obs/null ≥ 1.1); each at z ≥ $z_q$ (\|z\| for the trigonality) | true when the width clears (`edge_spread`), else an axis family (`axis_family`), else the trigonality (`trigonality`); false `less_distorted` (the width below, no pattern) or `within_null` |
| `lessDistorted` | ladder width against the shape null (below) | true `below_null`; null for one edge (`single_edge`, a dimer) |
| `breathing` | breathing sd against independent atoms | true `above_null`; false `below_null` (the size stiffer) or `within_null` |
| `rigid` | ladder width (below) and breathing sd (below) | true when no split member sites and the width is below without a pattern (`less_distorted`) or the breathing is below (`stiffer_bonds`); false `split_sites`, `pattern` or `within_null` |
| `staticDistortion` | the largest edge spread in sampling errors (`idealSpread`, null 0) across tested groups or site templates | true at $z \ge \sqrt{25 + 4\ln g}$ for $g$ tested groups on shared sites, otherwise at $z \ge 5$. A negative requires full coverage |
| `splitMemberSites` | each member site's PC1 excess kurtosis (`split_site_evidence`, Step 20) | true when at least half of the analysed kind's member sites are split; `sites` lists every split one, `memberSites` the member sites |
| `trigonalLean` | T2 trigonality against the shape null | true when \|z\| ≥ $z_q$ and \|Δ\| ≥ 0.02: `leans_trigonal` below the null (C₃ᵥ), `leans_one_edge` above; null for other clusters (`not_tetrahedra`) |
| `favouredAxes` | every long- and short-axis family against the shape null (above, at $z_q$) | true when any family clears; `families` gives each its own answer |
| `window.extendedNetwork`, `.mixedSizes`, `.bondsOutsideWindow`, `.contactsBetweenClusters` | the network; the share of clusters outside the analysed set; bonds outside the window; contacts between clusters per atom | an extended network; a share > 0.1; > 0.05; > 0.05 (`above_bar`) |

**The shared bar.** "Distorted" is true when any of $q$ one-sided questions says so: the ladder width
(more than one edge), the trigonality up and down (tetrahedra), and each axis family. That is
$q = 3$ for a pair, 9 for a tetrahedron and 7 for any other cluster. Each is asked at
$z_q = \sqrt{8 + 2\ln q}$ (3.19, 3.52, 3.45), where $q$ normal tails together stay near the 0.27 %
of one two-sided test at 3. The other findings keep $z = 3$. In made-up boxes of independent atoms with
27 to 1,000 clusters, the rule before (24 shuffles, $z = 3$) called 27 of 6,000 with pairs, 144 of
6,000 with triangles and 246 of 6,300 with tetrahedra distorted; this one 16, 56 and 28.
A limit: where the null has only about one cluster or fewer along a family, a few clusters there can
reach the bar. Of 1,560 boxes whose tetrahedra all share one fixed distortion or none (64 to 512
clusters), 9 were called distorted against the null (79 before), 8 of them for this reason.

When no kind is analysed every shape finding is null, with `because` set to `extended_network`,
`no_clusters` or `too_few_clusters`, and `window.extendedNetwork` says which (true or false). The split member sites
come from the engine's own member clouds (`site_ellipsoids` / `siteEllipsoids`, pinned by
`pca_sites_fixture.json`). The Demo's Ta₄: distorted (`axis_family`: <111> long and short axes),
less distorted, breathing, not rigid (`pattern`), statically distorted (5.5 SE), no split member
site, 8 % of the bonds outside the window.

**Parity and margins.** `tests/generate_clusters_fixture.py` writes the verdicts and their closed
vocabularies into `clusters_fixture.json`. It refuses to write a case where a decided statistic
sits within 1e-6 of its threshold, so the two engines, which agree to ~1e-12, cannot disagree on a
verdict there; `tests/test_clusters_fixture.py` fails when the file is stale. Known answers
(`tests/test_clusters.py` and the JS engine tests): independent atoms find nothing; one edge
pinched (vertices 0 and 1 moved ±t along it, t ~ N(0, 0.15 Å) per cluster) is `edge_spread` and
`leans_one_edge`; rigid tetrahedra are less distorted and rigid; breathing tetrahedra breathe and
nothing else (against independent atoms their edge spread is at z < −3, against the shape null it
is not); one vertex pushed gives `axis_family` and `leans_trigonal`; Jahn–Teller F₆ octahedra (6³
cells, every F site split, κ₁ ≈ −1.3) give split member sites, distorted (axis family), less
distorted and not rigid (`split_sites`); rigid dimers give `stiffer_bonds`. On the validation's
dev cases (dev-breathing, dev-jahn-teller, dev-cell-wrap) the engine gives the decisions the tool
gave.

**Cost.** The site walk checks (sites of the element)² × image shifts. The atom walk also checks
all cells per candidate bond and sorts the atoms before traversal. For each site pair, each
distinct offset involving a stray needs a joint count over the occupied cells of the first site.
This cost depends on the occupations and number of strays. Each shuffle is linear in the
atoms of the element. The demo, with 200 shuffles: 2.8 s in Python (load included), 4.1 s in the port after the parse.

---

### Step 19 — Displacement modulations: order that enlarges the cell (`analyze_modulations`)

**Why.** The average structure (and so `detect_symmetry` and the noise floor of Step 5) folds every
cell into one: it cannot show order whose period is longer than one cell — the cell doubling of
GaNb₄Se₈ below 29 K (P2₁2₁2₁, $c' = 2c$; Yang et al., Phys. Rev. B 109, 144101 (2024)) or of
GaTa₄Se₈ below 50 K, tilts, charge-density waves. The configuration can. Reference:
`displacement_modulations()` in [`rmc_toolkits/modulations.py`](../../rmc_toolkits/modulations.py);
port [`workers/modulations.js`](../../web_app/frontend/src/workers/modulations.js) (a separable DFT
for numpy's `fftn`), parity-tested against `modulations_fixture.json`
(`tests/generate_modulations_fixture.py`; the 5 K run agrees to $10^{-15}$).

**Which atoms enter each test.** A reference site holding two or more species names is
shared, including a site with one element and `Va`. The engines check this before changing the
input. Missing atoms alone do not make a site shared. With no shared site the Fourier path and
its result are unchanged. Otherwise the following two analyses run separately.

- Only sites filled by one species enter the Fourier calculation below, including any site of
  `Va` alone. Its significance family counts the elements moving on those sites. The engine
  keeps the moving-site count in `sites` and lists only those sites in `siteRefs`.
  The summary uses those numbers for `sites` and names the sites before the findings.
- On each shared site, take each real element's occupied cells separately. Subtract the mean
  Cartesian position of just those atoms on that site. Atoms sharing a site number and cell
  each contribute one observation, including in the shuffle. Empty places contribute no rows.
  A single atom fixes its own mean and leaves no independent displacement. It gives
  `not_testable` before the RMS check.
  The test never compares element means, combines different shared sites, or tests correlations
  between neighbouring cells. A wave can be visible in one set of atoms and absent in the other.

**Waves on a shared site** (`occupied_waves` in [`site_waves.py`](../../rmc_toolkits/site_waves.py) and `occupiedWaves` in `workers/modulations.js`).
The assumption is “If there is no wave, the element's displacements could be exchanged among its cells, and only chance would change”.
For the current element let $E$ count all real elements in the file and $S$ count the shared sites
holding that element. Neither count changes when a call names one element.
Use the one-sided three-standard-deviation tail $\alpha=0.0013498980316301$ and the per-site
limit $\alpha/(ES)$. The following steps apply to one element and site.

1. Test every nonzero grid point, keeping the smaller linear index of each $\pm q$ pair,
   including long waves. Start the fit with a constant. For each $q$ remove the current fit
   from the columns $\cos(2\pi q\cdot c)$ and $\sin(2\pi q\cdot c)$ at the occupied cells $c$.
   Rotate to orthogonal columns, keeping squared lengths above $10^{-6}n$ for $n$ atoms, then
   normalise. Write $U$ for these $r$ columns. A doubling has one column. Occupation alone
   can leave only one even at a general $q$. With $Y$ the $n\times3$ residual displacements,
   explained motion is $\lVert U^T Y\rVert_F^2$ in Å².
2. Judge a point only for $r>0$ with every row leverage $\sum_j U_{ij}^2\le1/8$
   (absolute tolerance $10^{-9}$). If the phase groups have counts $m_j$ and $b_k$ groups
   have size $k$, require $n!/(\prod_j m_j!\prod_k b_k!)\ge ES/\alpha$.
   Count groups by phase modulo one cycle to six decimals and compare in logs. This rough
   screen ignores exchanges of equal-sized groups. The phase groups are fixed by occupation.
   Apply both screens in every round, with the current fit removed for leverage.
3. Put $V=U^T\mathrm{diag}(\lVert Y_i\rVert^2)U$ and
   $R=\mathrm{tr}(V^{-1}U^TYY^TU)$. Compare ranks on the common scale
   $z=((R/r)^{1/3}-1+d)/\sqrt d$, $d=2/(27r)$. Each atom contributes its own scatter,
   including the cross term of the two columns.
4. Shuffle whole residual vectors among the same occupied cells and remove the current fit again.
   For each observed score count the shuffled **maximum** over all judged points that reaches
   it, counting ties against the wave ($z_\mathrm{shuffle}\ge z-10^{-9}|z|$).
   Include the observation once among $5000ES$ arrangements. A passing count is at most six.
   A negative decision can stop early only after the sixth shuffled exceedance of the largest observed score.
   `shuffle_permutation` / `shufflePermutation` uses the cluster hash and fixed seed, the draw
   number, atom count and fitted rank. Sort the atoms by displacement rounded to $10^{-9}$ Å,
   then by wrapped cell, comparing $z,y,x$ in that order. No site number or input row number
   enters the seed. Keep the first passing maximum's probability throughout. It refers to
   a pattern anywhere on the grid, never to the selected name.
5. Of the points that pass, choose the one explaining the most motion.
   If an unjudged point explains more and remains necessary
   after fitting the chosen point by the difference test below, fit the strongest such
   point instead and leave its name unreported. Repeat on the residuals. Stop at the first
   failed test, below 0.0001 Å RMS, or after six fits including unnamed ones. At six, warn that
   more waves may exist. If the initial RMS is already below the floor, skip the test.
6. In the joint fit test each selected wave beyond the others. Drop the weakest unnecessary
   wave and repeat until none can be dropped. For each remaining reported wave $A$ replace it
   in turn by every other point $B$ with a nonzero column beyond the other fits, judged or
   unjudged. Keep $B$ if $A$ is no longer necessary. Sort $A$ and these alternatives by
   motion explained beyond the other fits, preferring $A$ on a tie. The first name is “most
   like”. Its eligibility is the one in the round that selected $A$.
7. A surviving unnamed fit outside all lists gives an untold pattern, even beside later
   detections. Separately, fit the first names together, substituting the reported points
   for **all** the first names if any coincide. The smallest motion any one of these explains
   beyond the others sets the bar. With these names fitted, name every unjudged point outside
   all lists that explains more additional motion than that bar ($10^{-9}$ relative tolerance).
   The comparison names the point setting the bar.

**Ties.** For every ranking in steps 5–7, first sort by the exact value, largest first
(or smallest first when dropping a wave or setting the bar). Start a group at the next
unused value $v$ and include successive values within $10^{-9}|v|$ of $v$. Use increasing
grid index inside the group, after $A$ itself in step 6. Comparing to the first value
prevents a chain of near ties from joining widely separated values.

**Difference test.** Test the extra columns of $A$ after fitting the other waves and any
replacement. Use the same $z$, with the scatter in $V$ now taken from each atom's residual
in the joint fit divided by $1-h_i$ before squaring, where $h_i$ is joint leverage
(floor $10^{-9}$ on $1-h_i$). Require $z\ge3$ for the full sample and again after omitting,
one at a time, each atom carrying over one eighth of the extra columns' leverage.
No remaining column means no distinction. For effectively zero scatter (trace of $V$ at most
$10^{-18}$ of total centred motion) require explained motion above $10^{-12}$ of that total.
The 3 is a rule of thumb, not a chance limit.

**Size and error.** Show amplitudes only with one name per reported wave, no untold or
stronger unjudged pattern and a full-rank joint fit including the mean. A wave
$C\cos(2\pi q\cdot c)+S\sin(2\pi q\cdot c)$ has size
$a=\sqrt{|C|^2+|S|^2}$. For motion along one direction this is the peak of the continuous
wave. No atom need reach it. For circular motion the size is $\sqrt{2}$ times the radius,
so a radius of 0.100 Å gives 0.141 Å. The summary explains this once when it gives a size
without a direction.
For doubling $S=0$ and the result includes the signed Cartesian vector $C$.
With $P$ the pseudoinverse of the joint design and $e_i$ the joint residual,
the squared error is $\sum_i[(P_{Ci}C+P_{Si}S)\cdot e_i/a]^2/\max(1-h_i,10^{-9})$.
The dot product before squaring retains cross terms between Cartesian components.
For each nonzero component the period in cells is its reduced denominator.
When that equals the box length the absolute numerator gives the number of periods in the box.

**Reading the result.** `sharedSites` (`shared_sites` in the summary) gives the element, site, atom
count, outcome, `pAnyWave`, `waves` (each `wavevectors`, `firstJudged`, `amplitudeA`), `wavevectorNotTold`, `strongerNotJudged`, `notJudged` and `moreMayExist`.
The first test supplies the count and the engine's `untested` points. A failed naming step with
a surviving pattern gives `not_named`. A detection with only long names gives `long_wave`.
Other detections give `found`. A list crossing the long-wave boundary leaves the kind of order
open, even when the long name is beyond the three shown in prose.
`not_found` means points were judged without a detection. `not_testable` and `below_limit`
mean no test. An unfinished question gives `too_long` (see Cost below). For disorder the
check matches the element and site and counts `found`, `long_wave`, `not_named` and
`not_found` as tested. Shared sites give no evidence about neighbouring cells.
The summary rounds amplitudes to six decimal places, displays three in prose, and shortens
long name lists for the character budget, recording `wavevectors_omitted` or `names_omitted`
beside a shortened list.

For a structure with a shared site, the answer's own words on waves and order are not compared
with this result, at its unshared sites either: free wording about several elements and sites
was misread too often. The outcome line under the answer says so (`uncheckedNote` in
`verification/facts.js`). The disorder check above and all checks on other analyses still run.

**Limits and calibration.** Atoms moving together without a wave, including ordinary thermal
motion, can look like a long wave. A few atoms that jump or move much more than others can give
a wave that is not there or a wrong name. A weak wave shared by all atoms of a mixed site is
found less often than with the former pooled calculation. Selection makes displayed weak
waves too large on average. The stated error does not cover this bias.

In `tests/calibrate_site_waves.py`, 10,000 unordered boxes per case at $E=2$, $S=1$
gave 13 Gaussian, 5 heavy-tailed and 7 exponential detections for 98 and 16 atoms in the two
halves. With four times the Gaussian spread in the smaller half the counts were 5, 6 and 7
for 8, 16 and 30 atoms. Two positions in an 80/20 ratio at four times the spread gave **274**
for 16 atoms. Random 30 % occupation gave 10 Gaussian detections. The three naming checks
missed the planted point in 0, 0 and 2 of 200 boxes. Among 65 atoms in $6^3$ cells, doublings
of 0.030 and 0.060 Å averaged 0.037 and 0.060 Å when shown.

**Fourier calculation for sites with one species.** For each reference site $s$ of an element, its displacements $\mathbf u_s(\mathbf c)$ from the
site mean are placed on the $N_1\times N_2\times N_3$ cell grid (a missing copy is a zero, and
counted) and transformed,

$$\mathbf U_s(\mathbf q) = \sum_{\mathbf c} \mathbf u_s(\mathbf c)\,e^{-2\pi i\,\mathbf q\cdot\mathbf c},\qquad
\mathbf q = (h/N_1, k/N_2, l/N_3),\qquad
P_s(\mathbf q) = \frac{|\mathbf U_s(\mathbf q)|^2}{n_s\,\mathrm{tr}\,C_s},$$

so independent displacements give $\langle P_s\rangle = 1$ at every $\mathbf q \ne 0$ ($C_s$ the
site's population covariance). The element's power is the mean over its sites (zero-spread sites
skipped). Every $\mathbf q \ne 0$ of the grid is the comparison set — the configuration's own
diffuse background, which keeps RMC's long-wavelength correlations a white-noise null ignores (on
both real runs a χ² test against independent cells gave χ²/dof ≈ 0.4–0.9, i.e. *less* zone-boundary
power than white noise, because neighbouring cells move together). Reported per element:

- the **zone-boundary points** with components in $\{0, \tfrac12\}$ (seven; only those whose halved
  axes have an even $N_i$, the rest listed as `untestable`);
- the five **strongest modes**, $\pm\mathbf q$ counted once as the member with the smaller grid
  index (their powers agree to rounding; folded components in $(-\tfrac12, \tfrac12]$);

each with its ratio to the median power over $\mathbf q\ne0$, and its percentile and rank among the
**compared modes**: one per $\pm\mathbf q$ pair (the smaller grid index), $\mathbf q \ne 0$, leaving
out the long waves (every $|q_i| \le 0.25$, `LONG_WAVE_Q`) — the share of them with power below
$P(1 - 10^{-9})$, and 1 + the number above $P(1 + 10^{-9})$ (`comparedModes` gives their count).
Counting both members of a pair, and the box-scale waves RMC leaves, pushed real order down: the
2026-10-12 review's Ti order at (0, 0, ½), 55× the median, sat at the 98.6th percentile of all
$\mathbf q$ under a stronger long wave and its partner; among the compared modes it is rank 1.

**The polarisation of a mode** (plan item 4.3, 2026-10-19; `mode_polarisation` / `modePolarisation`).
Every reported point also carries the direction the element's atoms move in that mode. The
element's power tensor at $\mathbf q$ is the real part of its cross-spectral tensor, normalised as
the power,

$$T(\mathbf q) = \frac1m\sum_s \frac{\mathrm{Re}\left[\mathbf U_s(\mathbf q)\,\mathbf U_s(\mathbf q)^\dagger\right]}{n_s\,\mathrm{tr}\,C_s},\qquad \mathrm{tr}\,T(\mathbf q) = P(\mathbf q),$$

summed over the element's $m$ sites that move (`element_spectrum` / `elementSpectrum`). The real
part is the mode's mean-square displacement tensor: an elliptical mode $\mathbf a + i\mathbf b$
moves along an ellipse with second moment $\mathbf a\mathbf a^T + \mathbf b\mathbf b^T$. The
imaginary part is antisymmetric (the ellipse's circulation) and carries no axis, and
$T(-\mathbf q) = T(\mathbf q)$. Each site's tensor is free of its own phase, so sites moving in
antiphase add like sites in phase. `polarisation` = {`direction`: the leading eigenvector, a
Cartesian unit vector; `uvw`: the same as a direct-lattice $[u\,v\,w] = M^{-T}\mathbf d$, largest
component 1 (the form of `list_sites`' `pc1_uvw`, never a plane normal); `share`: $\lambda_1/\mathrm{tr}\,T$,
1 for a linearly polarised mode and ⅓ when no direction is preferred}. An axis has no sign: both
are given in the sense that makes the closest crystal axis acute (`crystalOrientationRows`' rule),
the first of two axes whose $|\cos|$ lies within $10^{-9}$ (`AXIS_TIE_RTOL`); null without power.
The share is not a significance: one site at a zone-boundary point has a real amplitude, a rank-1
tensor, share 1, whatever the data (a standing wave is linear by construction). The tool shows the
polarisation of ordered points only. Known answers: both sites of an element displaced 0.1 Å along
the direct-lattice [1 0 1] of a monoclinic cell (β = 105°, where [1 0 1] is 14° from the Cartesian
(1, 0, 1)), at q = (½, 0, 0), over 0.06 Å of noise in 128 cells, in antiphase with each other: the
polarisation lies within 5° and the share above 0.95 (`POLARISATION_DEG`, `POLARISATION_SHARE`);
over 60 seeds its scatter is the sampling error $\sigma/(\delta\sqrt{mn})$ rad per component (the
mean squared angle within 25 % of twice its square, none beyond 10°). On dev-zone-boundary the Ti
order is 5.5° from its planted axis (one site, 512 cells: 1.5° of error per component; the PC1 that
arm A+ read before, an estimator of the same noise, 6.0°) and the decoy long wave 4.7° from its own.

**The independent-cell null** (finding F1, 2026-10-19; `independent_cell_null` /
`independentCellNull`, `null_tail` / `nullTail`). The null is the configuration's own cells placed
at random: every correlation inside a cell is kept (the six ligands of a Jahn–Teller octahedron
share its long axis, the vertices of a cluster its elongation or breathing) and every correlation
between cells is destroyed. With $\mathbf y(\mathbf c)$ the $3m$ displacements of the element's $m$
moving sites in cell $\mathbf c$ (a missing copy a zero) and $\mathbf U(\mathbf q)$ their transform,
the permutation of cells gives, at every $\mathbf q \ne 0$,

$$\mathrm E\left[\mathbf U(\mathbf q)\,\mathbf U(\mathbf q)^\dagger\right] = \frac{N}{N-1}\sum_{\mathbf c}\mathbf y(\mathbf c)\,\mathbf y(\mathbf c)^T
= \frac{1}{N-1}\sum_{\mathbf q'\ne0}\mathbf U(\mathbf q')\,\mathbf U(\mathbf q')^\dagger,$$

a white cross-spectral matrix (exactly the Parseval average over $\mathbf q \ne 0$: no estimation
beyond the configuration's own cells), with $\mathrm E[\mathbf U\mathbf U^T] = 0$ unless
$2\mathbf q \equiv 0$. The element's power is $P = \mathbf U^\dagger W\mathbf U$,
$W = \mathrm{diag}(1/(m\,n_s\,\mathrm{tr}\,C_s))$, so under the null

$$P = \sum_k \lambda_k\,\chi^2_{1,k}\ \text{(a zone-boundary point: a real sum)},\qquad
P = \sum_k \lambda_k\,\tfrac12\chi^2_{2,k}\ \text{(a general }\mathbf q\text{)},$$

with $\lambda_k$ the eigenvalues of $W^{1/2}\,\frac{N}{N-1}\sum_{\mathbf c}\mathbf y\mathbf y^T\,W^{1/2}$
(largest first; below $10^{-12}$ of the largest left out, `NULL_WEIGHT_RTOL`); $\sum_k\lambda_k =
N/(N-1)$, the mean power. Each element reports `nullDof` $= (\sum\lambda)^2/\sum\lambda^2$, its
effective number of independent components: $3m$ for independent isotropic sites, about 3 for the
six F of the dev Jahn–Teller octahedra. The tail is exact (a gamma) when the weights are equal
(`NULL_EQUAL_RTOL` $= 10^{-12}$), and otherwise the Lugannani–Rice saddlepoint: with
$K(t) = -a\sum_k\log(1-b_kt)$ ($a = \frac12$, $b = 2\lambda$ for a real sum; $a = 1$, $b = \lambda$
for a complex one), $K'(\hat t) = P$ solved by bisection (`SADDLEPOINT_STEPS` = 200),
$w = \mathrm{sign}(\hat t)\sqrt{2(\hat tP - K(\hat t))}$, $u = \hat t\sqrt{K''(\hat t)}$ and
$\Pr(P_0 \ge P) = 1-\Phi(w) + \phi(w)(1/u - 1/w)$ (its limit within $|w| < 10^{-6}$ of the mean,
`SADDLEPOINT_W_MIN`). Against the exact tail (a Moschopoulos series) it lies 0 to +8 % above it
from $10^{-2}$ to $10^{-9}$ on every weight pattern checked — one dominant component over several
small ones, an anisotropic site, two equal over many — while a three-moment gamma (orientation.py's
map test) fell to 0.36 of it at $10^{-6}$. Until F1 the null took the sites as independent,
$P \ge \chi^2_m/m$ ($\chi^2_{2m}/2m$ at a general $\mathbf q$): anti-conservative where sites
share a cell-level variable (fewer components than $m$) and conservative where they do not (an
isotropic site has three, the bound took one). Over 1,000 fresh configurations of each of the validation's
dev generator kinds it found order in 8.8 % of the Jahn–Teller, 12.1 % of the two-feature and
31.8 % of the octahedral-cluster configurations; the calibrated null in 0.1–0.6 %, each of its
three tests at its 0.135 % (`tests/test_modulation_calibration.py`; the decision record has every
count and interval). The weak zone-boundary order of the judgment kind (one isotropic site) is
found in 99 % of its configurations where it was a coin flip (44 %), at the amplitude the judgment
pair then had. Protocol 2026-10-19.19 re-set that amplitude so that the expected (median) σ against
this null is 3σ, a coin flip again; `validation/judgment-spec.md` gives the formula: the power at
q is σ²/(3σ² + δ²)·χ'²₃(nδ²/σ²) against three weighted χ²₁ terms.

**The verdict** (the engine's since 2026-10-19, architecture candidate 5; `summarizeModulations`
says it through `MODULATION_SENTENCES`). A zone-boundary point is ordered displacement when its
ratio ≥ 3 (`MODULATION_RATIO`, the effect size) **and** its calibrated significance against
independent cells is ≥ 3σ (`MODULATION_SIGMA`, `zoneBoundarySigma`, the real-sum tail above); the
p-value is Šidák-corrected over every zone-boundary point of
every element the configuration has (with displacements), whichever elements the call names, and
each row carries it as a fourth entry. Asking about one element after seeing the data is selective
inference, so the family never shrinks with the request (finding F3, 2026-10-19: until then it was
the elements of the call, and naming one element of three took a point just below the bar over it:
a weak Nb doubling at 2.99σ over the 21 points of Ga, Nb and Se reads 3.31σ, "ordered", over Nb's
own 7). (Until 2026-10-14 the rule was "top 1 %
of the compared modes, or rank 1", with no correction over the 7 points × elements: the validation
cases found "order" in 6 of 12 configurations without any, e.g. Ba at (½, 0, 0) under pure thermal
motion.) Real RMC runs carry *less* zone-boundary power than independent cells (above), so the test
is conservative there. At a general q (neither a zone-boundary point nor a long wave) the Fourier
sum is complex (the complex-sum tail above), Šidák-corrected over the compared modes of every element
of the configuration (`generalModeSigma`, review L4). An element's strongest mode within 0.25 of the zone centre
on every axis at ≥ 5× the median (`LONG_WAVE_RATIO`) is a long-wavelength (box-scale) wave, not a
superstructure.

- **Each point** (zone-boundary and strongest) carries `sigma`, `kind` (`zone_boundary`,
  `long_wave`, `general`), `ordered`, `because` and `bar` ({ratio 3, sigma 3}). σ is the tool's
  arithmetic, unchanged: the power is ratio × median, the p-value capped below 1, then
  1 − (1 − p)^F without cancellation. Far below the background σ is ill-conditioned
  (1 − (1 − p)^F rounds), and the same arithmetic keeps it bit for bit what the tool reported. σ
  reads as the tool showed it: null for a strongest mode that is a zone-boundary point (tested in
  `zoneBoundary`) or a long wave (not tested), for power ≤ 0, and where it is −∞; +∞ (an upper
  tail that underflows) is `SIGMA_MAX` = 40, which no finite double reaches (≈ 38.5 at
  p = 5·10⁻³²⁴), shown as '>8'. `because` is `ordered`, `below_ratio`, `below_sigma`,
  `undefined_statistic` (σ undefined: `ordered` null), or the untested kind.
- **Each element** has `verdict` = {`cellDoubling`, `generalOrder`, `longWave`, `diffuseOrder`};
  the first three are `{answer, because, decidedBy, nearest}`: `decidedBy` lists the q of the ordered points (or the
  long wave), `nearest` is the miss with the largest σ (null as −∞, the first on a tie).
  `cellDoubling` is null `untestable` when no axis can be halved; `generalOrder` null
  `no_general_mode` when none of the five strongest modes is general; an element whose
  sites are all displaced by less than 0.0001 Å (rms: only the file's rounding) gives `no_displacements`. `diffuseOrder` is `{answer, because, evidence}` (below).
- **The payload** carries `family` (the zone-boundary points and compared modes the corrections
  counted, `diffuse` the diffuse tests (one per element), and `elements`, the elements they belong
  to: every element with displacements on sites it fills alone, whatever the call names; for a call without an element the
  sizes are what the tool counted before) and `rules` (with the diffuse test's constants).
- **One long-wave predicate**, `is_long_wave` / `isLongWave`: every |q_i| ≤ 0.25 + 10⁻¹². It
  replaces the engine's compared-mode test and the tool's |q_i| ≤ 0.25. On a grid they never
  differ (k/N is ¼ exactly or at least 1/(4N) from it): the tests check every grid point up to
  N = 256 in both engines.

**Diffuse order between cells** (plan item 4.4, 2026-10-19; `diffuse_order` / `diffuseOrder`).
Short-range order between cells — correlated displacements over a few cells, a diffuse sheet, rod
or hump in reciprocal space — spreads its power over many $\mathbf q$, each far below the per-mode
bars (ratio 3, 3σ over hundreds of compared modes). Correlation $\Gamma(\mathbf R)$ between a
site's displacements in cells $\mathbf R$ apart enters the power as

$$P(\mathbf q) = \bar P\Big(1 + 2\sum_{\mathbf R}\Gamma(\mathbf R)\cos 2\pi\mathbf q\cdot\mathbf R\Big)$$

(the power is the Fourier transform of that correlation; the sum takes one of each ±R pair, and the
2 is for the two cells R and −R). Where R and −R are one cell of the periodic box
($2\mathbf R = 0$ modulo the box on every axis: each non-zero step lies on an axis of one or two cells) the lag
enters once, without the 2. Parseval fixes the mean power over
$\mathbf q \ne 0$ ($N/(N-1)$, each site's mean subtracted), so the test is about how the power is
spread, never its total. Over the **diffuse modes** — the compared modes (one per ±q pair, no long
wave) that are not zone-boundary points (real sums, each tested on its own) and that the general
test did not find ordered — the normal scores $a$ of the ranks of $P$ (ties within $10^{-9}$ share
their mean rank) are regressed on the constant and the templates $\cos 2\pi\mathbf q\cdot\mathbf R$
of the 13 neighbour-cell lags (`DIFFUSE_LAGS`: the 26 cells around a cell, one of each ±R pair):

$$\chi^2 = (K-1)\,\frac{\lVert \Pi\,a\rVert^2}{\lVert a\rVert^2},$$

$\Pi$ the projection onto the templates orthogonal to the constant (modified Gram–Schmidt; a lag
the grid does not resolve, within $10^{-9}$ of the earlier ones, `DIFFUSE_RANK_RTOL`, is left out
with its degree of freedom). Under independent cells (the null above) the power at every diffuse
mode is identically distributed, so the ranks are exchangeable whatever the cells hold and
$\chi^2$ is $\chi^2_r$; its σ is Šidák-corrected over every element (as F3). A model-based variant
(the raw power against the null's variance $\sum\lambda^2$) was anti-conservative on shared-variable
configurations: the power's fourth cumulant correlates the squared template coefficients
($\mathrm{Var}\,\chi^2 = 2r + \kappa_4\sum_q h_q^2$, 31.5 against 26 on the Jahn–Teller configurations). Ranks
bound what any one $\mathbf q$ adds: the statistic is unchanged by any increasing function of the
power, and by making the strongest mode a million times stronger. The effect size is the strongest
correlation $|\Gamma(\mathbf R)|$ of the least-squares fit of the power itself,
$\Gamma = \beta_{\mathbf R}/(2\bar P)$ (a ±2|Γ| modulation of the power across the diffuse modes), or
$\beta_{\mathbf R}/\bar P$ (±|Γ|) for a lag that is its own negative in the box, which until 2026-12-22
was given half its correlation (σ does not depend on it);
it estimates the neighbour-cell displacement correlation with a bias from the modes left out
(−0.34 ± 0.14 for a planted −0.27, +0.25 ± 0.06 for +0.27, on 8³ cells). Diffuse order needs
σ ≥ 3 (`DIFFUSE_SIGMA`) **and** $|\Gamma| \ge 0.1$ (`DIFFUSE_CORRELATION`): with thousands of
cells a correlation of 0.02 is significant and still means nothing physically. The test needs at
least two diffuse modes per term of the regression (`DIFFUSE_MODES_PER_TERM`; a 4³ grid has 15).

- **Long waves stay out**, as they stay out of the compared modes: RMC's box-scale waves are the
  `longWave` finding, not short-range order. Correlation beyond them still counts: neighbouring
  cells moving together leave the power leaning toward the zone centre beyond the long waves, in
  phase (Γ > 0), and an order alternating between cells leaves it leaning toward the zone
  boundary, in antiphase (Γ < 0).
- **What it adds** to the zone-boundary and general tests: a pattern spread over many q at one test
  per element. A single mode, however strong, cannot make it: a zone-boundary point is not among
  its modes, an ordered general mode is left out, and ranks bound any other.
- **`diffuse`** per element: `{modes, df, chiSquare, sigma, correlations (Γ per lag, null for a lag
  left out), lag, correlation, phase}` (`in_phase` or `antiphase`, by the strongest lag's sign).
  **`verdict.diffuseOrder`** = `{answer, because, evidence}` with one Evidence record in the
  cluster engine's form (`evidence_clears`): `statistic` neighbourCellCorrelation, `against`
  independentCells, `observed` = the strongest $|\Gamma|$, `null` 0, `z` = σ, `change`,
  `bar` {z 3, change 0.1}, `side` above, with the lag, correlation, phase, χ², df and modes. The
  answer is the record's `clears`; `because` is `correlated_in_phase`, `correlated_antiphase`,
  `below_correlation`, `below_sigma`, `undefined_statistic`, `too_few_modes` or `no_displacements`.
- **Calibration** (`tests/test_modulation_calibration.py`; 1,000 configurations per family): diffuse σ ≥ 3
  in 0–2 of 1,000 configurations of every family without order between cells (thermal, Jahn–Teller,
  two-feature, octahedral clusters, breathing triangles, rigid dimers: 2 of 6,000, 0.03 %), at 2σ
  12–23 against 22.8 and at 1σ 114–165 against 158.7 (the rank test is slightly conservative); 6 of
  5,000 octahedral configurations (0.12 %). **Power:** B displacements correlated by −0.27 between
  neighbouring cells along a (the power on the whole sheet $q_a = \frac12$, no mode near the bar)
  are found in 100 of 100 configurations, by +0.27 along c in 100 of 100, by −0.19 in 74, by −0.10 in 4. No
  dev case reads as diffuse order; dev-zone-boundary's Ti doubling (18.9σ) leaves it at −3.1σ.
- **The real runs.** The Demo's three elements are correlated in phase beyond the long waves (5.8,
  13.4 and 9.1σ; +0.13, +0.22, +0.11, every axial and diagonal lag positive and decaying with the
  lag): the smooth correlated motion RMC's box-scale waves extend to, which the tool says as
  neighbouring cells moving together. The GaNb₄Se₈ 5 K run's lie below the effect bar (+0.05 to
  +0.09 at 3.1–3.7σ).

The tool's checks say it: ok — each ordered zone-boundary point with its polarisation, or no cell
doubling (the nearest miss of every element tested); ok — each element's first ordered general
mode with its polarisation; note — a long wave dominates; ok — each element correlated in antiphase
between neighbouring cells ("Short-range order between cells: … move in antiphase …, not a
long-range superstructure"); note — every element correlated in phase, in one sentence ("…
neighbouring cells moving together (correlated motion; as RMC's long waves and acoustic-like
thermal motion give), not order"; until 2026-10-24 "…, not a superstructure": the local-order
interview's answer 6, only antiphase or general-q order past its bar is order, in-phase correlation
is correlated motion and never supports "no correlation"); note — untestable points. The long-wave
note's "(common in RMC)" and the in-phase note's "; as RMC's long waves …" say what the pattern is
evidence of: method advice (`methodCheck`), which the validation's arm C reads without (protocol
2026-10-19.19): arm C reads "… neighbouring cells moving together (correlated motion), not order".
The verdict is read by one predicate pair in the tool (`isDiffuseOrder`: `correlated_antiphase`;
`isCorrelatedMotion`: `correlated_in_phase`), which the tool's facts (`facts.modulation.diffuse`)
and arm A+ (`SWEEP_RULES.diffuseOrder`) share. Each element's `diffuse` row is [lag, correlation, σ],
the correlation shown by F2's rule against its 0.1 bar. A nearest miss whose σ is −∞ reads
"< −8σ" (it printed "nullσ" until the calibrated null first reached it). A ratio or σ
below its bar (3, 3σ) is never printed rounded onto it (finding F2, 2026-10-19): where its usual
rounding (two significant digits in a sentence and for a row's ratio, one decimal for a row's σ)
reads at or above the bar, it is shown with the fewest significant digits that stay below it
(2.96, not 3), and nearer than six digits as below the bar (`'<3'` in a row, "< 3σ" in a
sentence); the no-order sentence then adds "below the 3σ bar" (that 2.98σ point read "3σ after
the correction" beside "No order", and its row 3). A value at or above its bar rounds to at or
above it, as before. `tests/generate_modulations_fixture.py` writes the
verdicts and polarisations into `modulations_fixture.json` and refuses a case where a ratio or σ
sits within 10⁻⁶ of its bar, where a polarisation's two largest eigenvalues lie within 10⁻⁴ of
the trace, or where its sense is decided near the tie tolerance. Known answers: a planted doubling,
order under a stronger long wave, order at q = (3/8, 0, 0) on an 8-cell axis (alone, and under a
stronger long wave at (1/8, 0, 0): both found), independent displacements (nothing), the polarised
monoclinic mode above, (F3) a weak Nb doubling at 2.99σ over the 21 points of Ga, Nb and Se
that stays below the bar with Nb named (its own 7 points give 3.31σ; under the null before F1 the
known answer was a stronger doubling at 2.98σ and 3.30σ), (F1) Jahn–Teller octahedra whose F mode
five times the median read 3.66σ against independent sites and reads 1.4σ against independent
cells, and (4.4) short-range order in antiphase along a and in phase along c; the generator also
refuses a diffuse σ or correlation within 10⁻⁶ of its bar, rank ties, lag resolutions and strongest
lags near their tolerances, and near-equal null weights; on the dev cases the no-order cases find
none and dev-zone-boundary finds only its Ti at (0, 0, ½).
A planted doubling (Nb ± 0.1 Å along z in alternate cells, 6³ cells) gives 204× at (0,0,½), the
strongest of 215 wavevectors. Both real runs: no zone-boundary point near the top (below the 85th
percentile over all $\mathbf q$ when first measured; the Demo's highest is now the 78th percentile of
its 441 compared modes, Se at (½, ½, ½), 1.3× the median); the
strongest modes are box-scale waves — GaNb₄Se₈ 5 K: q = (0.1, −0.2, −0.2) for all three elements
(5–14×); GaTa₄Se₈ 250 K: (0.1, 0.2, −0.1) and (0.2, 0, 0) (13–33×). The 5 K configuration therefore
carries neither the orthorhombic cell doubling nor a cluster distortion beyond independent atoms
(Step 18), where diffraction finds both: the RMC started from, and stayed near, the cubic model.

**Cost.** On sites with one species, one 3-D transform per site and component, and per element the null's eigenvalues (a 3m × 3m
matrix) and the diffuse regression: 0.02 s (numpy) and 0.1 s (port; 0.05 s before F1 and 4.4) for
52 sites on a 10³ grid.

For $n$ atoms of one element on a shared site in $N$ cells, each shuffle sorts $n$ hashed keys
and transforms $3+K$ real fields for a fit of rank $K$. These are the three residual
components and the squared length times each fit row, with the constant row scaled to one.
Each field sums contributions at the same cell. In particular, sum the individual squared
lengths, and use each atom's weight once in the fit's Gram matrix.
The values at zero, $q$ and $2q$ give the projections and the weighted scatter. For fixed
rank, the transforms cost $O(N\log N)$ in Python and $O(N(N_a+N_b+N_c))$ for the separable
direct transforms in the browser, which pack two fields together. A round uses up to
$5000ES-1$ shuffles. Building columns and comparing alternative names still scan atoms
for each point outside the shuffle loop. Columns are temporary, so working storage grows
linearly with grid size for fixed rank and box proportions. With only the mean fitted,
the browser can combine atoms at equal phase. It scales each column by the square root
of the count, divides the sum of displacements by that root and uses the mean of the
squared residuals for scatter. Leverage is still per atom.

One call has a shared-site budget of 30,000,000,000 units (`SHUFFLE_WORK_LIMIT` in both
engines). For a box of $N=N_aN_bN_c$ cells a shuffle costs
$N(N_a+N_b+N_c)\lceil(3+K)/2\rceil$ units. The observed arrangement costs no shuffle.
Count through the sixth exceedance when it ends the test, even within a batch. At 10³
and rank one this allows 500,000 shuffles. This deterministic estimate targets about
a minute under Node, leaving room for the Fourier calculation and fitting in the
120-second call. Other work and machine speed still affect elapsed time.

Process elements in name order and their sites in increasing site-number order, independent
of where their atoms appear in the file. If a round runs out
of work units before a decision, discard that question's partial results. It and every
later question give `too_long`, with no probability or waves. Earlier answers and the
whole Fourier part remain available. A call for all elements may leave more sites
untested. Asking for one element gives it the full budget, keeping the same correction
and the same results wherever both calls finish.

For one ordered element occupying half a site ($ES=2$), measured times were 0.76 s
in Python and 1.44 s under Node at 10³, then 9.05 s and 26.71 s at 20³. Peak memory
above imports at 20³ was 101 MB and 189 MB respectively. With both elements ordered
at 10³, one shared site took 1.61 s and 2.92 s, four took 23.61 s and 40.91 s.
With eight such sites (30% Cu), all elements took 27.76 s in Python and 49.02 s under
Node. Cu alone took 27.32 s and 50.67 s. Both calls finished the first six Cu sites.
One ordered element occupying half a site ($ES=2$) reached `too_long` at 30³ in 19.89 s
and 33.79 s, and at 40³ in 58.86 s and 37.32 s, respectively.

---

### Step 20 — A split site's static displacement and its sampling error (`list_sites`)

**Why.** A site whose copies sit in two positions (two-site disorder, or the folded cloud of an
antiphase order) has a prolate cloud whose PC1 marginal is bimodal, and its ellipsoid alone reads as
large thermal motion. `list_sites` names such a site by the rule the cluster summary uses, and gives
its static displacement with a sampling error, so an answer quotes the engine's number by reference
(`{{r1.sites.0.delta_A}}`) instead of working it out by hand, which provenance flags as unsourced.
Code: `splitDisplacement` and `summarizeSites` in
[`copilotTools.js`](../../web_app/frontend/src/copilotTools.js), from the engine's site rows
(`site_ellipsoids` / `siteEllipsoids`, [pca-ellipsoid.md](pca-ellipsoid.md) Steps 3 and 12), the
same in both runtimes (plan 4.1, 2026-10-19); the rule itself, `isSplitSite`, lives in the cluster
engine since candidate 5 (2026-10-19): `is_split_site` / `split_site_evidence` in
[`clusters.py`](../../rmc_toolkits/clusters.py), `isSplitSite` / `splitSiteEvidence` in
[`workers/clusters.js`](../../web_app/frontend/src/workers/clusters.js), and `list_sites` imports it.

**The rule** (`isSplitSite`). PC1 resolved (its eigenvalue gap to PC2 above three sampling errors,
pca-ellipsoid.md 12b), and its excess kurtosis $\kappa_1 \le -0.5$ (`SPLIT_SITE_KURTOSIS`: two equal
wells $\pm\delta$ of thermal width $\sigma$ have $\kappa = -2\delta^4/(\delta^2+\sigma^2)^2$, which is
$-0.5$ at $\delta = \sigma$, where the marginal turns bimodal) and $\kappa_1 \le -3\sqrt{24/n}$
(`SPLIT_SITE_SE`: three sampling errors of a Gaussian's sample kurtosis below zero). One definition:
the cluster verdict's split member sites (Step 18) apply it to the engine's own member rows. Since
it moved into the engine the second bound is written as the evidence record carries it,
$z = \kappa_1/\sqrt{24/n} \le -3$ ($z$ null unless PC1 is resolved), the same rule; the two
comparisons could differ only on the last bit of a value exactly at the bound.

**The estimator.** With $\lambda_1 \ge \lambda_2 \ge \lambda_3$ the eigenvalues of the site's
covariance (unbiased, $1/(n-1)$; $\mathrm{rms}_a = \sqrt{\lambda_a}$),

$$\hat\delta^2 = \lambda_1 - \tfrac12(\lambda_2 + \lambda_3) = \mathrm{rms}_1^2 - \mathrm{rms}_\perp^2,
\qquad \mathrm{rms}_\perp^2 = \tfrac12\big(\mathrm{rms}_2^2 + \mathrm{rms}_3^2\big).$$

For a cloud $\mathbf u = s\,\delta\,\mathbf e + \boldsymbol\varepsilon$ ($s = \pm1$, thermal motion
$\boldsymbol\varepsilon$ with $\mathbf e$ one of its principal axes), $\Sigma = \delta^2\mathbf e\mathbf e^{\top} +
\Sigma_\varepsilon$, so $\delta^2 = \lambda_1 - \sigma_e^2$ exactly, with $\sigma_e^2$ the thermal
variance along the split, which no second moment separates from $\delta^2$. The estimator takes it
as the mean thermal variance across the split: exact for isotropic or uniaxial thermal motion
($\sigma_2 = \sigma_3 = \sigma_e$); otherwise $\hat\delta^2$ is off by
$\sigma_e^2 - \tfrac12(\sigma_2^2 + \sigma_3^2)$ (a thermal ellipsoid 0.07 Å along a 0.2 Å split and
0.05 Å across it reads 0.206 Å).

*Why the RMS of both other axes, not $\mathrm{rms}_2$ alone* (arm A's $\sqrt{\mathrm{rms}_1^2 -
\mathrm{rms}_2^2}$, `validation/armA.js`): the two agree when PC2 and PC3 are equal, as for every
split the dev cases plant (dev-offcentre Nb 0.2019 against 0.2015 Å, dev-zone-boundary Ti 0.0989
against 0.0987 Å). Where they are equal, $\hat\lambda_2$ is the larger of two noisy equal variances,
biased upward (eigenvalue repulsion), so $\mathrm{rms}_2$ alone biases $\delta$ low, while
$\tfrac12(\hat\lambda_2 + \hat\lambda_3) = \tfrac12(\mathrm{tr}\,S - \hat\lambda_1)$ is unbiased and
averages two variances. It is also a smooth function of $S$ when $\lambda_2 = \lambda_3$, so the
delta method below holds there; $\hat\lambda_2$ alone is not differentiable at a degenerate pair.
The scoring's magnitude tolerance (`validation/scoring.js`, 25 % or 0.03 Å) was set for
"$\sqrt{\mathrm{rms}_1^2 - \mathrm{rms}_\perp^2}$ and similar estimators (sampling error ~3 % at 500
atoms per site)"; this one's is 1.4–3.4 % in the tests below.

For two equally occupied positions $\delta$ is their half separation. For occupations $p$ and $1-p$
at $+a$ and $-b$ ($pa = (1-p)b$) it is their RMS, $\sqrt{ab}$, which the second moments cannot split
into $a$ and $b$; the +u/−u asymmetry of `analyze_displacement_directions` shows the imbalance.

**The sampling error.** To first order $\hat\lambda_1 - \lambda_1 \approx \mathbf e^{\top}(S -
\Sigma)\,\mathbf e$ (a simple eigenvalue) and $\mathrm{tr}\,S$ is linear, so
$\hat\delta^2 - \delta^2 \approx \frac1n\sum_m Z_m - \mathbb E Z$ with $Z = y_1^2 - \tfrac12(y_2^2 +
y_3^2)$, $y_a$ a copy's displacement along principal axis $a$:

$$n\,\mathrm{Var}(\hat\delta^2) \approx \mathrm{Var}(y_1^2) + \tfrac14\mathrm{Var}(y_2^2) +
\tfrac14\mathrm{Var}(y_3^2) - \mathrm{Cov}(y_1^2, y_2^2) - \mathrm{Cov}(y_1^2, y_3^2) +
\tfrac12\mathrm{Cov}(y_2^2, y_3^2).$$

The covariances vanish when the components are independent: thermal motion along PC1 independent of
the position taken and of the motion across it, as for any Gaussian thermal motion along the
principal axes with the two positions along one of them. They are dropped. Each
$\mathrm{Var}(y_a^2)$ is estimated from the engine's own per-axis moments,
$m_4 - m_2^2 = (\kappa_a + 2)\,m_2^2$ with $m_2 = \lambda_a(n-1)/n$: the standard error its axis
resolution uses (pca-ellipsoid.md 12b). So

$$\mathrm{SE}(\hat\delta^2)^2 = \frac{(\kappa_1+2)\,m_{2,1}^2 + \tfrac14(\kappa_2+2)\,m_{2,2}^2 +
\tfrac14(\kappa_3+2)\,m_{2,3}^2}{n},\qquad \mathrm{SE}(\hat\delta) =
\frac{\mathrm{SE}(\hat\delta^2)}{2\hat\delta}$$

(a collapsed axis, whose $\kappa$ is undefined, counts as Gaussian: its $m_2$ is round-off). For two
equal Gaussian wells this is $\sqrt{(4\delta^2\sigma^2 + 3\sigma^4)/n}\,/\,(2\delta)$: the split
adds no variance ($s^2 = 1$), so the error is set by the thermal width — 0.0027 Å (1.4 %) at
dev-offcentre's $\delta$ = 0.2, $\sigma$ = 0.06 Å, $n$ = 512.

*What it is not.* The scatter of independent copies: copies that move together (domains, an ordered
pattern) scatter differently from one configuration to the next, and the thermal-width assumption
above is a systematic error outside it. It is quoted only for a split site, where the kurtosis bound
keeps $\hat\delta$ many errors from zero; for a site near the rule's threshold, the sites the rule
calls split carry $\hat\delta$ a few tenths of an error high (selection on $\hat\kappa_1$).

**Known answer** ([`listSitesSplit.test.js`](../../web_app/frontend/src/__tests__/listSitesSplit.test.js)).
Synthetic clouds through the engine's site rows, 1,000 seeds each, $z = (\hat\delta - \delta)/\mathrm{SE}$:

| Planted | Called split | mean $z$ | sd $z$ | $\lvert z\rvert \le 1.96$ | PC1 off the planted [u v w], median / max |
|---|---|---|---|---|---|
| equal wells, $\delta$ = 0.2 Å = 3.3σ, $n$ = 512, cubic [0 0 1] | 1000 | 0.034 | 0.996 | 0.958 | 0.8° / 2.9° |
| equal wells, $\delta$ = 0.09 Å = 1.5σ, $n$ = 512, cubic [1 1 1] | 998 | 0.072 | 1.036 | 0.939 | 2.4° / 7.6° |
| equal wells, $\delta$ = 0.15 Å, $n$ = 216, hexagonal [2 1 0] | 1000 | 0.031 | 1.027 | 0.943 | 1.7° / 5.1° |
| occupations ⅓ / ⅔ at +0.21 / −0.105 Å ($\delta = \sqrt{ab}$ = 0.148 Å), monoclinic [1 0 2] | 999 | 0.017 | 0.985 | 0.958 | 1.1° / 3.4° |
| equal wells, 0.15 Å, thermal 0.07 / 0.05 Å across, their RMS along, cubic [1 2 3] | 1000 | −0.008 | 1.013 | 0.955 | 1.3° / 4.9° |

The test holds each within about three standard errors of N(0, 1) over 1,000 seeds, every PC1
within the scoring's 15°, and `[u v w]` read back as a direct-lattice direction in oblique cells
(hexagonal [2 1 0] → [1 0.5 0], whose plane normal would be [5 4 0]; monoclinic −[1 0 2] → [0.5 0 1],
the sense whose closest axis is acute). A prolate Gaussian (0.1 Å along, 0.05 Å across) is never
called split (0 of 1,000 seeds; 0 of 5,000 at $n$ = 512 and at 216 when measured); an isotropic site
resolves no axis, an oblate one only PC3, and a zero-spread site gives nothing. On the dev cases:
dev-offcentre Nb $\delta$ = 0.202 ± 0.0028 Å (planted 0.2) along [0 0 1]; dev-zone-boundary Ti
0.0989 ± 0.0029 Å (planted 0.1: the single-site statistics of an antiphase order, which
`analyze_modulations` tells from disorder); dev-jahn-teller 4 of its 6 F sites, 0.149–0.160 Å (one
long bond in three: the RMS of $+\tfrac23\Delta$ and $-\tfrac13\Delta$ is $\Delta\sqrt2/3$ = 0.151 Å for
Δ = 0.32 Å), the same sites `analyze_clusters` names; no split site on the six others (the breathing
Mo and the perovskite O are anisotropic Gaussians). Arms A and A+ do not read `list_sites`, and their
dev records are unchanged.

**In the row** (`summarizeSites`): `kurtosis_axes` (3 s.f.), `pc1_uvw` (`crystalOrientationRows`:
$M^{-T}$ times the axis, largest component 1, two decimals), `delta_A` (3 s.f.) and `delta_se_A`
(2 s.f.). Split sites come first (largest `delta_A` first), then by |Mardia kurtosis|, so trimming
to the 3,000-character budget never drops a split site before another, and a note check names them.
The Demo's 52 sites have none; three of the 13 rows its budget keeps resolve PC1 (heavy-tailed,
κ₁ 7.4–8.0).

### Step 21 — Polyhedral distortion: Baur's DI, Robinson's quadratic elongation and angle variance (`polyhedral_distortion`)

**Why.** The user's interview answer 7 for the coordination-shells skill (approved by the manager
on the user's delegation, 2026-10-24): polyhedra that share corners or edges — an extended network,
the TiO6 of a perovskite, the tetrahedra of a spinel — are judged by their angle spreads and a
standard polyhedral distortion index, never by `analyze_clusters`' shuffle null, which needs finite
clusters of one element (Step 18) and reports an extended network instead. The three indices are the
standard ones, measured over the configuration's polyhedra and over the average structure's, so a
static distortion separates from the spread thermal motion adds. Code: `polyhedral_distortion` in
[`rmc_toolkits/distortion.py`](../../rmc_toolkits/distortion.py) (source of truth),
`polyhedralDistortion` in [`workers/distortion.js`](../../web_app/frontend/src/workers/distortion.js)
(the port; golden `distortion_fixture.json` from `tests/generate_distortion_fixture.py`, held to
$10^{-9}$ relative by `distortion.test.js`, stale-checked by `tests/test_distortion_fixture.py`), the
PCA worker's `distortion` request and `/api/distortion`; the tool's summary `summarizePolyhedra` in
[`copilotTools.js`](../../web_app/frontend/src/copilotTools.js).

**The polyhedra.** For a centre element C and a ligand element L, the L atoms within $[r_\min,
r_\max]$ of each C atom, inclusive with `WINDOW_TOL`, from the bond-angle engine's linked-cell search
with explicit image shifts ([bond-geometry.md](bond-geometry.md), Steps 2–4; `_neighbor_bonds` /
`neighborBonds`, never a second search): the bond set `compute_bond_angles` reads for L–C–L in that
window, triclinic cells and boxes smaller than the window included. The coordination histogram and
its summary (`coordination_summary`, Bond Geometry's) are returned; the polyhedra measured are those
of the most common count $n$ among the centres with at least one ligand (the lowest count on a tie),
and every centre with another count is left out and counted (`skipped`). No centre with a ligand, or
$n = 1$, is the engine's refusal ("no polyhedra"). The app boundaries count the bonds first, with a
search that stores nothing, and refuse a window holding more than `APP_MAX_BONDS` = 10⁶.

**The indices.** Per polyhedron, with $l_i$ the $n$ centre–ligand distances:

$$\mathrm{DI} = \frac{1}{n}\sum_{i=1}^{n}\frac{\lvert l_i - \bar l\rvert}{\bar l},\qquad \bar l = \frac1n\sum_{i=1}^{n} l_i$$

Baur's bond-length distortion index (W. H. Baur, *Acta Cryst.* B30 (1974) 1195–1215), for any $n$.
For octahedra ($n = 6$) and tetrahedra ($n = 4$), Robinson's quadratic elongation and bond-angle
variance (K. Robinson, G. V. Gibbs and P. H. Ribbe, *Science* 172 (1971) 567–570):

$$\langle\lambda\rangle = \frac{1}{n}\sum_{i=1}^{n}\left(\frac{l_i}{l_0}\right)^2,\qquad
\sigma^2_\theta = \frac{1}{m-1}\sum_{i=1}^{m}\left(\theta_i - \theta_0\right)^2$$

with $l_0$ the centre-to-vertex distance of the regular polyhedron of the same volume $V$:
$V = \tfrac43 l_0^3$ for the octahedron, $V = \tfrac{8\sqrt3}{27}\,l_0^3$ for the tetrahedron
(`OCTAHEDRON_RADIUS_CUBED_PER_VOLUME` = 3/4, `TETRAHEDRON_RADIUS_CUBED_PER_VOLUME` = 9√3/8). The
angles are Robinson's set: the $m$ cis angles L–C–L, those the polyhedron's edges subtend at the
centre — all $m = 6$ of a tetrahedron with $\theta_0 = \arccos(-\tfrac13) = 109.4712°$ (Robinson's
109.47°; the exact value, so a regular tetrahedron gives 0), and the $m = 12$ of an octahedron that
are 90° in the regular one ($\theta_0 = 90°$): its 15 angles less the three trans ones. In degrees
squared. Each index is 0, 1 and 0 for a regular polyhedron with the atom at its centre and grows
with any distortion: ⟨λ⟩ ≥ 1, and a regular octahedron with the centre $\delta$ off its middle gives
$1 + (\delta/l_0)^2$.

*The trans pairs.* In a distorted octahedron the three trans pairs are the perfect matching of its
six vertices (one of 15, `OCTAHEDRON_MATCHINGS`) whose three angles have the largest sum; a matching
within `TRANS_TIE_DEG` = $10^{-9}$° of that sum goes to the first in the fixed order (the first vertex
paired with each later one in turn, the rest recursively). For any octahedron whose trans angles
exceed its cis ones this is the edge set Robinson counts; a trigonal prism has no such set, and its
"octahedral" σ²θ is large by construction. The mean of each octahedron's three trans angles is
returned as `transAngle` (180° when regular), so a polyhedron that is not octahedral shows.

*The volume.* The octahedron's is that of the polyhedron bounded by its 8 faces, each holding one
vertex of every trans pair: summed over the 8 signed face tetrahedra, multilinearity of the
determinant gives $V = \lvert\mathbf d_1\cdot(\mathbf d_2\times\mathbf d_3)\rvert/6$ with
$\mathbf d_k$ the difference of the $k$-th trans pair's vertices (the regular octahedron's diagonals
$2l_0$ give $\tfrac43 l_0^3$); the tetrahedron's is
$\lvert(\mathbf v_2-\mathbf v_1)\cdot((\mathbf v_3-\mathbf v_1)\times(\mathbf v_4-\mathbf v_1))\rvert/6$.
Both are independent of where the centre sits. A flat polyhedron ($V = 0$: a square plane read as a
tetrahedron) has no ⟨λ⟩ and is left out of that summary, whose `count` then falls short of
`polyhedra`.

*The summaries.* Each index over the polyhedra as `{count, mean, sd, p10, median, p90}`: the sample
sd ($n-1$; null for one polyhedron), quantiles by linear interpolation between order statistics
(written out in both engines, not numpy's). `bondLength` is the same over every bond of the
polyhedra measured.

**The average structure.** The same indices on the average-structure basis (`structure_basis` /
`structureFromRmc6f`: one site per reference number at its `mean`, the unit cell $L/N$; [run-dashboard.md](run-dashboard.md)
Part A), each centre site's polyhedron from the same window and the same search, whatever its
coordination (`sites`: reference number, species, `mixed`, copies, coordination, sorted
`bondLengths`, its own indices), summarised over the sites of the configuration's count $n$. A site
counts as its most abundant species, with ties to the code-point first symbol. PCA and distortion
both include `Va` in this choice. The symmetry basis excludes it from `el` wherever real
atoms are present, and treats its copies as vacancies in the filling test.
`reason` says why there is no summary: `no_basis` (a coords-only file), `no_centre_sites` (the centre
species holds no site), `coordination_differs` (no centre site has $n$ ligands in the window). Every
index is non-negative and 0 (⟨λ⟩: 1) only for a regular polyhedron, so thermal motion and any
disorder the average folds away raise the configuration's values but not the average's, whose site
means carry only their sampling error ($\sigma/\sqrt{N}$ per axis over $N$ copies): **a distortion
the average polyhedron carries too is static; one only the configuration's polyhedra show is local**
(thermal, or a static distortion whose orientation the average folds away).

**Known answers** ([`tests/test_distortion.py`](../../tests/test_distortion.py)), on isolated
polyhedra, their bond vectors in closed form:

| Polyhedron (bonds $R$ = 2 Å unless given) | DI | ⟨λ⟩ | σ²θ (deg²) |
|---|---|---|---|
| regular octahedron, regular tetrahedron | 0 | 1 | 0 |
| 4 × 1.93 + 2 × 2.25 Å at right angles (Jahn–Teller) | $(4\lvert1.93-\bar l\rvert + 2\lvert2.25-\bar l\rvert)/(6\bar l)$ = 0.069831, $\bar l$ = 2.03667 | $(4\cdot1.93^2+2\cdot2.25^2)/(6\,l_0^2)$, $l_0^3 = 1.93^2\cdot2.25$: 1.010845 | 0 |
| trigonal octahedron, bonds at $\psi$ = 50° from the threefold axis | 0 | $\left(\tfrac{3\sqrt3}{2}\sin^2\psi\cos\psi\right)^{-2/3}$ = 1.013558 | $12\delta^2/11$, $\delta = 90° - \arccos\frac{3\cos^2\psi-1}{2}$: 51.61 |
| tetrahedron $(\pm s, 0, c)$, $(0, \pm s, -c)$, $c$ = 0.5 (flattened) | 0 | $\left(\tfrac{3\sqrt3}{2}\,c\,s^2\right)^{-2/3}$ = 1.017524 | $[2(120°-\theta_0)^2 + 4(\arccos(-c^2)-\theta_0)^2]/5$ = 64.29 |
| regular octahedron, centre 0.2 Å off along [0 0 1] | 0.034328 (lengths $R\mp\delta$, $4\times\sqrt{R^2+\delta^2}$) | $1+(\delta/R)^2$ = 1.01 | 23.83 |

Each holds to $10^{-12}$ (σ²θ to $10^{-9}$), and the indices do not move under a rigid rotation of
the whole configuration (a triclinic-looking lattice). On configurations:

- *Orientationally disordered Jahn–Teller octahedra* (CuF6 in 27 cells, 4 × 1.93 + 2 × 2.25 Å with
  the long axis along x, y or z by cell, each F site long in exactly a third of the cells): every
  polyhedron's DI is 0.069831 and σ²θ 0, while the average octahedron is regular — six bonds at
  2.03667 Å, DI $4\times10^{-16}$ — and in the first peak alone (4 F) the average site holds 6
  (`coordination_differs`).
- *A thermal-only corner-sharing network* (SrTiO3, 1,000 TiO6 octahedra, only the O displaced,
  isotropic Gaussian 0.05 Å per axis, each site's displacements centred over its copies): the six
  bonds of one octahedron are six different O atoms, independent, $l_i = \bar l + \varepsilon_i$ with
  $\varepsilon_i \sim N(0, s^2)$ to first order in $s/\bar l$, $s$ the bond-length sd, so
  $\mathrm E\lvert l_i - \tfrac1n\sum_k l_k\rvert = \sqrt{2/\pi}\sqrt{(n-1)/n}\,s$ and
  $\mathrm E[\mathrm{DI}] = \sqrt{2/\pi}\sqrt{5/6}\,s/\bar l = 0.7284\,s/\bar l$; a cis angle moves by
  the two tangential components, $\mathrm E[(\theta-90°)^2] = 2(s/\bar l)^2$ rad², so
  $\mathrm E[\sigma^2_\theta] = \tfrac{24}{11}(s/\bar l)^2(180/\pi)^2$ = 4.71 deg². Measured: DI 0.01862
  against 0.01880 (−1.0 %), σ²θ 4.74 against 4.71 deg²; over seeds 11–15 the DI departs by −1.0 to
  +0.6 % and σ²θ by −1.0 to +1.4 %. The test's tolerance is four standard errors of the mean over the
  polyhedra plus 1 % (DI, 5.2 % in all) or 2 % (σ²θ) for the second-order terms ($(s/\bar l)^2 \approx
  7\times10^{-4}$). The average octahedron is regular exactly (DI $2\times10^{-17}$); without the
  centring its DI stays below 0.3 of the configuration's (64 copies: $1/\sqrt{64}$).
- *A sheared (triclinic) cell* distorts every octahedron alike: the average polyhedron carries more
  than half the configuration's DI and a σ²θ above 1 deg².
- *Refusals*: an inverted or empty window, an unknown element (naming the elements present), no
  polyhedra, a count of one, and the bond budget, before any bond is stored.

On the Demo (GaTa4Se8, 250 K): the TaSe6 octahedra in the whole first shell (2.21–3.23 Å; 15,932 of
16,000 Ta have six Se) have DI 0.0469 ± 0.017, ⟨λ⟩ 1.0405 ± 0.013 and σ²θ 127 ± 37 deg², and the
average structure's 16 octahedra DI 0.0415, ⟨λ⟩ 1.0341 and σ²θ 111 deg² with bonds 3 × 2.52 + 3 ×
2.75 Å and trans angles of 159.6°: the static 3 + 3 trigonal distortion of the lacunar spinel's TaSe6
(each Ta off its octahedron's middle along a threefold axis, towards its Ta4 cluster), on which
thermal motion adds a little. The GaSe4 tetrahedra (2.0–2.8 Å) have DI 0.0278 and σ²θ 19.8 deg² in
the configuration but 0.0010 and 0.03 deg² in the average structure: regular, distorted by thermal
motion only. dev-jahn-teller's CuF6 (the long axis drawn per cell): the configuration's DI above
0.0698, the average octahedron's below a tenth of it.

**The tool.** `polyhedral_distortion(centre, ligand, r_min, r_max, window_confirmed?)` sends the
`distortion` request through the run's engine and shapes the payload (Step 17's table). It declares
its bond window (`shellWindows`), so the Workbench asks about a window that cuts the shell before the
call runs (`clarify.js`), and it refuses on the same rule as `compute_bond_angles` (`windowCut`: the
CN margin where the window meets the run's first shell of the pair, the engine's coordination
counts only where the run reads no shell), unless `window_confirmed`; on every natural window of
the Demo the two tools and the Workbench agree (`copilotTools.test.js`). Its description says only
what it computes, which is what arm C reads; its `method` advice — the window from
`find_gr_peaks`' `first_shell.window_A`, octahedra or tetrahedra isolated or in an extended
network, the cut-window question, and the static/local reading of the two sets — is sent in the
dock and arm B only (`method.js`). It returns no facts: no answer check reads it yet. The
verification's claim catalogue backs a "distorted octahedra" conclusion with `analyze_clusters`
only (`verification/claims.js`); see *Caveats*.

**Caveats.** DI sees bond lengths only and σ²θ angles only; ⟨λ⟩ couples both and the centre's
position. All three are means over polyhedra of non-negative quantities, so the configuration
always carries a thermal baseline: read it against the average structure's values (and, for
independent thermal motion, against the expectations above), never against zero. A window that
cuts the shell measures part-polyhedra, which is why it is refused unless the user chose it.

---

### Runtime-mode differences (static vs Flask) — read this before quoting the assistant

The browser parses picked folders and the Demo. For a server folder, Flask supplies the series
through `/api/plot/data` and the average structure through `/api/structure` (Step 1).

| Context block | Static mode (browser parsing) | Flask mode (backend) |
|---|---|---|
| `run`, `live_mode` | yes | yes |
| `structure` (cell, angles, composition) | yes | yes (`/api/structure`) |
| `configuration_optimization` | yes | yes — `/api/structure` returns the header's move counters (`moves`) |
| `run_settings` | yes | **no** — the `.dat` is read only from a locally picked folder |
| `symmetry` (+ per-site displacements, `frac`) | yes | yes — `/api/structure` returns the `basis` (`structure_basis.py`, the browser's rows to round-off; through 0.7.0 it had none and the block was absent); none for a coords-only file. Above the finder's 2000-site cap only `basisOmitted: {sites, cap}`: the same "not analysed" block as the browser's, without `noise_floor_A` (the browser's is null too when every site has one copy) |
| `detect_symmetry`, `measure_symmetry_lowering` | yes (needs reference-site columns) | yes — on `/api/structure`'s `basis`, computed in the browser as for a picked folder; above the cap offered and answering "Not analysed", as the browser's are (the lowering's default tolerance assumes the 0.02 Å floor of one-copy sites) |
| `pair_correlations` | yes (needs parsed partials) | yes (needs parsed partials) |
| `datasets` | `kind` + `title` + `rwp` (never `stog`) | same |
| `convergence` + watchdog badge | yes | yes, from the charted run's joined logs |
| `pca_displacements` | after opening the PCA Ellipsoid page | after opening the PCA Ellipsoid page (`/api/pca/sites`) |
| `partial_weights` | yes (element counts + the `.dat` blocks or plot kinds) | from the plot kinds only (no `.dat`) |
| `analyze_clusters`, `analyze_modulations` | yes (worker; needs site/cell columns) | yes (`/api/clusters`, `/api/modulations`) |
| `polyhedral_distortion` | yes (worker; a coords-only file has no average structure) | yes (`/api/distortion`) |
| `compare_fit`, `find_gr_peaks` | yes | yes |

Two cross-cutting notes: STOG datasets (`.gr`, `.sq`, `.fq`) are filtered out by `isDashboardPlotFile`
before the assistant sees anything, in **both** modes; and the Dashboard visibility toggle affects
`convergence`/watchdog but not `datasets`/`pair_correlations` (Step 1).

A code comment in `symmetryContext()` says the block also works from a minimal `{spaceGroup}` object "in
Flask mode"; that code path exists and is tested, but no caller currently supplies it — in Flask mode
the run module (`copilotRun.js` `runSymmetry`) builds the full card from `/api/structure`'s basis, as
for a browser-loaded run. It passes `symmetry = null` while there is no matching structure or
when the structure lacks a basis (a coords-only file). In Flask mode the Dashboard re-reads that
structure when App's configuration epoch moves ([run-dashboard.md](run-dashboard.md), Step 9).

---

### Parameters and defaults

| Name | Value | Units | Where | Meaning |
|------|-------|-------|-------|---------|
| `CONTEXT_CHAR_BUDGET` | 6500 | characters | `runContext.js` | Target size of the serialized context (`compactJson`; 6000 until 2026-10-24) |
| `TREND_WINDOW_FRACTION`, `TREND_MIN_ROWS`, `TREND_NOISE_FACTOR`, `MIN_TOTAL_DROP` | 0.1, 10, 3, 0.1 | of the rows; rows; × the residual sd; ln χ² | `watchdog/heuristics.js` | The convergence rule (Step 14, the user's of 2026-10-24): a series falls when its least-squares line over the last tenth (≥ 10 rows, from the last restart) drops by more than 3 × the scatter about it; a flat run that never dropped by 0.1 is stalled. `WINDOW_DELTA_EPSILON` (0.02) left |
| `HISTORY_POINTS` | 48 | points | `runContext.js` | Convergence history cap; also `downsampleSeries`'s default argument |
| history trim ladder | 24, then 12 | points | `contextToJson()` | Successive re-downsamples of the *already downsampled* 48-point array |
| `MAX_SITES` | 12 | sites | `runContext.js` | Cap on symmetry sites and PCA sites at build time |
| budget site caps | 6 (PCA), 8 (symmetry), 12 (datasets) | entries | `contextToJson()` | Caps applied only under budget pressure |
| `roundSig` default | 3 | significant figures | both context files | Global rounding; 2 s.f. for displacements, residuals, tolerances, slope; 4 s.f. for cell lengths/angles; `n_steps`, `supercell`, `total_atoms` and the three move counters are **not** rounded |
| chi floor | $10^{-12}$ | raw $\chi$ (before the natural log) | `browserData.js` | $\chi \le 10^{-12}$ maps to $\ln(10^{-12}) \approx -27.6$, not $-\infty$ |
| recent-window length | $\max(\min(N,5), \lceil 0.2N\rceil)$ | points | `runContext.js`, `heuristics.js` | Tail used for the slope ($=N$ when $N<5$) |
| `WINDOW_DELTA_EPSILON` | 0.02 | $\ln\chi$ (≈2 % in $\chi$) | `heuristics.js` | Flat-vs-moving threshold on $\Delta_\mathrm{win}$ |
| `MIN_TOTAL_DROP` | 0.1 | $\ln\chi$ (≈10.5 % in $\chi$) | `heuristics.js` | Converged-vs-stalled threshold on the total drop |
| `significantChange.relativeDelta` | 0.02 | fraction of $\chi$ | `heuristics.js` | Re-ask threshold, compared as $\ln(1+0.02)$; a call-site **option**, never overridden |
| `significantChange.stepDelta` | 200 | log lines | `heuristics.js` | Re-ask threshold on new points; also a call-site option |
| `watchdogIntervalMin` | 5 | minutes | `settings.js`, `ConnectionSettings.jsx` | Minimum spacing between watchdog LLM calls. The saved value stays in use during editing. Leaving the field, pressing Enter or closing settings saves whole minutes ≥ 1. The arrows stop at 120, but typed values can be higher. An empty or invalid entry restores the saved value. |
| `watchdogEnabled` | `false` | — | `settings.js` | Badge is off until enabled |
| `rMax` | 6 | Å | `pairCorrelations.js` | Upper $r$ limit for peak finding |
| `maxPeaks` | 2 | peaks | `pairCorrelations.js` | Peaks kept per pair (first two by $r$) |
| smoothing width | 5 | grid points | `pairCorrelations.js` | Moving-average window (truncated at **both** edges: divisors 3/4/5/4/3) |
| peak floor | 0.15 | × window max | `pairCorrelations.js` | Minimum smoothed height for a peak |
| coincidence cutoff | $10^{-3}$ | Å | `context/cellImages.js` | Distances up to this are ignored |
| images searched | all within reach | – | `context/cellImages.js` | Periodic images searched for nearest neighbours; one cell either way only where the shortest edge is below 1 Å; $10^7$ steps for all the searches of a structure beyond the first 20 of each, far above what a crystal asks for |
| `maxPairs` | 10 | pairs | `pairCorrelations.js` | Cap on `pair_correlations` entries |
| `HISTORY_MESSAGES` | 8 | messages | `prompts/copilot.js` | Memory messages re-sent (questions + final answers, in-memory only) |
| `maxRounds` | 6 | rounds | `copilot/agentLoop.js` | Model requests with tool calls per question |
| `maxCallsPerRound` | 4 | calls | `copilot/agentLoop.js` | Extra calls are answered "skipped" |
| `toolTimeoutMs` | 120 000 | ms | `copilot/agentLoop.js` | One analysis; its signal is aborted |
| `maxTurnMs` | 600 000 | ms | `copilot/agentLoop.js` | No new round of tools after this |
| `resultCharBudget` | 3 000 | characters | `copilot/agentLoop.js` | One `tool` message |
| `turnCharBudget` | 12 000 | characters | `copilot/agentLoop.js` | All `tool` messages of one question, without the atom-label sentences; older ones compacted to their checks |
| `maxQuestions` (`MAX_QUESTIONS`) | 2 | questions | `copilot/askUser.js`, `copilot/agentLoop.js` | `ask_user` calls per question (one per round), the Workbench's included |
| `CN_CHANGE_ABS`, `CN_CHANGE_REL` | 0.5, 0.15 | atoms, of the shell's CN | `context/shells.js` (`cnChanges`) | A window changes the answer when its CN differs from the whole shell's by at least the larger: the CN-margin reading of a cut (`cnMarginCut`), which decides wherever a window meets a shell — the one cut rule (`windowCut`) of the Workbench's question and of `compute_bond_angles`' refusal (approved by the user, 2026-10-19) |
| `BONDED_REACH` | 1.4 | × the nearest shell's start | `copilot/clarify.js` | Partners offered for "around <element>" |
| `NOISE_FLOOR_MARGIN` | 1.25 | × the noise floor | `context/runContext.js` (`lowerGroupTolerance`) | A ladder group must hold to this to make the tolerance a question (`copilot/clarify.js`); the lower group's tolerance, `measure_symmetry_lowering`'s default and arm A+'s group (one constant since candidate 8; `NOISE_MARGIN` and the tool's own copy until 2026-10-19) |
| `SKILL_RESULT_BUDGET` | 9 000 | characters | `copilot/skills.js` | `read_skill`'s own result budget (kept, never compacted) |
| `POLYHEDRON_SPLIT_DEG` | 135 | ° | `copilotTools.js` | Splits cis from trans for a whole shell of 6 ± 0.5 neighbours (demo TaSe₆: 80 % at a mean 89°, 20 % at 158.8°) |
| `MIN_OPTIONS`, `MAX_OPTIONS` | 2, 4 | options | `copilot/askUser.js` | Choices a question offers |
| `CHARS_PER_TOKEN`, `JSON_CHARS_PER_TOKEN`, `MESSAGE_OVERHEAD_TOKENS` | 2.5, 1.4, 8 | chars / token, tokens | `provider/contextGuard.js` | The prompt estimate (errs high; tool results and arguments at the JSON ratio) |
| `REPLY_RESERVE_TOKENS` | 8 192 | tokens | `provider/contextGuard.js` | Room for the reply in an Ollama `num_ctx` |
| `CONTEXT_STEP`, `MIN_CONTEXT` | 8 192, 16 384 | tokens | `provider/contextGuard.js` | An asked-for `num_ctx` is a multiple of the step, at least the minimum |
| `LMSTUDIO_REPLY_MIN_TOKENS` | 4 096 | tokens | `provider/contextGuard.js` | Room an LM Studio context must leave beyond the prompt |
| `READ_SHARE_LIMIT` | 0.4 | of the estimate | `provider/contextGuard.js` | Ollama `prompt_eval_count` below this: the prompt was cut; the turn stops |
| `copilotTools` | `true` | — | `settings.js`, `ConnectionSettings.jsx` | *Let the Copilot run analyses* |
| `MIN_ORIENTATION_POINTS` | 100 | vectors | `copilotTools.js` | Below: "the map is noisy" |
| `SIGNIFICANCE_SIGMA` | 3 | σ (calibrated, one-sided) | `copilotTools.js`, `prompts/copilot.js` | Peak / map significance threshold for the checks |
| `DIRECTION_FINDING_ENHANCEMENT`, `DIRECTION_HINT_SIGMA` | 1.2, 2.5 | × isotropic; σ | `copilotTools.js` (`directionTier`) | A peak direction is a finding at ≥ 3σ and ≥ 1.2× that holds at the neighbouring resolution, a hint at ≥ 3σ under 1.2×, at 2.5–3σ or not held, nothing below 2.5σ (the user's tiers, 2026-10-24); arm A+ takes a split site's peak only for a finding (`SWEEP_RULES.directionTier`) |
| `UNBONDED_APEX_FRACTION` | 0.5 | fraction | `context/shells.js` (`countsCut`) | The counts fallback of the cut rule (`windowCut`), only where the run reads no shell to compare a window with: central atoms with no A–B bond in the window above this (the engine's `coordinationSummary.unbondedShare`) — `compute_bond_angles` refuses unless `window_confirmed` (then warn). Until 2026-10-19 the rule for every window |
| `MODAL_COORDINATION_SHARE` | 0.6 | fraction | `context/shells.js` (`countsCut`) | The counts fallback, as above: central atoms with the most common A–B bond count (`coordinationSummary.modalShare`) below this share — refused unless `window_confirmed` (then warn) (a spread coordination, as when the window cuts through a shell; demo Se–Ta–Se at 2.3–2.7 Å: 0.47, whole shells 0.83–0.96). Where a shell exists the share is information (`coordination.modal_share`): dev-offcentre's whole Nb–Nb shell reads 0.52 |
| `SHELL_TROUGH_FRACTION` | 0.2 | of the first peak | `context/shells.js` | A deeper local minimum closes the first shell; a shallower dip is inside a split shell |
| `SHELL_ONSET_FRACTION`, `SHELL_EMPTY_FRACTION` | 0.01, 0.001 | of the first peak | `context/shells.js` | Shell onset; a tail below this closes the shell |
| `PEAK_SEARCH_MAX_A`, `BOUNDARY_REACH_A`, `CUT_SHIFT_A` | 8, 3, 0.2 | Å | `context/shells.js` | Peaks below 8 Å; the minimum closing the shell sought to max(8, r₁ + 3); the shell's top moved this far for the cut sensitivity |
| `DEFAULT_MAX_SEND_BACKS` | 2 | send-backs per turn | `verification/index.js` (`maxSendBacks`; a run's `limits.maxEvidenceGates` sets it) | The evidence gate sends an answer back at most this often, once per rule (THY-18) |
| `POLYHEDRON_COUNTS` | [4, 6] | neighbours | `context/shells.js` (`networkCentresOf`) | An element that is no cluster element and whose nearest closed first shell of another element holds a tetrahedron or an octahedron (within `CN_MATCH_TOLERANCE`) centres polyhedra no finite cluster holds: "no order" needs `polyhedral_distortion` on it where the turn offers it (the local-order interview, 2026-10-24) |
| `CLUSTER_CN_MAX` | 4.5 | neighbours | `context/shells.js` (`clusterElementsOf`) | An element whose own first shell holds 0.5 to this many neighbours may form finite clusters: "no order" needs `analyze_clusters` on it, and arm A+ tries its clusters (one rule since candidate 8) |
| `APP_MAX_BONDS` | 10⁶ | bonds | `distortion.py`, `workers/distortion.js` | The bonds one `polyhedral_distortion` request may hold, counted by a search that stores nothing; above it the route and the worker refuse (the engine is unrestricted) |
| `MAX_DISTORTION_WINDOW` | 8 | Å | `app.py`, `pcaKdeWorker.js` | `rMax` cap of `/api/distortion` and the worker's `distortion` request (a polyhedron's bonds are first-shell distances) |
| `TRANS_TIE_DEG` | $10^{-9}$ | degrees | `distortion.py`, `workers/distortion.js` | Two trans matchings of an octahedron whose angle sums lie this close are a tie, which goes to the first in `OCTAHEDRON_MATCHINGS` |
| `TETRAHEDRAL_ANGLE_DEG` | arccos(−1/3) = 109.4712206 | degrees | `distortion.py`, `workers/distortion.js` | θ₀ of a tetrahedron's bond-angle variance (Robinson's 109.47°, exact so a regular tetrahedron gives 0) |
| `CLUSTER_RESULT_BUDGET` | 4 500 | characters | `copilotTools.js` | `analyze_clusters`' own result budget |
| `MODULATION_RESULT_BUDGET` | 4 500 | characters | `copilotTools.js` | `analyze_modulations`' own result budget (the largest results are three elements each: the Demo's 3,687 characters with its notes, dev-zone-boundary's 3,344 with an ordered point's polarisation; a fourth element adds about 500) |
| `SPLIT_SHELL_REACH_A`, `IDEAL_COORDINATION`, `CN_MATCH_TOLERANCE` | 0.5, [4, 6, 8, 12], 0.5 | Å; atoms; atoms | `context/shells.js` | A later peak within the reach joins a shell cut at a deep trough when the summed CN is an ideal count (review L1); two counts agree within `CN_MATCH_TOLERANCE` (`cnMatches`: the Workbench's named polyhedron, the answer checks, the octahedron/tetrahedron reading; `IDEAL_CN_TOLERANCE` until 2026-10-19) |
| `SEPARATION_G_FRACTION` | 0.02 | of the first peak | `context/shells.js` | $\tilde g$ at the shell boundary above this: shells not separated (one constant since 2026-10-19, for `SHELL_OVERLAP_FRACTION` and `PAIR_FLAG_FRACTION`; until 2026-10-24 also the constraint's) |
| `CONSTRAINT_LIMIT_FRACTION` | 0.05 | of the first peak | `context/shells.js` | Raw $g$ just above a closest-approach constraint above this: the peak is constraint-limited (the user's rule, 2026-10-24) |
| `AVERAGE_SHELL_REACH_A` | 0.5 (= `SPLIT_SHELL_REACH_A`) | Å | `context/shells.js` (`averageStructureBonds`) | The average structure's first shell for a pair: every site-mean distance from the shortest to this beyond it; `find_gr_peaks` warns when one lies outside the shell's window by more than the first peak's FWHM (`averageShellCheck`; the user's rule, 2026-10-24) |
| `WINDOW_MATCH_A` | 0.05 | Å | `verification/facts.js` | A window an answer states is the whole shell's when its top agrees within this and it starts no later than the shell's onset: the coordination check then reads the claim as the shell's |
| `MISFIT_CONCENTRATION`, `RELATIVE_MISFIT_FACTOR` | 0.4, 3 | share; × the dataset's R | `runTools.js` | `compare_fit`'s concentration and weak-signal notes |
| `ABOVE_NOISE_SIGMA` | 3 | σ(r) | `runTools.js` | `compare_fit`: an X-ray G(r)'s residual feature at least this many σ(r) at its position is above noise (2026-10-24; only against σ(r), never the data's rms) |
| `DEFAULT_SHUFFLES`, `SHUFFLE_SEED`, `AXIS_CONE_DEG` | 200, `0x5EED`, 15° | — | `clusters.py`, `clusters.js` | The cluster null and the axis families |
| `MAX_CLUSTER_WINDOW` | 8 | Å | `app.py`, `pcaKdeWorker.js` | Largest `rMax` of a cluster request |
| `CLUSTER_Z`, `CLUSTER_EFFECT`, `TRIGONALITY_EFFECT`, `AXIS_ENHANCEMENT` | 3, 5 %, 0.02, 1.1 | — | `clusters.py`, `workers/clusters.js` (`CLUSTER_RULES`, echoed in the verdict) | A cluster statistic is a finding only when both its z and its size clear these; the questions behind `distorted` share a higher z (Step 18, the verdict) |
| `SPLIT_SITE_KURTOSIS`, `SPLIT_SITE_SE` | −0.5, 3 | PC1 excess kurtosis; its sampling errors $\sqrt{24/n}$ | `clusters.py`, `workers/clusters.js` | A site with a resolved PC1 is split when $\kappa_1$ is at or below both (`is_split_site` / `isSplitSite`: `list_sites`' `delta_A`, the cluster verdict's split member sites; Step 20) |
| `STATIC_SPREAD_SE` | 5 | sampling errors | `clusters.py`, `workers/clusters.js` | Baseline spread for the average cluster, adjusted for multiple groups on shared sites (Step 18) |
| `CLUSTER_OUTLIER_FRACTION`, `MIXED_SIZE_SHARE` | 0.05, 0.1 | fraction / per atom; share of clusters | `clusters.py`, `workers/clusters.js` | Bonds outside the window, contacts between clusters (above); clusters of other sizes (above) |
| `MODULATION_RATIO`, `MODULATION_SIGMA` | 3, 3σ | × median; family-wise σ (`zoneBoundarySigma`, `generalModeSigma`) | `modulations.py`, `workers/modulations.js` (`MODULATION_RULES`) | A zone-boundary point (or a general mode) is order at both or above |
| `LONG_WAVE_Q`, `LONG_WAVE_TOL` | 0.25, 1e-12 | of the reciprocal axes | `modulations.py`, `workers/modulations.js` | A mode with every component within this (`is_long_wave` / `isLongWave`, the one predicate) is a long wave: left out of the compared modes, never tested as a general mode |
| `LONG_WAVE_RATIO`, `SIGMA_MAX` | 5, 40 | × median; σ | `modulations.py`, `workers/modulations.js` | A strongest mode this strong and a long wave is a box-scale wave; σ = +∞ is reported as `SIGMA_MAX` (no finite double reaches it) |
| `AXIS_TIE_RTOL` | 10⁻⁹ | relative | `modulations.py`, `workers/modulations.js` | A polarisation is given in the sense that makes the closest crystal axis acute; axes whose \|cos\| lies within this of the largest tie, and the first decides |
| `NULL_WEIGHT_RTOL`, `NULL_EQUAL_RTOL` | 10⁻¹², 10⁻¹² | of the largest weight | `modulations.py`, `workers/modulations.js` | The independent-cell null (F1): a weight below the first is a direction no site moves in, left out; weights within the second of each other are one, and the tail is the exact gamma |
| `SADDLEPOINT_STEPS`, `SADDLEPOINT_W_MIN` | 200, 10⁻⁶ | bisection steps; \|w\| | `modulations.py`, `workers/modulations.js` | The Lugannani–Rice tail of the null: the saddlepoint equation's bisection, and the band about the mean where its limit replaces the formula |
| `DIFFUSE_SIGMA`, `DIFFUSE_CORRELATION` | 3σ, 0.1 | family-wise σ; \|Γ(R)\| | `modulations.py`, `workers/modulations.js` (`MODULATION_RULES`) | Diffuse order between cells (plan item 4.4) needs both: the rank statistic over the 13 neighbour-cell lags at 3σ (Šidák over the elements) and the strongest neighbour-cell correlation at 0.1 |
| `DIFFUSE_LAGS`, `DIFFUSE_MODES_PER_TERM`, `DIFFUSE_RANK_RTOL` | 13 lags, 2, 10⁻⁹ | cells; modes per term; relative norm | `modulations.py`, `workers/modulations.js` | The lags (the 26 cells around a cell, one of each ±R pair); the test needs two diffuse modes per term of the regression; a lag whose template the earlier ones span within the tolerance is left out |
| `BAR_DIGITS_MAX` | 6 | significant digits | `copilotTools.js` | A ratio or σ below its bar is shown with up to this many digits to stay below it, else as `'<3'` (F2) |
| constraint margin | 0.05 | Å | `copilot/runTools.js` | First-peak low side within this of the closest-approach constraint: warn |
| `temperature` (chat) | 0.2 (editable 0–2, step 0.1) | — | `settings.js`, `ConnectionSettings.jsx` | Sampling temperature |
| `temperature` (watchdog) | 0 | — | `useWatchdog.js` | Fixed |
| `baseUrl` | `http://localhost:11434/v1` | — | `settings.js` | Default endpoint (Ollama) |
| `model`, `apiKey` | `''` (empty) | — | `settings.js` | `model` may be auto-set to `models[0]` by the mount probe; `apiKey` is the entry of `apiKeys` for `baseUrl` |
| symmetry tolerance | 0.2 **initial**, then user-set | Å | `App.jsx` (`SymTolContext`), `ModelSummary.jsx` | Shared "Detected SG" tolerance; changes the whole `symmetry` block |
| ladder max tolerance | 1.0 unless set on the card | Å | `copilotRun.js` | the view's `toleranceMaxA` |
| PCA cluster distance | 1.5 (slider 0.4–2.5, step 0.1) | Å | `PcaKdePage.jsx` | Only for reconstructed sites; re-numbers `ref` when moved |
| `DEGENERATE_RATIO` | $10^{-6}$ | — | `pcaKde.js`, `pca_kde.py` | $\lambda_3/\lambda_1$ below this flags a planar/linear cloud |
| Rwp acceptability band | 0.01–0.10 | — | `prompts/system.js` | **Prompt assertion only** — no code enforces or cites it |
| `accepted_moves_per_atom` rubric | single digits = lightly sampled; tens+ = well sampled | moves/atom | `prompts/system.js` | **Prompt assertion only** |
| ladder-onset heuristic | onset tolerance ≈ mean static displacement | Å | `prompts/system.js` | **Prompt assertion only** |

---

### Caveats / what this is not

- **The assistant sees summary statistics, never your data.** It cannot re-fit anything, cannot inspect a
  curve, and cannot verify its own claims. Any statement it makes beyond the numbers in the context block
  is unsupported — the system prompt says as much, but a prompt is not a guarantee. Verify against the
  plots.
- **"No atom coordinates" is not quite true.** Per-atom rows never leave the device, but the
  representative fractional coordinate of every reported Wyckoff orbit (`symmetry.sites[].frac`, up to 12
  triples at 3 s.f.) does. Those are average-structure positions, not instantaneous ones — but they are
  coordinates.
- **Cloud providers receive the context, and the analysis results.** Selecting OpenAI, Gemini, or
  Anthropic sends the summarized run context (including run/dataset names, composition, and the
  `frac` triples above) to that provider under your API key. With analyses on, the results of every
  analysis the model runs go too: Step 17, which includes every orbit's coordinates from
  `detect_symmetry`. Turn the analyses off to send the context only. Merely opening the page issues an authenticated `GET /models` before you type
  anything. This is opt-in and warned about in the UI, but it is a real disclosure. Local providers keep
  everything on the machine.
- **The context inspector is only available before your first question.** It lives in the empty
  state, so once a conversation starts you cannot re-read the context without *New conversation*
  (which clears the conversation), and it re-serializes the *current* context, which under Live Data may
  differ from what accompanied an earlier answer. Analysis results stay inspectable on their step cards.
- **The Outcome chip is computed from checks, which see only what they test.** *Achieved* means
  every analysis the answer rests on ran and passed its checks and no answer check contradicts it
  (THY-18); it cannot know a claim the checks do not cover is wrong, and says so where the answer's
  words on waves were not compared (a structure with a shared site, Step 19). The validation reports how
  often an *achieved* answer still scored below 1 against the planted truth ("over").
- **The peak finder is a cue extractor, not a PDF refinement.** No baseline model, no profile function,
  no interpolation, no uncertainty. The reported `r` is the grid abscissa of the *smoothed* local
  maximum — quantised to the file's $r$ step and pulled toward the heavier flank of an asymmetric peak —
  and on a flat top it reports the plateau's trailing edge. The FWHM is a grid-snapped, zero-baseline
  half-height walk and is an overestimate whenever peaks overlap or the curve sits above a nonzero
  background. Peaks near the 6 Å cut are additionally tested and widened against edge-truncated
  smoothing averages. It looks only below 6 Å and keeps only the first two peaks by distance. Never quote
  these positions as refined peak centres or these widths as measured correlation widths.
- **Nearest-neighbour distances are average-structure distances**, computed from the circular-mean basis
  sites of the folded configuration over the periodic images, not from a coordination-shell analysis of
  the instantaneous configuration. For an element with a single basis site, the A–A entry degenerates to
  the shortest conventional-cell lattice translation — a lattice repeat, not a bond — and nothing in the
  context flags it.
- **`mean_disp_A` / `max_disp_A` mix static disorder with thermal motion**: they are the single-snapshot
  rms displacement of each reference site about its mean (Cartesian, through the full cell metric).
- **The whole `symmetry` block is tolerance-dependent, and the tolerance is a live UI control.** Space
  group, point group, operation count, residual, and the entire orbit partition (hence which sites exist
  and how their displacements are averaged) change with the shared "Detected SG" tolerance. Only
  `tolerance_A` records the value used. Two sessions on the same run can get different answers.
- **`detect_symmetry` and `measure_symmetry_lowering` ignore the card's *Max. tolerance*.**
  Both search up to 1 Å, except that the lower group search extends to its default tolerance
  (1.25 times the noise floor) if that is higher.
- **PCA sites may be reconstructed.** If the configuration has no reference-site columns, the site
  partition is a distance clustering at a user-set threshold, and `ref` numbering changes when that
  slider moves. The context carries neither the `reconstructed` flag nor the threshold, so the model
  cannot tell.
- **A PCA row can silently degrade to `{ref, element}`.** Missing or non-finite `U_iso_A2`,
  `rms_axes_A`, `anisotropy` are dropped by JSON serialization with no marker.
- **`degenerate` means planar/linear, not isotropic** — $\lambda_3/\lambda_1 < 10^{-6}$, a rank-deficient
  cloud whose ellipsoid statistics should not be trusted.
- **The convergence "steps" axis is log lines, concatenated across restart logs**, not RMCProfile move
  counts, and the concatenation assumes the logs sort chronologically. While any sibling log is mid-parse
  (routine during Live Data), the concatenation is skipped and only the first log is described.
- **That axis is log rows, not moves**, as the system prompt says; the move counters are the only move
  numbers in the context.
- **`rwp` is unweighted** (Step 10) despite its name (the system prompt says so), and exists for
  only five dataset kinds. It is normalized by the experimental column; when it is undefined (no finite
  pair, or an all-zero experiment) it is `null` and the key is simply absent from the dataset entry.
- **The convergence series is one χ² term, not the total** (Step 11): the last `.log` column, named in
  `convergence.column`. A run whose other terms stall while that one improves is still reported as
  improving.
- **The character budget is best-effort.** Several blocks are never trimmed; an unusual run can exceed
  6,500 characters. And only four of the eight trim steps leave an `*_omitted` counter — a dropped second
  $g(r)$ peak, a re-downsampled history, and a dropped PCA `note` are invisible in the delivered JSON.
- **Downsampling is decimation, not averaging.** A spike between kept indices disappears from the history
  shown to the model, though it still affects `min`/`max` (computed on the full series). Under budget
  pressure the 24- and 12-point traces are decimations *of the 48-point trace*, not fresh resamples of
  the source.
- **`seriesStats()` uses `Math.min(...values)` / `Math.max(...values)`**, a spread over the entire
  history. Tests exercise 50,000 points; a much longer history could exceed the JS engine's argument
  limit and throw. No guard exists. The same unbounded-spread pattern appears twice more, though on
  much smaller arrays: `Math.max(...disps)` over one Wyckoff orbit's basis members in `symmetryContext()`
  (bounded by the number of reference sites in the conventional cell, **not** by the supercell atom
  count, because `structure.basis` holds one entry per reference number), and `Math.max(...smooth)` over
  the peak-finding window in `extractPeaks()` (bounded by the number of grid points below its rMax: 8 Å for the shell reading).
- **The watchdog thresholds are heuristics, not statistics.** There is no noise model, no significance
  test, and no dependence on the number of datasets or the acceptance rate. `stalled` vs `converged` is
  decided by a single 0.1-in-$\ln\chi$ total-drop rule that a run resumed from an already-good
  configuration will fail by construction (it never dropped 10 % *in this log*). Step 15 explains
  when a new judgement calls for a note.
- **The LLM never overrides the badge.** If the model is wrong, the status chip is still the heuristic;
  only the tooltip sentence comes from the model, and a malformed reply falls back to the first 200
  characters of whatever it said.
- **Chat history is ephemeral.** Turns live in component state and are cleared by a reload. A question
  whose turn produced no answer (aborted, failed, or reasoning only) is dropped from the re-sent
  history together with it (the turn module's history window, `copilot/turn.js`). Reasoning text is
  never re-sent.
- **Three of the system prompt's numeric rules have no code behind them** (Step 13): the 0.01–0.10 Rwp
  band, the accepted-moves-per-atom rubric, and the ladder-onset ≈ mean-static-displacement heuristic.
  They are author assertions in a prompt string, not validated thresholds.
- **No Python equivalent exists for this pipeline.** Nothing in this section is computed in
  `rmc_toolkits/`. Two upstream helpers do exist in both languages, and they do **not** agree equally
  well:
  - `rwp` — `browserData.js` and `rmc_toolkits/parsers.py` implement the identical unweighted formula,
    the identical column-role resolution (`rwpColumns` / `rwp_columns`) *and* the identical `null`/`None`
    sentinel for the undefined cases. **Exact match** (to floating-point round-off).
  - `detect_plot_kind` — the `pdf_partials`, `npdf`, `xpdf`, `xray_sq`,
    `neutron_sq`, `bragg`, `exafs_q`, `exafs_r` and `r_value` (`*-NN.log`) branches match exactly, which
    covers everything this section depends on. The **`stog` branch differs**: the JS returns `'stog'` for
    any name matching `/\.(gr|sq|fq)$/i`, while the Python returns `'stog'` only for the three literal
    default names `{scale_ft.gr, scale_ft.sq, scale_ft_rmc.fq}`. (This has no effect on the assistant,
    which never sees `stog` files at all.)
  - `DEGENERATE_RATIO` in the PCA engines (Step 6) also matches exactly between `pcaKde.js` and
    `pca_kde.py`.
