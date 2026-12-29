# Run Dashboard — algorithm reference

> Part of the [Algorithms and Math Reference](../ALGORITHMS.md). Every step is anchored to the source; if this document and the code disagree, **the code wins**.

How a run folder becomes plots and numbers: file detection and parsing, the fit-quality metrics, the plot renderer and export path, and the model summary with the client-side symmetry finder.

## Contents

- [Run Dashboard — file detection, parsing, and fit-quality metrics](#run-dashboard--file-detection-parsing-and-fit-quality-metrics)
  - [What this section covers — parsing and metrics](#what-this-section-covers--parsing-and-metrics)
  - [Step 1 — Enumerate the run folder](#step-1--enumerate-the-run-folder)
  - [Step 2 — Classify each file: `detect_plot_kind()`](#step-2--classify-each-file-detect_plot_kind)
  - [Step 3 — Pick the structure file and the run-control `.dat`](#step-3--pick-the-structure-file-and-the-run-control-dat)
  - [Step 4 — Parse the file into series](#step-4--parse-the-file-into-series)
  - [Step 5 — Compute the numbers](#step-5--compute-the-numbers)
  - [Step 6 — Assemble titles, axis labels, and series for drawing](#step-6--assemble-titles-axis-labels-and-series-for-drawing)
  - [Step 7 — Build the model summary from the `.rmc6f`](#step-7--build-the-model-summary-from-the-rmc6f)
  - [Step 8 — Order, group, and render](#step-8--order-group-and-render)
  - [Step 9 — Live Data: change detection and refresh](#step-9--live-data-change-detection-and-refresh)
  - [Parameters and defaults — parsing and metrics](#parameters-and-defaults--parsing-and-metrics)
  - [Caveats / what this is not](#caveats--what-this-is-not)
- [Plot rendering, interaction, and figure export](#plot-rendering-interaction-and-figure-export)
  - [What this section covers — plot rendering and export](#what-this-section-covers--plot-rendering-and-export)
  - [Step 1 — Where the series arrays come from](#step-1--where-the-series-arrays-come-from)
  - [Step 2 — Series ordering, roles, colours and marker style](#step-2--series-ordering-roles-colours-and-marker-style)
  - [Step 3 — Legend visibility filter (and the label-identity assumption)](#step-3--legend-visibility-filter-and-the-label-identity-assumption)
  - [Step 4 — Axis domain selection (autoscale and padding)](#step-4--axis-domain-selection-autoscale-and-padding)
  - [Step 5 — Viewport geometry and the data → pixel affine map](#step-5--viewport-geometry-and-the-data--pixel-affine-map)
  - [Step 6 — Tick generation ("nice numbers"), tick labels and tick geometry](#step-6--tick-generation-nice-numbers-tick-labels-and-tick-geometry)
  - [Step 7 — Path construction: clipping, NaN handling, markers, no decimation](#step-7--path-construction-clipping-nan-handling-markers-no-decimation)
  - [Step 8 — Pointer → user-space coordinates](#step-8--pointer--user-space-coordinates)
  - [Step 9 — Nearest-point hover search](#step-9--nearest-point-hover-search)
  - [Step 10 — Drag-to-zoom: rectangle → data range inversion](#step-10--drag-to-zoom-rectangle--data-range-inversion)
  - [Step 11 — Wheel zoom (x only)](#step-11--wheel-zoom-x-only)
  - [Step 12 — Reset, double-click, and view-state lifetime](#step-12--reset-double-click-and-view-state-lifetime)
  - [Step 13 — Export path: SVG serialisation and PNG rasterisation](#step-13--export-path-svg-serialisation-and-png-rasterisation)
  - [Step 14 — "Save all figures" → one ZIP](#step-14--save-all-figures--one-zip)
  - [Step 15 — Canvas figures: device pixel ratio, the 3× export, and colormaps](#step-15--canvas-figures-device-pixel-ratio-the-3-export-and-colormaps)
  - [Step 16 — The matplotlib path (`plots.py`) and the metrics](#step-16--the-matplotlib-path-plotspy-and-the-metrics)
  - [Parameters and defaults — plot rendering and export](#parameters-and-defaults--plot-rendering-and-export)
  - [Screen vs. export: what actually changes](#screen-vs-export-what-actually-changes)
  - [Caveats / what this is not](#caveats--what-this-is-not-1)
- [The G(r) error ribbon (Fourier-transform error propagation)](#the-gr-error-ribbon-fourier-transform-error-propagation)
- [Termination ripples (the Copilot's check_ripples)](#termination-ripples-the-copilots-check_ripples)
  - [Step 1 — How RMCProfile makes the model it compares (established on its own files)](#step-1--how-rmcprofile-makes-the-model-it-compares-established-on-its-own-files)
  - [Step 3 — The r-resolution](#step-3--the-r-resolution)
  - [Known answers — termination ripples](#known-answers--termination-ripples)
  - [Caveats / what this is not](#caveats--what-this-is-not-3)
- [Model summary and the Detected SG symmetry finder](#model-summary-and-the-detected-sg-symmetry-finder)
  - [What this section covers — model summary and symmetry](#what-this-section-covers--model-summary-and-symmetry)
  - [Part A — Model information](#part-a--model-information)
  - [Part B — The Detected SG symmetry finder](#part-b--the-detected-sg-symmetry-finder)
  - [Part C — The symmetry-averaged CIF of a ladder brick](#part-c--the-symmetry-averaged-cif-of-a-ladder-brick)
  - [Parameters and defaults — model summary and symmetry](#parameters-and-defaults--model-summary-and-symmetry)
  - [Caveats / what this is not](#caveats--what-this-is-not-4)

---

## Run Dashboard — file detection, parsing, and fit-quality metrics

### What this section covers — parsing and metrics

The **Run Dashboard** turns an RMCProfile run folder into a page of charts without asking the user
to name anything. It enumerates the folder, classifies each file by *filename pattern only*, parses
the recognized ones into (x, y…) series, computes a small set of numbers per file (an R-factor, a
PDF index, a final χ value), and draws every series as an interactive SVG chart. It also shows a
collapsible **R-value** strip built from the run's `.log` files, a model summary from the `.rmc6f`,
and — when Live Data is on — refreshes all of that on a fixed poll while the run is still going.

Two independent implementations exist and both are documented here:

| Runtime | File listing | Parsing + metrics | Rendering |
|---|---|---|---|
| **Flask mode** | `GET /api/files` ([web_app/backend/app.py](../../web_app/backend/app.py) → `list_files()`) | Python, [rmc_toolkits/parsers.py](../../rmc_toolkits/parsers.py) + [rmc_toolkits/plots.py](../../rmc_toolkits/plots.py), served by `/api/plot/metadata` and `/api/plot/data` | browser SVG ([InteractivePlot.jsx](../../web_app/frontend/src/components/InteractivePlot.jsx)) |
| **Static mode** (GitHub Pages) | browser directory pick, or the bundled demo | JavaScript, [web_app/frontend/src/browserData.js](../../web_app/frontend/src/browserData.js) | same SVG renderer |

**Which implementation runs is decided at load time by a four-branch rule**, not by a single
environment variable (`browserData.js` → `isStaticMode()`):

1. `VITE_STATIC_MODE === 'true'` → static;
2. `VITE_STATIC_MODE === 'false'` → Flask;
3. otherwise `import.meta.env.DEV && !VITE_API_BASE_URL` → static;
4. otherwise `window.location.hostname.endsWith('github.io')`.

Branch 3 matters in practice: a plain `vite dev` session with no API base URL silently uses the
**JavaScript** parsers even though a Flask server may be running. Everywhere the two
implementations disagree — and they do, in the ways catalogued below — the deployment decides which
answer the scientist sees.

The matplotlib figures in `plots.py` (`make_plot()` → `plot_to_png()`) are *not* what the dashboard
draws. They are reachable only through `GET /api/plot`, whose only consumer,
`PlotViewer.jsx`, is not mounted anywhere in the current app. In Flask mode `make_plot()` is still
called by `/api/plot/metadata` and `/api/plot/data` — a full matplotlib `Figure` is constructed and
immediately closed — purely to obtain the `metrics` dictionary and the title. That detour has two
observable consequences (a hard column-count precondition, Step 6, and a repeated-parse cost,
Step 9).

#### Notation and units

$Q$ = momentum transfer (Å⁻¹); $r$ = radial distance (Å); $k$ = photoelectron
wavenumber (Å⁻¹); ToF = neutron time of flight (µs); $\chi_r$ = RMCProfile's goodness metric as parsed from the last `.log` column
(dimensionless; described as `chi^2` elsewhere in the codebase — see 5d); $N$ = number of data rows in a file.

**Reproducing the examples.** Every filename-level example below is taken from the run bundled with
the repository at [web_app/frontend/public/demo/](../../web_app/frontend/public/demo/) — a GaTa₄Se₈
250 K run, 10 tracked files: `GTS_250K.rmc6f`, `GTS_250K.dat`, `GTS_250K-00.log`,
`GTS_250K-01.log`, `GTS_250K-02.log`, `GTS_250K_FQ1.csv`, `GTS_250K_FQ1partials.csv`,
`GTS_250K_FT_XFQ1.csv`, `GTS_250K_PDFpartials.csv`, `GTS_250K_XFQ1.csv`. Where an example needs a
file the demo does not contain (notably `scale_ft_rmc.fq`), that is stated explicitly: `data/` is
gitignored ([.gitignore](../../.gitignore) line 2) and no run folder under it ships with the repo.

---

### Step 1 — Enumerate the run folder

**Inputs:** one of three things — a folder path (Flask), a browser directory selection (static), or
the bundled demo run (either mode).

**Flask mode.** `list_files()` resolves the requested directory through `_resolve_inside_root()`
(rejects anything outside `RMC_TOOLKITS_DATA_ROOT`, default = repo root, plus any folder the user
picked with the native picker), lists immediate subdirectories whose name does not start with `.`,
then globs the directory for these patterns (`SUPPORTED_PATTERNS`, app.py):

```
*.csv  *.log  *.rmc6f  Frac*.txt  scale_ft.*  stog_input.dat  *.inp  *.sq  *.dat
```

The glob is **non-recursive** (one directory level). Hits are collected into a dict **keyed by the
resolved `Path`**, so a file matched by several patterns (e.g. `scale_ft.sq` matches both
`scale_ft.*` and `*.sq`) appears exactly once. Each hit becomes
`{name, path, type, plotKind, modified, size}` via `_file_payload()`, where `modified` is
`st_mtime` in **seconds since the epoch (float)** and `size` is bytes. A readable `.rmc6f` entry
also carries `modelSave` ([notation.md §3c](notation.md#3c-the-two-runtime-modes)). The returned list is sorted
by `(item['type'] != 'directory', item['name'].lower())` — **directories first, then
case-insensitive name**.

An empty listing gives “No supported RMCProfile files found in this folder.”
Before a folder opens, the Dashboard keeps “Open a run folder.”
A model without plots still gives “No plot files in this folder.”

`_file_payload()` swallows `OSError` from `stat()` and returns `modified = size = None`. Those
nulls become empty strings in the change signature (Step 9), so **a file whose `stat()` fails is
invisible to change detection** — it will never trigger a Live Data refresh.

**Static mode.** `makeRunFromEntries()` in `browserData.js` filters `{path, file}` pairs through
`isSupportedFile()`, which accepts a name if it ends with `.csv`, `.log`, `.rmc6f`, `.inp`, or
`/\.(gr|sq|fq)$/i`, **or** starts with `Frac`, **or** is one of
`{scale_ft.gr, scale_ft.sq, scale_ft_rmc.fq, stog_input.dat}`. `modified` here is
`File.lastModified`, **milliseconds** since the epoch.

**Demo run (both modes).** The header's **Demo** button calls `loadDemoRun()`, which `fetch`es a
hard-coded list of the 10 files above from `${BASE_URL}demo/`, wraps each blob as
`new File([blob], name, { lastModified: Date.now() })` under the path prefix `Demo/`, and feeds the
result through the *same* `makeRunFromEntries()` pipeline as a folder pick. Two consequences worth
knowing: the demo is always parsed by the **JavaScript** readers even when a Flask backend is
present, and because `lastModified` is the moment of loading, **the demo's file timestamps carry no
information about the run** and every demo load produces a different change signature (Step 9).

A file that cannot be loaded is left out, and the Demo opens as a picked folder without that file
does: a refused request, a lost connection, an empty answer, or a web page sent in its place with
status 200 (some network filters do that), recognised by its first character other than blank space,
`<`, which none of the ten files begins with. A line in the header names the missing files, why, and
what the app lacks without them, for example "The Demo opened without GTS_250K.dat (403): the run
settings are missing."; it stays while the Demo is open or until it is closed. Without
`GTS_250K.rmc6f` the Demo does not open and the header shows the error.

> **The two file lists differ.** Flask accepts every `*.dat` and every `*.sq` but **not** `*.gr` or
> `*.fq` (`scale_ft.*` matches only names with the literal prefix `scale_ft.`, so a file named
> `scale_ft_rmc.fq` is *not* listed by Flask — an example from a local, gitignored run folder, not
> from the bundled demo). The browser accepts every `.gr`/`.sq`/`.fq` but no generic `.dat`.
> A folder therefore yields slightly different file sets in the two runtimes.

Directory recursion also differs: the File System Access path walks subdirectories recursively
(`collectHandleEntries()`), the `<input webkitdirectory>` path receives whatever the browser
enumerates, and Flask never recurses.

**Code:** `app.py` → `list_files()`, `_file_payload()`; `browserData.js` → `isSupportedFile()`,
`makeRunFromEntries()`, `buildLocalRun()`, `buildLocalRunFromHandle()`, `collectHandleEntries()`,
`loadDemoRun()`.

---

### Step 2 — Classify each file: `detect_plot_kind()`

**Inputs:** the **basename only**. No file content, no header sniffing, no size check.

The Python `detect_plot_kind()` ([plots.py](../../rmc_toolkits/plots.py)) and the JavaScript
`detectPlotKind()` ([browserData.js](../../web_app/frontend/src/browserData.js)) first look for
an ending RMCProfile writes after a run's name, **in this order**, and return on the first match (`<n>`,
`<k>`: digits 0–9):

| Ending of the name | Kind | Meaning |
|---|---|---|
| `-EXAFS-<…>_Q_OUTPUT.csv` | `exafs_q` | EXAFS k-space output |
| `-EXAFS-<…>_R_OUTPUT.csv` | `exafs_r` | EXAFS R-space (Fourier-transformed) output |
| `_FT_XFQ<n>.csv` | `xpdf` | X-ray PDF obtained by Fourier-transforming F(Q) |
| `PDFpartials.csv` | `pdf_partials` | per-pair partial PDFs |
| `PDF<n>.csv`, `PDF.csv` | `npdf` | G(r) fit: neutron `_PDF<n>`, X-ray `_Xray_PDF<n>` |
| `PDF<n>_Dummy.csv`, `PDF_Dummy<n>.csv` | `npdf` | calculated-only G(r): neutron `_PDF<n>_Dummy`, X-ray `_Xray_PDF_Dummy<n>` |
| `_FQ<n>.csv` | `xray_sq` | reciprocal-space fit, titled by its function (`F(Q)`, `F(Q) #2`, …) |
| `_SQ<n>.csv` | `neutron_sq` | reciprocal-space fit, titled by its function (`S(Q)` unless the header says otherwise) |
| `_bragg.csv` | `bragg` | Bragg profile |
| `-<NN>.log`, two or more digits (inline, not `R_VALUE_LOG_RE`) | `r_value` | RMCProfile run log (χ history) |
| `_XFQ<n>.csv` | `null` | X-ray F(Q) as calculated |
| `_FQ`, `_XFQ`, `_SQ`, each with `<n>partials.csv` or `partials.csv` | `null` | partial F(Q) / S(Q), also `_Magnetic_SQ<n>partials` |
| `_FQ<n>_Dummy.csv`, `_XFQ<n>_Dummy.csv`, `_SQ<n>_Dummy.csv`, `_FT_XFQ_dummy<n>.csv` | `null` | calculated-only F(Q), S(Q) and X-ray transform |
| `_FT_SQ<n>_<k>.csv`, `_SQ_CONV<n>.csv`, `_Magnetic_SQ<n>_normalized.csv` | `null` | real-space intervals of a neutron S(Q), convolved S(Q), magnetic S(Q) |
| `_anglehist_<n>.csv`, `.singlecrystal_<n>.csv`, any other `_Q_OUTPUT.csv` / `_R_OUTPUT.csv` | `null` | angle histogram, single-crystal reflections, EXAFS outputs named without `-EXAFS-` |
| `_metadata.csv`, `_fit.csv`, `_source_reflections.csv`, `_nuclear_structure_factors.csv`, `_magnetic_structure_factors.csv` | `null` | tables written beside a Bragg profile |
| `_bragg_<bank>.csv`, any bank name without `PDF` | `bragg` | Bragg profile of one bank |

A name with none of these endings goes on to two looser rules, else it is `null` (not plotted):

| Test | Kind |
|---|---|
| ends `.csv` and has `PDF` anywhere | `pdf_partials` if it has `PDFpartials`, else `npdf` |
| **Python:** name ∈ `{scale_ft.gr, scale_ft.sq, scale_ft_rmc.fq}`<br>**JS:** `\.(gr\|sq\|fq)$` (case-insensitive) | `stog` |

**The ending decides, not the run's name.** A run called `box_PDF` has its `box_PDF_FQ1.csv` drawn as
F(Q), its `box_PDF_bragg.csv` as a Bragg profile and its `box_PDF_XFQ1.csv` not at all; until 2026-12
nearly any `.csv` with `PDF` in its name was drawn as a G(r) against r, and in a run called `box_bragg_b`
the unplotted outputs were drawn as Bragg profiles. The list is `_OUTPUT_ENDINGS` / `OUTPUT_ENDINGS`,
from the RMCProfile manual, the file names in the program and the outputs of real runs. A renamed copy
such as `box_PDF1_old.csv` has no known ending and is still drawn by the word in it.

A Bragg bank whose own name is one of the listed endings has two readings.
`box_bragg_XFQ1.csv` is read as the X-ray F(Q) of a run `box_bragg`, not as the bank `XFQ1` of `box`,
so it is not plotted; `box_bragg_fit.csv` likewise.

Both engines are tested on one table of run names × endings
([plot_kinds.json](../../web_app/frontend/src/__tests__/fixtures/plot_kinds.json)).

**Known consequences of pattern-only classification** (all reproducible against the bundled demo
folder, [web_app/frontend/public/demo/](../../web_app/frontend/public/demo/)):

* `GTS_250K_XFQ1.csv` matches the unplotted `_XFQ<n>.csv` ending. In the demo it duplicates
  `GTS_250K_FQ1.csv` at higher precision.
* `GTS_250K_FQ1partials.csv` matches the unplotted `_FQ<n>partials.csv` ending.
  Partial PDFs (`PDFpartials.csv`) have their own plot kind.
* `_FQ<n>` and `_SQ<n>` accept **any dataset number**, like `_FT_XFQ<n>` and the stem chooser;
  until 2026-09 they
  matched only the literal `_FQ1.csv` / `_SQ1.csv`, so a second reciprocal-space dataset was never
  classified, charted, given an Rwp or described to the assistant. The kind names `xray_sq` /
  `neutron_sq` are internal identifiers only: the **title and y label name the function the file
  holds** (Step 6) and claim no radiation type.
* A log needs **two or more** digits: `run-01.log` is an R-value log, `run-1.log` and
  `derivative.log` are not (`tests/test_plots.py::test_detect_plot_kind_for_supported_outputs`
  pins `GNSe.log → None`, `run-info.log → None`, `GNSe-123.log → r_value`).
* The Bragg rules require the character after `bragg` to be `_` or `.`; the same test pins
  `GNSe_braggish.csv → None`.

**Python/JS agreement:** every rule but `stog` is equivalent. `stog` **differs**: the
browser treats *any* `.gr`/`.sq`/`.fq` as `stog`, the Python only three fixed filenames. This is
deliberate (`browserData.js` comment: "runs often use descriptive data-file names") and pinned by
`web_app/frontend/src/__tests__/browserData.test.js` ("detects any .gr / .sq / .fq file as a STOG
plot").

**`stog` files never reach the Dashboard.** `Dashboard.jsx` filters with
`isDashboardPlotFile = (file) => file.plotKind && file.plotKind !== 'stog'`, applied *before* any
metadata or plot-data call, so STOG files are detected and counted in the run diagnostics but are
neither charted nor listed on this page.

---

### Step 3 — Pick the structure file and the run-control `.dat`

**Inputs:** the classified file list.

A run folder usually holds several `.rmc6f` files (e.g. the working configuration and an
`…AVERAGE.rmc6f`). The chosen one is the `.rmc6f` whose **stem matches an output file's stem**,
searched in this priority order. Here `<n>` means one or more digits 0–9.

| Priority | Name around `<stem>` | Output |
|---|---|---|
| 0 | `<stem>-<NN>.log` (at least two digits) | run log |
| 1 | `<stem>-EXAFS-<…>_Q_OUTPUT.csv` or `_R_OUTPUT.csv` | EXAFS |
| 1 | `<stem>_FT_XFQ<n>.csv` | xPDF |
| 1 | `<stem>_FQ<n>.csv` or `<stem>_SQ<n>.csv` | F(Q) or S(Q) |
| 1 | `<stem>_PDF<n>.csv`, also without the number, unless the stem ends in `_Xray` | neutron G(r) |
| 1 | `<stem>_PDFpartials.csv` | partial PDFs |
| 1 | `<stem>_bragg.csv` or `<stem>_bragg_<bank>.csv` classified as Bragg in Step 2 | Bragg |
| 2 | `Frac_coord_<stem>.txt` | fractional-coordinate export |
| 3 | `<stem>_Xray_PDF<n>.csv`, also without the number | X-ray G(r) of `<stem>` |
| 4 | Same file | neutron G(r) of `<stem>_Xray` |

`box_Xray_PDF1.csv` has two readings. A file such as `box_Xray_PDFpartials.csv` or
`Frac_coord_box_Xray.txt` names `box_Xray` unambiguously and takes precedence in the same
folder. With only `box_a.rmc6f`, `box_a_Xray.rmc6f` and `box_a_Xray_PDF1.csv`, the names
cannot tell which run wrote the PDF. The chooser prefers `box_a` by convention.

`box_bragg_b_PDF1.csv` names `box_bragg_b`. A repeated `_bragg` or `-EXAFS-` splits at the last one that fits.
Calculated-only PDFs and unplotted CSVs do not choose a model. Both runtimes use the
[run name tests](../../web_app/frontend/src/__tests__/fixtures/run_names.json).

**Only usable candidates take part.** A `.rmc6f` that is empty (0 bytes) or shows no Atoms marker
(`/^\s*atoms\b/i`) in its first 64 KiB — typically left by a killed run — is skipped
(`parsers.py` → `rmc6f_problem()`, `browserData.js` → `structureFileProblem()`, same rule). Before
2026-09 a stem match was taken unconditionally, so in `data/250K_try1/supercell` the empty
`new_x.rmc6f` (stem-matched by `Frac_coord_new_x.txt`) hid six valid configurations and the page
failed with an unhelpful metadata error. When no candidate is usable the error lists each file and
why (`No usable .rmc6f file: new_x.rmc6f (empty (0 bytes))`). In the browser this is the run's
`structureError`; a folder with no `.rmc6f` at all reads `No model structure detected`, and when a
usable file is found `structureError` is `null` — each page parses the file on demand and shows its
own loading cue (the Dashboard's is "Loading structure…").

An output names a usable `.rmc6f` only in its own folder. Among matches the shallowest folder
wins, then priority, lower-cased output name, stem and folder path, in code-point order.
With no match, take the shallowest usable `.rmc6f`, then the first by path. Reordering the
same files on a Live Data check leaves the choice unchanged. Python lists just one folder.
The backend (`_find_rmc6f()`) and `rmc-triplets` share `parsers.find_run_configuration()`.

The package function `read_structure(directory)` (a `Frac_coord_*.txt` reader, not used by the
page) applies the same principle to its **pair** of files: `Frac_coord_<stem>.txt` is paired with
`<stem>.rmc6f` (usable candidates only); a folder with exactly one Frac file and one usable `.rmc6f`
pairs them regardless of name; any other ambiguity raises; `frac_path=` / `rmc6f_path=` choose
explicitly; and the pair is cross-checked (every Frac cell index inside the `.rmc6f` supercell, every
Frac reference number a site of it). It used to take the alphabetically first file of each kind
independently, which in `data/250K_try1/supercell` folded a 5×10×10 configuration with a 10×10×10
supercell and dropped every atom on sites 53–104.

**Code:** `parsers.py` → `run_stem_from_output_name()`, `find_run_configuration()`,
`rmc6f_problem()`, `read_structure()`; `app.py` → `_find_rmc6f()`, `_require_usable_rmc6f()`; `browserData.js` → `runStemFromOutputName()`,
`structureFileProblem()`, `chooseStructureFile()`.

**Run-control file (static mode only).** `chooseSettingsEntry()` computes
`wanted = structureFile.path.replace(/\.rmc6f$/, '.dat')` and returns the raw entry whose `path`
equals it exactly. **The exact path/stem match is what distinguishes the run-control file** from the
auxiliary `.dat` files a run folder carries (`chi2.dat`, `optimization.dat`, `adv_opt.dat`, …). The
lookup runs over the **raw** entries rather than the filtered list only because `isSupportedFile()`
would already have discarded it — generic `.dat` is not a supported browser file type
(`SUPPORTED_NAMES` admits only `stog_input.dat`).

`pairFitTypes()` then reads the **first 131072 bytes (128 KiB)** of up to **6** candidate `.dat`
files (`runControlCandidates()` — the stem-matched entry first, then any other `.dat`) and runs
`parseRunSettings()` on that head. Its control flow has three properties that are easy to miss:

* It **returns after the first candidate that yields a non-empty fit-type map.** A wrong-but-parseable
  `.dat` earlier in the list therefore wins outright, and the correct one is never read.
* Every read/parse failure is swallowed by a bare `catch {}`. A truncated, binary or unreadable
  `.dat` produces no warning; labels silently fall back to the extension.
* The map from `fitTypeByFilename()` is keyed by `basename(dataset.file).toLowerCase()`. A
  `FILENAME` declared with a directory path still matches on basename alone, and two datasets whose
  files share a basename collide (last one wins). `FIT_TYPE` wins over `DATA_TYPE`; at most **8**
  `*_DATA` blocks are kept.
* `pairFitTypes` then iterates the **whole supported-file list**, not just plot files, so any
  supported file whose lowercase basename appears in the map gets a `fitType` property — including
  a `.rmc6f` or `Frac*.txt` if a dataset block happened to name it.

**What `fitType` actually does on this page: nothing.** It is consumed only inside the
`kind === 'stog'` branches of `plotMetadataFromFile()` and `plotDataFromText()`, and
`isDashboardPlotFile` drops every `stog` file before either function is called. The `D(r)`-instead-of-
`G(r)` label override is therefore **unreachable from the Run Dashboard**; it lives in
`browserData.js` and is exercised only by `browserData.test.js`. **No conversion is applied to the
numbers** in any case — the same column is plotted either way.

The run-control `.dat`'s one live effect on this page is on the **AI Copilot's run context**:
`localRun.settingsFile` is re-read and passed to `parseRunSettings()` in a separate effect that is
gated on `wantAssistantData`, i.e. it stays idle until the user opens the AI Copilot chatbox.

---

### Step 4 — Parse the file into series

**Inputs:** file text. **Outputs:** `{labels, data}` where `data` is column-major (transposed).

#### 4a. Standard RMC CSV — `read_rmc_csv()` / `readRmcCsv()`

Used for `xpdf`, `npdf`, `pdf_partials`, `xray_sq`, `neutron_sq`, `bragg`.

* Lines are split on `\r\n|\r|\n`; **blank lines are ignored**, and the first non-blank line is the
  header; labels = comma-split, whitespace-stripped, **empties preserved**.
* Every subsequent line is comma-split, stripped, and **empty fields are dropped** (this is what
  lets RMCProfile's trailing-comma data rows, e.g. `GTS_250K_PDFpartials.csv`, parse against a
  header that has no trailing comma).
* A row whose surviving field count ≠ the label count raises
  `"<path> line <n> has <k> values; expected <m>"`, with `<n>` the **true file line** in both runtimes.
* Every cell goes through `parse_fortran_number()` / `parseFortranNumber()`: a number (`E` or Fortran
  `D` exponent) is kept, an explicit non-finite token (`NaN`, `Inf`, `Infinity`, `****`) becomes `NaN`
  — a masked region — and anything else raises `"<path> line <n>: '<cell>' is not a number"`.
* Result is `np.asarray(rows, float).T` — column 0 is x, columns 1… are the y series.

**Both runtimes apply these rules identically** (`read_rmc_csv()` ⟷ `readRmcCsv()`). Until 2026-09
they did not: the browser pre-filtered blank lines while Python took the raw first line as the header
(a leading blank line gave a one-label header in Flask), the browser numbered error lines among
non-blank lines, and a stray non-numeric cell failed the whole file in Python but became a silent
`NaN` in the browser. Pinned by `tests/test_parsers.py::test_read_rmc_csv_cell_rules_match_the_browser`
and the matching block in `plotParity.test.js`.

**For this reader only,** both runtimes accept the literal token `NaN` as a number and neither masks
it before computing metrics (see 5a). That is not true of the other three readers: see 4b, 4c
and 4d.

**Transport: non-finite values reach the browser as JSON `null`.** Flask serializes every response
through the app-wide `StrictJSONProvider` in [app.py](../../web_app/backend/app.py): any non-finite
float (NaN, ±Inf) anywhere in the payload — series arrays, metrics, nested objects, NumPy scalars and
arrays — is written as `null`, and `json.dumps(..., allow_nan=False)` guards the path, so no response
can contain the bare tokens `NaN`/`Infinity` that `JSON.parse` rejects. Before 2026-09 a masked CSV
region or a NaN χ² made `/api/plot/data` invalid JSON; axios then returned the raw text as
`response.data` and the chart render threw. A masked region now plots in Flask exactly as in static
mode: `null` and `NaN` are both non-finite, so the renderer drops the point (Plot rendering, Step 7)
and the hover never snaps to it (Step 9). `InteractivePlot` also refuses a payload that is not an
object with a `series` array (`plotDomain.js` → `plotPayloadError()`), showing a message instead of
rendering. Pinned by `tests/test_parsers_json_transport.py` (strict `json.loads` with
`parse_constant` raising) and `plotPayload.test.js` / `interactivePlotNull.test.jsx`.

#### 4b. EXAFS CSV — `read_exafs_csv()` / `readExafsCsv()`

RMCProfile's `_Q_OUTPUT` files carry a descriptive title row *above* the column header; `_R_OUTPUT`
files do not. Both readers therefore scan for the **first fully numeric comma-separated row**, take
the line immediately above it as the header, and skip every later non-numeric line. A file whose
first line is already numeric (`data_start == 0`) is rejected — there would be no header. Pinned by
`tests/test_parsers.py::test_read_exafs_csv_skips_q_output_title_row` and
`…accepts_r_output_header`.

**"Fully numeric" is one rule in both runtimes.** `_numeric_csv_values()` / `numericCsvValues()` accept
a row only when every cell passes `parse_fortran_number()` / `parseFortranNumber()` — a number, or an
explicit non-finite token kept as `NaN` — so a NaN-masked row is a data row in both, the same line
becomes the header, and both keep the same rows. (Python used `float()` and JavaScript demanded finite
values until 2026-09, so a masked row was data to one and a header candidate to the other.)

Typical columns: Q-space `k, calculated, experiment`; R-space
`r, Re_Calc, Im_Calc, Mod_Calc, Re_Ex, Im_Ex, Mod_Ex`. Every column after the first is drawn as its
own series.

#### 4c. STOG data file — `read_stog()` / `readStog()`

Both skip **exactly the first two lines** (the classic STOG layout is `count`, then a title line),
whitespace-split the rest, transpose, and plot only columns 0 and 1 — one rule in both runtimes
(`parsers.py` → `read_stog()`, `browserData.js` → `readStog()`):

* a row is kept when it has **at least two tokens** and **every token is a finite number**, read with
  `parse_fortran_number()` / `parseFortranNumber()` (`E` or Fortran `D` exponents) — so a text row, a
  stray scalar line and a row holding `NaN`/`Inf`/`****` are dropped;
* only rows with the **modal column count** survive (the first-seen count wins a tie), so a torn final
  row with fewer columns cannot make the array ragged;
* undecodable bytes are replaced (Python reads `utf-8-sig` with `errors="replace"`, as
  `read_stog_xy()` does; the browser's `File.text()` already replaces), so a latin-1 `Å` in the title
  line is harmless;
* no row at all → "`<file>` does not contain STOG numeric rows".

Until the 0.6.0 gate the two differed: Python `float()`-parsed every token, so a latin-1 title, a `D`
exponent or a torn last row failed the whole file (HTTP 500), and it kept `NaN` rows; the browser
dropped non-finite rows but let a torn row through. Pinned by `tests/test_parsers.py::ReadStogTests`
and its twin in `__tests__/browserData.test.js` (the same `STOG_EDGE_BODY` text); on the Fortran
outputs in `data/stog_tests` the arrays are unchanged.

#### 4d. R-value log — `read_chi_log()` / `readChi()`

Per `.log` file, identically in both runtimes (`parsers.py` → `read_chi_log()`, `read_chi()` a thin
wrapper; `browserData.js` → `readChi()`):

1. **Lines** are split on `\r\n|\r|\n`. The last element of that split is either `''` (the file ends
   with a line break) or a line RMCProfile is **still writing** — it is dropped either way (and counted
   in `skipped_rows` when it held data). Live Data re-reads a log while it grows, and until 2026-09 a
   poll landing mid-line turned the partial row into the "final" χ²: cutting the demo 5 K log at each
   of the 121 byte offsets of its final line gave a wrong last value at 89 of them (a move counter
   `131863`, a lone `0.` → χ² = 0, or a truncated mantissa `0.117` for `0.117E-03`), in both runtimes.
2. **Line 1 names the columns** — in the demo run
   `Time, moves_acc, moves_gen, F(Q)_1, Curvature ×6, X_ray_(R)1` (11 names) — and **fixes the token
   count a data row must have**. A row with any other count (a partial line that did get its line
   break, a stray message) is skipped and counted. A log whose line 1 names fewer than two columns (no
   column-name header, e.g. a synthetic test log) takes the count from its first data row.
3. **Line 2** (`h/m/s/.th  WEIGHT PARAMETERS  0.100E+01 …`) is skipped. Those per-dataset weights are
   **discarded here and never applied anywhere in the app** (see 5a).
4. From every accepted row: $\chi_Q \leftarrow$ `parts[-2]`, $\chi_r \leftarrow$ `parts[-1]`, parsed with
   `parse_fortran_number()` / `parseFortranNumber()` (`E` or Fortran `D` exponents). **A row is never
   dropped for its value:** `NaN`, `Inf`, a Fortran `****` overflow or any non-number becomes `NaN`, so
   a run that blew up keeps its rows (the browser used to drop them — the watchdog then judged only the
   last finite points and could report `improving` for a NaN tail — while Python kept them: the two
   runtimes now agree). The name of the last column (`X_ray_(R)1` here) is returned as `column`.
   Across the logs of one run, each log that contributes a row adds its last-column name
   (`ChiLog.columns`, in order, no repeats): a restart whose fit term changed is titled
   `χ² history: X_ray_(R)1 / X_ray_(R)1_new`, and `chiColumn` is set only when every
   contributing log agrees — the rule `combineRValueFiles()` applies in the browser. A header-only
   log (a restart RMCProfile has just begun) contributes nothing and is skipped silently in both
   runtimes (the browser used to report it as a parse error on the panel).

So $\chi_r$ is **the last log column by position** — in the demo run the χ² of the X-ray real-space fit
term `X_ray_(R)1`, not a total (`F(Q)_1`, the reciprocal-space term of the same data, is the fourth
column); `parts[-2]` is a (here identically zero) curvature-constraint column, parsed into `chi_q`
(Python only) and never displayed. **For a run with a different dataset/constraint ordering, a
different term is plotted**, which is why the series is labelled by its header name (Step 6).

Pinned by `tests/test_parsers.py::ReadChiLogTests` and `__tests__/chiLog.test.js` (the demo log cut at
every byte of its final line; token-count, NaN/`****` and no-header cases).

**Every χ² term and their total (2026-10-24), for the AI Copilot and the watchdog — not the chart.**
From the same accepted rows, both runtimes also read every χ² **term**: the columns after the clock time
and the two move counters (`CHI_TERMS_START = 3`; line 2's `WEIGHT PARAMETERS` gives one weight to each),
in the demo run `F(Q)_1`, six `Curvature` constraints and `X_ray_(R)1`. A log whose line 1 names fewer
than four columns has no terms. The **total** is each row's sum of its terms as printed (`NaN` where a
term is non-finite); the app applies no weight of its own (line 2's weights are the run's starting ones:
with `WEIGHT_OPTIMIZATION` RMCProfile changes them during the run, and the log does not record the new
ones). Across the logs of one run the total and the rows per log (`segments`) always concatenate; the
per-term histories only when every log names the same terms in the same order (else `names` and `series`
are null, as `chiColumn` is). The payload is `plotData.chiTerms` = `{names, series, total, segments}` in
the chart's ln transform (`browserData.js` → `readChi()`, `chiTermsPlotData()`, `combineChiTerms()`;
`parsers.py` → `read_chi_log()` (`ChiLog.term_names`, `terms`, `total`, `segments`), `plots.py` →
`chi_terms_payload()`, sent by `/api/plot/data`; `plotDataCache.js` turns its nulls back into NaN). The
chart still draws the last column only. Pinned by `ReadChiLogTests::test_every_chi_term_and_their_total`,
`::test_restarts_concatenate_the_terms_only_when_every_log_names_the_same`,
`tests/test_parsers_demo_run.py::test_log_data_carries_every_chi_term_and_their_total`, `chiLog.test.js`
and `flaskCopilotRun.test.jsx` (the server's and the browser's terms agree).

**Multiple logs of ONE run are concatenated — the same rule in both modes.** Python
`related_r_value_logs()` re-scans the log's parent directory for every file matching
`^(.+)-(\d{2,})\.log$` (`R_VALUE_LOG_RE`) with the **same stem**, and `sort_r_value_logs()` orders
them by (lowercase stem, integer sequence, lowercase name) — so `run-01.log, run-02.log, run-10.log`,
*numerically*, not lexicographically
(`tests/test_parsers.py::test_related_r_value_logs_use_numeric_suffix_order`). This runs **server-side
inside `/api/plot/data`**, on every request.

The browser's `combineRValueFiles()` (`browserData.js`, used by `Dashboard.jsx`) first **groups the
visible logs by folder and exact stem** (`rValueGroupKey()`, the same `^(.+)-(\d{2,})\.log$` stem as
Python) and picks **one group** (`chooseRValueGroup()`): the one whose folder and stem match the
structure file the Model information card describes (`localRun.structureFile.path` in static mode,
`structure.source` in Flask mode), else the first group in `comparePlotFiles()` order — which is the
log Flask is handed, so both modes chart the same run. Only that group's already-parsed y arrays are
concatenated; the other runs are counted by a "+N runs" chip beside the panel title (their stems
in its tooltip) and are never spliced in. Until 2026-09 the browser flat-mapped **every** visible log, so a folder
holding two runs (a restart under a new stem, or a parent folder walked recursively) produced one
"convergence" curve spliced from both — 2550 points with a jump from ln χ² = −9.05 to +0.10 at the
join and `final_chi_r` from whichever stem sorted last — while Flask showed the single run.
It then **short-circuits and returns the chosen group's first file unchanged** when any of these
hold:

1. the group has only one log;
2. no file carries `sourceFile`, `plotData` or `parseError` — which is exactly the **Flask** case,
   where files come from `/api/files` and carry none of those (the server concatenates);
3. any browser-backed log of the group is still being parsed (`sourceFile && !plotData && !parseError`).

The run the Dashboard publishes for the AI Copilot in Flask mode is the one exception to condition 2.
There only the charted log carries `plotData`, the server's whole history fetched once for the
Copilot, and the concatenation over that one log returns the history as it is. It never splices in
a copy per log.

So the concatenation shown here happens **client-side only in static mode**. Condition 3 means that
during a Live Data re-parse the strip transiently shows only the first log's curve. And the
"hiding a log removes its segment from the combined curve" behaviour (Step 8) is **static-mode
only**: in Flask mode `related_r_value_logs()` always reads every same-stem log on disk regardless
of what the user hid.

The χ² card lists the joined logs in sequence. For a picked folder it uses the parsed
`sourceNames`. For a server folder it uses the same group as the chart's file signature,
including hidden logs. This needs no extra request.

---

### Step 5 — Compute the numbers

Three metric keys exist across the whole page: `rwp`, `pdf_index`, `final_chi_r`.

#### 5a. The R-factor reported as "Rwp"

**Inputs:** the parsed CSV columns. **Applies to:** `xpdf`, `npdf`, `xray_sq`, `neutron_sq`,
`bragg` — and only when the file has **≥ 3 columns**. Never for `pdf_partials`, `exafs_*`, `stog`,
or `r_value`.

`rwp()` in [parsers.py](../../rmc_toolkits/parsers.py) (and the near-identical `rwp()` in
`browserData.js`):

```python
paired = isfinite(observed) & isfinite(fitted)   # NaN on either side drops the point
if not paired.any(): return None                 # nothing to compare
denom = sum(observed[paired]**2)
if denom == 0: return None                       # no scale to normalize against
residual = fitted[paired] - observed[paired]
return sqrt(sum(residual**2) / denom)
```

Called through `fit_rwp(labels, data)` (`fitRwp(csv)` in the JS), which first resolves the
**column roles** with `rwp_columns()` / `rwpColumns()` and then calls
`rwp(x, observed=<experimental column>, fitted=<calculated column>)` — the x column is passed and
**ignored** (`void x` in the JS). So the reported number is

$$R \;=\; \sqrt{\dfrac{\sum_{i=1}^{N}\bigl(y^{\mathrm{calc}}_i - y^{\mathrm{expt}}_i\bigr)^2}{\sum_{i=1}^{N}\bigl(y^{\mathrm{expt}}_i\bigr)^2}}$$

the conventional normalization by the **measurement**. The roles:

* **Default — RMCProfile's positional order.** RMCProfile writes its fit CSVs as
  `(x, calculated, experimental)` — verified in the demo run: `Q, F(Q)_RMC, F(Q)_Expt` and
  `r(A), X_ray-calc, X_ray_exp_renorm`. So column 2 is $y^\mathrm{calc}$ and column 3 is
  $y^\mathrm{expt}$.
* **A header that names both roles wins.** If one data-column label matches `/exp|obs/i` and another
  matches `/calc|rmc|fit/i` (and not the experimental pattern), the first of each is used, whatever
  their positions — a file written `(x, experimental, calculated)` is still normalized by its data.
  The two patterns are identical in `parsers.py` (`_EXPERIMENTAL_LABEL` / `_CALCULATED_LABEL`) and
  `browserData.js` (`EXPERIMENTAL_LABEL` / `CALCULATED_LABEL`).

Until 2026-09 both runtimes called `rwp(data[0], data[1], data[2])`, i.e. normalized by the
**calculated** column (`‖calc − expt‖ / ‖calc‖`): 0.1–0.3 % off for the converged demo fits, but
43 % high (0.4286 instead of 0.3000) for a calculated curve at 0.7 × the data, as early in a run or
with a wrong scale. `tests/test_plots.py::RwpColumnRoleTests` and `rwpColumns.test.js` pin the
corrected roles for `_FQ1`, `_FT_XFQ1`, `_PDF1`, `_SQ1` and `_bragg` headers.

Four things must be stated plainly:

1. **It is not weighted.** There is no $w_i = 1/\sigma_i^2$ anywhere. Despite the "Rwp" chip label
   and the parameter names, this is the unweighted R-factor $R = \|\Delta\|_2 / \|y\|_2$. The run's
   own per-dataset weights *are* physically present, on line 2 of the `.log`
   (`WEIGHT PARAMETERS 0.100E+01 …`), and are skipped by `read_chi()`/`readChi()` and used nowhere.
2. **The denominator is the experiment** (see the roles above), as in the conventional
   definition — but with unit weights it is still **not** the standard crystallographic
   $R_\mathrm{wp}$.
3. **Only two columns ever enter it.** For a file with four or more numeric columns (multi-bank
   outputs, partial-inclusive exports) every other column is **drawn but contributes nothing to the
   number**. Which two are compared follows the header roles when the header names them, and the
   positional `(x, calculated, experimental)` order otherwise.
4. **It is strictly per-dataset.** One value per file, over **every row in the file** — no Q or r
   window, no exclusion region, no point weighting by Δx (so a non-uniform grid is summed as a
   plain point sum). There is no combined/global R anywhere in the app, and the app never
   reproduces RMCProfile's own weighted total χ².

`tests/test_parsers.py::test_rwp_uses_observed_series_as_denominator` pins the formula:
`rwp([0,1,2], [2,4,4], [1,5,6]) == sqrt(6/36)`.

**Python vs JavaScript:** the formula and inputs are the same, and on clean numeric data the two
agree to floating-point round-off (relative ~1e-15, since NumPy sums pairwise and the JS `reduce`
sums sequentially) rather than bit-for-bit. **On degenerate input they now agree as well:**

| Input | Python `rwp()` | JavaScript `rwp()` |
|---|---|---|
| `denom == 0` (flat-zero experimental column) | `None` | `null` |
| `NaN` throughout the calculated column | `None` | `null` |
| `NaN` throughout the experimental column | `None` | `null` |
| `NaN` in *some* rows of either column | value over the finite rows | value over the finite rows |

This matters because it is reachable in static mode: `readRmcCsv` turns unparseable cells into
`NaN` instead of raising (4a). Until 2026-07-25 the guards were `if denom == 0` (parsers.py) versus
`if (!denom) return 0` (browserData.js), and `!NaN === true` — so a file whose calculated column
was entirely non-numeric rendered a chart with a confident-looking **"Rwp 0.000"** chip, while
Python returned `NaN` for the same file and `json.dumps` emitted it as the bare token `NaN`, which
is not valid JSON, leaving Flask-mode callers with no usable metrics object at all. Both now return
the unavailable sentinel, which serializes as JSON `null` and reaches both runtimes intact. The
degenerate cases are pinned by `tests/test_parsers.py::test_rwp_is_none_when_*` /
`::test_rwp_uses_only_points_finite_in_both_series` and the matching `describe('Rwp metric')` block
in `browserData.test.js`.

Displayed as a chip, `Number(metrics.rwp).toPrecision(4)` — **4 significant digits** — or `—` when
the metric is the null sentinel (`Dashboard.jsx` → `renderRwpChip()`, shared by the plot card and
the R-value panel). The chip is neutral at every value.

#### 5b. `pdf_index`

For `npdf` only: `pdf_index()` extracts the integer from `PDF(\d+)\.csv$`, or **0** when the name
has no number. It is metadata (which of several neutron PDF banks this is), not a fit quality
number, and it is not currently surfaced in the dashboard UI.

#### 5c. `final_chi_r`

For `r_value`: the **last** element of the raw `chi_r` array — **not** log-transformed —
after concatenating the logs of the one run (4d); `NaN` (JSON `null`) when that last row's χ² is
non-finite. `tests/test_plots.py::test_log_plot_combines_related_logs_in_numeric_order`
pins that three logs `run-01/02/10` yield the value from `run-10.log`. In static mode
`combineRValueFiles()` takes `final_chi_r` from the **last parsed** log file of the chosen run, matching the Python;
in Flask mode `combineRValueFiles()` short-circuits (4d) and the value is whatever the server
computed from its own concatenation.

#### 5d. The logarithm — where and why

The R-value series is plotted as the **natural logarithm** of the parsed column:

$$y_i \;=\; \ln\!\bigl(\max(v_i,\, 10^{-12})\bigr)$$

where $v_i$ is the raw value from the last whitespace column of log row $i$.

* `browserData.js` → `plotDataFromText()` (kind `r_value`): `Math.log(Math.max(value, 1e-12))`,
  `NaN` for a non-finite value.
* `app.py` → `plot_data()` and `plots.py` → `_chi_plot()` (JSON and PNG): `chi_history_ln()`, the same
  clamp with the same `NaN` gaps (JSON `null`).

The reason for the log is dynamic range: the metric falls by orders of magnitude over a run, and
additive shifts in ln-space are *relative* changes in the metric, which is exactly what the
convergence watchdog thresholds on.

> **What is actually being plotted.** The series is the **last column** of the run's `.log`, named by
> its header: in the bundled demo run `X_ray_(R)1`, the χ² of the X-ray **real-space** fit term
> (`(R)` = real space; RMCProfile's `.chi2` file lists the same term as `X-real_1` beside the
> reciprocal-space `Expt_1` and the total `chi2`). It is **one term of the fit, not a total** and not an
> R-factor: the reciprocal-space `F(Q)_1` column of the same data is ~26× larger at the end of the 5 K
> run and can stall while the real-space term still improves. So every producer names it by that
> header — panel title `χ² history: X_ray_(R)1`, series label `X_ray_(R)1`, y label `ln(χ²)`
> (`plots.py` → `chi_history_labels()`, `CHI_HISTORY_Y_LABEL`; `browserData.js` → `chiHistoryLabels()`,
> `CHI_HISTORY_Y_LABEL`; a log with no column header reads `χ² history: last log column`), and the AI
> context says `ln of the chi^2 in the last .log column 'X_ray_(R)1' … one fit term of the run, not a
> total` with `column: 'X_ray_(R)1'`. `final_chi_r` keeps its historical key name. The transform is a
> **natural** log with a $10^{-12}$ floor.

The x-axis is the **row index** (`0, 1, 2, …`) labelled `"Time steps"`. The `.log`'s actual first
column is a wall-clock stamp (`hhmmss.sss`) and is discarded, so one "time step" is one log row,
i.e. one RMCProfile print/save period — for the demo run, `SAVE_PERIOD :: 10.00 MINUTES`, not a
Monte-Carlo step.

**Downstream use (dashboard badge) — opt-in, and usually invisible.** `WatchdogBadge` classifies the
run's ln χ² series via `src/llm/watchdog/heuristics.js`, but `useWatchdog()` returns
`{status: 'off', …}` unless **both** `settings.watchdogEnabled` is true (an AI-assistant setting)
**and** the combined series has ≥ 2 points, and `WatchdogBadge` renders `null` on `status === 'off'`.
By default nothing is drawn. For a server folder, `ServerWatchdog` asks for the charted log
only while enabled. The badge, chart and Copilot share the read at `rValueVersion`.
After a failure, all three take the next good answer for that path and version, whoever
asked. A failed log drives retries (`plotAttempt`) only while a reader follows it.
A 400 waits for the logs to change.

With several visible runs and a model file, the badge waits for the model to select the run.
If the first read fails, it uses the charted run. If a later re-read fails, the badge
waits only while the model file is needed to choose between runs. With one visible run,
the badge and note stay in place.
While enabled, it keeps the verdict during a log save of the same run. After a save
while disabled, it waits for the current history. Switching folders or runs clears the
previous verdict and note, even if the next read fails. The badge judges each new
history, including changes to inner rows ([ai-assistant.md](ai-assistant.md), Step 15).

When it does run, it judges **every χ² term of the run's logs and their total** (`plotData.chiTerms`,
Step 4d; the user's rule of 2026-10-24, the one the AI Copilot reads): a run is `converged` only when
no term and not the total is still falling beyond its noise over the last tenth of the run. For each
series, the last max(⌈0.1·N⌉, min(N, 10)) rows, never back past the last restart, are fitted by least
squares against the row index; the series falls (rises) when the fitted change across the window
exceeds 3 × the scatter of its points about the fit. The run is `diverging` on a non-finite latest value
or a rising total, `improving` when any series falls, `diverging` when a term rises and none falls,
`stalled` when everything is flat and nothing ever dropped by 0.1 in ln χ², else `converged`; terms that
are 0 in every row are left out (constraints not in use). A log that names no columns is judged on its
last column alone. The definition, the choice of 3 and its false-alarm rates are in
[ai-assistant.md](ai-assistant.md), Step 14 (`classifyRun`, `judgeConvergence`, `seriesTrend` in
`src/llm/watchdog/heuristics.js`). The badge reads the status alone when it judged every term (its
tooltip says so), and `X_ray_(R)1: Improving` when it judged the named column only.

Until 2026-10-24 the badge judged the charted column alone, by a fixed threshold: over the last
max(min(n, 5), ⌈0.2n⌉) points, the least-squares slope times the window length, `diverging` above 0.02,
`improving` below −0.02, else `stalled` when the total drop $y_0 - y_{n-1} < 0.1$, else `converged`.

These are pure heuristics; the LLM only narrates them, and the narration
gate (`useWatchdog.js`) is stricter than the heuristic itself. A call is made only when a provider
`baseUrl` **and** `model` are configured, no call is already in flight, and either

* this is the first call for the run, address and model, **or**
* the classified `status` **changed** since the last LLM call, **or**
* **both** at least `watchdogIntervalMin` minutes (default `5`) have elapsed since the last call
  **and** `significantChange()` fires — ≥ 200 new steps, or a last-value move of at least
  `ln(1.02)`.

A note belongs to its verdict. A save with the same verdict keeps a pending reply.
If the verdict changes, the old note goes. When the request settles, the badge
checks the current verdict again. Even a failed request counts towards the interval.

---

### Step 6 — Assemble titles, axis labels, and series for drawing

**Inputs:** kind + parsed columns. **Outputs:** the object the SVG renderer consumes:
`{kind, title, metrics, xLabel, yLabel, series[]}`.

**A Python-only precondition applies first.** `_series_plot()` raises
`ValueError("<path> needs at least two numeric columns")` whenever the parsed file has fewer than
2 columns. Because `/api/plot/metadata` *and* `/api/plot/data` both call `make_plot()` before doing
anything else, a single-column file makes **both endpoints return HTTP 500 in Flask mode** — no
title, no metrics, no chart. The JavaScript has no such guard: `plotDataFromText()` returns
`series: []` and the card renders an **empty chart**. Note that this check lives inside the
matplotlib builder, so it applies even though the dashboard never uses the PNG.

| Kind | Title | x label | y label | Rwp? |
|---|---|---|---|---|
| `exafs_q` | `EXAFS Q-space` | `k (Å⁻¹)` | `χ(k) k²` | no |
| `exafs_r` | `EXAFS R-space` | `r (Å)` | `FT[χ(k) k²]` | no |
| `xpdf` | `xPDF` | `r (Å)` | header function, else `G(r)` | yes |
| `npdf` | last `_`-segment of the stem (e.g. `PDF1`) | `r (Å)` | header function, else `G(r)` | yes |
| `pdf_partials` | `Partial g(r)` | `r (Å)` | `g(r)` | no |
| `xray_sq` | header function (`F(Q)`), `#n` for dataset n > 1 | `Q (Å⁻¹)` | header function, else `F(Q)` | yes |
| `neutron_sq` | header function, `#n` for dataset n > 1 | `Q (Å⁻¹)` | header function, else `S(Q)` | yes |
| `bragg` | `BRAGG` | `ToF (µs)` **or** `Q (Å⁻¹)` | `Intensity` | yes |
| `r_value` | `χ² history: <last log column>` (e.g. `χ² history: X_ray_(R)1`) | `Time steps` | `ln(χ²)` (see 5d) | no |
| `stog` † | see below | `r (Å)` if `.gr`, else `Q (Å⁻¹)` | see below | no |

† **The `stog` row is unreachable from the Run Dashboard** (`isDashboardPlotFile` drops it, Step 2)
and the three implementations do not agree on it, so it is recorded here only for completeness:

* browser **metadata** (`plotMetadataFromFile`): `title = fitType` if known, else the name default
  below;
* browser **plot data** (`plotDataFromText`): `title = file.name`; the fit-function label lands in
  `yLabel` only;
* **Flask**: no `fitType` concept at all — `/api/plot/data` returns the extension default
  `stog_function_label()` (`scale.gr` and `*_ft.gr` → `g(r)`, since they hold the classic stog
  g(r) → 1 at large r; any other `.gr`, including Keen's `*_rmc.gr`, → `G(r)`; `.fq` → `F(Q)`;
  else `S(Q)`; the browser's `stogFunctionLabel()` is the same rule), and the title comes from
  `make_plot()` → `_stog_plot()`,
  which sets `title = path.name`.

**Where the function names come from.** `plots.py` → `series_titles(kind, name, labels)` is the one
source for Flask (`/api/plot/data`), the matplotlib figures (`make_plot`) and — mirrored as
`browserData.js` → `seriesTitles()` — the browser. `fit_function_label()` / `fitFunctionLabel()` reads
the function from the file's own data-column headers (`/([A-Za-z])\(([QqRr])\)/` →
`F(Q)_RMC` gives `F(Q)`); without one, a reciprocal-space file falls back to its name (`FQ` → `F(Q)`,
`SQ` → `S(Q)`). This is not cosmetic: RMCProfile writes **F(Q)** into `*_FQ1.csv`
(`Q, F(Q)_RMC, F(Q)_Expt`; the demo data tend to ≈ −1 at low Q and 0 at high Q, where an S(Q) would
tend to 1), and **partial g_ij(r)** into `*_PDFpartials.csv` (exactly 0 below the closest approach,
≈ 1 at large r, where a G(r) would oscillate about 0). Both used to be labelled `S(Q) (x-ray)` /
`G(r)` — on every exported figure and in the assistant's dataset titles, contradicting the assistant's
own `pairCorrelations.js`, which treats the partials as g(r). Pinned against the demo files (with the
F(Q) → 0 and g(r) → 1 asymptotes checked from the data) by `tests/test_plots.py::FunctionLabelTests`,
`tests/test_parsers_plot_payload.py` and `plotLabels.test.js`.

**Bragg axis selection** — `bragg_is_tof(header)` (plots.py) / `braggAxis(header)`
(browserData.js) is a case-insensitive regex on the **first column's header text**:

```
/tof|flight|time/  →  ToF (µs)      anything else  →  Q (Å⁻¹)
```

The raw x values are used **as written** — no ToF↔Q conversion, no unit rescaling. RMCProfile's
time-of-flight Bragg CSVs label the column `Flight time (us)`; the app takes microseconds as given.
`tests/test_plots.py::BraggAxisTests` pins `"Flight time (us)"`, `"TOF,ms"`, `"Time"` → ToF, and
`"Q or theta"`, `"2-theta, deg"`, `""`, `None` → not-ToF. Note the last two: a `"TOF,ms"` header is
still labelled **µs**, and a 2θ-in-degrees Bragg dataset is labelled **Q (Å⁻¹)**. Both are
mislabels the code makes knowingly.

**`_clean_axis_label()` / `cleanAxisLabel()` never run on this page.** Both sit in the final `else`
of a branch chain that has already handled every kind `detect_plot_kind()` can return, so the branch
is dead for the dashboard. For the record, the substitution table is
`Q` → `Q (Å^{-1})`, `r`/`R` → `r (Å)`, `(A^-1)`/`(A^{-1})` → `(Å^{-1})`, `(A)` → `(Å)` — a cleanup
step the axis labels **do not** get.

**Series construction.** Every column after the first becomes one series with the file's own header
text as its label; an empty label becomes `Series <n>` where **n is the 1-based index among the
non-first labels** (so column 2 of the file is `Series 1`). A label that is declared but has no
matching column is skipped (`if idx < len(series.data)` / `.filter((series) => series.y)`).

**Series identity is the label string.** The legend uses `key={series.label}` and the hidden-series
set stores labels, so two columns sharing a header — common in partials exports — collapse into one
legend button and are hidden/shown together. The renderer also honours per-series `role: 'guide'`,
`defaultHidden` and a chart-level `initialYDomain`; **none of these are ever produced by the
dashboard's parsers** (they exist for the Auto StoG page) and can be ignored when reading this
section.

**Transformations applied to the numbers before drawing: none.** No offset, no normalization, no
scaling, no smoothing, no rebinning, no subsampling, and **no difference/residual curve is ever
computed or drawn** — `grep` for `residual` in the dashboard path finds only the two lines inside
`rwp()`. What you see is the file's columns, in file order, plotted against the file's first column.
The one exception is the R-value panel's natural log (Step 5d).

The SVG renderer does apply presentation-only adjustments. These are documented in full in the
**Plot rendering, interaction, and figure export** section; the ones that change what a dashboard
user sees or reads off a chart are:

* **Measured markers are conditional.** Series whose label matches `/exp|obs/i` are treated as measured
  data and drawn first as hollow markers (radius 2.8) with the calculated curve on top **only when
  the chart contains both a matching and a non-matching series**
  (`paired = experimental.length > 0 && calculated.length > 0`). Otherwise file order is kept and
  every series draws as a plain polyline.
* **Autoscale in y follows the x window.** The y domain is computed only from `y` values whose
  matching `x` lies inside the *current* x domain (falling back to the full y range when that filter
  is empty), so zooming in x silently rescales y. Both domains are then padded by 5 % of their
  range; if min = max the domain is first widened by ±1, and if no finite values remain it is
  `[0, 1]`. Ticks are snapped to 1/2/5 × 10ⁿ, 7 x × 6 y for grid cards and 11 x × 4 y for the wide
  R-value strip.
* **Clipping is done in data space with no edge interpolation.** `seriesShapes` drops every point
  whose x lies outside the current x domain before building the path, so a zoomed line ends at the
  last in-window data point rather than at the axis. Non-finite points are dropped too.
* **Hover is a nearest-neighbour lookup, not an interpolation.** `nearestHover()` scans every point
  of every visible non-guide series and picks $\arg\min_i |x_i - x_\mathrm{cursor}|$ **independently
  per series**, so the tooltip can report points at different x values for different series. The
  crosshair is anchored to the *first* visible series' chosen point, not to the cursor. The scan is
  O(N) per series per pointer move.
* **The tooltip numbers are rounded.** `formatNumber()` returns `value.toExponential(2)` when
  $|v| \ge 10^6$ or $0 < |v| < 0.01$, `Math.round(value).toLocaleString()` when $|v| \ge 1000$ (so
  any value above 1000 is shown as an **integer**), and `value.toPrecision(4)` otherwise. Tick
  labels are compacted separately (`12.5k`, `3.2M`; exponential below 1e-4 or above 1e9). Hover
  readouts are therefore 4-significant-digit renderings of the parsed value, not the parsed value.

**Code:** `plots.py` → `make_plot()`, `_series_plot()`, `_chi_plot()`, `_stog_plot()`;
`app.py` → `plot_data()`, `plot_metadata()`;
`browserData.js` → `plotDataFromText()`, `plotMetadataFromFile()`;
`InteractivePlot.jsx` → `orderedSeries`, `domains`, `seriesShapes`, `nearestHover`, `formatNumber`.

> **PNG path (matplotlib only).** Since 0.6.0 the figures built by `_series_plot()` carry the same
> axis-label strings as the interactive charts (in LaTeX form): the x label is the table's
> (`Q (Å⁻¹)` for `xray_sq`/`neutron_sq`, `r (Å)` for the real-space kinds, the `bragg_is_tof()`
> ToF/Q label for `bragg`) and the y label is the `series_titles()` one. Before 0.6.0 the PNG left the
> y label at `_series_plot()`'s default `"data"` and passed the raw first CSV header as the
> `xray_sq`/`neutron_sq` x label. What still differs is styling — `lw=1.0, alpha=0.65` strokes, and
> a legend and title baked into the figure (Step 16b and item 1 of "Screen vs. export").
>
> `_stog_plot()` additionally draws a **dashed black horizontal reference line** at $y = 1$ (or
> $y = 0$ when the name ends `.fq`) spanning `data[0][0]` to `data[0][-1]`, colours its single
> series red, and uses a taller figure (6.75 × 4.725 in). That line is the **only** reference/guide
> line anywhere in this page's code, and it is on the PNG path the UI never calls.

---

### Step 7 — Build the model summary from the `.rmc6f`

**Inputs:** the `.rmc6f` chosen in Step 3. **Outputs:** the object `ModelSummary.jsx` renders
(unconditionally, above the charts) and the point cloud the Structure pages reuse. This runs
**concurrently** with Steps 4–6.

**Static mode.** `Dashboard.jsx` spawns `workers/localStructureWorker.js`, which reads the file text
and calls `browserData.js` → `structureFromRmc6f(file, maxPoints)` with **`maxPoints = 100`** by default.

**Flask mode.** By default the Dashboard requests `GET /api/structure?dir=…&maxPoints=100`. The query
argument is clamped to $[100,\ \texttt{MAX\_STRUCTURE\_POINTS} = 1{,}000{,}000]$.

For cell repeats or an open comparison on shared sites, both paths can request the full box
(up to 1 000 000 atoms, Part B Step 6b).

The two produce **different subsamples and different fields**:

* **Flask — site-stratified quota.** `_sample_atoms_by_site()` returns all atoms unchanged when
  $N_\mathrm{atoms} \le$ `max_points`. Otherwise it groups atoms by `reference_number`, sets
  $\mathrm{quota} = \max(1, \lfloor \text{max\_points}/n_\mathrm{sites}\rfloor)$, and from each group
  (ascending reference number) takes `group[::max(1, len(group)//quota)][:quota]`, finally
  truncating to `max_points`. With the dashboard's `maxPoints = 100` and, say, 52 reference sites,
  that is **1 atom per site**. The `sampleStride` reported back to the UI is a *different* number,
  $\max\bigl(1,\ \lfloor N_\mathrm{atoms}/\text{max\_points}\rfloor\bigr)$ — not the stride actually
  applied to any group. The `max(1, …)` is defensive — this branch is reached only when
  $N_\mathrm{atoms} >$ `max_points`, so the floor is already $\ge 1$; the
  $N_\mathrm{atoms} \le$ `max_points` early return reports `1` outright.
* **Static — uniform global stride.** `structureFromRmc6f()` uses
  $s = \lceil N_\mathrm{atoms}/\mathrm{maxPoints}\rceil$, keeps every $s$-th atom and truncates with
  `.slice(0, maxPoints)`. No site stratification, so rare sites can vanish from the sample entirely.

Unit-cell folding also differs in form (both are equivalent up to the removal of an integer):
Python computes `reduced = coords − cell_indices/supercell` then `(reduced * supercell) % 1.0`;
the browser computes `((coords * supercell) % 1 + 1) % 1` directly, which also works for old files
that carry no per-atom cell index.

**Counts are over all atoms; points are the subsample.** `elementCounts`, `totalAtoms` and
`atomIndices` are accumulated over **every** atom in the file in both runtimes; only `points` is
subsampled (`sampledAtoms`). The element rows and totals a user reads off the card are therefore
exact even though the plotted cloud is a sample.

**The average-structure basis, from both runtimes.** `basis`: one representative site per
`reference_number`, built from per-axis **circular means** of the within-cell fraction, with its
moments (`mean`, `covFrac`, `count`, `elementCounts`) and a per-site rms displacement `dispA` in Å (the
Cartesian rms through the full cell metric). The browser computes it in `structureFromRmc6f()`; Flask
returns the same rows from `rmc_toolkits/structure_basis.py` (since plan item 4.5; before, the Flask
response had none and the Detected SG card was static-mode only). The derivation and the parity are
documented in the **Model summary and the Detected SG symmetry finder** section (Part A, Step 5); they
are not repeated here.

**Fields both runtimes produce.**

* `moves` — run-history counters from the `.rmc6f` header: `readMovesMetadata()` in the browser and
  `parsers.read_moves_metadata()` on the Flask `/api/structure` path, the same four regexes
  (`Number of moves generated/tried/accepted:`, `Accumulated time (s)…:`) over the text before the
  Atoms marker (or the **first 4000 characters** if that marker is not found in the leading text).
  Python returns only the counters it found (keys absent otherwise); the browser returns all four
  keys with `null` for a missing one. Both render on the **Model information card** as
  Generated / atom, Accepted / atom and Accepted / generated (`ModelSummary.jsx` → `moveRatios()` in
  `moveStats.js`), and both feed the AI context's `configuration_optimization` block — which reports the
  acceptance ratio as accepted / **tried**, whereas the card's is accepted / **generated**.
* `parseReport` / `parseWarning` — the atom-line parse report (Model summary, Part A Step 2).

**Element names are normalized the same way.** Both parsers store the element token like Python's
`str.capitalize()` (`SE`/`se` → `Se`), and both accept the legacy coords-only line
(`referenceNumber = null`, excluded from the site basis): they share one atom-line grammar.

**What `ModelSummary.jsx` computes on top of this** — box lengths $|\text{lattice row}|$,
conventional cell lengths $|\text{lattice row}_i| / \max(\mathrm{supercell}_i, 1)$, the three cell
angles from `acos` of the normalized dot products (with a `1e-12` denominator floor and a $[-1,1]$
clamp), the display rounding (3 fractional digits for lengths, 1 for angles, locale-formatted), and
the client-side symmetry finder at a **default tolerance of 0.2 Å** with a tolerance ladder up
to **1.0 Å**, a limit the user can set — is documented in the **Model summary and the Detected SG symmetry finder** section.
It is listed here because the card is part of this page and its numbers come from the data path
above.

**Code:** `Dashboard.jsx` → the `localRun` effect (worker spawn, default `maxPoints: 100`) and
`loadServerDashboard()`; `workers/localStructureWorker.js`; `browserData.js` →
`structureFromRmc6f()`, `readMovesMetadata()`; `rmc6f.js` → `readRmc6fCellVectors()`, `parseAtomLine()`;
`app.py` → `structure()`, `_sample_atoms_by_site()`; `parsers.py` → `iter_rmc6f_atoms()`,
`read_cell_vectors()`, `read_atom_indices()`; `ModelSummary.jsx`.

---

### Step 8 — Order, group, and render

`Dashboard.jsx` sorts the **chartable** plot files (`allPlotFiles = files.filter(isDashboardPlotFile)`)
with `comparePlotFiles()`:

1. by kind, using the fixed order
   `['r_value', 'bragg', 'xray_sq', 'neutron_sq', 'exafs_q', 'exafs_r', 'xpdf', 'npdf', 'pdf_partials']`
   (a kind absent from the list sorts *first*, because `indexOf` returns −1 — reachable only if a
   new kind is added without updating this array);
2. for two r-value logs, by lowercase stem then integer sequence (`rValueLogParts`, a browser-side
   copy of `R_VALUE_LOG_RE`);
3. otherwise by filename with `localeCompare(..., {numeric: true, sensitivity: 'base'})`.

`r_value` files are then pulled out into the collapsible **R-value** strip (collapsed by default,
`showRValue = false`, rendered in the `wide` 1440×320 viewport); everything else goes into the plot
grid (720×450 cards).

**Only one R-value card is ever rendered**, for the chosen run's combined (or, per 4d, first)
r-value file, titled by its log column (`χ² history: X_ray_(R)1`). The remaining logs still appear in
the loaded-files list with an `r_value` badge but get no chart of their own; logs of *other runs* in
the folder are also named beside the card title.

The **"Loaded N plot files"** panel lists every *chartable* plot file — i.e. those with a non-null
`plotKind` other than `stog` — with its kind badge, and lets the user hide individual charts.
Files without a plot kind (e.g. `GTS_250K_XFQ1.csv`, `GTS_250K_FQ1partials.csv`) and detected `stog` files
appear **neither in the list nor in the count N**; there is no "unrecognized files" report anywhere
on the page. Hidden paths are removed from `plotFiles`, which — in static mode only (4d) — also
removes them from the combined R-value curve.

**More than one run folder.** A picked folder is read with its subfolders, so the grid can hold the
charts of several runs beside the one model `chooseStructureFile()` opened. When the charted
files (χ² logs aside: only the model's are charted) and the model lie in more than one folder, a warning row of the Problems section says so
(`runFoldersNotice()`): "2 run folders · Model from “…”, charts mixed."
A subfolder of `stog` data files alone does not count, and Flask lists one folder, so it never shows
there. Two runs under different stems in *one* folder give no such row.

Under Live Data the open model can become another run's without any `.rmc6f` changing (that run's first
log appears). The page re-reads the model whenever the open `.rmc6f` is not the one last read to the
end; until the new one is read, the model card and the Copilot have no structure rather than the
previous run's beside the new run's files.

Per-file parse failures are non-fatal: the file gets a `parseError` string, its card renders no
chart, and a dismissible alert shows the message. On the combined R-value strip, when more than one
chi² log failed, the alert is one counted line ("N chi² logs could not be parsed") and the per-log
`name: message` list sits behind its "Error details" ? help (`combineRValueFiles()` returns the
failures as `parseErrors: [{ name, message }]` beside the unchanged joined `parseError` string).

---

### Step 9 — Live Data: change detection and refresh

**The change signal** is a string fingerprint, `fileSignature()` in `browserData.js`:

```js
items.map(f => f.modelSave ?? `${f.path}:${f.modified ?? ''}:${f.size ?? ''}:${f.plotKind ?? ''}`).sort().join('|')
```

so any added, removed, resized, or re-timestamped file changes it. `WATCH_INTERVAL_MS = 3000`
(3 seconds) is the single polling constant, shared by both runtimes.

**Flask mode** (`Dashboard.jsx`, `checkFolder()`): `GET /api/files` every 3 s with Live Data on. An opening,
and a **Load** of the folder already shown, take the listing App just got (the `listing` prop) and ask for one
only if App has none. If the new signature differs from `signatureRef.current`,
call `loadServerDashboard({silent: true})`, which re-fetches `/api/plot/metadata` for every plot file, and
`/api/structure` if a file came or went, a `.rmc6f` was saved or the last read was not whole
(`modelVersion()`). For a log that only grew the structure is not asked for: a save made since the listing
would show on this page and in the Copilot alone. If other model files are listed while the structure is on
its way, its answer is shown, but not taken as the read of either listing. The titles and Rwp are read after
the listing: for a plot file saved in between, a card can show a newer Rwp than its chart until the next
**Load** or check. One check runs at a time. `silent: true` suppresses the loading spinner and
preserves the user's hidden-chart selection. Freshness uses byte size and modification time
(`st_mtime_ns` for models, floating-point seconds for other files).
The structure alone is also re-read (`loadServerStructure({silent: true})`) when App's configuration
epoch moves — the `dataEpoch` prop ([notation.md](notation.md) §3c). In the other direction the page
tells App which model each `/api/structure` answer is of, or that it was refused, and for which listing
(`onServerRead`; [notation.md](notation.md) §3c says when App counts it). So App hears of a listing that only
this page has once the model of it is on screen, not before.

*The order of the listings* (`listFolder()` in `serverReads.js`). App and this page number their
`/api/files` requests when they ask, and whoever gets an answer goes by the newest listing known: one that
was asked for earlier and arrives later is not used, and one that its asker no longer uses (Live Data was
switched off, another folder opened) does not become the newest. An opening or a **Load** takes a number too
(`beginListing()`), so no listing asked for before it is used after it. A **Load** whose own listing is overtaken by
a check's ends with the check's, which was asked for later and so has every file saved before the **Load**.

*Limit.* Listings cannot show a change that comes and goes between two of them. If a model is saved while a
folder opens and the earlier file is then put back with its old time, or a second model's log comes and goes,
a page that read in between keeps what it read, also after a **Load**. So does one that read a change which
only this page's checks listed, while App's failed. The next save of a `.rmc6f`, or opening another
folder and coming back, brings every page to the file on disk. Nor can a listing show that a model file has
no Atoms section, which the server passes over: if logs switch the model beside such a file, a page can
stay on the wrong one until the next save.

*Failed and late answers.* Opening another folder clears the page at once, so a folder that cannot be
listed shows its error and no other run's plots; the next check that can list it opens it. Loads and
structure requests are numbered, and only the latest one's answer is applied. A failed
`/api/structure`, `/api/plot/metadata` or `/api/plot/data`, or one with an unusable body, is asked again
although no file changed, except after a 400 (the server read the file and refused it). Only what
failed is asked again, at the next check and then 6, 12, 24 s and every 30 s later while something
keeps failing, or at once on a **Load**; a folder where nothing failed costs the listing alone. A failed check leaves the plots with a line in the Problems section, which the
next good check clears.

*The analysis pages' failed requests* (`serverReads.js`). The Atomic Density, Bond Geometry, PCA Ellipsoid
and Displacement Directions pages send theirs through `readServer()`: structure, KDE slice, site table, 3D
volume, direction histogram, partials. After each listing the Dashboard's check calls `retryFailedReads()`,
which asks again for what failed on the page in view, by the same rules: the same pace (each request counts
its own), at once on a **Load**, and only in a folder with a model. A **Load** made while a request is
out counts once if that request fails and can be retried. A 400 ends the read. While the Dashboard page
itself has failed, App's own check or **Load** passes its listing on instead. That adds no listing, but a
request that had failed is then asked again, as it is while the Dashboard works.

The same call passes the listing to Bond Geometry (`watchServerFiles`), even after a successful read
or when there were no partials. The page starts a new read when the open model's partials appear,
change or return ([bond-geometry.md](bond-geometry.md) Step 5).

`usable()` treats an answer missing the fields the page draws as a failure. It does not check the
values inside those fields. The page's message stays until the next outcome. In a server folder,
retries due on a check or a **Load** wait until the page is visible. So do Bond Geometry's own
listing and partials requests. Once opened, Bond Geometry reads picked partials immediately,
even while hidden. **Compute** is never repeated unasked.

**Static mode** (`App.jsx`, the `fsAccess && watchFiles` effect): every 3 s,
`buildLocalRunFromHandle(dirHandleRef.current)` re-walks the picked directory handle recursively.
`FileSystemFileHandle.getFile()` returns a **fresh `File`** each call, so `size` and `lastModified`
reflect the current on-disk state; only metadata is read at this stage, not contents. If the
signature changed, App sets a new `localRun` with the **same `runId`**, which is what tells the
Dashboard "same run, new files". An unchanged `.rmc6f` keeps its earlier `structureFile` entry
(`withReadModel()` in `modelFile.js`), so the pages do not read it again; if one of them could not read
it (`markUnread()`), the next change of the folder brings a new entry and one more attempt. So a read that takes longer than the
log takes to grow finishes and shows; Bond Geometry drops one under way only for another model file. A walk can fail because a file was being
replaced: Live Data stops, with a message, only after three failures in a row on the same folder. A folder picked by
mistake (nothing readable in it) leaves the open run open and watched.

**In-place refresh (both modes).** When `localRun.runId` matches the previous one, `Dashboard.jsx`
does not tear down the view. Instead:

* Per plot file: if `prev.plotData` exists **and** `prev.modified === file.modified` **and**
  `prev.size === file.size`, the already-parsed data is reused. Otherwise the file is re-read
  (`readAndParseLocalPlotFile()` → `sourceFile.text()`, the **whole** file) and re-parsed.
* The `.rmc6f` is re-parsed (in `workers/localStructureWorker.js`) only if it is not the save last
  read to the end (path, mtime, size); the previous model summary stays on screen until the new one
  arrives, so there is no flash to empty. A parse under way runs on while other files change (a large
  box takes longer to parse than the 3 s between polls) and is dropped when the model file itself
  changes or another run opens. A model whose new save cannot be read, or whose file is gone, stays
  with the *previous read* chip.
* `InteractivePlot` receives `refreshKey = "${file.modified}:${file.size}"`, which forces the
  Flask-mode `/api/plot/data` fetch to re-run when a file changes. The χ² panel's key is the
  `fileSignature` of every log of its run, because the server concatenates them all: the chart
  follows a later restart log as it grows, not only the first log. With the AI Copilot open, the run
  the Dashboard publishes asks again only for the files whose key moved, and keeps a file's previous
  data until the new answer lands; a load of another folder drops the answers still in flight.

**Cost of a refresh — every parse is a full parse.** Nothing here is incremental: an appending
`.log` is never tail-read, it is re-read and re-parsed from byte 0.

* In **Flask mode** a single silent poll re-issues `/api/plot/metadata` for **every** plot file, not
  only the changed ones, and each of those calls `make_plot()` — which parses the file with
  matplotlib and immediately throws the figure away. For `xray_sq`, `neutron_sq` and `bragg`,
  `make_plot()` additionally calls `read_rmc_csv(path)` a *second* time purely to read the header
  row for the axis label. `/api/plot/data` then parses the file again for the changed cards. Budget
  **2–3 full parses per file per refresh**. `related_r_value_logs()` also re-globs the log directory
  on every r-value request.
* In **static mode** a changed file is re-read in full via `sourceFile.text()` and re-parsed from
  scratch in the main thread (the `.rmc6f` goes to a worker; the plot files do not).

**Availability.** Static-mode Live Data requires the **File System Access API**
(`window.showDirectoryPicker`), i.e. Chromium browsers (Chrome, Edge, Arc, Opera).
`supportsFileSystemAccess()` additionally returns `false` in the Vite dev server when no
`VITE_API_BASE_URL` is set. Firefox/Safari fall back to `<input webkitdirectory>`, which yields a
**one-shot snapshot** with no watching — re-pick the folder to refresh. The demo run is likewise a
one-shot snapshot. In Flask mode Live Data works in any browser because the polling is server-side
file listing.

**Limitations of the change signal.** It has the resolution of the filesystem's mtime as exposed to
the runtime (milliseconds for picked files, nanoseconds for Flask models and floating-point
seconds for other server files) — a file rewritten
within the same tick to the same byte length would not be noticed. A file whose `stat()` raised
`OSError` carries `modified = size = null` and can never trigger a refresh (Step 1). And a file that
is being written when the poll lands may be read half-complete. That is handled explicitly rather
than hoped to fail loudly: a `.log`'s unterminated last line is dropped and rows are checked against
the header's column count (Step 4d), and an `.rmc6f` read whose atom lines are still missing
against its header's `Number of atoms:` keeps the previous complete model summary on screen with a
*previous read* chip in the Model information heading (Model summary, Part A Step 2).
The same chip marks a previous structure kept through HTTP 409 during a write.
A CSV caught mid-write fails the strict column-count check (4a) and surfaces as a
per-card alert until the next poll. That holds for the Dashboard cards; the backend's parsed-file
caches (KDE slice, PCA, triplets, scaling) are keyed on a full file signature (`st_mtime_ns`,
`st_ctime_ns`, `st_size`, `st_ino`) and never keep a parse of a file that changed during the read
(409 if it keeps changing), and in Flask mode Live Data reloads the analysis pages in place when the
`.rmc6f` signature changes ([notation.md](notation.md) §3c).

---

### Parameters and defaults — parsing and metrics

| Name | Value | Where | Meaning / units |
|---|---|---|---|
| `WATCH_INTERVAL_MS` | `3000` | `browserData.js` | Live Data poll period, ms (both runtimes) |
| `SUPPORTED_PATTERNS` | `*.csv, *.log, *.rmc6f, Frac*.txt, scale_ft.*, stog_input.dat, *.inp, *.sq, *.dat` | `app.py` | Flask file-listing globs (non-recursive) |
| `SUPPORTED_NAMES` | `scale_ft.gr, scale_ft.sq, scale_ft_rmc.fq, stog_input.dat` | `browserData.js` | extra exact names the browser accepts |
| demo file list | 10 files under `<base>/demo/` | `browserData.js` → `DEMO_FILES` | bundled GaTa₄Se₈ 250 K run; `lastModified = Date.now()` |
| `maxPoints` (dashboard) | `100` | `Dashboard.jsx` | default point sample, raised for cell repeats and shared sites (Part B Step 6b) |
| `MAX_STRUCTURE_POINTS` | `1_000_000` | `app.py` | clamp on `/api/structure?maxPoints` (min 100) |
| structure sampling | site quota $\lfloor 100/n_\mathrm{sites}\rfloor$ (Flask) vs stride $\lceil N/100 \rceil$ (browser) | `app.py`, `browserData.js` | atoms; counts still use all atoms |
| circular-resultant floor | `1e-6` | `browserData.js` → `structureFromRmc6f` | guards $\sqrt{-2\ln R}$ |
| `.rmc6f` header window | `4000` characters | `browserData.js` → `readMovesMetadata` | fallback when `Atoms:` is not found early |
| symmetry tolerance (default) | `0.2` Å | `ModelSummary.jsx` | model-summary space-group search |
| symmetry ladder limit | `1.0` Å, the user's 0.05–1.5 Å | `symmetryModel.js` `LADDER_TOL_MAX`, `LADDER_TOL_RANGE` | upper bound of the tolerance sweep |
| χ² clamp | `1e-12` | `browserData.js`, `app.py` | floor before `ln`; ⇒ y ≥ −27.63. **Absent** in `plots.py` |
| R-value log-header skip | first **2** lines | `read_chi_log()` / `readChi()` | fixed, not sniffed (line 2 holds the discarded `WEIGHT PARAMETERS`) |
| R-value row token count | = number of names on line 1 (first data row's count when line 1 names < 2) | `read_chi_log()` / `readChi()` | other counts are skipped; an unterminated final line is always dropped |
| STOG header skip | first **2** lines | `read_stog()` / `readStog()` | fixed, not sniffed |
| R-value classification | inline `-\d{2,}\.log$` | `plots.py`, `browserData.js` | ≥ 2 digits required |
| R-value grouping/sorting | `R_VALUE_LOG_RE = ^(.+)-(\d{2,})\.log$` | `parsers.py`; mirrored by `rValueLogParts` (sort) in `Dashboard.jsx` and `R_VALUE_LOG_RE` / `rValueGroupKey()` (one run per folder + exact stem) in `browserData.js` | anchored stem + integer sequence |
| run-control head read | `131072` bytes | `pairFitTypes()` | 128 KiB per candidate `.dat` |
| run-control candidates | `6` | `runControlCandidates()` | max `.dat` files tried; stops at first non-empty map |
| datasets parsed | `8` | `parseRunSettings()` | max `*_DATA` blocks kept |
| Rwp chip precision | `4` significant digits | `Dashboard.jsx` | display only |
| min columns for Rwp | `3` | `plots.py`, `browserData.js` | x + 2 y columns |
| min columns to plot at all | `2` | `plots.py` → `_series_plot` | **Flask only**; fewer ⇒ HTTP 500 |
| PNG dpi | `150` (tests use 72) | `plot_to_png()` | `/api/plot` only |
| matplotlib figure size | `6.75 × 4.05 in` (`6.75 × 4.725` for STOG) | `plots.py` | `/api/plot` only |
| STOG PNG reference line | dashed at `y = 1` (`y = 0` for `.fq`) | `plots.py` → `_stog_plot` | `/api/plot` only |
| SVG viewport | `720 × 450` grid, `1440 × 320` wide | `InteractivePlot.jsx` | display only |
| axis padding | 5 % of range each side; ±1 if min = max; `[0,1]` if no finite values | `InteractivePlot.jsx` → `niceDomain` | display only |
| tick counts | 7 x × 6 y (grid), 11 x × 4 y (wide) | `InteractivePlot.jsx` | display only |
| tick multiplier rule | ν < 1.5 → 1; < 3 → 2; < 7 → 5; else 10 | `InteractivePlot.jsx` → `niceTicks` | display only |
| wheel zoom factors | ctrl/⌘ + wheel only; `1.22` out / `1/1.22` in per notch, `exp(Δ/100)` for smaller pixel deltas, anchored at the pointer, clamped to the base x domain, min span `1e-9` | `InteractivePlot.jsx` → `wheelZoomFactor`, `zoom` | display only |
| drag-zoom threshold | `8` px per axis (mouse and pen) | `InteractivePlot.jsx` → `finishDrag` | display only |
| touch drag | x only; a swipe is > `16` CSS px across, less is a tap (the readout) | `InteractivePlot.jsx` → `TOUCH_SWIPE_PX`, `finishDrag` | display only |
| marker radius / palette | `2.8`; 8 colours cycled mod 8 | `InteractivePlot.jsx` | display only |
| tooltip precision | 4 significant digits; `toExponential(2)` outside `[0.01, 1e6)`; integer above 1000 | `InteractivePlot.jsx` → `formatNumber` | display only |
| watchdog enable | `settings.watchdogEnabled` (default off) + ≥ 2 points | `useWatchdog.js` | badge renders nothing otherwise |
| watchdog window | `max(⌈0.1N⌉, min(N, 10))` rows, from the last restart | `heuristics.js` → `seriesTrend` | the last tenth of the run, each χ² term and their total (`max(min(N,5), ⌈0.2N⌉)` of one column until 2026-10-24) |
| watchdog thresholds | fitted change > `3` × the residual sd; total drop `0.1` | `heuristics.js` → `TREND_NOISE_FACTOR`, `MIN_TOTAL_DROP` | falling beyond its noise; ≈ 10 % in the metric (a fixed `0.02` in ln units until 2026-10-24) |
| watchdog LLM gate (data) | `≥ 200` new steps, or `\|Δ last\| ≥ ln(1.02)` | `heuristics.js` → `significantChange` | necessary, not sufficient — ANDed with the interval below |
| `watchdogIntervalMin` | `5` | `useWatchdog.js` | minutes; minimum spacing between LLM calls when the status has *not* flipped |
| watchdog LLM gate (overall) | `statusChanged \|\| (intervalElapsed && significantChange)`, and `baseUrl` + `model` set | `useWatchdog.js` | throttles narration only |
| watchdog stat rounding | 3 sig. digits (values), 2 (last-tenth change) | `heuristics.js` → `watchdogStats` / `watchdogRunStats` | prompt payload only |

---

### Caveats / what this is not

* **Classification is by filename only.** Nothing on this page inspects file content to decide what
  a file is. Rename a file and the app will plot it as something else; use a naming convention the
  patterns in Step 2 do not cover and the file is silently ignored. There is no "unrecognized files"
  report — the "Loaded N plot files" panel counts only *chartable* files.
* **"Rwp" is not weighted.** It is
  $\sqrt{\sum(y^\mathrm{calc}-y^\mathrm{expt})^2 / \sum (y^\mathrm{expt})^2}$ with unit weights —
  normalized by the experiment (column 3 of an RMCProfile CSV, or the column the header names as
  experimental). Any further columns are drawn but never enter it. The run's own `WEIGHT PARAMETERS` line is parsed past and discarded. Do not quote this
  number as $R_\mathrm{wp}$ in a paper without recomputing from the columns yourself. It is
  per-file; there is no combined R across datasets.
* **A degenerate R-factor is reported as unavailable, not as a number.** Both implementations sum
  only the points where the calculated *and* experimental values are finite, and return
  `None`/`null` — displayed as the chip **"Rwp —"** — when no such point exists or when the
  denominator is zero. Neither case is a fit quality, so no number is offered for one. A *partly*
  NaN column still produces a value, computed over the finite points only and therefore over
  silently fewer rows than the file has; the chip does not say how many (5a).
* **The R-value curve is "the last column of the log file" — one χ² term, not a total.** It is
  picked by position and named by its header (`X_ray_(R)1` in the demo run: the X-ray real-space
  term); other terms (e.g. the reciprocal-space `F(Q)_1`) and the weighted total are not plotted
  (5d). The second-to-last column is parsed into `chi_q` (Python only) and never displayed.
* **"Time steps" are log rows**, one per RMCProfile print/save period — not Monte-Carlo steps, and
  not uniform wall-clock time (the actual timestamps in column 1 are discarded).
* **The convergence badge is off by default.** It renders only when the user enables the watchdog in
  the AI-assistant settings *and* the series has ≥ 2 points; with fewer than three finite rows in the
  last tenth the classification is `'unknown'`.
* **No residual/difference curve exists** anywhere on this page, and no data is offset, normalized,
  scaled, smoothed, rebinned, or subsampled before drawing. Every parsed point is handed to the
  renderer. The only reference line in the codebase is on the unused matplotlib STOG path.
* **What the tooltip shows is rounded.** 4 significant digits, or an integer above 1000. Read exact
  values from the file, not the hover readout.
* **The model summary's point cloud is a 100-atom subsample**, drawn by two different algorithms in
  the two runtimes (site-stratified quota in Flask, uniform stride in the browser). The element
  counts and totals shown on the card are over *all* atoms, so counts and cloud disagree by
  construction — that is intended, not a bug.
* **`fitType` (`FIT_TYPE` from the run-control `.dat`) has no effect on this page.** The
  `D(r)`-instead-of-`G(r)` relabel exists only in the `stog` branches of `plotMetadataFromFile`/
  `plotDataFromText`, and `stog` files are filtered out before those run. The `.dat`'s live effect
  here is on the AI-assistant context only, and only after the assistant page has been opened. In
  no case is any conversion applied to the numbers — the app never converts G(r) ↔ D(r) ↔ T(r).
* **`stog` files are detected but never charted here**, and the Flask file listing does not even
  return `.gr`/`.fq` files (only `*.sq` and literal `scale_ft.*`).
* **Static and Flask parsing are separate implementations, and which one runs depends on the
  deployment** (`isStaticMode()`, four branches — a dev server without `VITE_API_BASE_URL` uses the
  JavaScript parsers). They agree on every detection rule but `stog`, on the Rwp formula for clean numeric data
  (to floating-point round-off) *and* on its degenerate cases (5a), on the χ² clamp, and on the
  log-combination order, and — since 2026-09 — on the CSV, EXAFS and `.log` readers' cell, row and
  line rules (4a, 4b, 4d), the function labels (Step 6) and the Rwp column roles (5a). That agreement
  is pinned for layouts no real run on hand covers (neutron `*_PDFn` / `*_SQn`, ToF and Q `*_bragg`,
  EXAFS Q/R, partials; NaN-masked regions, CRLF, trailing commas, a leading blank line, E-notation)
  by a golden of the **Flask** payloads, `web_app/frontend/src/__tests__/fixtures/plot_parity_fixture.json`
  (regenerate with `python tests/generate_plot_parity_fixture.py`), which `plotParity.test.js` holds
  the browser to and `tests/test_parsers_plot_payload.py` keeps current, checking each case's R-factor
  against the column roles it was built with. They still differ on:
  the `stog` rule (any `.gr/.sq/.fq` vs three fixed names); the file-listing patterns; `NaN` handling
  in the STOG reader (4c); the `.rmc6f` fallback pick; whether hidden logs are excluded
  from the combined R-value curve; the atom-sampling strategy; and the presence of `basis` in
  the structure payload. (The `.rmc6f` atom-line grammar, element-name normalization and the parse
  report are shared — Model summary, Part A Step 2.)
* **The repository's reference run folders are not in the repository.** `data/` is gitignored, so
  examples such as `scale_ft_rmc.fq` cannot be reproduced from a clean clone; the reproducible run
  is [web_app/frontend/public/demo/](../../web_app/frontend/public/demo/).
* **The GNSe-backed tests skip in CI, but the committed demo run is tested.** The GNSe reference
  dataset is gitignored, so the assertions that pin `final_chi_r ≈ 0.00405` etc. do not run on CI.
  Their counterparts run on the committed demo run (`web_app/frontend/public/demo/GTS_250K.*`) in
  `tests/test_parsers_demo_run.py` and `__tests__/demoRun.test.js` — CSV shapes, the Rwp of the F(Q)
  and xPDF fits, the three-restart log concatenation and final χ², the `.rmc6f` composition, sites and
  move counters, Frac conversion, `read_structure`, and the Flask files/plot/structure/convert
  endpoints — with every expected value read from the files by independent code.
* **The matplotlib rendering path is effectively dead UI.** `PlotViewer.jsx` and `FileExplorer.jsx`
  are not mounted; `GET /api/plot` still works as an API. Its STOG reference line and its figure
  styling differ from what the dashboard draws (its titles, axis labels and $\ln\max(\chi^2,
  10^{-12})$ curve follow the same helpers since 0.6.0) — but its
  two-numeric-column precondition still gates the live Flask endpoints, because they build the
  figure to get the metrics.


## Plot rendering, interaction, and figure export

### What this section covers — plot rendering and export

The **Run Dashboard** ([`Dashboard.jsx`](../../web_app/frontend/src/components/Dashboard.jsx)) renders
every recognised RMCProfile output file in a run folder as its own chart card: Bragg profiles,
S(Q) (neutron and x-ray), EXAFS in Q- and R-space, PDF/xPDF fits and partials, plus a collapsible
full-width R-value (convergence) strip. Each chart is drawn by
[`InteractivePlot.jsx`](../../web_app/frontend/src/components/InteractivePlot.jsx), which is a
hand-written SVG renderer — **no plotting library is involved in the browser**. Every pixel
coordinate in the figure comes from the ~30 lines of arithmetic documented below.

Two things matter for a scientist reading this section:

1. **In the SVG chart path, nothing is smoothed, binned, decimated, or interpolated.** Every finite
   data point inside the current x-window becomes one vertex of the drawn polyline. The only lossy
   step is rounding the *pixel* coordinates to two decimals. This invariant covers the dashboard and
   Auto StoG charts only — the `<canvas>` KDE/3D panels of Step 15 *do* interpolate (bilinear
   heatmap smoothing) and *do* approximate (5-anchor colormaps).
2. **The exported figure is not a screenshot.** It is a re-serialisation of the same SVG DOM at a
   fixed nominal size, with the legend redrawn above it and the other HTML chrome (title, tooltip,
   $R_\mathrm{wp}$ chip) left behind. See Step 13 and the "Screen vs. export" list.

A second, matplotlib-based rendering path exists in
[`rmc_toolkits/plots.py`](../../rmc_toolkits/plots.py). It is the **package-API** figure path
(`rmc_toolkits.make_plot` / `rmc_toolkits.plot_to_png`, re-exported from
[`rmc_toolkits/__init__.py`](../../rmc_toolkits/__init__.py)), exposed over HTTP as `GET /api/plot`, and
described in Step 16. Two honest qualifications:

- The repo's only console script is `rmc-autoscale = rmc_toolkits.scaling_cli:main`
  ([`pyproject.toml`](../../pyproject.toml)), and `scaling_cli.py` imports no matplotlib and no
  `plots.py`. So "CLI figure path" would be wrong: `make_plot`/`plot_to_png` are used by
  [`app.py`](../../web_app/backend/app.py), by the tests, and by library callers, nothing else.
- `GET /api/plot` (the PNG endpoint) is **unreachable from the shipped UI**. Its only frontend
  consumer is [`PlotViewer.jsx`](../../web_app/frontend/src/components/PlotViewer.jsx), which is
  imported by no component — it is dead code in the current app. What the dashboard shows is always
  the SVG renderer.

#### Notation and units

| Symbol | Meaning |
| --- | --- |
| $x_i, y_i$ | the $i$-th data pair of one series, in the file's own units (Å⁻¹ for Q/k, Å for r, µs for ToF, arbitrary for intensity/S(Q)/G(r)) |
| $[x_0, x_1]$, $[y_0, y_1]$ | the current x- and y-**domains** (data units) |
| $p_x, p_y$ | coordinates in the SVG **user space** = viewBox units (dimensionless; *not* CSS pixels) |
| $L, R, T, B$ | left/right/top/bottom margins of the viewBox (user units) |
| $W, H$ | viewBox width/height (user units) |
| $W_p = W - L - R$, $H_p = H - T - B$ | plot-area width/height (user units) |
| $s$ | screen scale factor, CSS px per user unit |
| $W_c, H_c$ | canvas panel width/height in CSS px (Step 15) |

---

### Step 1 — Where the series arrays come from

**Inputs:** one output file (CSV, `.log`, or STOG text).
**Outputs:** a JSON-shaped `plotData` object

```
{ kind, title, metrics, xLabel, yLabel, series: [{ label, x: [...], y: [...] }] }
```

There are two producers, one per runtime mode:

- **Flask mode** — `GET /api/plot/data`
  ([`web_app/backend/app.py`](../../web_app/backend/app.py) → `plot_data()`), which calls
  `rmc_toolkits.parsers.read_rmc_csv` / `read_exafs_csv` / `read_chi` / `read_stog`. Column 0 of the
  CSV is the shared x array; every remaining column becomes one series, labelled by its header cell
  (an *empty* header cell is replaced by `Series {idx}`, 1-based over the data columns; a
  *duplicate* header is left as-is — see Step 3).
  `InteractivePlot` fetches this itself when no `plotData` prop is supplied, through
  [`plotDataCache.js`](../../web_app/frontend/src/plotDataCache.js). The chart shares its read
  at `refreshKey` with the watchdog for the χ² log and with the run published for the AI Copilot
  once the Copilot is open
  ([ai-assistant.md Step 1](ai-assistant.md#step-1--inputs-and-when-the-context-is-built)). A masked
  point arrives as JSON `null` and is `NaN` again, as `plotDataFromText` gives it.
- **Static mode** — [`browserData.js`](../../web_app/frontend/src/browserData.js) →
  `plotDataFromText()`, a JS re-implementation of the same parsing and labelling, run in the browser
  on a locally-picked file. `Dashboard.jsx` passes the result down as the `plotData` prop, and the
  card heading/metrics come from `plotMetadataFromFile()`.

#### 1a — Axis labels: the x axis by kind, the y axis by the function the file holds

The x-axis strings are constants chosen by `kind` — **an assumption about the file's units**, not a
measurement of them. The y label of a fit CSV is the function its own headers name, through
`plots.series_titles()` / `browserData.seriesTitles()` (Parsing, Step 6). Both producers use the same
table (`app.py::plot_data`, `browserData.js::plotDataFromText`):

| kind | xLabel | yLabel |
| --- | --- | --- |
| `exafs_q` | `k (Å^{-1})` | `χ(k) k²` |
| `exafs_r` | `r (Å)` | `FT[χ(k) k²]` |
| `xpdf`, `npdf` | `r (Å)` | header function, else `G(r)` |
| `pdf_partials` | `r (Å)` | `g(r)` |
| `xray_sq`, `neutron_sq` | `Q (Å^{-1})` | header function, else `F(Q)` / `S(Q)` by file name |
| `bragg` | `ToF (µs)` or `Q (Å^{-1})` (see 1b) | `Intensity` |
| `r_value` | `Time steps` | `ln(χ²)` |
| `stog` | `r (Å)` if `.gr`, else `Q (Å^{-1})` | `G(r)` / `F(Q)` / `S(Q)` by extension (Python) — see the third bullet in 1e |
| anything else | `cleanAxisLabel(header[0])` | `data` |

Only the fallback branch reads the file's own first-column header, through
`app.py::_clean_axis_label` / `browserData.js::cleanAxisLabel`, which apply four rewrites:
a header of exactly `Q` → `Q (Å^{-1})`; exactly `r` or `R` → `r (Å)`; the substring `(A^-1)` or
`(A^{-1})` → `(Å^{-1})`; the substring `(A)` → `(Å)`. Nothing else is touched. The `^{…}`
syntax in these strings is what `AxisLabel` renders as a superscript (Step 6).

#### 1b — The Bragg ToF-vs-Q axis is a substring guess on the column header

`plots.py::bragg_is_tof(header)` (Python) and `browserData.js::braggAxis(header)` (JS) both test the
**first column header** of the CSV against the case-insensitive regex `/tof|flight|time/`. A match
labels the x-axis `ToF (µs)`; anything else labels it `Q (Å^{-1})`. The two implementations agree
exactly. Two honest limitations:

- **No unit conversion is ever applied.** The raw column-0 values are plotted as-is under whichever
  label the regex picked. If the label is wrong, the axis is mislabelled and nothing else changes.
- The test is a plain substring search, so a header containing `lifetime`, `timestamp` or
  `time constant` would also be read as time-of-flight.

#### 1c — The R-value series is a concatenation of several log files

R-value ("convergence") charts are not one file. In **Flask mode**, `plot_data()` calls
`read_chi_log(related_r_value_logs(path))`; `parsers.related_r_value_logs` globs the *parent directory*
for every sibling matching `R_VALUE_LOG_RE = ^(.+)-(\d{2,})\.log$` with the same stem, and
`sort_r_value_logs` orders them by `(stem.lower(), sequence, name.lower())`. All of their chi values
are concatenated into one array. In **static mode**, `browserData.js::combineRValueFiles` does the
equivalent client-side for **one run**: it groups the parsed logs by folder and stem
(`chooseRValueGroup()`, Parsing Step 4d), `flatMap`s `plotData.series[0].y` over the chosen group only,
and re-indexes `x = 0 … N-1`.

Consequences worth stating:

- The x-axis ("Time steps") is a **running index over the concatenation**, with no marker at the
  stage boundaries. A discontinuity in the curve is a run restart, not a physical jump.
- `final_chi_r` is taken from the **last** file only (`_chi_plot` returns `float(chi_r[-1])`;
  `combineRValueFiles` copies `lastParsed.plotData.metrics.final_chi_r`). It is the **raw, un-logged**
  last chi, even though the plotted quantity is its logarithm.
- `combineRValueFiles` bails out to `rValueFiles[0]` when there is only one file, when none of them
  is a locally-parsed file (Flask mode — the server does the concatenation instead), or while any of
  them is still parsing.

**Which column is chi.** `parsers.read_chi_log` / `browserData.js::readChi` keep a data row only
when it has as many tokens as line 1 names, drop an unterminated final line, and take `parts[-1]` as
$\chi_r$ (Parsing, Step 4d). **Only $\chi_r$ is ever plotted.** A non-finite or non-numeric $\chi_r$
stays in the series as `NaN` (JSON `null` from Flask), so the sample index is an index into the
**complete data rows** of the logs.

All producers — both interactive ones and the matplotlib `_chi_plot()` — plot
$\ln\!\big(\max(\chi_r, 10^{-12})\big)$ against that index (`plots.py` → `chi_history_ln()`), with a
non-finite $\chi_r$ left as a gap.

#### 1d — Metrics

`metrics` carries at most `rwp`, `pdf_index` and `final_chi_r`. Their definitions, applicability
conditions and display rounding are given in Step 16, since the same numbers are produced by the
matplotlib path.

#### 1e — Known differences between the Python and JS producers

The two agree on structure, series ordering, and (with the exceptions below) axis-label strings and
metrics.

- **Non-numeric CSV cells — now the same.** Both readers keep `NaN`/`Inf`/`****` as masked `NaN`
  cells (dropped at draw time, Step 7) and raise on any other non-number, naming the true file line.
- **R-value log clamp.** Every producer (both interactive ones and matplotlib `_chi_plot()`) uses
  the same $\ln\max(\chi,10^{-12})$ (`chi_history_ln()`), so a zero entry is $-27.63$ everywhere and
  a non-finite one is a gap everywhere.
- **STOG y-label and card title.** The browser prefers the fit-function form declared in the
  run-control `.dat` file (`file.fitType`, e.g. `D(r)`, harvested by `browserData.js::pairFitTypes`
  → `fitTypeByFilename`) for *both* the y-label (`plotDataFromText`) and the card heading
  (`plotMetadataFromFile`). The Flask path always uses the extension default for the y-label
  (`stog_function_label()`: `.gr` → `G(r)`, `.fq` → `F(Q)`, else `S(Q)` — the same default the browser
  falls back to) and the bare file name for the title (from `_stog_plot`). The same file therefore
  shows y-label `D(r)` / heading `D(r)` in static mode but y-label `G(r)` / heading `scale_ft.gr` in
  Flask mode.
- **CSV line numbering and EXAFS data-row detection — now the same** (Parsing, 4a/4b): true file
  line numbers, and one "fully numeric" rule, in both runtimes.
- **Strict column count (both).** Every data row must have exactly `len(labels)` values or the read
  raises — a hard failure, not a skipped row. In static mode this surfaces as the card's parse
  error; in Flask mode as a 500 from `/api/plot/data`.

Whichever producer ran, `InteractivePlot` treats `x` and `y` as opaque numbers in the file's own
units and performs **no unit conversion whatsoever**.

**Code:** `app.py::plot_data`, `app.py::_clean_axis_label`, `plots.py::bragg_is_tof`,
`parsers.py::read_chi`, `parsers.py::related_r_value_logs`, `parsers.py::sort_r_value_logs`,
`browserData.js::plotDataFromText`, `browserData.js::plotMetadataFromFile`, `browserData.js::readChi`,
`browserData.js::braggAxis`, `browserData.js::cleanAxisLabel`,
`Dashboard.jsx::combineRValueFiles`, `InteractivePlot.jsx` (the `useEffect` that GETs
`/api/plot/data`).

---

### Step 2 — Series ordering, roles, colours and marker style

**Inputs:** `plotData.series`. **Outputs:** `orderedSeries`, each with a resolved `color`,
`marker` and `guide` flag.

`InteractivePlot.jsx` → `orderedSeries` (a `useMemo`) applies, in order:

1. **Split off guides.** Any series with `role: 'guide'` is removed from the data set. Guides are
   theory/reference lines (e.g. the `S → 1` line and the $-\langle b\rangle^2$ level on the Auto
   StoG page, Step 4a). They are appended *after* the data series, so they draw on top; they default
   to the colour `#98a2b3` (`GUIDE_STROKE`), **never consume a palette slot**, and are **excluded
   from the hover search** (Step 9).
   Their CSS class is `series-path series-path--guide`. In
   [`InteractivePlot.css`](../../web_app/frontend/src/components/InteractivePlot.css)
   `.series-path--guide` declares `stroke-dasharray: 7 5`, `stroke-width: 1.3` and `opacity: 0.9`,
   **but the `stroke-width: 1.3` never takes effect**: `.series-path` is declared *later* in the same
   file with `stroke-width: 2` and has identical specificity (0,0,1,0), so the later rule wins.
   Guides therefore draw at **2 units, non-scaling**, dashed `7 5`, at opacity 0.9. This propagates
   into every export, because `figureExport.js::inlineComputedStyles` freezes `getComputedStyle`
   values — the exported SVG/PNG carries `stroke-width:2` on guides too.
2. **Classify measured vs. calculated.** `isExperimental(label)` uses the same `/exp|obs/i`
   test as `rwpColumns` (Step 5a). It matches `Experiment`, `F(Q)_Expt`, `X_ray_exp_renorm` and `I_obs`.
3. **Reorder.** If *both* an experimental and a non-experimental series exist (`paired`), the
   experimental ones are moved first so they are drawn underneath; otherwise the original order is
   kept.
4. **Colour.** `entry.color || palette[index % 8]` with
   `palette = ['#1f6fd6', '#e8590c', '#099268', '#d6336c', '#6741d9', '#66a80f', '#0c8599', '#e67700']`
   and `index` counted over the reordered *data* series only.
5. **Marker flag.** `marker = paired && isExperimental(label)`. Marker series are drawn as hollow
   circles instead of a line (Step 7).

The memo's only dependency is `effectivePlot`, so the assignment is stable while the user toggles
the legend but is recomputed whenever the series list itself changes — see the colour caveat at the
end of this section.

**Code:** `browserData.js` → `isExperimental`, `InteractivePlot.jsx` → `orderedSeries`, `palette`, `GUIDE_STROKE`,
`InteractivePlot.css` → `.series-path`, `.series-path--guide`.

---

### Step 3 — Legend visibility filter (and the label-identity assumption)

**Inputs:** `orderedSeries`, the `hidden` set of labels. **Outputs:** `visibleSeries`.

Each legend chip is an HTML `<button>`; clicking it toggles the series label in a `Set`
(`setHidden`). `visibleSeries = orderedSeries.filter(s => !hidden.has(s.label))`.

Series may start hidden: when the caller supplies `plotData` directly, any entry flagged
`defaultHidden: true` is seeded into `hidden` (used by the Auto StoG page to park the "Measured
(unscaled)" and "Pre-enforcement fit" diagnostics one click away).

**Series identity is the label string, not the column index.** `hidden` is a `Set` of labels, the
legend buttons use `key={series.label}`, and the emitted `<path>` elements use `key={series.label}`
(Step 7). Two series that share a header — common in partials CSVs, or any file with a repeated
column name — therefore toggle together from a single legend chip, collide as React reconciliation
keys, and cannot be told apart in the tooltip. Nothing deduplicates labels: `plot_data()` substitutes
`Series {idx}` only for an *empty* header cell, never for a duplicate one.

**This filter feeds autoscale.** Everything in Step 4 is computed from `visibleSeries` only, so
hiding the measured curve rescales both axes to the calculated curve alone, and *vice versa*.
Hiding a series also changes the wheel-zoom clamp (`baseX`, Step 11). Guide series **do** count
toward the domains, so a guide line that extends past the data widens the axes.

**Code:** `InteractivePlot.jsx` → `visibleSeries`, the `.plot-legend` buttons.

---

### Step 4 — Axis domain selection (autoscale and padding)

**Inputs:** `visibleSeries`, the user zoom state `xDomain` / `yDomain`, an optional
`plotData.initialYDomain`, and the `fullExtent` toggle.
**Outputs:** `domains = { x, y, baseX, baseY }` in data units.

The padding helper is

```js
niceDomain(values):  m = min(finite), M = max(finite)
                     if m === M: m -= 1, M += 1
                     pad = (M - m) * 0.05
                     return [m - pad, M + pad]
```

i.e. a symmetric **5 % of the data range** added on each side:

$$[\,\min_i v_i - 0.05\,\Delta,\; \max_i v_i + 0.05\,\Delta\,],\qquad \Delta = \max_i v_i - \min_i v_i .$$

Degenerate cases: an empty/all-non-finite set returns $[0,1]$; a constant series is first widened to
$[v-1, v+1]$ and *then* padded by 5 % of the widened range, giving $[v-1.1, v+1.1]$.

The x- and y-domains are then chosen as:

- $\mathrm{baseX} = \texttt{niceDomain}$ over the concatenated `x` of all visible series.
- $[x_0, x_1] = \texttt{xDomain}$ if the user has zoomed, else $\mathrm{baseX}$.
- $\mathrm{baseY} = \texttt{niceDomain}$ over the `y` values **of points whose `x` lies inside the
  current x-window**, i.e. over $\{\,y_i : x_0 \le x_i \le x_1\,\}$. If that set is empty the
  fallback is all `y` of all visible series.
- $[y_0, y_1] = \texttt{yDomain}$ (user y-zoom) **else** `plotData.initialYDomain` (a caller-supplied
  default window, used for the Auto StoG low-r zoom; suppressed while `fullExtent` is true) **else**
  $\mathrm{baseY}$.

The in-window filter is implemented as
`series.y.filter((_, index) => series.x[index] >= currentX[0] && series.x[index] <= currentX[1])` —
an **index-based pairing** that assumes `x` and `y` have the same length. Two silent exclusions
follow: for caller-supplied `plotData` (Auto StoG guides, hand-built series) a length mismatch makes
the comparison `undefined >= number`, which is false, so those `y` values drop out of the
y-autoscale; and a NaN `x` fails both comparisons, so its `y` is excluded too. `niceDomain` then
independently drops any non-finite `y` via `Number.isFinite`.

Consequence worth stating plainly: **the y-axis re-autoscales on every x-zoom** unless the user has
explicitly y-zoomed. Panning/zooming in x therefore changes the apparent amplitude of features.
`initialYDomain` is used verbatim — it is *not* padded and *not* rounded to nice numbers.

#### 4a — The Auto StoG guide constants

[`AutoStogPage.jsx`](../../web_app/frontend/src/components/AutoStogPage.jsx) is the only caller that
supplies guides, `defaultHidden` and `initialYDomain`, so its numbers belong here:

| chart | guide series (`role: 'guide'`) | x span | colour |
| --- | --- | --- | --- |
| S(Q) (`variant="wide"`) | `S → 1` at $y = 1$ | `q[0]` → `q[-1]` | default `#98a2b3` |
| S(Q) | `Level <fmt(level,5)>` at $y = $ `guides.level` | `guides.levelWindow` | `#4c7df0` |
| S(Q) | `S(0) FZ target <fmt(s0Target,3)>` | `q[0]` → `min(q[0] + 1.5, q[-1])` (Å⁻¹) | `#0c8599` |
| $G_K(r)$ | `−⟨b⟩² theory`, flat at `level = guides.gkLowR` | `0` → `min(RMAX_DISPLAY = 8, r[-1])` Å | default |
| $D(r)$ | `−4πρ₀⟨b⟩²r theory`, sloped $0 \to$ `drSlope · guideEnd` | `0` → `min(8, r[-1])` Å | default |

The $G_K(r)$ chart is the only one with `initialYDomain`, set to
$[\,2.1\,\ell,\; -3.2\,\ell\,]$ with $\ell = $ `guides.gkLowR` (negative), i.e. an asymmetric window
around the $-\langle b\rangle^2$ level. `defaultHidden: true` is set on `Measured (unscaled)` (S(Q))
and on `Pre-enforcement fit` (both real-space charts).

Two consequences: the guide **labels embed display-rounded numbers** (`fmt(level, 5)`,
`fmt(s0Target, 3)`), so the legend text is itself a rounded quantity, not the working value; and
because guides count toward the domains (Step 3) and the real-space guides start at $r = 0$, the
x-axis of the $G_K(r)$ and $D(r)$ charts is widened to include the origin even when the data start
later.

**Code:** `InteractivePlot.jsx` → `niceDomain`, `domains` (`useMemo`); `AutoStogPage.jsx` →
`sqPlot`, `gkPlot`, `drPlot`, `RMAX_DISPLAY`.

---

### Step 5 — Viewport geometry and the data → pixel affine map

**Inputs:** `domains`, the `variant` prop. **Outputs:** `xScale`, `yScale`, `xInvert`, `yInvert`.

Two fixed viewBoxes, chosen by `variant`:

| variant | $W \times H$ | $L$ | $R$ | $T$ | $B$ | plot area $W_p \times H_p$ |
| --- | --- | --- | --- | --- | --- | --- |
| grid card (default) | 720 × 450 (8:5) | 60 | 18 | 16 | 58 | 642 × 376 |
| `wide` (R-value strip, Auto StoG S(Q)) | 1440 × 320 | 64 | 20 | 18 | 58 | 1356 × 244 |

The `<svg>` is `width: 100%; height: auto` with a CSS `aspect-ratio` that exactly matches the
viewBox (8/5 and 1440/320), so `preserveAspectRatio` never letterboxes and the user-space → CSS-px
map is a single uniform scale $s = W_{\mathrm{CSS}}/W$. The element also carries
`touch-action: pan-y pinch-zoom`: a finger's vertical drag scrolls the page and a pinch zooms it, as
over any other content, and only a drag that starts sideways reaches the chart, which zooms x
(Step 10). Through 0.7.0 it was `touch-action: none`, so every finger drag on a chart zoomed it, and
a phone Dashboard, which is mostly charts, could hardly be scrolled by touch.

The data → user-space map is affine and axis-independent:

$$p_x(x) = L + \frac{x - x_0}{x_1 - x_0}\,W_p, \qquad
p_y(y) = T + H_p - \frac{y - y_0}{y_1 - y_0}\,H_p .$$

The $y$ form is written with the subtraction because SVG $y$ grows downward: $y_0$ maps to the
bottom edge $T + H_p$ and $y_1$ to the top edge $T$. In the code the denominators are written
`(domains.x[1] - domains.x[0] || 1)`, i.e. a zero (or NaN) span is replaced by 1, collapsing the
series onto the left/bottom edge instead of producing NaN geometry.

The inverses, used by every pointer interaction, are

$$x(p_x) = x_0 + \frac{p_x - L}{W_p}\,(x_1 - x_0), \qquad
y(p_y) = y_0 + \frac{T + H_p - p_y}{H_p}\,(y_1 - y_0).$$

Note the inverses carry **no `|| 1` guard** on the span, so with a degenerate domain they return the
domain minimum rather than NaN.

No logarithmic axes exist anywhere in the chart renderer. The R-value plot is "log" only because the
*data* were log-transformed upstream (Step 1c); the axis itself is linear in $\ln\chi$.

**Code:** `InteractivePlot.jsx` → `view`, `plotWidth`, `plotHeight`, `xScale`, `yScale`,
`xInvert`, `yInvert`; `InteractivePlot.css` → `.interactive-plot svg`.

---

### Step 6 — Tick generation ("nice numbers"), tick labels and tick geometry

**Inputs:** a domain $[a,b]$ and a target tick count $n$. **Outputs:** `{ ticks, step }`.

`niceTicks(domain, count = 5)` is the classic 1–2–5 decade algorithm (the default `count = 5` is
never used by the chart — both axes pass an explicit target):

$$\mathrm{raw} = \frac{b-a}{\max(1,n)},\qquad
m = 10^{\lfloor \log_{10}\mathrm{raw}\rfloor},\qquad
\nu = \frac{\mathrm{raw}}{m} \in [1,10)$$

$$\mu = \begin{cases}
1 & \nu < 1.5\\
2 & 1.5 \le \nu < 3\\
5 & 3 \le \nu < 7\\
10 & \nu \ge 7
\end{cases}
\qquad \mathrm{step} = \mu\, m$$

Ticks start at the first multiple of `step` inside the domain,
$t_0 = \lceil a/\mathrm{step}\rceil \cdot \mathrm{step}$,
and are generated by repeated addition while $t \le b + 10^{-6}\,\mathrm{step}$
(the $10^{-6}$ slop admits a final tick that floating-point accumulation would otherwise push just
past $b$). Any tick with $|t| < 10^{-9}\,\mathrm{step}$ is snapped to exactly `0`. If the span is
non-finite or $\le 0$, the result is the single tick $[a]$ with `step = 1`.

Because ticks are produced by accumulation rather than $t_0 + k\cdot\mathrm{step}$, the last tick of a
long axis carries $O(N\varepsilon)$ float drift; this affects only the printed label digits, never
the drawn data.

Target counts (these are *targets*; the realised count is whatever the 1–2–5 step yields):

| axis | grid card | wide |
| --- | --- | --- |
| x | 7 | 11 |
| y | 6 | 4 |

**Tick label text** — `formatTick(value, step, axisMax)`, where
$\mathrm{axisMax} = \max_k |t_k|$ over that axis's ticks so a whole axis shares one unit suffix.
Branch selection uses $\mathrm{magnitude} = \max(|\mathrm{axisMax}|, |v|)$, but the number printed is the
raw $v$, so a small tick on a large axis is printed with the axis's suffix (e.g. a $5\times10^5$
tick on a $2\times10^6$ axis prints `0.5M`):

- $|v| < 10^{-12}$ → `"0"` (this short-circuit runs *before* any `axisMax` logic).
- magnitude $\ge 10^{9}$ or $< 10^{-4}$ → `toExponential(1)` with `e+` collapsed to `e`
  (e.g. `1.2e9` for the large branch, `3.0e-5` for the small one).
- magnitude $\ge 10^{6}$ → $v/10^6$ with an `M` suffix, at `decimalsForStep(step / 1e6)` decimals.
- magnitude $\ge 10^{4}$ → $v/10^3$ with a `k` suffix, at `decimalsForStep(step / 1e3)` decimals.
- otherwise → fixed point at `decimalsForStep(step)` decimals.

**The decimal count is per branch, not global**: the `M` and `k` branches feed `decimalsForStep` the
*rescaled* step, so the suffixed labels keep consecutive ticks distinct; the exponential branch is a
flat one digit regardless of `step`.

`decimalsForStep(step)`: with $e = \lfloor\log_{10}\mathrm{step}\rfloor$, zero decimals when
$e \ge 0$, else $\min(6, -e)$ decimals. It falls back to **2 decimals** when `step` is non-finite or
$\le 0$ — a branch unreachable from `niceTicks`, which always returns a positive step.

**Grid and tick geometry are asymmetric by design.** For each y-tick: a full-width horizontal grid
line (`.plot-grid-line`) from $x=L$ to $x=W-R$, plus a label at $(L-10,\; p_y(t)+4.5)$ with
`text-anchor="end"`. For each x-tick: only a **5-unit** tick stub from $y = T+H_p$ to
$y = T+H_p+5$ (`.plot-tick-mark`), plus a label at $(p_x(t),\; H-36)$ anchored middle. There is no
vertical grid.

**The grid is not clipped.** The `.plot-bg` rect, the grid lines, the tick marks, the tick labels,
the `.plot-frame` border and the axis labels are all emitted *outside* the `<g clipPath=…>` group;
only the series paths and the hover marks are inside it (Step 7). The final tick admitted by the
`step × 1e-6` slop therefore draws its grid line a hair beyond the plot rectangle.

**Axis labels** are rendered by `AxisLabel`, which recognises the pattern `…^{…}…` and emits a
`<tspan baselineShift="super" fontSize="70%">` for the exponent (so `Q (Å^{-1})` renders as
Q (Å⁻¹)). Only one superscript group per label is handled, and the greedy `(.*)` prefix means a
label with two groups renders only the last one as a superscript. The x-label sits at
$(L + W_p/2,\; H-10)$; the y-label at $(18,\; T + H_p/2)$ rotated −90°. Tooltip text uses a
different converter, `labelToText`, which substitutes Unicode superscript glyphs (⁻¹ etc.).

**Code:** `InteractivePlot.jsx` → `niceTicks`, `formatTick`, `decimalsForStep`, `AxisLabel`,
`labelToText`, the `yTicks`/`xTicks` render blocks.

---

### Step 7 — Path construction: clipping, NaN handling, markers, no decimation

**Inputs:** `visibleSeries`, `domains`. **Outputs:** one SVG `path` `d` string per series
(`seriesShapes`, memoised on `[visibleSeries, domains, view…]` so hover re-renders do not rebuild
them).

For each series, in file order:

1. **X-window filter.** A point is skipped if `x < domains.x[0] || x > domains.x[1]`.
2. **Finiteness filter.** A point is skipped if `x` or `y` is not finite (NaN comparisons are false,
   so NaN x survives step 1 and is caught here).
3. **Map** through $p_x, p_y$ of Step 5 and round each coordinate with `toFixed(2)`.
4. **Emit.** Line series become `M x y L x y L x y …`. Marker series become one closed circle per
   point, built from two 180° arcs:
   `M (c_x - r) c_y  a r r 0 1 0 (2r) 0  a r r 0 1 0 (-2r) 0` with $r = 2.8$ user units
   (`MARKER_RADIUS`), filled with `var(--plot-bg)` and stroked in the series colour (a hollow
   circle) at `stroke-width: 1`, non-scaling.

**There is no decimation, no LTTB, no min/max binning, no averaging, and no point budget.** A 2649-
point S(Q) (the size asserted in [`tests/test_backend_api.py`](../../tests/test_backend_api.py)
`test_plot_metadata_and_data_endpoints`) produces a 2649-vertex path. The consequences to be honest
about:

- **Pixel-coordinate rounding is the only quantisation.** Two decimals in user space is
  $0.01/W_p$ of the axis: for a 0–30 Å⁻¹ Q-axis on a grid card that is
  $0.01/642 \times 30 \approx 4.7\times10^{-4}$ Å⁻¹ in x, and $0.01/376$ of the y-range in y.
  Two data points closer than that render at the same coordinate; nothing is *dropped*, the polyline
  just has a zero-length segment. **No feature can be hidden by decimation, because there is none**
  — but a feature narrower than one rendered device pixel can still be invisible on screen, exactly
  as with any un-decimated plot.
- **Non-finite points are bridged, not gapped.** A NaN in the middle of a series does not break the
  polyline: the neighbouring points are joined by a straight segment, so a hole in the data looks
  like a straight interpolation. Nothing in the UI marks this.
- **Edge clipping is by point, not by segment.** Points outside $[x_0,x_1]$ are discarded whole, so
  the segment that would cross the domain boundary is never drawn. After a zoom, the curve therefore
  starts at the first *in-range* sample rather than at the axis, leaving a sub-sample-spacing gap at
  each edge. A `clipPath` (unique per chart instance via `useId()`) additionally crops all series
  and hover marks to the plot rectangle so a y-zoom cannot draw over the axes.
- **Dense marker series merge.** With 2649 experimental points across 642 user units the spacing is
  0.24 units while the marker radius is 2.8 — the hollow circles overlap ~20-fold and read as a
  solid band. This is cosmetic, not numerical.

Line style comes from CSS, not from the data: `.series-path` is `fill: none; stroke-width: 2;
stroke-linejoin/linecap: round; vector-effect: non-scaling-stroke`. `non-scaling-stroke` means the
2-unit stroke is realised as **2 CSS px regardless of how wide the chart is displayed**, so relative
line weight changes with the panel size (and again on export — Step 13). Guides inherit the same
2 px (Step 2), differing only in dash pattern and opacity.

**Code:** `InteractivePlot.jsx` → `seriesShapes`, `MARKER_RADIUS`, the `<g clipPath=…>` block;
`InteractivePlot.css` → `.series-path`, `.series-markers`.

---

### Step 8 — Pointer → user-space coordinates

**Inputs:** a `PointerEvent` (`clientX`, `clientY` in CSS px).
**Outputs:** $(p_x, p_y)$ in viewBox user units.

`pointerToView` uses the browser's own matrix rather than manual arithmetic:

```js
const m = svgRef.current.getScreenCTM();
const p = new DOMPoint(event.clientX, event.clientY).matrixTransform(m.inverse());
```

This is exact for any page zoom, CSS transform, or scroll position; it returns `{x: L, y: T}` if the
ref or the CTM is unavailable. Two clamps keep interactions inside the axes:
`clampPlotX` to $[L,\;W-R]$ and `clampPlotY` to $[T,\;H-B]$.

**Every pixel threshold in the interaction code (the 8-unit drag threshold below) is expressed in
user units, not CSS pixels.** At display scale $s$ a threshold of 8 user units is $8s$ CSS px — about
5.3 CSS px for a grid card rendered 480 px wide, 8 px at 720 px wide, 16 px at 1440 px wide.

**Code:** `InteractivePlot.jsx` → `pointerToView`, `pointerToViewX`, `clampPlotX`, `clampPlotY`.

---

### Step 9 — Nearest-point hover search

**Inputs:** pointer position; `visibleSeries` minus guides. **Outputs:** `hover = { x, px, values[] }`.

The metric is **x-distance in data units only** — not Euclidean, not screen-space, and with no y
term at all:

$$i^\star_{(s)} = \arg\min_{i}\; \big| x^{(s)}_i - \hat{x} \big|, \qquad
\hat{x} = x(p_x)\ \text{from Step 5's inverse.}$$

Because $x \mapsto p_x$ is affine and strictly monotonic, minimising the data-x distance is
equivalent to minimising the screen-x distance; the choice of units does not change the winner.

Details that matter:

- The search is an **independent linear scan per series** (`series.x.forEach`), $O(N)$ per series per
  `pointermove`. No binary search is used even though the x arrays are monotonic in practice, and no
  spatial index is built. For a handful of few-thousand-point series this is imperceptible; for very
  large files it is the dominant hover cost.
- The scan runs over the **full** `series.x` array, including points outside the current x-window.
  With a zoom that excludes all data, the reported point can lie outside the visible axes; its dot is
  clipped away but the tooltip still prints its value.
- **There is no proximity cut-off.** The nearest point is always found, however far the cursor is;
  hovering an empty region snaps to the closest endpoint.
- **Ties go to the lowest index.** The comparison is strictly `distance < bestDistance`, so an exact
  tie keeps the earlier sample.
- **Only drawable points are candidates.** The scan (`plotDomain.js` → `nearestFiniteIndex()`) skips
  every point whose `x` or `y` is not finite — NaN, ±Inf, and the JSON `null` a masked region arrives
  as from Flask (`null - x` would otherwise coerce to `0` and win near the origin). A series with no
  finite point at all is left out of the tooltip; when no visible series has one, there is no hover.
- **Series with different x-grids report different x.** Each series answers with *its own* nearest
  sample, but the crosshair position and the tooltip header x are taken from `values[0]` — the first
  visible non-guide series. If two series are on different grids (e.g. an experimental file and a
  finer calculated grid), the tooltip header shows series 0's x while the other rows show y at their
  own, slightly different x. The tooltip does not display each row's x. The fallback
  `values[0]?.x ?? dataX` (the raw cursor data-x) applies **only** when there is no first series at
  all.
- Guides (`role: 'guide'`) are excluded from the search entirely.
- Hover is cleared when the pointer leaves the SVG (`onPointerLeave`) or moves outside
  $[L,\,W-R]$ horizontally; there is no vertical bound, so hovering over the tick-label strip still
  produces a crosshair. Any press on the SVG clears it too (`startDrag`), and so does a double-click
  (Step 12).
- **A finger has no hover; a tap reads the value.** A touch `pointermove` never searches. A tap (a
  touch press that travels at most `TOUCH_SWIPE_PX` = 16 CSS px across, Step 10) runs the same search
  at the lift point, and the readout stays up: a finger leaves the SVG as it lifts, so a touch
  `pointerleave` does not clear it. The next press on the chart does, including one the browser
  turns into a page scroll, and so does a double tap.

Rendering: a dashed vertical line at $p_x$ of the series-0 match, one filled circle of radius 3.6
user units per series (a group marked `data-export="omit"`, which `figureExport.js` drops from a
saved figure, so a tap's readout is never exported), and an **HTML** tooltip positioned at
$\mathrm{left} = 100\,p_x/W\,\% + 14\mathrm{px}$ (or mirrored to `right` when $p_x > W/2$) so it sits on
the emptier side. Tooltip numbers use `formatNumber`: `toExponential(2)` when $|v|\ge10^6$ or
$0<|v|<0.01$; rounded and locale-grouped when $|v|\ge1000$; otherwise `toPrecision(4)`.

**Code:** `InteractivePlot.jsx` → `nearestHover`, `formatNumber`, the `.plot-tooltip` block.

---

### Step 10 — Drag-to-zoom: rectangle → data range inversion

**Inputs:** pointer-down/move/up in user space. **Outputs:** new `xDomain` and/or `yDomain`.

- `startDrag` rejects a press outside $[L,\;W-R]$ horizontally, tries `setPointerCapture` (failure is
  tolerated), stores `{x0, y0, x1, y1}` all clamped into the plot rectangle, and clears hover.
- `moveDrag` updates `(x1, y1)`; the preview rectangle is drawn at
  $(\min(x_0,x_1), \min(y_0,y_1))$ with size $(|x_1-x_0|, |y_1-y_0|)$.
- `finishDrag` computes the clamped extremes
  $x_{lo}, x_{hi}, y_{lo}, y_{hi}$ and applies **per-axis thresholds of 8 user units**:

$$\mathrm{zoomX} \Leftrightarrow x_{hi}-x_{lo} > 8, \qquad
\mathrm{zoomY} \Leftrightarrow y_{hi}-y_{lo} > 8 .$$

  A genuine box zooms both axes; a thin horizontal swipe zooms x only; a thin vertical swipe zooms y
  only; a click (both below 8) zooms nothing and simply clears the drag.

**A finger selects an x range, never a box.** That is the rule above for the mouse and a pen. For a
touch press (`pointerType === 'touch'`) the drag reaches the chart only when it starts sideways:
`touch-action: pan-y pinch-zoom` (Step 5) hands a vertical start to the browser, which scrolls the
page and sends `pointercancel` (the drag is dropped, nothing zooms), and a second finger to its page
zoom (both pointers cancelled). For a drag the chart keeps:

- `startDrag` sets the rectangle's y-extent to the whole plot, $[T,\,T+H_p]$, and records the press's
  `clientX`; `moveDrag` moves only $x_1$, so the preview is a full-height band.
- `finishDrag` never zooms y. A finger drifts far more than 8 user units: at a phone's 346 CSS px
  chart card, $s = 346/720 \approx 0.48$, so 8 units are 3.8 CSS px, and 1.9 on the `wide` strip, so
  with the box rule nearly every swipe would also squash y into a thin band. y re-fits to the new x
  window instead (Step 4), as after a wheel zoom.
- The press is a swipe when it ends more than `TOUCH_SWIPE_PX` = 16 CSS px across from where it
  started, measured in client pixels so the same finger travel counts on every card size. A swipe
  zooms $\texttt{xDomain} \leftarrow [x(x_{lo}),\,x(x_{hi})]$ when $x_{hi}-x_{lo} > 8$ user units (a
  swipe that ran off the plot edge clamps to less and zooms nothing). Anything shorter is a tap and
  shows the readout (Step 9).

The inversion uses Step 5's inverses evaluated with the **pre-zoom** domain:

$$\texttt{xDomain} \leftarrow [\,x(x_{lo}),\; x(x_{hi})\,], \qquad
\texttt{yDomain} \leftarrow [\,y(y_{hi}),\; y(y_{lo})\,].$$

Note the y swap: screen y grows downward, so the *larger* pixel value $y_{hi}$ is the *smaller* data
value and must become the domain minimum. The resulting domains are exactly the dragged rectangle —
**no 5 % padding and no nice-number rounding is applied to a user zoom**, so the axis limits after a
drag are arbitrary reals and the ticks are re-derived from them by Step 6.

**Interaction-ordering hazard.** The press-time coordinates `drag.x0`/`drag.y0` are captured and
clamped in *user space* at pointerdown, but they are inverted at release through whichever
`xInvert`/`yInvert` closure is current then. A wheel notch during an active drag (Step 11) replaces
`xDomain`, so the release inverts old pixels against a new domain and the resulting window does not
correspond to the rectangle the user saw. Nothing guards against this.

There is no limit on how far in one may zoom, and no pan gesture.

**Code:** `InteractivePlot.jsx` → `TOUCH_SWIPE_PX`, `startDrag`, `moveDrag`, `finishDrag`, the
`.zoom-selection` rect; `InteractivePlot.css` → `touch-action`.

---

### Step 11 — Wheel zoom (x only)

**Inputs:** a `wheel` event with ctrl or ⌘ held (a trackpad pinch arrives as one). **Outputs:** a
new `xDomain`.

A plain wheel (neither ctrl nor ⌘) is not handled: it scrolls the page, as over any other content.
The Dashboard is a grid of charts, and a chart that took the plain wheel would trap the page scroll
under the pointer. With ctrl or ⌘ held, `zoom(event)` calls `preventDefault()`, so the browser does
not zoom the page, and rescales the **x-domain only**, anchored at the pointer. With
$u = (\mathrm{clampPlotX}(p_x) - L)/W_p$ the pointer's fraction of the plot width and
$c = x_0 + u\,(x_1 - x_0)$ the value under it,

$$\Delta' = (x_1 - x_0)\cdot f,\qquad
f = \exp\big(\mathrm{clamp}(s,\ -\ln 1.22,\ \ln 1.22)\big),\qquad
s = \begin{cases} \Delta_{\mathrm{wheel}}/100 & \text{pixel deltas}\\
\mathrm{sign}(\Delta_{\mathrm{wheel}})\,\ln 1.22 & \text{line or page deltas}\end{cases}$$

$$\texttt{xDomain} \leftarrow \big[\max(\mathrm{baseX}_0,\; c - u\,\Delta'),\;
\min(\mathrm{baseX}_1,\; c + (1 - u)\,\Delta')\big]$$

applied only if the resulting span exceeds $10^{-9}$. $\Delta_{\mathrm{wheel}} > 0$ zooms out.

The listener is native, `addEventListener('wheel', …, { passive: false })` in an effect keyed on the
plot being on screen, and calls the latest `zoom` through a ref. React registers `onWheel` as a
passive listener, where `preventDefault()` is ignored (Chromium logs "Unable to preventDefault
inside passive event listener invocation"); through 0.7.0 that made every wheel over a chart both
scroll the page and zoom the chart.

Honest details:

- A notched mouse wheel ($|\Delta_{\mathrm{wheel}}| \ge 20$ px, or a line/page delta) zooms by
  exactly 1.22 out or 1/1.22 in, so a zoom-out undoes a zoom-in at the same pointer (up to
  round-off and the clamp below).
- A trackpad pinch arrives as many ctrl + wheel events with small pixel deltas. Chromium reports a
  pinch of scale $k$ as $\Delta_{\mathrm{wheel}} = -100\ln k$, so the span follows the fingers
  ($\Delta' = \Delta/k$). Each event applies to the latest range (a functional state update), so
  events that arrive before the chart re-renders compose instead of being lost, and the anchor keeps
  many small steps from panning. A pinch a browser reports as `gesture*` events (WebKit's own)
  rather than ctrl + wheel is not handled.
- The clamp is applied to each endpoint independently against `baseX` (the padded full extent of the
  *visible* series). Zooming out near an axis end therefore produces an asymmetric window rather than
  re-centring, and the zoom-out limit is the un-zoomed extent — you cannot wheel out past the data.
- The wheel never touches y. Because `yDomain` stays null until the user drags a y-box, the y-axis
  re-autoscales to the new x-window on every wheel step (Step 4).
- `zoom` clears **neither** an in-progress `drag` nor the `hover` state; see the hazard in Step 10.

**Code:** `InteractivePlot.jsx` → `wheelZoomFactor`, `zoom` and the native `wheel` listener.

---

### Step 12 — Reset, double-click, and view-state lifetime

- The **Reset zoom** chip appears whenever `xDomain`, `yDomain`, or `fullExtent` is set, and clears
  all three.
- **Double-click** always clears `xDomain` and `yDomain`. Additionally, when the chart was supplied
  with an `initialYDomain` *and* was already at its default view, it toggles `fullExtent`, i.e. it
  switches between the caller's preferred y-window and the full 5 %-padded data extent. Without an
  `initialYDomain` a double-click is a plain zoom reset. It also clears the hover, whose crosshair
  was placed in the old range (a mouse's returns on its next move). A double tap is a double-click:
  the chart's `touch-action` excludes the browser's double-tap zoom, so the browser sends
  `dblclick`.
- When a *new* `plotData` object arrives (static mode / Auto StoG), the component resets `hidden`
  (re-seeded from `defaultHidden`), `xDomain`, `yDomain`, `hover`, `drag`, and `fullExtent` during
  render, using React's "adjust state when a prop changes" pattern rather than an effect.
- **In Flask mode the reset is asymmetric.** The corresponding branch runs after a successful fetch
  when `file.path` changed, and it resets `hidden`, `xDomain`, `hover` and `drag` but **omits
  `setYDomain(null)` and `setFullExtent(false)`**. A y-zoom therefore survives a switch to a
  different file, and the new file is drawn into the previous file's y-window. This is a real
  inconsistency between the two modes, not a documented design choice.
- `refreshKey` normally uses the file's `"<modified>:<size>"`. For χ² it covers every log
  in the run. The browser shares the read for that version. A new version makes the
  server read and parse the files again (Step 16).

**Code:** `InteractivePlot.jsx` → the `onDoubleClick` handler, the `plotData !== lastPlotData`
render-time reset, the fetch `useEffect`; `Dashboard.jsx` → `renderPlotBody` (passes `refreshKey`).

---

### Step 13 — Export path: SVG serialisation and PNG rasterisation

All figure export lives in
[`figureExport.js`](../../web_app/frontend/src/figureExport.js). Charts offer two formats
(`CHART_SAVE_OPTIONS = png | svg`) through the shared
[`SaveMenu.jsx`](../../web_app/frontend/src/ui/SaveMenu.jsx) badge (which saves immediately when
only one format is offered, otherwise opens a small menu that closes on outside-pointerdown or
Escape).

**13a — Clone and freeze styles.** `standaloneSvg(svgElement)`:

1. Reads the nominal size from `svgElement.viewBox.baseVal` → 720 × 450 (or 1440 × 320), falling back
   to `clientWidth/clientHeight` and finally to 720 × 450.
2. `cloneNode(true)`.
3. `inlineComputedStyles(source, clone)` walks both trees in lockstep over `.children` and, for each
   node **including the root `<svg>` itself**, copies `window.getComputedStyle(source)` values for
   exactly these 16 properties onto the clone's `style` attribute: `fill, fill-opacity, stroke,
   stroke-width, stroke-dasharray, stroke-linejoin, stroke-linecap, opacity, font-family, font-size,
   font-weight, font-style, letter-spacing, text-anchor, font-variant-numeric, vector-effect`.
   This is what makes the file self-contained: the charts are styled through external CSS classes and
   CSS custom properties (`var(--plot-bg)`, `var(--accent)`), and the computed value resolves those to
   literal colours. **Any presentation property not on that list is silently dropped** (e.g.
   `stroke-opacity`, `paint-order`, `dominant-baseline`, filters). The recursion walks `.children`
   only — it assumes the clone is structurally identical (true for `cloneNode(true)`) and never
   touches text nodes.
4. Adds the legend strip (`legendStrip`): the entries of the chart's `.plot-legend` that are not
   hidden, with their on-screen names, colours, order and swatch kinds, as rows of 22 units plus 4
   units of padding *above* the figure. The viewBox becomes `0 −h W H+h`, so no coordinate of the
   figure changes. Rows start at the plot area's left edge and wrap at its right edge; a name wider
   than the plot area is shortened with "…". Text is measured in the page's font with
   12 % to spare for another font. A chart that shows no legend entry gets no strip.
5. Stamps `xmlns`, `width`, `height` attributes. **`width`/`height` are the viewBox numbers**, so the
   exported SVG's intrinsic size is 720 × 450 (or 1440 × 320) CSS px, plus the strip ($h$ = 26 for one
   row), regardless of how large the
   chart was on screen. This is the fact the line-weight argument in item 5 of "Screen vs. export"
   rests on.

Two further properties of the clone: it keeps its `class` attributes (harmless, since no stylesheet
travels with it and every visual property is already inlined), and it keeps its
`clip-path="url(#plot-clip-…)"` reference. That reference resolves because `<defs>` is cloned with
it, but the id is only unique **within one page** (`useId()`), so two exported figures pasted into a
single host document can collide on the id.

**13b — SVG file.** `svgToSvgString` runs `XMLSerializer().serializeToString(clone)`, removes the
characters XML 1.0 does not allow (`serializeFigure`, also for the PNG: a control character in a column
header would make the file unreadable) and prefixes
`<?xml version="1.0" encoding="UTF-8"?>`. Saved as `<run>_<title>.svg` (13d) with MIME
`image/svg+xml;charset=utf-8`. This is **true vector output** — the same coordinates, to the same
two decimals, as on screen. No background rectangle is added beyond the chart's own `.plot-bg` rect,
so the margins are transparent.

**13c — PNG file.** `svgToPngBlob(svgElement, { scale = 2, background = '#ffffff' })`:

1. Serialise the styled clone and wrap it in a
   `data:image/svg+xml;charset=utf-8,<encodeURIComponent(...)>` URL. `encodeURIComponent` typically
   inflates the payload 2–3×, and this is the practical size ceiling of the PNG path: a chart with
   very long path data can exceed the browser's data-URI limit, and the failure surfaces as the
   `Could not rasterize the figure` rejection below.
2. Load it into an `Image`; a load error rejects with `Could not rasterize the figure`.
3. Create a canvas of $\lfloor W\cdot\mathrm{scale}\rceil \times \lfloor H\cdot\mathrm{scale}\rceil$ —
   **1440 × 900** for a grid card, **2880 × 640** for a wide strip, at the default `scale = 2`, plus
   twice the legend strip's height (1440 × 952 and 2880 × 692 with one row).
4. Fill it with opaque `#ffffff` **first**, then `drawImage(image, 0, 0, canvas.width, canvas.height)`.
   Because the fill precedes the draw, the chart's own `.plot-bg` rect composites *over* white rather
   than replacing it. The four-argument `drawImage` stretches the image to the whole canvas box; this
   is distortion-free only because the canvas is exactly `viewBox × scale` in both dimensions.
5. `canvas.toBlob(…, 'image/png')`; a null blob rejects with `Could not encode the figure`.

Both rejection messages reach the page's **Problems section**: inside a page, `InteractivePlot.jsx::saveFigure`
lets the rejection through to `SaveMenu`, which lists it as *Save · <chart title>* until the same save
succeeds (a rejection with no message reads "Could not save the figure"). The chart stays on screen.
Outside a page scope (a chart rendered alone) it falls back to a one-line danger banner under the
plot toolbar, cleared by the next save.

**The chart PNG resolution is fixed by the viewBox and `scale`, not by the browser window and not by
`window.devicePixelRatio`.** `devicePixelRatio` is never consulted on the chart path; the exported
raster is identical on a 1× and a 3× display. `scale` is a parameter but no caller overrides it, so
**2× is the effective constant** for charts. (The 3× export in this codebase belongs to the
canvas-based KDE/3D panels — Step 15.)

**13d — Filenames.** `sanitizeFilename(name)` strips `^{…}` braces down to the exponent text,
replaces every run of characters outside `[A-Za-z0-9_.-]` with `_`, trims leading/trailing
underscores, and falls back to `figure`. Because JS `\w` is ASCII-only, `Å`, `χ` and `µ` are
replaced by `_`, so filenames are always ASCII-safe. For a chart, `runFilename`
([`figureNames.js`](../../web_app/frontend/src/figureNames.js)) puts the run's name first
(`GTS_250K_F_Q.png`): the stem of the RMCProfile output file the chart draws (`figureRun`, the same
reader as Step 3 for logs and CSVs, then `_Xray_PDF_Dummy<n>.csv` and other charted `_PDF….csv`
files, with the first log for the χ² history), which `InteractivePlot` states as `data-figure-run`.
Each part is cut at 90 characters, a leading dot is dropped, and a Windows device name (`con`, …)
gets a leading `_`. A chart of no run file (Bond Geometry, Auto StoG) and the canvas panels have no
run prefix.

`dashboardFigureNames` assigns each CSV one name for both save buttons, including hidden charts
in the comparison. `InteractivePlot` puts it on the chart as `data-figure-name`.

- X-ray PDFs keep `Xray_` before the chart title, even when saved alone. For example,
  `box_Xray_PDF1.csv` gives `box_Xray_PDF1` and `box_Xray_PDF_Dummy1.csv` gives `box_Xray_Dummy1`.
- Other unique names keep the chart title. Bragg figures always keep the bank, as in `MIX_BRAGG`
  and `MIX_BRAGG_2`.
- If names coincide without regard to case, the charts with that title and its numbered variants
  use the file ending after the run name, without `.csv`. For example, two xPDFs give
  `MIX_FT_XFQ2` and `MIX_FT_XFQ3`. Two EXAFS Q charts give `MIX_EXAFS-A_Q_OUTPUT` and
  `MIX_EXAFS-B_Q_OUTPUT`. A shared F(Q) title gives `MIX_FQ1`, `MIX_FQ2` and `MIX_SQ1`.
  A CSV with no title also uses its file ending.
- `distinctNames` numbers any remaining repeats as in Step 14. The χ² history keeps its title.

**13e — Download.** `downloadBlob` creates an object URL, clicks a synthetic `<a download>`, removes
it, and revokes the URL on the next tick.

**Code:** `figureExport.js` → `standaloneSvg`, `inlineComputedStyles`, `STYLE_PROPS`,
`legendStrip`, `svgToSvgString`, `svgToPngBlob`, `loadImage`, `saveSvgAsPng`, `saveSvgAsSvg`, `saveSvgFigure`,
`sanitizeFilename`, `downloadBlob`; `InteractivePlot.jsx` → `saveFigure`.

---

### Step 14 — "Save all figures" → one ZIP

**Inputs:** the live DOM of the dashboard page. **Outputs:** `<run>_figures-png.zip` or `<run>_figures-svg.zip` (no
prefix when the figures belong to several runs, or one of them names no run).

`Dashboard.jsx` → `handleSaveAllFigures(format)` queries the page root for every `[data-figure-card]`, takes
its `.interactive-plot svg` node and its `.ui-card__title` text as a fallback name, and hands the list
to `saveSvgFiguresAsZip`. A `savingAll` flag guards re-entry. A rejection (for example
`Could not rasterize the figure` from one PNG entry) is listed in the page's Problems section as
*Save · All figures* ("Could not save the figures" when it carries no message) until the same save
succeeds or another run folder opens (outside a page scope: a banner under the "Loaded N plot files"
header). Selection and naming rules:

- **A card with no `.interactive-plot svg` is skipped entirely** — a still-parsing card, or one
  showing a parse error, contributes nothing to the archive.
- The fallback name is `figure-<n>`, where `n` counts only the cards that actually yielded an SVG,
  not the card's position on the page.
- Because it reads the *live* nodes, each chart is exported **in its current zoom and legend state**;
  the R-value strip is included only when the panel is expanded; and charts hidden via the
  "Loaded N plot files" panel are excluded (they are not rendered).

`saveSvgFiguresAsZip` names each figure as in 13d and numbers repeats (`distinctNames`): the first
figure of a name keeps it, and a repeat gets the first of `_2`, `_3`, … that no other figure has, so a
figure whose own title ends in `_2` is never lost. Names are compared without case. It then encodes each figure (`TextEncoder` for SVG, `svgToPngBlob` at the
default 2× for PNG) and calls `buildZip`.

**Performance and memory, honestly:** the PNG entries are produced **sequentially** with `await`
inside the loop — N full rasterisations one after another, each allocating a complete
`viewBox × 2` canvas — and `buildZip` allocates **one `ArrayBuffer` sized to the entire archive**, so
the whole ZIP is materialised in memory before the download starts. That is the practical limit on
"save all" for a dashboard carrying many large charts.

[`zipArchive.js`](../../web_app/frontend/src/zipArchive.js) → `buildZip(entries)` is a dependency-free
writer: local file headers (signature `0x04034b50`, version-needed 20, general-purpose flags 0),
**compression method 0 = store (no compression)**, CRC-32 over each entry (standard reflected
polynomial `0xEDB88320`, table built once), a central directory, and an EOCD record. Its limits:

- Last-mod time and date are both written as **0**, which is not a legal DOS date; extractors render
  it inconsistently (1979-11-30 is common, not 1980-01-01).
- **General-purpose flag bit 11 (the UTF-8 filename flag) is not set**, although the names are
  encoded with `TextEncoder` (UTF-8). This is harmless only because `sanitizeFilename` guarantees
  ASCII names — that dependency is load-bearing.
- The EOCD entry counts and the filename-length fields are `uint16`, so the archive is capped at
  **65535 entries**, and sizes/offsets are `uint32` (not ZIP64), so it tops out at 4 GiB.
- It writes no directory entries.

**Code:** `Dashboard.jsx::handleSaveAllFigures`, `figureExport.js::saveSvgFiguresAsZip`,
`zipArchive.js::buildZip`, `zipArchive.js::crc32`.

---

### Step 15 — Canvas figures: device pixel ratio, the 3× export, and colormaps

Two pages render to `<canvas>` rather than SVG, so they export as PNG only. They are **not** the same
machinery and are described separately. Their science is documented in the KDE/3D sections; what
belongs here is the geometry of drawing and saving them.

#### 15a — `StructurePage.jsx` (KDE slice, Slab-In-Cell, folded-unit-cell 3D)

[`StructurePage.jsx`](../../web_app/frontend/src/components/StructurePage.jsx) owns
`PANEL_SAVE_OPTIONS = [{ id: 'png', hint: '1×' }, { id: 'png3x', hint: '3×' }]`, the two 2D panels,
`save2dPanel`, `makePlaneMapper` and the LUT heatmap. Everything in this subsection is
`StructurePage.jsx` only.

**Live canvas sizing.** Each 2D panel measures its CSS box with `getBoundingClientRect()`, floors it,
clamps it to a minimum (**320 × 260** CSS px for the KDE slice, **220 × 260** for the slab), reads
`dpr = window.devicePixelRatio || 1`, sets the backing store to $W_c\!\cdot\!dpr \times H_c\!\cdot\!dpr$,
and applies `ctx.setTransform(dpr,0,0,dpr,0,0)` so all drawing code works in CSS units. A
`ResizeObserver` bumps a `sizeTick` so the panel is redrawn crisp once layout settles.

**Native PNG export** calls `canvas.toBlob` on that live element, so its pixel dimensions are
$W_c\!\cdot\!dpr \times H_c\!\cdot\!dpr$ — i.e. **the native PNG size depends on the user's display**.

**3× PNG export** (`save2dPanel(..., format='png3x')`) does not upscale pixels: it re-measures the
element, allocates an offscreen canvas of $3W_c \times 3H_c$, sets `ctx.setTransform(3,0,0,3,0,0)`,
and **re-runs the same draw function**, so vector content (outlines, contours, text) is genuinely
re-rasterised at 3×.

**Canvas plane mapping.** `makeProjectedPlane(u⃗, v⃗, uvPoints)` + `makePlaneMapper(plane, W_c, H_c,
padding = 18)` is a **two-stage** map, not a single axis-aligned fit. Given plane fractional
coordinates $(u_f, v_f)$ and the plane's Cartesian basis vectors $\vec u, \vec v$ (Å, obtained from
the fractional slice directions through the unit-cell vectors):

$$\text{(1) projection:}\qquad x = u_x u_f + v_x v_f,\qquad y = u_y u_f + v_y v_f$$

$$\text{(2) padded uniform fit:}\qquad
k = \min\!\left(\frac{W_c - 2\cdot 18}{\Delta x},\; \frac{H_c - 2\cdot 18}{\Delta y}\right)$$

$$p_x = \frac{W_c - k\,\Delta x}{2} + (x - x_{\min})\,k,\qquad
p_y = \frac{H_c - k\,\Delta y}{2} + (y_{\max} - y)\,k$$

where $\Delta x = x_{\max}-x_{\min}$ and $\Delta y = y_{\max}-y_{\min}$ are the spans of the
**projected polygon bounds** computed by `makeProjectedPlane` over `planePolygon` — *not* the spans
of $u_f$ and $v_f$. Stage (1) is what makes the map a general linear projection: for a skewed
(non-orthogonal) cell the plane axes are not perpendicular on screen, and the drawn cell outline is a
parallelogram. Guards: `makePlaneMapper`'s own `spanX`/`spanY` fall back to `1` when zero (`|| 1`).
The mapper computes no aspect ratio; separately, `makePlane` (line 139) and `makeProjectedPlane`
(line 159) each store an `aspect = Δx / max(Δy, 1e-9)`, and it is `makeProjectedPlane`'s that
`slicePanelGeometry` (line 531) reads back as `planeAspect` (line 535) and `sideAspect` (line 540)
and hands to the panels' CSS `--panel-aspect` custom property — `planeAspect` for the KDE-slice panel
(line 1321), `sideAspect` for the "Slab In Cell" panel (line 1351), and `Math.max(planeAspect, 1)`
for the "Folded Unit Cell" 3D panel (line 1364), which clamps a taller-than-wide plane back to at
least square. A layout quantity, not part of the point map.

`invert(p_x, p_y)` undoes both stages: first the algebraic inverse of the offset/scale
($x = (p_x - \mathrm{offset}_x)/k + x_{\min}$, $y = y_{\max} - (p_y - \mathrm{offset}_y)/k$), then a 2×2
determinant solve back to $(u_f, v_f)$ with $\det = u_x v_y - v_x u_y$, returning $(0,0)$ when
$|\det| < 10^{-12}$. This is what the slab drag handler uses.

**Heatmap drawing** (`drawKdeSlice`). The heatmap branch runs **only** when
`density && grid > 0 && kde.vmax > kde.vmin`; otherwise no heatmap is drawn at all and the panel
shows a short text instead (structure.md, "An empty canvas says why"). A perfectly flat density field therefore
renders **empty, not uniform**. When it does run:

1. `span = vmax - vmin || 1`; each cell is normalised, quantised to the 256 LUT levels with
   `Math.max(0, Math.min(255, Math.round(normalized * 255)))`, and written into a `grid × grid`
   `ImageData` with **alpha forced to 255** for every cell.
2. `ctx.imageSmoothingEnabled = true`, then the projected cell outline is used as a `ctx.clip()`
   path.
3. The unit-square placement is an explicit matrix built from `mapper.map` of the extent corners:
   `ctx.transform(uEdge.x-origin.x, uEdge.y-origin.y, vEdge.x-origin.x, vEdge.y-origin.y, origin.x,
   origin.y)` with `origin = map(xMin,yMin)`, `uEdge = map(xMax,yMin)`, `vEdge = map(xMin,yMax)`,
   followed by `drawImage(off, 0,0,grid,grid, 0,0,1,1)`.
4. Contour polylines (when enabled) are stroked **over** the smoothed image at `lineWidth = 1` in the
   theme contour colour, then the cell outline is stroked in the theme border colour.

**So the on-screen heatmap is bilinearly interpolated from the KDE grid, not shown at native grid
resolution** — the one place in this section where the renderer smooths data.

**3D view.** The live three.js renderer uses `renderer.setPixelRatio(Math.min(window.devicePixelRatio,
2))` — **capped at 2** — and is created with `preserveDrawingBuffer: true` so the frame stays
readable. `captureModelBlob(3)` sets `renderer.setPixelRatio(3)`, calls `setSize(w, h, false)`,
re-renders, captures with `toBlob`, then restores the previous ratio, re-sizes and re-renders.

#### 15b — `PcaKdePage.jsx` (WebGL only)

[`PcaKdePage.jsx`](../../web_app/frontend/src/components/PcaKdePage.jsx) has **no 2D slice or slab
canvas, no `save2dPanel`, and no `PANEL_SAVE_OPTIONS`**. Its own constant is
`SAVE_OPTIONS = [{ id: 'png', label: 'Standard PNG', hint: '1×' }, { id: 'png3x', label: 'High
quality PNG', hint: '3×' }]` — the same two ids, different labels. `saveMainView(format)` operates on
the three.js renderer canvas: the standard path re-renders and calls `saveCanvasAsPng` on
`renderer.domElement` (again relying on `preserveDrawingBuffer`); the `png3x` path reads the current
size, sets `setPixelRatio(3)`, `setSize(size.x, size.y, false)`, re-renders, `toBlob`s, then restores
the previous ratio and re-renders. There is no offscreen 2D re-draw anywhere on this page.

**Its live pixel ratio is uncapped**: `renderer.setPixelRatio(window.devicePixelRatio || 1)`.

#### 15c — What "3×" actually means

The **3× export is absolute** (3 × the CSS size) on both pages, while the **native export is
display-dependent and page-dependent**:

| page | live pixel ratio | native PNG | "3×" PNG | ratio of the two |
| --- | --- | --- | --- | --- |
| `StructurePage.jsx` 2D panels | `dpr` | $W_c\,dpr \times H_c\,dpr$ | $3W_c \times 3H_c$ | $3/dpr$ |
| `StructurePage.jsx` 3D | $\min(dpr, 2)$ | $W\min(dpr,2)$ | $3W$ | $3/\min(dpr,2)$ — never below 1.5 |
| `PcaKdePage.jsx` 3D | $dpr$ (uncapped) | $W\,dpr$ | $3W$ | $3/dpr$ |

So on a 2× display the "3×" file is only 1.5× the native one everywhere; on a 3× display it equals
the native file on `PcaKdePage` but is still 1.5× on `StructurePage`'s 3D view because of the
$\min(dpr,2)$ cap.

#### 15d — Colormaps

[`colormaps.js`](../../web_app/frontend/src/colormaps.js) holds **5-anchor piecewise-linear RGB ramps**
named `viridis`, `magma`, `seismic`, `reds`, `greys`, baked once into a 256-entry
`Uint8ClampedArray` LUT and cached per name. For LUT index $i$: $t = i/255$, $\sigma = 4t$, lower
anchor $\lfloor\sigma\rfloor$, upper anchor $\min(4, \lfloor\sigma\rfloor + 1)$, and each channel is
linearly interpolated by $\sigma - \lfloor\sigma\rfloor$.

Honest qualifications:

- `viridis`, `magma`, `seismic` and (loosely) `reds` are 5-anchor samples of the matplotlib maps of
  the same name — **not** the published 256-entry tables, so a figure using them is not
  byte-identical to a matplotlib render.
- **`greys` is not matplotlib `Greys`.** The anchors run
  `[12,13,15] → [70,74,80] → [130,136,144] → [195,200,207] → [245,247,250]`, i.e. **dark → light**
  (matplotlib `Greys` runs white → black, so this is closer to `Greys_r`) and slightly **blue-tinted**
  rather than neutral. A reader who assumed a matplotlib-equivalent ramp would read the density scale
  backwards.
- An **unrecognised colormap name silently falls back to `viridis`** (`ANCHORS[name] ||
  ANCHORS.viridis`) and is cached under the unrecognised name.
- The `upper` anchor is clamped to the last anchor, so $t = 1$ interpolates the last anchor against
  itself with `frac = 0`.
- The LUT is a `Uint8ClampedArray`, so every interpolated channel is **rounded to an integer**
  (ties-to-even) — a second quantisation on top of the 256 levels.
- Two consumer entry points, with different responsibilities:
  `getLut(name)` returns the raw table (used by `StructurePage.jsx::drawKdeSlice`,
  `PcaKdePage.jsx` and `orientationSphere.js::colorbarGradient`), and the caller does its own
  normalisation and clamping; `sampleColormap(name, v)` maps one value by
  `clamp(round(v · 255), 0, 255)` — it **clamps but does not normalise**, so out-of-range inputs
  saturate at the ends and callers must map their data into $[0,1]$ themselves (`PcaKdePage.jsx`
  does exactly that with `t < 0 ? 0 : t > 1 ? 1 : t`).

**Code:** `StructurePage.jsx` → `PANEL_SAVE_OPTIONS`, `save2dPanel`, `captureModelBlob`,
`drawKdeSlice`, `drawSlab`, `makeProjectedPlane`, `makePlaneMapper`;
`PcaKdePage.jsx` → `SAVE_OPTIONS`, `saveMainView`; `colormaps.js` → `ANCHORS`, `buildLut`, `getLut`,
`sampleColormap`; `figureExport.js` → `canvasToPngBlob`, `saveCanvasAsPng`.

---

### Step 16 — The matplotlib path (`plots.py`) and the metrics

[`rmc_toolkits/plots.py`](../../rmc_toolkits/plots.py) is the **package-API** figure path —
`make_plot()` / `plot_to_png()`, re-exported from `rmc_toolkits/__init__.py` — exposed over HTTP as
`GET /api/plot` (PNG) and `GET /api/plot/metadata` (JSON). It is a *separate* renderer from the
interactive chart and agrees with it only in what data it reads. As noted in the intro, no console
script uses it (`rmc-autoscale` is the only one, and it never imports matplotlib), and its PNG
endpoint has no live consumer in the shipped UI.

#### 16a — `detect_plot_kind(path)` and its precedence

Classification is by **file name**: the table of endings and the two looser rules of
[Step 2](#step-2--classify-each-file-detect_plot_kind), tested on `Path(path).name`. Here `stog` is a set
membership test, `name in {"scale_ft.gr", "scale_ft.sq", "scale_ft_rmc.fq"}`. A name with no kind
gives `None`, and `/api/plot/data` answers **400**.

The JS counterpart is `browserData.js::detectPlotKind`, and the Python side is pinned by
[`tests/test_plots.py`](../../tests/test_plots.py) `test_detect_plot_kind_for_supported_outputs` and
`test_plot_kind_follows_the_ending_not_the_run_name`.
**The two detectors agree on every rule except `stog`:** Python accepts only the three legacy exact
names above, while the browser accepts *any* file with a `.gr`, `.sq` or `.fq` extension,
case-insensitively (`/\.(gr|sq|fq)$/i`). The browser therefore *classifies* as `stog` a set of
`.gr`/`.sq`/`.fq` files for which Flask returns **400 `Unsupported plot file type: <name>`**
(`app.py` → `plot_data()`). **Neither runtime charts them**: `Dashboard.jsx`'s
`isDashboardPlotFile` drops every `stog` file before any metadata or parse call (Step 2), and
`readAndParseLocalPlotFile` / `plotDataFromText` / `plotMetadataFromFile` have no other production
caller — a `grep` across `web_app/frontend/src` finds only `Dashboard.jsx` and
[`__tests__/browserData.test.js`](../../web_app/frontend/src/__tests__/browserData.test.js). The
classification difference is observable only in the run diagnostics — `plotFileCount` counts every
file with a truthy `plotKind`, `stog` included — never in a chart.

#### 16b — The figure builders

- `_series_plot()` **raises `ValueError` when the file has fewer than 2 numeric columns**. Otherwise
  it builds `plt.figure(figsize=(6.75, 4.05))` (inches) with one `ax.plot` per CSV column index
  `1 ≤ idx < len(series.data)` against column 0, all at `lw=1.0, alpha=0.65` — i.e. **every curve is
  65 % opaque**, so overlapping curves blend, unlike the opaque browser strokes. A header row with
  more labels than data columns therefore silently drops the extra labels (the JSON API mirrors this
  and substitutes `Series {idx}` for a *blank* header cell). Legend `loc=1` (upper right),
  `fontsize=9`, `frameon=False`; axis labels at 11 pt; `fig.suptitle(title, fontsize=14)`.
  $R_\mathrm{wp}$ is computed here only when `calculate_rwp` is set *and* the file has ≥ 3 columns.
- `_chi_plot()` plots `chi_history_ln(chi_r)` $=\ln\max(\chi^2, 10^{-12})$ against the log-row
  index, with non-finite rows left as `NaN` gaps — the same clamp as the interactive path — over the
  concatenated sibling logs of Step 1c. Title and legend come from `chi_history_labels()`: the last
  `.log` column's own header (`χ² history: X_ray_(R)1` in the demo), never "R-value". It returns the
  metric `final_chi_r = float(chi_r[-1])`, the **raw, un-logged** last value. The dashboard and the
  static path report the same quantity. (Before 0.6.0 it plotted an unclamped `np.log(chi_r)`.)
- `_stog_plot()` uses `figsize=(6.75, 4.725)` and a single **opaque** red curve (`alpha=1.0,
  color="r"`). Its dashed black horizontal reference is `ax.hlines(y, data[0][0], data[0][-1],
  ls="--", lw=0.5, color="black")` with $y = 0$ for `.fq` and $y = 1$ otherwise — spanning the
  **first and last x samples**, not the axis limits. It emits **no `fig.suptitle`**: the only text
  identifying the file is the legend label.
- Titles and y-labels come from `series_titles()`, the port of the browser's `seriesTitles()`:
  `*_FQn.csv` / `*_SQn.csv` are titled by the function the headers (else the file name) name —
  `F(Q)`, with `#n` for dataset $n>1$, and no radiation claimed; `*_PDFpartials.csv` is
  `Partial g(r)` with y-label `g(r)`; `npdf` takes its title from `path.stem.split("_")[-1]` and
  additionally reports `pdf_index` from `parsers.pdf_index`, the filename regex `PDF(\d+)\.csv$`
  (default 0, matching the JS `pdfIndex`).
- The `xray_sq` and `neutron_sq` branches label the x-axis `Q (Å⁻¹)` and `bragg` `ToF (µs)` or
  `Q (Å⁻¹)` (`bragg_is_tof()` on the first header), with the `series_titles()` y-label — the
  interactive chart's strings of Step 1a. Before 0.6.0 they passed the raw first CSV header as the
  x-label and left the y-label at `"data"`.
- `plot_to_png(result, dpi=150)` writes with `bbox_inches="tight"`, so the raster is
  $6.75\times150 = 1012$ px wide *before* the tight crop trims whitespace; the final pixel size is
  therefore layout-dependent and not a fixed number.

#### 16c — Cost of the JSON endpoint

`/api/plot/data` calls `make_plot(path)` purely to obtain `title` and `metrics`, then immediately
`close_plot()`s it. **The interactive endpoint therefore builds and discards a complete matplotlib
figure on every request**, and there is no server-side cache: each Live Data `refreshKey` change
re-reads and re-parses the whole file (and re-globs the sibling logs, for R-value).

#### 16d — Where it differs from the browser chart

| | browser SVG chart | matplotlib PNG |
| --- | --- | --- |
| axis limits | explicit 5 % padded `niceDomain`, or the user's zoom | matplotlib autoscale (the code sets no `set_xlim`/`set_ylim`), padded by the `axes.xmargin`/`axes.ymargin` rcParams — 0.05 in a default install; `plots.py` sets **no** rcParams |
| ticks | 1–2–5 `niceTicks`, target 7/6 (or 11/4) | matplotlib's own `MaxNLocator` |
| curve opacity | opaque, including guides (Step 2) | `alpha=0.65` on every series **except** `_stog_plot`, which is opaque (`alpha=1.0`) |
| markers | hollow circles for `*exp*` series when paired | none; all series are lines |
| R-value log | $\ln\max(\chi,10^{-12})$ | $\ln\max(\chi,10^{-12})$ (`chi_history_ln`) |
| title | HTML card header only (not in the figure) | `fig.suptitle` for `_series_plot`/`_chi_plot`; **`_stog_plot` adds none** (its file name appears only in the legend) |
| axis label text | per kind (Step 1a) | the same strings: `Q (Å⁻¹)` / `ToF (µs)` x-labels and the `series_titles()` y-labels |
| legend | HTML chips outside the SVG; the visible ones are drawn above the figure on export (Step 13a) | inside the figure, upper right |
| interactivity | zoom/hover/legend toggles | none (static PNG) |
| output size | 1440 × 900 px plus the legend strip (PNG) or true vector (SVG) | ≈1012 px wide at dpi 150, then `bbox_inches='tight'` |

#### 16e — The $R_\mathrm{wp}$ metric

The formula is computed identically in both languages — `parsers.rwp(x, observed, fitted)` and
`browserData.js::rwp`:

$$R_\mathrm{wp} = \sqrt{\frac{\sum_i (f_i - o_i)^2}{\sum_i o_i^2}}$$

with $o$ = the **experimental** column and $f$ = the **calculated** column as resolved by
`rwp_columns()` / `rwpColumns()` (5a): RMCProfile's positional `(x, calculated, experimental)` order,
overridden by a header that names both roles. The `x` argument is accepted and ignored by both. The two runtimes agree to floating-point round-off. The conditions and the display
rounding matter as much as the formula:

- It is computed **only** for kinds `xpdf`, `npdf`, `xray_sq`, `neutron_sq` and `bragg` — never for
  `exafs_q`, `exafs_r`, `pdf_partials`, `stog` or `r_value` — and **only when the CSV has ≥ 3
  columns**. Otherwise the card shows no chip.
- When the denominator $\sum_i o_i^2$ is exactly zero, or no row is finite in both columns, both
  implementations return the unavailable sentinel **`None`/`null`** (chip "Rwp —"), never `0.0`,
  which would read as a perfect fit.
- The dashboard chip prints `Number(rwp).toPrecision(4)` (4 significant figures). The unmounted
  `PlotViewer.jsx` metric strip prints every metric at `toPrecision(5)`.

**Code:** `plots.py` → `detect_plot_kind`, `bragg_is_tof`, `_series_plot`, `_stog_plot`, `_chi_plot`,
`make_plot`, `plot_to_png`, `close_plot`; `parsers.py` → `rwp`, `rwp_columns`, `fit_rwp`, `pdf_index`;
`app.py` → `plot_file`, `plot_metadata`, `plot_data`; `browserData.js` → `detectPlotKind`, `rwp`,
`rwpColumns`, `pdfIndex`.

---

### Parameters and defaults — plot rendering and export

**Geometry and scales**

| Parameter | Value | Units | Where |
| --- | --- | --- | --- |
| viewBox, grid card | 720 × 450 | user units | `InteractivePlot.jsx` → `view` |
| viewBox, `wide` variant | 1440 × 320 | user units | `InteractivePlot.jsx` → `view` |
| margins L/R/T/B, grid | 60 / 18 / 16 / 58 | user units | `InteractivePlot.jsx` → `view` |
| margins L/R/T/B, wide | 64 / 20 / 18 / 58 | user units | `InteractivePlot.jsx` → `view` |
| domain padding | 5 % of data range, each side | — | `niceDomain` |
| degenerate-series widening | ±1 before padding | data units | `niceDomain` |
| touch behaviour | `touch-action: pan-y pinch-zoom` on the `<svg>` | — | `InteractivePlot.css` |

**Ticks and labels**

| Parameter | Value | Units | Where |
| --- | --- | --- | --- |
| tick step family | 1, 2, 5, 10 × 10ⁿ | — | `niceTicks` |
| tick multiplier thresholds | ν < 1.5 → 1; < 3 → 2; < 7 → 5; else 10 | — | `niceTicks` |
| `niceTicks` default count | 5 (never used — both axes pass a target) | — | `niceTicks` |
| target tick count, x | 7 (grid) / 11 (wide) | — | `InteractivePlot.jsx` |
| target tick count, y | 6 (grid) / 4 (wide) | — | `InteractivePlot.jsx` |
| tick loop slop | `step × 1e-6` | — | `niceTicks` |
| zero-snap threshold | `step × 1e-9` | — | `niceTicks` |
| tick-label decimals, fixed-point | 0 if ⌊log₁₀step⌋ ≥ 0, else min(6, −⌊log₁₀step⌋) | — | `decimalsForStep` |
| tick-label decimals, `k` / `M` branch | same rule on `step/1e3` / `step/1e6` | — | `formatTick` |
| tick-label decimals, exponential branch | fixed 1 digit | — | `formatTick` |
| `decimalsForStep` fallback | 2 (non-finite or ≤ 0 step; unreachable from `niceTicks`) | — | `decimalsForStep` |
| k/M suffix thresholds | 1e4 → k, 1e6 → M, ≥1e9 or <1e-4 → exponential | — | `formatTick` |
| zero short-circuit | \|v\| < 1e-12 → `"0"` | — | `formatTick` |
| y-tick label offset | x − 10, y + 4.5; `text-anchor: end` | user units | `InteractivePlot.jsx` |
| x-tick label position | x = `xScale(t)`, y = H − 36; anchor middle | user units | `InteractivePlot.jsx` |
| x tick stub length | 5 | user units | `InteractivePlot.jsx` |
| x-axis label position | (L + W_p/2, H − 10) | user units | `AxisLabel` |
| y-axis label position | (18, T + H_p/2), rotated −90° | user units | `AxisLabel` |
| tick text | `#475467`, 14.5 px, weight 450, `tabular-nums` | CSS px | `.plot-tick` |
| axis-label text | `#1d2939`, 16 px, weight 600, letter-spacing −0.01em | CSS px | `.axis-label` |

**Series, hover and interaction**

| Parameter | Value | Units | Where |
| --- | --- | --- | --- |
| palette | 8 colours, cycled by position | — | `palette` |
| marker radius | 2.8 | user units | `MARKER_RADIUS` |
| marker stroke | 1, non-scaling; fill `var(--plot-bg)` | CSS px | `.series-markers` |
| series stroke width | **2 for all line series** (the guide rule's declared 1.3 is overridden by the later, equal-specificity `.series-path`), non-scaling | CSS px | `InteractivePlot.css` |
| guide stroke | `#98a2b3` (`GUIDE_STROKE`), dash `7 5`, opacity 0.9 | — | `GUIDE_STROKE`, `.series-path--guide` |
| path coordinate precision | 2 decimals | user units | `seriesShapes` |
| grid line | `rgba(16,24,40,0.06)`, width 1 | — | `.plot-grid-line` |
| tick mark | `rgba(16,24,40,0.35)`, width 1 | — | `.plot-tick-mark` |
| plot frame | `rgba(16,24,40,0.18)`, width 1, `fill: none` | — | `.plot-frame` |
| hover line | `rgba(16,24,40,0.3)`, width 1, dash `3 4` | — | `.hover-line` |
| hover dot | radius 3.6 user units, stroke `#fff` at 1.6 | — | `.hover-dot` |
| zoom-selection rect | fill `var(--accent-soft)`, stroke `var(--accent)` at 1.2 | — | `.zoom-selection` |
| tooltip offset / placement | 14 px from the crosshair, `top: 0.7rem`, `max-width: min(17rem, 100% − 1.5rem)` | CSS px | `.plot-tooltip` |
| legend strip | `max-height: 4.2rem`, overflow auto | — | `.plot-legend` |
| tooltip number format | exp(2) if ≥1e6 or <0.01; rounded if ≥1000; else 4 sig figs | — | `formatNumber` |
| drag-zoom threshold (mouse, pen) | 8, per axis | user units | `finishDrag` |
| touch swipe vs tap | 16, across | CSS px | `TOUCH_SWIPE_PX` |
| wheel zoom-out / zoom-in factor (ctrl/⌘ + wheel) | 1.22 / 1/1.22 per notch; `exp(Δ/100)` below 20 px | — | `wheelZoomFactor` |
| minimum zoom span | 1e-9 | data units | `zoom` |
| plot-area background | `#f8fafc` (default/dark theme) / `#ffffff` (light) | — | `index.css` → `--plot-bg` |
| $R_\mathrm{wp}$ chip precision | 4 significant figures | — | `Dashboard.jsx` |
| `PlotViewer` metric precision | 5 significant figures (dead code) | — | `PlotViewer.jsx` |

**Auto StoG chart constants**

| Parameter | Value | Units | Where |
| --- | --- | --- | --- |
| `RMAX_DISPLAY` (real-space guide end) | 8 | Å | `AutoStogPage.jsx` |
| $G_K(r)$ `initialYDomain` | `[2.1·level, −3.2·level]`, `level = guides.gkLowR` | data units | `AutoStogPage.jsx` |
| `S(0) FZ target` guide span | `q[0]` → `min(q[0] + 1.5, q[-1])` | Å⁻¹ | `AutoStogPage.jsx` |
| guide colour overrides | `#4c7df0` (Level), `#0c8599` (S(0) FZ target) | — | `AutoStogPage.jsx` |
| guide label rounding | `fmt(level, 5)`, `fmt(s0Target, 3)` | sig figs | `AutoStogPage.jsx` |

**Export**

| Parameter | Value | Units | Where |
| --- | --- | --- | --- |
| chart PNG scale | 2 (never overridden) | × viewBox | `svgToPngBlob` |
| chart PNG background | `#ffffff`, opaque, filled *before* `drawImage` | — | `svgToPngBlob` |
| chart PNG size | 1440 × 900 (grid), 2880 × 640 (wide), plus 2 × the legend strip | px | derived |
| exported SVG intrinsic size | 720 × 450 or 1440 × 320, plus the legend strip (the viewBox numbers) | CSS px | `standaloneSvg` |
| inlined style properties | 16, listed in `STYLE_PROPS` | — | `figureExport.js` |
| canvas panel export | native (`W_c·dpr`) or 3× re-render | px | `save2dPanel`, `captureModelBlob` |
| KDE slice canvas minimum | 320 × 260 | CSS px | `StructurePage.jsx` |
| slab canvas minimum | 220 × 260 | CSS px | `StructurePage.jsx` |
| canvas plane padding | 18 | CSS px | `makePlaneMapper` |
| live pixel ratio, `StructurePage` 3D | `min(devicePixelRatio, 2)` | — | `StructurePage.jsx` |
| live pixel ratio, `PcaKdePage` 3D | `devicePixelRatio` (uncapped) | — | `PcaKdePage.jsx` |
| colormap LUT | 256 entries from 5 anchors, `Uint8ClampedArray` | — | `colormaps.js` |
| ZIP compression | method 0 (store) | — | `zipArchive.js` |
| ZIP entry cap | 65535 (uint16 counts); 4 GiB (uint32 sizes, no ZIP64) | — | `zipArchive.js` |
| matplotlib figure size | 6.75 × 4.05 in (6.75 × 4.725 for STOG) | inches | `plots.py` |
| matplotlib dpi | 150 (default arg), `bbox_inches='tight'` | dpi | `plot_to_png` |
| matplotlib line style | `lw=1.0, alpha=0.65` (`alpha=1.0` for STOG) | — | `_series_plot`, `_stog_plot` |
| matplotlib STOG reference line | `ls='--', lw=0.5, color='black'`, spanning `data[0][0] … data[0][-1]` | — | `_stog_plot` |

---

### Screen vs. export: what actually changes

1. **The chart title and $R_\mathrm{wp}$ chip are not in the exported figure; the legend is redrawn.**
   All three are HTML siblings of the `<svg>`. The export draws the legend's visible entries in a
   strip above the figure (Step 13a). The filename uses the title or the source file (Step 13d).
2. **The hover readout is never exported.** The tooltip is HTML. The crosshair line and hover dots
   are inside the SVG, in a group marked `data-export="omit"`, which `figureExport.js` removes from
   the clone it saves. A mouse's leave clears them before Save anyway; a tap's readout stays up on
   touch (Step 9), and the mark is what keeps it out of the figure and out of "Save all figures".
3. **Margins turn white in PNG; the plot rectangle was already near-white.** On screen the area
   outside the plot rectangle is transparent and shows the (dark or light) panel background; the PNG
   is composited over opaque `#ffffff`. The exported SVG leaves those margins transparent, so an SVG
   viewed on a dark background shows the chart's hard-coded dark inks against it. The reason those
   inks are legible in the app's dark theme is that `--plot-bg` is `#f8fafc` — near-white — in the
   **default/dark** theme too, not only in the light theme (`#ffffff`). That is what makes hard-coded
   dark ink and a white PNG composite mutually consistent. Every stroke colour in the chart is
   theme-independent and hard-coded: ticks `#475467`, axis labels `#1d2939`, grid
   `rgba(16,24,40,0.06)`, tick marks `rgba(16,24,40,0.35)`, frame `rgba(16,24,40,0.18)`, hover line
   `rgba(16,24,40,0.3)`, hover-dot outline `#fff`. Only the series colours, `--plot-bg` and the
   zoom-selection rect come from variables.
4. **Fonts may differ.** The UI loads Inter from Google Fonts; the exported SVG inlines
   `font-family: Inter, ui-sans-serif, …` but carries no `@font-face`, and an SVG loaded through an
   `<img>` (the PNG rasterisation path) cannot fetch external resources. Text therefore falls back to
   a locally installed font. Glyph shapes and widths change; anchor positions do not, since every
   text element carries explicit `x`, `y` and `text-anchor`, and the font sizes are absolute px
   (14.5 / 16), hence identical user-unit sizes on screen and in the export.
5. **Relative line weight changes.** `vector-effect: non-scaling-stroke` fixes the stroke at 2 px of
   the current viewport. On screen that is 2 CSS px whatever the panel width; in the exported
   standalone SVG the viewport is exactly 720 (or 1440) units wide (item 5 of Step 13a), so the same
   declaration produces a different line weight relative to the data than a chart displayed at, say,
   480 px.
6. **The zoom, the legend state and the y-autoscale are baked in.** The export renders exactly the
   current `domains` — including a y-range that was auto-derived from whatever x-window happened to
   be showing.
7. **Numerically, nothing changes.** Both export formats use the same `seriesShapes` coordinates,
   rounded to the same two decimals, from the same domains. The PNG additionally quantises to its
   1440 × 900 raster.

---

### Caveats / what this is not

- **No decimation exists — large series cost time, not correctness.** Nothing is hidden by
  subsampling, and nothing protects you from a slow chart either. `domains` builds
  `visibleSeries.flatMap(s => s.x)` (and a second flatMap for y) on **every** zoom step and legend
  toggle, and `niceDomain` ([`plotDomain.js`](../../web_app/frontend/src/plotDomain.js)) scans that
  array in one pass. (Earlier versions spread it into `Math.min(...)`/`Math.max(...)`, which threw
  `RangeError: Maximum call stack size exceeded` past ~10⁵ points; that was fixed before 0.6.0.)
  There is no point budget, no progressive rendering, and no warning. The spread pattern survives
  only in `yAxisMax`/`xAxisMax` and in `makeProjectedPlane`, which operate on tick lists and polygon
  corners and are harmless.
- **The hover search is x-only and unbounded.** It ignores y entirely, so with several overlapping
  curves the tooltip reports every visible series' value at (its own) nearest x, not the curve you
  are pointing at. There is no "snap radius", so a cursor far from any data still produces a reading.
  Ties resolve to the lowest index; non-finite (NaN / `null`) points are never snapped to, and a series
  with no finite point is omitted from the tooltip.
- **The tooltip header x belongs to the first visible non-guide series.** On mismatched x-grids the
  other rows' y values are sampled at slightly different x than the header states.
- **Series identity is the label string.** Duplicate column headers merge into one legend chip, share
  one visibility flag, and collide as React keys. Only *empty* headers are renamed (`Series {idx}`).
- **NaN/Inf are bridged silently.** Gaps in a data file appear as straight-line interpolation with
  no visual cue.
- **Clipping is per point, and the grid is not clipped at all.** A zoomed view omits the partial
  segments that would cross the axis boundary, so curves can appear to start slightly inside the
  frame; conversely grid lines, tick marks, the frame and the axis labels are drawn outside the
  clip group.
- **Wheel zoom needs ctrl/⌘ (or a pinch).** A plain wheel scrolls the page (Step 11). A wheel zoom
  undone at the same pointer returns to the same window only up to round-off and the `baseX` clamp;
  "Reset zoom" or double-click is exact. A ctrl + wheel step *during* a drag makes the released
  rectangle disagree with the preview (Step 10).
- **A y-zoom survives a file switch in Flask mode.** The fetch-path reset omits `yDomain` and
  `fullExtent`; the static/`plotData` path resets both (Step 12).
- **`isExperimental` is a substring test.** Even an incidental “exp” or “obs” in a label
  matches the rule for markers and series order, just as it does for Rwp. The Bragg
  ToF-vs-Q axis label is likewise a substring guess (`/tof|flight|time/i`) on the column header,
  with no unit conversion behind it.
- **Series colours are positional, and stable only against legend toggles.** They come from an
  8-colour palette indexed by position in the reordered list. Hiding a series does **not** recolour
  the others, because `orderedSeries` depends only on `plotData`. But a *changed series list* re-runs
  the memo and can recolour everything: the reordering step moves all `/exp|obs/i` series to the front
  only when `paired` is true, so adding the first experimental series flips `paired`, reorders the
  list, shifts every palette index, *and* switches the measured series to hollow markers. Two
  different files can also use the same colour for different quantities. Colours are not
  accessible-contrast validated and repeat after 8 series.
- **These are inspection figures.** The chart renderer applies no error bars (error columns in the
  source CSVs are plotted as ordinary series if present as columns, and otherwise ignored), no
  weighting and no fit overlays beyond what the file contains. The exception is the xPDF plot: its
  σ column, if any, and the σ propagated from F(Q) draw an error ribbon
  ([The G(r) error ribbon](#the-gr-error-ribbon-fourier-transform-error-propagation)).
- **The colormaps are 5-anchor approximations** of `viridis`/`magma`/`seismic`/`reds`, not the
  published 256-entry tables — and `greys` is not an approximation of matplotlib `Greys` at all: it
  is a custom dark→light, slightly blue-tinted ramp (nearer `Greys_r`). An unknown name silently
  falls back to `viridis`. The KDE heatmap is additionally bilinearly smoothed on screen, and renders
  **empty** (not uniform) when `vmax == vmin`.
- **The ZIP writer is minimal**: stored (uncompressed), invalid zero timestamps, no ZIP64, no UTF-8
  flag (safe only because filenames are sanitised to ASCII), no directory entries, 65535-entry cap,
  and the whole archive is built in memory. Fine for a handful of figures; not a general archiver.
- **`PlotViewer.jsx` and the `GET /api/plot` matplotlib PNG path are dead code in the shipped UI.**
  They are exercised only by direct API calls, library callers and the tests. Nothing in this section
  describing the SVG chart depends on them.
- **Nothing on this page re-analyses data.** Every number drawn or reported comes from the parsers;
  the renderer's only arithmetic is the affine map, the tick algorithm and the display rounding
  described above. The one exception is the xPDF plot's error ribbon, computed from the run's
  files by the section below.


## The G(r) error ribbon (Fourier-transform error propagation)

### What this section covers — the G(r) error ribbon

An RMCProfile run that fits X-ray F(Q) data writes the data's Fourier transform,
`<stem>_FT_XFQ<n>.csv` (columns `r(A), X_ray-calc, X_ray_exp_renorm`), which the Dashboard draws as
its **xPDF** card. That file carries no uncertainty. The Dashboard rebuilds the transform from the
run's own files, proves that it reproduces the file, and propagates the measured F(Q)'s σ through
it: each r point's ±1σ, drawn as a ribbon around `X_ray_exp_renorm`, and the full covariance
between r points, whose correlation the caption states. The same payload feeds the AI Copilot's
`compare_fit` (its above-noise reading, [ai-assistant.md](ai-assistant.md)).

| Runtime | Engine | Run glue | Reaches the card |
|---|---|---|---|
| **Flask mode** | [`rmc_toolkits/ft_uncertainty.py`](../../rmc_toolkits/ft_uncertainty.py) (the source of truth) | `ft_uncertainty_for_run()`; `app.py` → `_ft_uncertainty()` (cached on the transform and its companions' signatures, the input read only inside the data roots) | `/api/plot/data` adds `uncertainty` to an xPDF plot's payload |
| **Browser** (a picked folder, the Demo, the Copilot's in-process run) | [`src/ftUncertainty.js`](../../web_app/frontend/src/ftUncertainty.js), a port | [`src/ftUncertaintyRun.js`](../../web_app/frontend/src/ftUncertaintyRun.js) → `attachFtUncertainty()` over every picked file (`makeRunFromEntries`' `allFiles`) | the parsed plot's `plotData.uncertainty` |

The two give the same payload for the same files: one golden,
`ft_uncertainty_fixture.json` (`tests/generate_ft_uncertainty_fixture.py`), held by
`ftUncertaintyParity.test.js` and `tests/test_ft_uncertainty_api.py` to $10^{-9}$ relative +
$10^{-12}$; `tests/test_ft_uncertainty_fixture.py` fails when it is stale.

#### Notation and units

$Q_k$ ($k = 0 \ldots n-1$) the run's F(Q) grid, uniform with step $\Delta Q$; $F_k$ its `F(Q)_Expt`
column (RMCProfile's normalised $S(Q)-1$, dimensionless); $r_i$ the transform file's r column (Å);
$G_i$ its `X_ray_exp_renorm` column; $F^{\mathrm{in}}_k$, $\sigma_k$ the input data file's second
and third columns; $s$, $c$ the run's fitted scale and offset; $R$ the box radius (Å).

### Step 1 — The files

From the transform's name `^(.+)_FT_XFQ(\d+)\.csv$` (stem, dataset $n$), beside it:

* `<stem>.dat` — the $n$-th `XRAY_RECIPROCAL_SPACE_DATA` block's `FILENAME` (the input data file),
  `CONVOLVE`, `FITTED_SCALE`, `FITTED_OFFSET` (`run_datasets` / `runDatasets`; a `> FLAG` with or
  without `::` is a flag). `NUMBER_DENSITY` and `R_SPACING` are read but not used: the transform
  has no $\rho_0$, and the r grid is the file's own (on the demo it is `REAL_SPACE_PARAMETERS` ×
  `R_SPACING`, 234–2000 × 0.01 Å, which a test checks).
* The input data file, resolved against the transform's folder (Flask: through the data-root
  guard, so a path outside the roots reads as absent; the browser: within the picked files only).
  Read as a classic stog file (`read_stog_xy` / `readStogXy`): count line, title, then Q, F(Q)
  [, σ].
* `<stem>_XFQ<n>.csv` (15 digits), else `<stem>_FQ<n>.csv` (7 decimals): the run's `F(Q)_Expt`.
* `<stem>_PDFpartials.csv` with `CONVOLVE`: its last r is $R$, the configuration's g(r) range
  (RMCProfile's "Using 5182 r points spaced at 0.010 A up to 51.820 A": 51.82 Å on the demo).

### Step 2 — The transform RMCProfile writes

$$G(r_i) = \sum_k \Delta Q\, Q_k\,\bigl(F_k + c\bigr)\,\sin(Q_k r_i)$$

(`rmc_ft()` / `rmcFt()`). A rectangle rule — every point weighted $\Delta Q$, the endpoints too —
with **no $2/\pi$ and no $\rho_0$**: Keen's $D(r) = (2/\pi)\int Q F \sin(Qr)\,dQ$ times $\pi/2$. No
Lorch window, no omitted-low-Q term, the Q range the F(Q) file's (1–2619 on the demo, its
`RECIPROCAL_SPACE_PARAMETERS`). $c$ is the run's fitted offset (`FITTED_OFFSET`), recovered by least
squares against the transform of a constant. On the committed demo run this reproduces
`X_ray_exp_renorm` from `GTS_250K_XFQ1.csv` to **$1.5\times10^{-14}$ of max |G|** ($c = 2.7258\times
10^{-4}$), from the 7-decimal `GTS_250K_FQ1.csv` to $4.5\times10^{-8}$. Every other convention tried
fails by orders of magnitude (`tests/test_ft_uncertainty.py::DemoReproductionTests`, largest
deviation over max |G|): the offset left out $3.2\times10^{-4}$, the trapezoid rule (stog, pystog,
MATERIA) $2.8\times10^{-4}$, with $2/\pi$ (Keen's $D(r)$) 0.36, with Lorch 0.21, Keen's
$G(r) = D/(4\pi\rho_0 r)$ 0.83. The `X_ray-calc` column is not the transform of `F(Q)_RMC` at machine
precision ($1.6\times10^{-5}$ of max |G|, $3.9\times10^{-5}$ rms on the demo), so the tests use the
experimental columns only.

### Step 3 — The run's F(Q) is the input file, renormalised and box-convolved

`F(Q)_Expt` is not the input file's F(Q):

$$F_k = s\,(K F^{\mathrm{in}})_k - c,\qquad (K F)(Q_k) = \frac{1}{\pi Q_k}\sum_j \Delta Q\, Q_j F_j \left[\frac{\sin((Q_k-Q_j)R)}{Q_k-Q_j} - \frac{\sin((Q_k+Q_j)R)}{Q_k+Q_j}\right]$$

(the $j=k$ term is $R$). $K$ — with `CONVOLVE`, else the identity — is the sine transform of $F$
truncated at $r = R$, transformed back: the box convolution that matches the data to a g(r) known
only to $R$ (`box_convolution()` / `boxConvolution()`, in Toeplitz − Hankel form, $O(n)$ sines).
$s$ and $c$ are fitted by least squares (`reproduce_input()`); the transform then takes
$F + c = s\,K F^{\mathrm{in}}$. Established on the two local runs (RMCProfile 6.7.9.5; `data/`,
gitignored, so `LocalRunChainTests` is data-gated): GaTa₄Se₈ 250 K (the demo's run) reproduces to
$4.6\times10^{-15}$ with $s = 1.14753505$ (the log prints "Renorm 1.1476 Constant = 0.0002"),
GaNb₄Se₈ 5 K to $6.3\times10^{-15}$ with $s = 1.28313083$; the two offsets cancel to $10^{-16}$.
Without $K$ the best affine fit misses by 0.096 of max |F|; with $R$ = 51.828 (the cell edge)
instead of 51.82, by $3.2\times10^{-4}$.

### Step 4 — The two reproduction tests and the tolerance

Both tests pass when their largest deviation is at most `RMC_FT_TOLERANCE` = $10^{-6}$ of the
reproduced function's largest |value|: (1) the run's G(r) column from its F(Q) column (Step 2,
`reproduce_transform()`); (2) the run's F(Q) column from the input file (Step 3). The tolerance sits
22× above the 7-decimal file's rounding and 280× below the smallest convention error. Both
residuals and the tolerance are in the payload (`reproduction`), the card's ? help and title, and
`compare_fit`'s `noise.reproduction`.

### Step 5 — σ(Q): the input file's own error column only

σ comes only from the input file's third column, and only when clean (`usable_sigma`'s rule,
`scaling_cli.py`: finite and > 0 on every row with finite Q and F; one bad row drops the column).
It is never made up. The run's F(Q) is $s\,K F^{\mathrm{in}}$, so σ enters as $s\,\sigma_k$.
RMCProfile's own `*_FQ1.csv` has no σ; neither have the stog or Auto StoG `_rmc.fq` files on hand,
so a ribbon needs an input file with a σ column.

### Step 6 — The propagation and the full covariance

The transform is linear, $G = A F$ with $A_{ik} = \Delta Q\,Q_k \sin(Q_k r_i)$, so for independent
$s\sigma_k$, exactly (JCGM 102):

$$\operatorname{Cov}[G(r_i), G(r_j)] = \sum_k (\Delta Q\, Q_k\, s\sigma_k)^2 \sin(Q_k r_i)\sin(Q_k r_j) = \tfrac12\bigl[P(r_i - r_j) - P(r_i + r_j)\bigr],\qquad P(x) = \sum_k (\Delta Q\, Q_k\, s\sigma_k)^2\cos(Q_k x)$$

`rmc_ft_covariance()` / `rmcFtCovariance()` (on a uniform r grid from the $O(n)$ Toeplitz and
Hankel values of $P$; its diagonal is `rmc_ft_sigma()`'s, bit for bit). The ribbon is
$\pm\sqrt{C_{ii}}$. `correlation_summary()` gives the stationary correlation $P(\Delta)/P(0)$
between neighbours (the grid step) and at $\pi/Q_\mathrm{max}$, the participation ratio
$n^2/\lVert\rho\rVert_F^2$ of the exact correlation matrix (independent points, Bretherton et al.
1999) and the Nyquist count $(r_\mathrm{max}-r_\mathrm{min})Q_\mathrm{max}/\pi$ (ported from MATERIA's
`grErrors.ts`). For a σ rising with Q on the demo grids: $\rho = 0.97$ between neighbours, $-0.76$
at $\pi/Q_\mathrm{max}$, ≈ 62 independent points of 1767 (Nyquist 152).

**The box convolution is left out of the propagation.** The exact operator from the input file is
$B = A K$; $K$ removes only noise components beyond $r = R$, so at $r$ well inside $R$, $AK \approx A$.
Measured on the demo's grids, including it lowers σ(r) by at most 0.19 % at r ≤ 20 Å (0.5 % at
40–45 Å, 34 % within 2 Å of $R$). It is checked exactly where it is largest:
`convolution_sigma_change()` computes $B$'s row at $r_\mathrm{min}$ and at 8 points over the last
$\pi/Q_\mathrm{max}$ before $r_\mathrm{max}$ ($O(n^2)$ each), and a change above
`CONVOLUTION_CHECK_LIMIT` = 1 % refuses the ribbon (`convolutionCheck`).

### Step 7 — The outcomes

| `status` | When | Panel | Problems section |
|---|---|---|---|
| `propagated` | σ clean, both tests pass, $s > 0$, the convolution check within 1 % | the ribbon, its caption | — |
| `unavailable` | no `<stem>.dat`; no X-ray dataset $n$ or no `FILENAME`; the input file absent ("F(Q) carries no uncertainties: … (named in …) is not in the run folder"); no third column ("… has no error column"); σ not clean; no F(Q) file; `CONVOLVE` without a PDFpartials file | "No error ribbon." and the reason | — |
| `failed` | a test fails; a grid is not uniform or not increasing, or a value not finite; $s \le 0$; the convolution check; a file that cannot be read ("could not compute the error ribbon: …") | "No error ribbon." and the reason | a warning row |

A reason carries no numbers; they are in `reproduction` and `convolutionCheck`. Without σ the tests
still run where their files are there, and the ? help shows their result: the demo's says the
transform reproduces its G(r) to $1.5\times10^{-14}$ (tolerance $10^{-6}$) and that
`scale_ft_rmc.fq`, named in `GTS_250K.dat`, is not in the folder.

### Step 8 — What the card shows

`InteractivePlot`'s opt-in `ribbon` prop (`{series, sigma, label}`): one closed band per run of
finite points (a non-finite y or σ breaks it), filled in the experiment's colour at
`--plot-area-opacity` under its markers, inside the y range (its edges join the autoscale), a legend
entry that hides it (muted while no band is drawn, as when its curve is hidden), and "value ± σ" in the hover readout; exported with the SVG/PNG. Which σ
(`grRibbon.js`): with no σ column in the G(r) file, the propagated one ("±1σ propagated"); a column
whose header names an uncertainty (`file_sigma_column`: sigma, σ, uncert…, error, the word err or
esd; never a column the fit's roles read; clean by `usable_sigma`'s rule) is the experimental
series' own `sigma` (`xpdfSigma` / `_xpdf_sigma`), drawn by default ("±1σ (file)"), with the
propagated one as a header toggle ("σ file | σ propagated"). The caption under the plot says which,
and that the r points are correlated (with ρ between neighbours); its ? help — and the row's
`title`, the native tooltip — gives the transform, both reproduction residuals with the tolerance,
the correlation and independent points, the convolution check, and that this is the statistical
error of the measured F(Q) only. A `failed` ribbon is also a warning in the page's Problems
section (`ribbonIssues`).

**Live Data.** Flask: an xPDF card's data are asked for at `plotDataVersion(file, files)`, its own
`modified:size` and those of `<stem>.dat`, `_XFQ<n>.csv`, `_FQ<n>.csv` and `_PDFpartials.csv` in the
listing, so a rewrite of any of them re-reads the ribbon (the input file is not listed by Flask;
RMCProfile reads it once, at the start of a run). Browser: `attachFtUncertainty` runs on every parse
round and keeps one payload per set of file versions, so an unchanged round returns the same object
(the chart keeps its zoom) and a changed file recomputes it.

### Parameters and defaults — the G(r) error ribbon

| Name | Value | Where | Role |
|---|---|---|---|
| `RMC_FT_TOLERANCE` | $10^{-6}$ of max \|·\| | `ft_uncertainty.py`, `ftUncertainty.js` | both reproduction tests |
| `CONVOLUTION_CHECK_LIMIT` | 0.01 | same | the largest change of σ the left-out box convolution may make |
| `CONVOLUTION_CHECK_POINTS` | 8 (+ $r_\mathrm{min}$) | same | the points checked over the last $\pi/Q_\mathrm{max}$ |
| `UNIFORM_GRID_RTOL` | $10^{-6}$ of ΔQ | same | a uniform Q grid; the input file's grid matched to the run's |
| `ABOVE_NOISE_SIGMA` | 3 | `llm/copilot/runTools.js` | `compare_fit`: a residual feature ≥ 3 σ(r) is above noise |

### Known answers — the G(r) error ribbon

`tests/test_ft_uncertainty.py`: the demo reproduction and every other convention failing; the
operator against an explicit loop; a brute-force Jacobian (σ and covariance from the value path
alone, uniform and ragged r); white noise against the continuum integral $\Delta Q\,\sigma^2\int
Q^2\sin^2(Qr)\,dQ$ (midpoint limits, $10^{-3}$); Monte Carlo (20 000 draws: variances within 5 %,
correlations within 0.035; and through the box convolution, within 2.5 % of $B$'s σ); white
integrand noise on the Nyquist grid exactly uncorrelated (DST-I); the continuum correlation
law $3[(u^2-2)\sin u + 2u\cos u]/u^3$, $\rho(\pi) = -6/\pi^2$; ≈ 5/9 of the Nyquist count for σ
const; MATERIA's pystog golden (`pystog_golden.json`, copied from its `pystogGolden.ts`) adapted to
RMCProfile's convention: $G_\mathrm{RMC} = (\pi/2)\,G_\mathrm{pystog} + \tfrac{\Delta Q}{2}$(the two
endpoint terms) to $10^{-12}$, and $\sigma^2_\mathrm{RMC} = (\pi/2)^2 dG^2 + \Delta Q^2(e_0+e_n)/2$ to
$10^{-12}$; RMCProfile's StoG on FeCoSn 199 K (data-gated): `fq_to_gpdf` with the low-Q term
reproduces its g(r) to $10^{-10}$, and RMCProfile's operator is $(\pi/2)$(StoG − its low-Q term) +
the endpoint halves.

### Caveats / what this is not

- **Statistical error only.** σ(r) is the propagated error of the measured F(Q)'s σ column; the
  reduction's systematic errors (background, normalisation, Compton) are not in it.
- **Correlated points.** Neighbouring r points are strongly correlated ($\rho \approx 0.97$ at
  0.01 Å on the demo grids): a run of adjacent points outside the ribbon is one feature, and the
  number of independent points is far below the grid's.
- **The box convolution is approximated in the propagation** (Step 6), within the checked 1 %.
- **Established on RMCProfile 6.7.9.5.** Another version that writes its transform otherwise fails
  the reproduction test and gets no ribbon, with the reason; it is never drawn on an assumed
  convention.
- **An input file outside the run folder.** Flask reads it inside the data roots; the browser sees
  only the picked files, so the same `.dat` can give a ribbon on the server and "not in the run
  folder" in the browser (an absolute `FILENAME`, or one above the picked folder).


## Termination ripples (the Copilot's check_ripples)

### What this section covers — termination ripples

A G(r) is the sine transform of F(Q) measured from $Q_\mathrm{min}$ to $Q_\mathrm{max}$. Cutting the
transform at $Q_\mathrm{max}$ convolves every peak with the termination kernel: the peak broadens,
and ripples of period $2\pi/Q_\mathrm{max}$ spread on both sides of it, decaying only as 1/distance.
RMC is a minimiser and fits whatever the data carry: fitted to a G(r) with ripples, against a model
G(r) without them, the box makes structure that reproduces them (the user's concern, 2026-11-01:
ripples must not be read as physical properties). `rmc_toolkits/ripples.py` says, per fitted
dataset of a run, from the run's files and first principles only: whether RMCProfile truncates the
model as the data (whether the box is asked to fit ripples), the data's Q range and window, and the
r-resolution. It does **not** judge whether a given peak or shoulder is a ripple: that reading (the
strong peaks fitted through the transform, their predicted ripples, the low-r level, the feature
classes) was not reliable enough on known-truth tests to ship and is kept, with its tests, on the
branch `wip/joint-fit`. It is the AI Copilot's `check_ripples` (no page); the dock only for now
(the validation's live arms leave it out by name, `LIVE_ARM_EXCLUDED`).

| Runtime | Engine | Run glue | Reaches the Copilot |
|---|---|---|---|
| **Flask mode** | [`rmc_toolkits/ripples.py`](../../rmc_toolkits/ripples.py) (the source of truth) | `ripples_for_run()`; `app.py` → `/api/ripples` (`path`, `qmax`, `qmin`, `window`; cached on every file the call may read, the input read only inside the data roots) | `src/ripplesFlask.js`, the run's ripple source |
| **Browser** (a picked folder, the Demo, the in-process run) | [`src/ripples.js`](../../web_app/frontend/src/ripples.js), a port | [`src/ripplesRun.js`](../../web_app/frontend/src/ripplesRun.js) → `ripplesForRun()` over every picked file | `ripplesSource(allFiles)` (LoadedRun `ripples`) |

The payload is `{datasets}`, one per fit file: `status`, `reason`, `file`, `kind`, `number`, the
`.dat` `block`, `fit` (Step 1), `transform` (Step 2), `resolution` (Step 3), `processing`. One golden,
`ripples_fixture.json` (`tests/generate_ripples_fixture.py`: the Demo and seven synthetic run
folders), held by `ripplesParity.test.js` and `tests/test_ripples_api.py` at the goldens' usual
tolerance; `tests/test_ripples_fixture.py` fails when it is stale.

### Step 1 — How RMCProfile makes the model it compares (established on its own files)

Whether the box is asked to make ripples depends on how RMCProfile computes the model function a
dataset is compared with — established on RMCProfile's own output files, not assumed:

| Dataset (`.dat` block, output file) | Model RMCProfile compares | Evidence | `risk` |
|---|---|---|---|
| X-ray F(Q) with `REAL_SPACE_FIT` (`_FT_XFQ<n>.csv`) | the same rectangle-rule transform $\sum_k \Delta Q\,Q_k F_k\sin(Q_k r)$ of the model's `F(Q)_RMC` over the run's Q grid as the data's | the Demo: the `X_ray-calc` column to $1.6\times10^{-5}$ of max \|G\| (the experiment's to $1.5\times10^{-14}$, [the ribbon](#the-gr-error-ribbon-fourier-transform-error-propagation)); the trapezoid rule misses by $6.6\times10^{-4}$; the manual: "the Fourier transform from the reciprocal space to the real space now is done internally" | `matched`: both carry the same ripples |
| `NEUTRON_REAL_SPACE_DATA` without `CONVOLVE` (`_PDF<n>.csv`) | the configuration's histogram $\sum_{ij} w_{ij}[g_{ij}(r)-1]$ from `_PDFpartials.csv` — **not truncated** | three runs: a local Mn₃Sn neutron run of the user's (not committed; to $3.9\times10^{-15}$ of max \|G\|), the RMCProfile tutorial's SF₆ (RMCProfile 6.7.9.1, $6.4\times10^{-15}$), a synthetic Ni box (6.9.0-rc.0, $4\times10^{-14}$) | `high`: the box is asked to make the data's ripples |
| the same with `CONVOLVE :: Q_c` | the histogram convolved in D-space: $G_c(r) = \frac{1}{r}\frac{1}{\pi}\sum_j \Delta r\,r_j G(r_j)\left[\frac{\sin Q_c(r-r_j)}{r-r_j} - \frac{\sin Q_c(r+r_j)}{r+r_j}\right]$ for $r \ge$ `R_CUTOFF`, the baseline $-\sum w_{ij}$ below it (`R_CUTOFF` defaults to the smallest `MINIMUM_DISTANCES`) | the synthetic Ni box, RMCProfile 6.9.0-rc.0: to $1.8\times10^{-14}$ with `R_CUTOFF` 2.0 Å (the default) and 0.5 Å; the sinc applied to G itself (no r) misses by 4 % | `matched` only when $Q_c$ is the data's $Q_\mathrm{max}$ within 2 % and neither has a window; `high` when the data were Lorch-windowed or $Q_c$ differs; **`unknown`** when the run's files do not say how the data were transformed |
| `XRAY_REAL_SPACE_DATA` (`_Xray_PDF<n>.csv`) | the histogram transformed to Q on the block's QMIN–QMAX grid at QSTEP and back by the rectangle rule | the Ni box: to $8\times10^{-6}$ of max \|G\| with QMIN 0 (its file has 7 decimals); with QMIN 0.5 a slowly varying term remains (≤ 1.3 % of max \|G\|, not identified; it does not change the cut at QMAX) | as `CONVOLVE`, against the block's QMAX |
| a fit in Q (`_FQ<n>.csv`, `_SQ<n>.csv`) | — | — | `none`: the box is not asked to make ripples (a G(r) transformed from these data still shows them) |

The synthetic Ni box's output (2048 atoms, no moves) is committed as
`tests/fixtures/rmcprofile_model_gr.json` with its `.dat`, so CI re-checks the histogram, the D-space
sinc, the `R_CUTOFF` baseline and the X-ray transform (`tests/test_ripples.py::RmcProfileModelGr`).
An `_FT_XFQ<n>.csv` with no `.dat` beside it is `matched` with `fitSpace` `unknown`: fitted in r or
not, its ripples are not fitted.

### Step 2 — The data's own transform

The Q range, step and window of the function the dataset fits, from the files beside it, in this
order: the caller's word (`qmax`, `qmin`, `window`: `argument`); an Auto StoG provenance JSON
(`*_provenance.json` in the folder or its `autoscale/`, `tool` rmc-autoscale) whose outputs name the
`.dat`'s `FILENAME` (`provenance`: `qmin`, the end of the data from
`q_tail_window` (it can lie below the `qmax` asked for), `lorch`, ΔQ from `n_q_points`, its Fourier-filter
`r_cutoff` and enforcement cutoff, reported in `processing`); a classic stog input (`*.inp`,
`stog_input.dat`) whose outputs name it (`stog`: line 3, the Lorch flag of line 10, the filter of lines
14–15, the RMC cutoff of line 22). The folder is searched first, then its `autoscale/`, and in each the
provenance before the stog input. So a stog input in the run folder is read before a provenance in
`autoscale/`; its Q range is the one asked for, and the data may end earlier. The check reads the newest
rmc-autoscale run of that file name; if you scale again, copy the new file into the fit too. Then
`CONVOLVE :: Q_c` (`convolve`, the model's stated Q range, window
unknown); a `XRAY_REAL_SPACE_DATA` block's QMIN/QMAX/QSTEP (`xray-block`); an X-ray transform's own
F(Q) file (`run-fq`, after RMCProfile's transform of it reproduces the fitted file — Step 2 of the
ribbon — else `transform-not-reproduced`); a fit in Q, its file's Q grid (`q-file`). None: `reason`
`qmax-unknown` (the tool asks for `qmax`, quoting a neutron S(Q) of the run that may come from the same
measurement). The rule: RMCProfile's rectangle for its own transforms, the trapezoid (stog, pystog,
Auto StoG) for a data file; a window or step the files do not give is assumed none / 0.01 Å⁻¹ and
marked `windowKnown: false`. A real-space dataset's input file is mapped onto the fitted file
($y = s\,y_\mathrm{in} + c$ by least squares within $10^{-5}$ of max \|y\|, `transform.input`); the r
grid read must be uniform (`r-grid-not-uniform` otherwise).

### Step 3 — The r-resolution

With weights $w_k$ (ΔQ, the trapezoid's halves at the ends, times the window) on the grid
$Q_k = Q_\mathrm{min} + k\Delta Q$, the termination kernel is $K(x) = \sum_k w_k\cos(Q_k x)$.
`resolution()` gives the Nyquist step $\pi/Q_\mathrm{max}$ (Farrow et al. 2011), the kernel's FWHM
(twice the first $x$ with $K(x) = K(0)/2$, by bisection: $3.79/Q_\mathrm{max}$ for a rectangle from 0
— $\sin u/u = 1/2$ at $u = 1.8955$; wider with Lorch), its main lobe (its first zero: $\pi/Q_\mathrm{max}$
for a rectangle), and the ripple period $2\pi/Q_\mathrm{max}$. Two features closer than the FWHM are not
resolved by the data (Toby & Egami 1992; Egami & Billinge 2012, ch. 5). Where a peak's ripples fall:
a Gaussian peak of width $\sigma$ at $r_0$, cut at $Q_\mathrm{max}$, leaves at $\Delta r = r - r_0$
$$\Delta(\Delta r) \propto -\int_{Q_\mathrm{max}}^{\infty} e^{-Q^2\sigma^2/2}\cos(Q\Delta r)\,dQ
\approx e^{-Q_\mathrm{max}^2\sigma^2/2}\Big[\frac{\sin(Q_\mathrm{max}\Delta r)}{\Delta r}
- \frac{Q_\mathrm{max}\sigma^2\cos(Q_\mathrm{max}\Delta r)}{\Delta r^2} + \dots\Big]
\propto \frac{\sin(Q_\mathrm{max}\Delta r - \varphi)}{\Delta r},\quad \tan\varphi = \frac{Q_\mathrm{max}\sigma^2}{\Delta r}$$
(integration by parts; the second term is the derivative of the Gaussian envelope at $Q_\mathrm{max}$).
Its extrema solve $\tan(x - \varphi) = x$ with $x = Q_\mathrm{max}\Delta r$, so $x \approx (n + \tfrac12)\pi + \varphi$,
$\varphi \in [0, \pi/2)$: from the extrema of $\sin x/x$ ($\tan x = x$, just inside $(n + \tfrac12)\pi$, by
$0.22/Q_\mathrm{max}$ at $n = 1$) for a sharp peak ($\varphi \to 0$) to $(n + 1)\pi/Q_\mathrm{max}$ for a broad
one ($\sigma Q_\mathrm{max} \gtrsim 2$) — hence "between about". Checked against an independent transform for
$\sigma$ 0.03–0.12 Å and $Q_\mathrm{max}$ 15–30 Å⁻¹, $n = 1$–4: every extremum lies between the $\tan x = x$
root and $(n + 1)\pi/Q_\mathrm{max}$ to 0.01 Å and at $\tan(x - \varphi) = x$ to 0.015 Å, while the rule
$n\pi/Q_\mathrm{max}$ fails at every $Q_\mathrm{max}$ (`tests/test_ripples_truth.py`). Their sign depends
on the peak's width, so none is stated.

### Step 4 — What the Copilot reads

`check_ripples` (`src/copilotRipples.js`; offered over the run's fit files, `xpdf`, `npdf`, `xray_sq`,
`neutron_sq`, when the run has a ripple source; arguments `dataset`, `qmax`, `window`) renders the
engine's codes in sentences (`RISK_SENTENCES`, `REASON_SENTENCES`): per dataset its risk, model, Q
range, window (`(assumed)` where the files do not give it), source and resolution; a `warn` per
high-risk or not-assessed dataset, notes otherwise; one note per assessed real-space dataset with
its r-resolution (the ripple period, where a peak's ripples fall, the kernel's FWHM; Lorch named);
a verdict, the risk only (`fail` only when nothing could be assessed); and the next step — fit in Q or
give RMCProfile `CONVOLVE :: Q_max` on an unwindowed G(r) for a `high` risk; give `qmax`; that the
check does not say whether a given feature is a ripple, and how to test one (a ripple moves with
Q_max, a real feature stays: a higher Q_max, a Lorch-windowed transform or the other radiation); a run
from a new start only for a specific suspect feature in a high-risk fit. The real-space datasets come
first, the riskiest first; the result has its own budget (`RIPPLES_RESULT_BUDGET`, 4,500 characters;
the Demo's result is 1,647), so no row is cut.

### Parameters and defaults — termination ripples

| Name | Value | Role |
|---|---|---|
| `DEFAULT_DQ` | 0.01 Å⁻¹ | the step of a transform whose files do not give it |
| `INPUT_MAP_TOLERANCE` | $10^{-5}$ | the input file's map onto the fitted file |
| the `CONVOLVE` / QMAX match | 2 % of the data's $Q_\mathrm{max}$ | `matched` against `*-q-differs` |

### Known answers — termination ripples

`tests/test_ripples.py`: RMCProfile's model functions (Step 1, from the committed Ni output and the
Demo); `fit_space_risk` for every block and transform; the rectangle and Lorch kernels; the `.dat`,
provenance and stog readers; a neutron G(r) made by stog beside its input (risk `high`, the stog
transform, Lorch, its filter); the Demo end to end (matched, $Q$ 0.8–26.98 Å⁻¹, the transform
reproduced to $10^{-12}$, FWHM 0.138 Å). `tests/test_ripples_truth.py`, against numpy alone:
`resolution()` gives $2\pi/Q_\mathrm{max}$ and $3.79/Q_\mathrm{max}$ (within 1 %) for $Q_\mathrm{max}$
15, 20, 25 Å⁻¹; a single Gaussian peak transformed exactly, cut at $Q_\mathrm{max}$ and back by the
rectangle rule has its ripple extrema, for $n = 1 \ldots 4$, σ 0.03, 0.07, 0.12 Å and $Q_\mathrm{max}$
15, 20, 30 Å⁻¹, between the $\tan x = x$ root and $(n + 1)\pi/Q_\mathrm{max}$ (to 0.01 Å) and at
$\tan(x - \varphi) = x$ (to 0.015 Å); the rule $n\pi/Q_\mathrm{max}$, a negative control, fails at every
$Q_\mathrm{max}$. A broad peak's extrema lie up to 0.04 Å outward of $(n + \tfrac12)\pi/Q_\mathrm{max}$,
toward $(n + 1)\pi/Q_\mathrm{max}$.

### Caveats / what this is not

- **No reading of a feature.** The check says whether the box is asked to fit ripples and where
  ripples can fall; it does not say whether a given peak, shoulder or split is one. The test is
  physical: a ripple moves with $Q_\mathrm{max}$, a real feature stays.
- **The data's transform is the files' word.** Without a stog input or an Auto StoG provenance a
  neutron G(r)'s window is assumed none (marked `(assumed)`).
  `check_ripples` ignores `window` unless you also give `qmax`, even if the files give the cutoff.
- **Established on RMCProfile 6.7.9.1 (the histogram), the user's Mn₃Sn run and 6.9.0-rc.0 (the
  histogram, CONVOLVE's sinc, R_CUTOFF, the X-ray real-space transform).** The X-ray real-space
  model with QMIN > 0 carries a smooth term not identified here.
- **The position rule is the rectangle kernel's.** A Lorch window suppresses the ripples and widens
  the kernel; a broad peak ($\sigma Q_\mathrm{max}$ of a few) moves its extrema outward, toward
  $(n + 1)\pi/Q_\mathrm{max}$, up to about 0.04 Å in the tests above ($\tan(x - \varphi) = x$).
- **Not a structure test.** A feature that is not a ripple is not thereby real: it can be noise, a
  processing artefact or the box's own (a run from a new start, for that feature, tells).


## Model summary and the Detected SG symmetry finder

### What this section covers — model summary and symmetry

The Run Dashboard renders two cards side by side, both produced by
[`web_app/frontend/src/components/ModelSummary.jsx`](../../web_app/frontend/src/components/ModelSummary.jsx)
(the same component is mounted again on the KDE/3D page,
[`StructurePage.jsx`](../../web_app/frontend/src/components/StructurePage.jsx)):

- **Model information** — the unit-cell edge lengths and angles, the supercell tiling, the atom
  count per element, and the number of distinct *reference sites* per element, all read from the
  run's `.rmc6f` configuration file.
- **Detected SG** — a client-side, FINDSYM-like space-group finder run on the
  **average (reference-site) structure** of the RMC configuration, plus an interactive
  *symmetry-vs-tolerance ladder*.

**The space-group finder runs entirely in the browser**, in JavaScript, with
no `spglib`, and no WASM. It consults **no external space-group database**; classification uses
in-repo tables — the 230 space groups with their standard short symbols and crystal classes
(`spaceGroupTable.js`), the Bravais centering vectors and the per-system symmetry directions
(`spaceGroupSymbol.js`), point-group orders (`symmetry.js`), and the Wyckoff positions of all 230
groups in their ITA standard setting (`wyckoffTable.js`) — all documented in Steps 10–14. There is
**no Python counterpart** anywhere in `rmc_toolkits/` or `web_app/backend/` — a repo-wide search for
`spglib`, `space_group`, or `point_group` in the Python tree returns nothing.

The **Model information** card is browser-computed too in static / local-folder mode. In
server-directory (Flask) mode its raw inputs come from Python: `Dashboard.jsx` and `StructurePage.jsx`
issue `GET /api/structure`, and the endpoint
([`web_app/backend/app.py`](../../web_app/backend/app.py) → `structure()`) returns
`latticeVectors`, `supercell`, `elementCounts`, `atomIndices`, `totalAtoms` and sampled `points`
produced by the Python parsers; only the *derived* quantities (edge lengths, angles) are computed in
JS on that path. It also carries the header's move counters (`moves`, Step 2b), the atom-line
`parseReport` / `parseWarning` (Step 2) and, since plan item 4.5, the **average-structure basis**
`basis` (Step 5), computed by [`rmc_toolkits/structure_basis.py`](../../rmc_toolkits/structure_basis.py)
from the same read, row for row what `browserData.structureFromRmc6f` gives a browser-loaded run. So
the *Detected SG* card, its CIF export and the AI Copilot's `detect_symmetry` /
`measure_symmetry_lowering` exist for a server folder too: the finder itself still runs only in the
browser, but its input comes from either runtime. Through 0.7.0 the response had no `basis` and the
card was suppressed in Flask mode (`describeSymmetry` returns `null` without a basis — as it still does for
a coords-only file, whose basis is empty).

#### Notation and units

| Symbol | Meaning | Units |
| --- | --- | --- |
| $L$ (rows $\mathbf L_i$) | $3\times3$ matrix whose **rows** are the RMC simulation-box (supercell) lattice vectors | Å |
| $N=(N_1,N_2,N_3)$ | supercell tiling declared in the `.rmc6f` header | dimensionless (integers) |
| $A$ (= $A_\mathrm{conv}$) | conventional-cell matrix, rows $\mathbf a_1,\mathbf a_2,\mathbf a_3$ | Å |
| $\mathbf x$ | fractional coordinate in the **conventional** cell, column vector, $x_i\in[0,1)$ | dimensionless |
| $G$ | metric tensor $G=AA^{\mathsf T}$ | Å² |
| $R$ | integer rotation part of a symmetry operation, acting on fractional columns | dimensionless |
| $\mathbf t$ | fractional translation part | dimensionless |
| $\tau$ (`tol`, `symTol`) | Cartesian atomic-position tolerance for symmetry acceptance | Å |
| $\varrho$ (`residual`) | worst-site Cartesian mapping error of one operation | Å |
| $\tau_L$ (`latticeTol`) | Cartesian tolerance on the lattice strain of a point operation (default $\tau$) | Å |

---

### Part A — Model information

`ModelSummary.jsx` returns `null` outright — **no card at all, not even Model information** — when
`structure.latticeVectors` or `structure.supercell` is missing (`if (!summary) return null`). The
card header shows the file *basename* (`structure.source.split('/').pop()`, fallback
`'Structure file'`) with the full path only as the hover `title`; `structure.source` is the parsed
file's `path`. On a phone the title spans the card and rounds both top corners.

#### Step 1. Read the lattice and supercell from the `.rmc6f` header

**Input**: the raw text of the selected `.rmc6f` file. The choice of *which* `.rmc6f` the whole page
analyses is made by `chooseStructureFile()` in
[`browserData.js`](../../web_app/frontend/src/browserData.js), which stem-matches the model against the
run's output files.

`pickStructureFile()` applies the order in Run Dashboard Step 3. A match beside the model
wins over a model with no matching output. In either case the shallowest folder wins first.

`readRmc6fCellVectors()` scans every line and takes:

- the line whose first token is `Supercell` → $N$ = the **last three** whitespace tokens;
- the line whose first token is `Lattice` → the **next three lines**, each split on whitespace,
  become the rows of $L$ (Å).

If either is missing the parse throws `<file> is missing lattice or supercell metadata` (the Python
wording; the browser error names the file too) and no summary is shown. Note that the last
`Supercell`/`Lattice` occurrence in the file wins (the loop overwrites). The shared reader is
`rmc6f.js` → `readRmc6fCellVectors(text, name)`; every browser reader splits lines on
`LINE_BREAK = /\r\n|\r|\n/`, so a file with bare-CR line endings (which Python's universal newlines
always read) no longer throws in the browser.

**Numeric validation (0.6.0).** Every header number is read with the atom lines' Fortran-aware
`parseFortranNumber()` (`0.207312D+02` is 20.7312), and the header must describe a real cell. Each
check throws `<file>: …` and stops the parse, so no summary, map or table is built from it:

| Check | Error text after `<file>: ` |
|---|---|
| $N$ = three positive integers (`2.0` and `0.3D+01` count; `0`, `-1`, `2.5`, `NaN` do not) | `supercell dimensions must be three positive integers, got '<tokens>'` |
| no blank or missing row among the three lattice rows | `the Lattice vectors block is truncated (expected three rows of three numbers)` |
| each row exactly three finite numbers | `lattice vector <i> must be three finite numbers, got '<row>'` |
| $\det L = \mathbf{a}\cdot(\mathbf{b}\times\mathbf{c})$ finite | `lattice vectors give a non-finite cell volume (values too large)` |
| $\lvert\det L\rvert > 10^{-8}\,\lvert\mathbf{a}\rvert\lvert\mathbf{b}\rvert\lvert\mathbf{c}\rvert$ | `lattice vectors are singular (zero cell volume)` |

The checks run in that order. The singular threshold is relative, so it does not depend on the
units or size of the box: real cells have a normalised volume of 0.01–1, while an exactly
collinear or coplanar lattice leaves round-off near $10^{-16}$. Before 0.6.0 none of this was
checked: `Supercell dimensions: 0 0 0` folded every atom onto the origin, a NaN row reached the
symmetry finder as `NaN` distances (the card degraded to `P1` with 0 operations), a collinear lattice
gave a PCA anisotropy of $10^{14}$, a $10^{300}$ lattice gave all-zero bond-angle counts, and a `D`
exponent was a raw float error in Python and a `NaN` in the browser.

**Code**: `rmc6f.js` → `readRmc6fCellVectors()`; Python equivalent
`rmc_toolkits/parsers.py` → `read_cell_vectors()` / `_validate_cell_header()` uses the identical
rule, checks and messages. The shared cases are
`web_app/frontend/src/__tests__/fixtures/rmc6f_header_cases.json`, asserted by
`tests/test_parsers_rmc6f_header.py` and `src/__tests__/rmc6fHeader.test.js`. Every consumer —
the dashboard, the KDE and 3D views, PCA, Displacement Directions, Bond Geometry, the Frac
conversion — reads the header through these, so a bad header is a 400 on every Flask route and a
thrown error in every worker.

#### Step 2. Per-atom parsing, element counts, and reference sites

`structureFromRmc6f(file, maxPoints = 100)` hands the text to `parseRmc6fAtoms()` in
[`rmc6f.js`](../../web_app/frontend/src/rmc6f.js), which implements **one atom-line grammar shared
verbatim with Python** (`parsers.py` → `classify_rmc6f_atom_line()` / `iter_rmc6f_atoms()`):

- **Section.** Atom lines are the non-blank lines after the first line matching `/^\s*atoms\b/i`
  (`Atoms:`, `Atoms :`, `atoms:`, `Atoms (fractional coordinates):` …). Before it, the header's
  `Number of atoms:` (the *declared* count) and `Supercell` line are read.
- **Line layout**, anchored from the **front** — `id element [label] <data>`:
  `id` a non-negative integer; `element` a token starting with a letter, normalized like Python's
  `str.capitalize()` (`SE`/`se` → `Se`, in both runtimes); an optional label — a bracket group
  (`[1]`, or split as `[ 1]`) or one non-numeric token; then `<data>` of **exactly 7** tokens
  `x y z ref cx cy cz` (full layout) or **exactly 3** tokens `x y z` (legacy coords-only;
  `referenceNumber`/`cellIndices` come back `null`).
- **Numbers** accept Fortran `D` exponents (`0.743D-01`); `NaN`, `Inf`, `Infinity` and an all-`*`
  Fortran overflow field are *non-finite*; anything else is not a number.
- **Validation of every accepted line:** `ref` a positive integer, each cell index an integer in
  $[0, N_i)$ ($N$ from the `Supercell` line), coordinates finite.
- **Outcome per line:** a full atom, a coords-only atom, *skipped for non-finite coordinates*, or
  *unparsed* (no layout fits, or validation failed). Nothing is inferred by indexing from the end of
  the line any more: until 2026-09 the browser read the last seven fields, so one extra trailing
  field shifted every column (y, z became x, y; a cell index became the reference number) with every
  value still finite, while Python dropped the same lines and its `read_atom_indices()` reported cell
  indices as "sites".

The per-line outcomes are counted in a **parse report** — `{declaredAtoms, atomLines, parsedAtoms,
coordsOnlyAtoms, nonFiniteLines, invalidLines, firstInvalidLine, firstNonFiniteLine}`, identical keys
from `structureFromRmc6f` and from Flask `/api/structure` (`Rmc6fParseReport.to_dict()`) — and
`rmc6fParseWarning()` / `Rmc6fParseReport.warning()` turn it into one sentence (same wording in both
runtimes), e.g. `parsed 31196 of 52000 atoms declared in the header; 1 of 31197 atom lines unparsed
(first: '…')` or `2 atom lines skipped for non-finite coordinates (first: '…')`. It is returned as
`structure.parseWarning` (`null` when clean) and shown on the Model information card as a
**Parse warning** cell (full sentence in its ? help). **Zero parsed atoms is an error**, not an
empty card: the browser throws `<file>: no atoms could be parsed — <warning>` and Flask answers the
same message; a file with no Atoms marker fails with `<file> does not contain an Atoms section` in
both. On a **Live Data** re-read whose atom lines are *missing* — parsed plus coords-only plus
non-finite lines short of the declared count, i.e. a configuration RMCProfile is still writing
(a line cut mid-write counts as missing, since it is unparsed) — the Dashboard keeps the previous
complete summary of the same file and flags it with the *previous read* chip (`structureReport.js` →
`isIncompleteStructure()`), in both runtimes.
A complete file whose atom blew up to NaN/Inf/`****` has every line present, so it is shown at once
with its parse warning (before 0.6.0's review fix such a read was held back as "still being written").

A line can be valid and still carry the wrong site number or cell. `structure.labelWarnings` holds the
sentences about such labels (`[]` when they fit the positions), and the page's Problems section lists
them ("Atom labels") while the Detected SG card shows a group. What is checked, and its limits:
[pca-ellipsoid.md, Step 1](pca-ellipsoid.md#step-1--parse-rmc6f-into-per-site-displacement-clouds).

The grammar is pinned on 17 variants of a real configuration (CRLF, bare CR, tabs, BOM, no label,
split label, E and D exponents, trailing blank lines, three marker spellings, upper-case elements,
an extra trailing field, a trailing `M: 2.5` pair, a label-without-reference line, coords-only),
plus truncation, non-finite and index-validation cases, with the same expectations in
`tests/test_parsers_rmc6f_grammar.py` and `__tests__/rmc6fGrammar.test.js`.

From this:

$$\texttt{totalAtoms} = \#\{\text{full + coords-only atoms}\},\qquad
\texttt{elementCounts}[e] = \#\{\text{atoms with element } e\}$$

$$\texttt{atomIndices}[e] = \{\, \text{distinct reference numbers of element } e \,\}\ \text{(sorted ascending)}$$

`elementCounts` counts atoms in the **whole simulation box**; `atomIndices[e].length` is the number
of distinct **reference sites**, i.e. sites of the conventional cell — that is the "N sites"
sub-label under each element in the card. Note that `atomIndices[element].add(referenceNumber)` is
keyed by *the atom's own element token*, so a reference number carried by atoms of more than one
species (a chemically mixed / swapped site) lands in more than one element's set; see Step 5 for the
consequences. The card's "Total atoms" line likewise shows `totalAtoms` with
$\sum_e |\texttt{atomIndices}[e]|$ as its sub-label (`ModelSummary.jsx` → `summary.referenceSites`).
The per-element and total "N sites" sub-labels render only when the count is $>0$.

**Display order.** `structure.elements` is `Object.keys(counts).sort()` (plain lexicographic, by code
point); the card's element rows are sorted independently by `a.localeCompare(b)` over the element
token (locale-aware). The two orders can differ under a non-default locale.

The `points` array (the 3D/slab preview sample) is a stride subsample followed by a hard cap:

```
stride = max(1, ceil(nAtoms / maxPoints))
points = atoms.filter((_, i) => i % stride === 0).slice(0, maxPoints)
```

The `.slice()` is defensive: since `ceil(n / ceil(n/m)) ≤ m` for all $n$, the stride filter can never
exceed `maxPoints` and the slice never actually truncates (checked by enumeration for
$n \le 5000$, $m = 100$). Each sampled atom's box coordinate is folded straight into one unit cell as
$((x_i N_i)\bmod 1 + 1)\bmod 1$; subtracting the atom's cell index first would be equivalent (it only
removes an integer before the modulo), which is why this fold **also works for the old coords-only
format** that carries no cell index. **The subsample never touches the summary numbers or the
symmetry finder** — those use all atoms / all reference sites.

`maxPoints` is **not** a single app-wide constant:

- **Run Dashboard** — `100` by default in both modes. Cell repeats and shared-site comparisons
  need every atom (Step 6b).
- **KDE/3D page** — `STRUCTURE_MAX_POINTS = 1000000` (`StructurePage.jsx`), used for both the worker
  post and the Flask query, so `points` there is effectively unsampled (stride 1 for any realistic
  configuration).

Both pages use the full basis for the file cell. Neither folds the cell nor compares kinds
using a sample. The Flask endpoint
additionally clamps the request to $[100, 10^6]$ (`app.py`, `MAX_STRUCTURE_POINTS = 1_000_000`) and
samples *per reference site* (`_sample_atoms_by_site()`) rather than by a flat stride.

The `.rmc6f` header's declared `Number of atoms:` is compared with the atoms actually accepted
(the parse report above); a mismatch is reported, never silently shown as the atom count.

**Code**: `browserData.js` → `structureFromRmc6f()`; `rmc6f.js` → `parseRmc6fAtoms()`,
`classifyAtomLine()`, `parseAtomLine()`, `parseFortranNumber()`, `rmc6fParseWarning()`.

**Python counterpart** (`rmc_toolkits/parsers.py`), used in Flask mode: `/api/structure` calls
`parse_rmc6f_atoms(path, include_coords_only=True)`, the same grammar and report, so both runtimes
count the same atoms (coords-only included) under the same element names, and `atomIndices` is built
from the same accepted full-layout lines (`read_atom_indices()` now reuses `iter_rmc6f_atoms()`).
`iter_rmc6f_atoms()` itself yields **only full-layout atoms by default** — its records promise an
integer `reference_number` and `cell_indices` to the PCA and Frac-conversion consumers — and yields
the coords-only records (with those two fields `None`) when called with `include_coords_only=True`;
pass `report=Rmc6fParseReport()` to receive the counts.

#### Step 2b. Run counters from the header (`readMovesMetadata`)

`structureFromRmc6f` also calls `readMovesMetadata(file.text)` and returns the result as
`structure.moves`. It slices the header up to the Atoms marker (the same case-insensitive
`/^[ \t]*atoms\b/im` rule as the atom parser), with a 4000-character fallback when the marker is
absent or at index 0, and applies four regexes:
`Number of moves generated:`, `… tried:`, `… accepted:` (each `([\d.]+)`) and
`Accumulated time \(s\)[^:]*:\s*([\d.]+)`. Each field is `Number(match[1])` or `null`, and the whole
object collapses to `null` unless at least one value is finite.

The **Python equivalent** is `parsers.read_moves_metadata()`, which `/api/structure` returns as
`moves` in Flask mode (same regexes and header slice; keys present only for the counters found, as
floats). In both runtimes the counters are **rendered on the Model information card** —
`ModelSummary.jsx` shows Generated / atom, Accepted / atom and Accepted / generated via `moveRatios()`
([`moveStats.js`](../../web_app/frontend/src/moveStats.js)), each row only when its inputs exist — and
they feed the AI-assistant run context (`runContext.js`: acceptance ratio $=$ accepted/**tried**,
accepted moves per atom, accumulated time in hours). Note the two acceptance ratios use different
denominators: the card divides by moves **generated**, the context by moves **tried**.

**Code**: `browserData.js` → `readMovesMetadata()`, called from `structureFromRmc6f()`;
`parsers.py` → `read_moves_metadata()`, called from `app.py` → `structure()`; `moveStats.js` →
`moveRatios()`; `ModelSummary.jsx`.

#### Step 3. Conventional-cell edge lengths

The `.rmc6f` lattice vectors describe the *box*; the conventional cell is obtained by dividing each
row by its supercell multiplicity:

$$\mathbf a_i = \frac{\mathbf L_i}{\max(N_i,1)},\qquad
a_i = |\mathbf a_i| = \frac{\sqrt{\sum_k L_{ik}^2}}{\max(N_i,1)} \ \ [\text{Å}]$$

Displayed as `a × b × c` with **at most** 3 fractional digits — `formatNumber()` is
`Number(value).toLocaleString(undefined, { maximumFractionDigits: digits })`, a *maximum*, not a
fixed precision, so trailing zeros are dropped (a 5 Å edge renders as `5`, not `5.000`). The same
helper renders every figure on the card: `digits = 3` for cell edges, `1` for angles, `0` for counts
and supercell multiplicities (counts are *rounded* for display, never validated as integers). Passing
`undefined` as the locale means the **viewer's** locale decides the decimal separator and digit
grouping — a French locale renders 10.532 Å as `10,532`.

**Code**: `ModelSummary.jsx` → `vectorLength()` and the `summary` memo; the same expression is
duplicated verbatim in
[`llm/context/runContext.js`](../../web_app/frontend/src/llm/context/runContext.js) →
`structureContext()` (deliberate duplication — the `src/llm/` module is not allowed to import from
the host app, per [AGENTS.md](../../AGENTS.md)), and the same division by `max(N_i, 1)` gives the unit-cell vectors of the `dispA` pass in `browserData.js` (`unitVectors`).

#### Step 4. Cell angles

$$\alpha = \angle(\mathbf A_{\mathrm{box},2},\mathbf A_{\mathrm{box},3}),\quad
\beta  = \angle(\mathbf A_{\mathrm{box},1},\mathbf A_{\mathrm{box},3}),\quad
\gamma = \angle(\mathbf A_{\mathrm{box},1},\mathbf A_{\mathrm{box},2})$$

with

$$\angle(\mathbf u,\mathbf v) = \frac{180}{\pi}\,
\arccos\!\left(\mathrm{clamp}\!\left[\frac{\mathbf u\cdot\mathbf v}{\max(|\mathbf u||\mathbf v|,\,10^{-12})},\,-1,\,1\right]\right)$$

The angles are computed from the **box** vectors, not the conventional-cell vectors. This is exact,
not an approximation: dividing each row by a positive scalar $N_i$ leaves all pairwise angles
unchanged. The $10^{-12}$ floor on the denominator and the $[-1,1]$ clamp guard against a
degenerate/zero row and against `acos` domain error from round-off. Displayed in degrees with **at
most** 1 fractional digit (`maximumFractionDigits: 1`), so a right angle renders as `90°`, not
`90.0°`.

**Code**: `ModelSummary.jsx` → `angleBetween()`; duplicated in `runContext.js` → `angleBetween()`
(identical, except `runContext` rounds to 4 significant digits for the LLM context).

#### Step 5. The average-structure basis (what the symmetry finder actually sees)

This is the step that turns a disordered RMC snapshot into an "average structure". Every atom
carries a **reference number** identifying which site of the conventional cell it is a copy of. The
loop **returns early for any atom with `referenceNumber === null`** — before `atomIndices` and before
the `rnAcc` accumulator — so the old coords-only format contributes to `totalAtoms` and
`elementCounts` and to `points`, but produces an *empty basis* and hence no symmetry analysis at all.

For each remaining atom, its position *within one conventional cell* is the box fraction taken
modulo 1 after multiplying by the supercell multiplicity:

$$w_i = \big((x_i \, N_i) \bmod 1 + 1\big) \bmod 1,\qquad i=1,2,3$$

where $x_i$ is the fractional box coordinate (the doubled modulo is the JavaScript idiom for a true
modulus, since `%` is a sign-following remainder).

**Supercell guard.** This fold uses the **raw** `supercell[i]`, whereas every other use of the
multiplicity divides by `Math.max(supercell[i], 1)` — the card's cell lengths (`ModelSummary.jsx`),
`unitVectors` (the `dispA` pass) in `browserData.js`, and `conventionalCell()` in
`symmetryModel.js`. Before 0.6.0 a header declaring `0` (or a non-integer) therefore gave a *guarded*,
finite conventional edge on that axis while collapsing every atom's $w_i$ to 0 — a one-site basis
and a spurious high-symmetry answer, with no error raised. `readRmc6fCellVectors()` now rejects such
a header (Step 1, numeric validation), so the raw and guarded values always agree; the `Math.max`
guards remain as defence only.

The per-site representative is the **circular mean** of $w$ over all box copies of that reference
number, computed independently on each axis:

$$\bar w_i = \frac{1}{2\pi}\,\operatorname{atan2}\!\Big(\textstyle\sum_c \sin 2\pi w_i^{(c)},\ \sum_c \cos 2\pi w_i^{(c)}\Big)
\ \ \text{wrapped into } [0,1)$$

A circular (not arithmetic) mean is required so that a site straddling the cell boundary
($w\approx0 \equiv w\approx1$) averages to the true position rather than to $0.5$. This is asserted
by `structureFromRmc6f site displacement (dispA) › handles a boundary-wrapping site (mean at 0 ≡ 1)`
in [`__tests__/browserData.test.js`](../../web_app/frontend/src/__tests__/browserData.test.js).

The per-site spread comes from a **second pass** over the atoms (`averageSites`, which also counts each
site's atoms and their elements; the cell fold of Step 6b calls the same function on its places). Each copy's within-cell offset from
its site mean is wrapped to the nearest image, $d_i = w_i - \bar w_i - \operatorname{round}(w_i - \bar w_i)$,
and mapped to Cartesian Å through the conventional-cell vectors $\mathbf a_i = \mathbf L_i / N_i$,
$\Delta\mathbf r = \sum_i d_i\,\mathbf a_i$, so the **full metric** enters. The site's rms displacement is

$$u_s \;\equiv\; \texttt{dispA} = \sqrt{\big\langle |\Delta\mathbf r|^2\big\rangle - \big|\langle\Delta\mathbf r\rangle\big|^2}
= \sqrt{\operatorname{tr} C_\mathrm{cart}}\ \ [\text{Å}]$$

— the square root of the trace of the site's Cartesian displacement covariance (population
normalization), i.e. $\sqrt{3\,U_\mathrm{iso}}$ in the PCA page's terms, independent of the cell
setting. Until 2026-09 it was $\sqrt{\sum_i(\sigma_i^{\mathrm{frac}} a_i)^2}$ with a per-axis circular
standard deviation $\sigma_i^{\mathrm{frac}}$ and edge **lengths** $a_i$, which drops the metric
cross-terms: for an isotropic cloud it read +10 % in a hexagonal cell and +23 % for fcc in its 60°
rhombohedral primitive cell (the same crystal gave different values in different settings); on the
orthogonal demo run the two agree within 0.2 %. `__tests__/dispMetric.test.js` pins the new value
against a directly computed Cartesian rms for hexagonal, rhombohedral and cubic cells.

This rms displacement is **not shown on the card**; it is consumed by the AI-assistant context
(`runContext.js` → `symmetryContext()` aggregates `mean_disp_A` / `max_disp_A` per Wyckoff orbit). It is
a **single-snapshot** spread: static disorder and thermal motion together. The unit test pins the
two-copy $\pm0.02$-fraction case on a 10 Å edge at exactly $0.2$ Å.

The same second pass gives each site's first two moments in cell fractions, which only the CIF
export (Part C) reads: `mean` $=\bar w + \langle \mathbf d\rangle$, the **arithmetic** mean of the
copies unwrapped about the circular-mean centre (the circular mean leans towards the mode of a
skewed or split site), and `covFrac` $=\langle \mathbf d\mathbf d^{\mathsf T}\rangle - \langle\mathbf d\rangle\langle\mathbf d\rangle^{\mathsf T}$,
the population covariance (÷ $n$, so a one-copy site has a zero covariance, not `NaN`). `count` is
the number of copies across all species and `elementCounts` the count per species.

Sites are keyed by reference number and emitted **sorted by reference number**, as
`{ el, referenceNumber, frac, dispA, count, elementCounts, mean, covFrac }`. Per the early return
above, an oldest-format file yields an empty basis, hence the Model information card and no
Detected SG card.

**Site labels and fillings.** The most abundant real element names a site (`el`). A tie goes
to the first symbol in code-point order. A site containing only `Va` keeps that label.
Only the basis asks `siteSpecies` in `siteLabel.js` and `site_species` in `structure_basis.py`
to ignore `Va`. Distortion and PCA still count it as a species.

All copies, listed `Va` atoms included, enter `frac`, `mean`, `dispA`, `covFrac` and the raw
counts. A basis row missing either count field represents a full site of its label. The per-element `atomIndices` of Step 2 still counts a shared reference number once per
species, so the sum of the card's site counts can exceed the number of basis rows.

**Code**: `browserData.js` → `structureFromRmc6f()`, the `rnAcc` accumulator (the circular means) and `averageSites()`.

**Python counterpart** (Flask mode): [`rmc_toolkits/structure_basis.py`](../../rmc_toolkits/structure_basis.py)
→ `structure_basis(atoms, lattice_vectors, supercell)` (and `read_structure_basis(path)`), which
`/api/structure` returns as `basis` from the same parse as the rest of its payload. It takes the
browser's floating-point steps in the browser's order — the same fold
$((x_i N_i) \bmod 1 + 1) \bmod 1$ with C's `fmod`, the per-site sums in file order (`np.bincount`),
`Math.round`'s rule for the wrap ($\operatorname{round}$ sends a tie towards $+\infty$:
`_round_half_up`, since `np.round` sends it to the even neighbour), the same products and sums for
$\Delta\mathbf r$, `mean` and `covFrac`, and the majority rule for `el` — so the two runtimes
differ only where their `cos`/`sin`/`atan2` do: on the demo run by at most $2.3\times10^{-16}$ in
`frac`, $8\times10^{-17}$ Å in `dispA` and $1.3\times10^{-19}$ in `covFrac`. The golden
`structure_basis_fixture.json` (`tests/generate_structure_basis_fixture.py`: the demo run, a synthetic
oblique-cell configuration with an edge-straddling, a minority-first mixed, a split, a correlated,
a tied still, a Cu/Va and a one-copy site plus coords-only atoms, and a coords-only file) holds `structureFromRmc6f` to it at
$10^{-12}$ (`structureBasisParity.test.js`), and the server's demo basis gives the browser's ladder,
orbits and CIF byte for byte; `tests/test_structure_basis_fixture.py` keeps the golden current. A
basis holding NaN or Infinity (a coordinate so large that $x_i N_i$ overflows) is a computed result,
so the route refuses it with a 400 (`_require_finite_basis`) instead of nulling it like a data point.
Above the finder's 2000-site cap the route sends no rows, only `basisOmitted: { sites, cap }` (Part B,
*Where and how often this runs*).

#### What Model information does *not* compute

There is **no cell volume and no number density** on this page. `ModelSummary.jsx` computes only
lengths, angles, counts and site counts; `runContext.js` mirrors the same set.

The only determinant in this subsystem is `det3()` in
[`symmetry.js`](../../web_app/frontend/src/symmetry.js), and it has exactly two call sites — neither of
which is a volume:

- `latticePointOps()` — keep only unimodular candidates, $|\det R| = 1$ (Step 7);
- `classifyRotation()` — split proper ($\det = +1$) from improper / roto-inversion ($\det = -1$)
  operations, which is what drives the rotation-type table of Step 10(d).

The metric tensor $G$ is likewise built only for the automorphism test; $V = \sqrt{\det G}$ is never
evaluated.

Number density $\rho_0$ (Å⁻³) is computed elsewhere in the app, for a different purpose — the Auto
StoG scaling pipeline — and never from the `.rmc6f` model. The conversion from a chemical formula and
a mass density lives in [`rmc_toolkits/scattering.py`](../../rmc_toolkits/scattering.py) →
`number_density_from_mass_density()`; the `NUMBER_DENSITY` header of a STOG `.dat` input is parsed in
[`rmc_toolkits/parsers.py`](../../rmc_toolkits/parsers.py) → `read_dat_header()` (→ `number_density`).
The scaling engines ([`rmc_toolkits/scaling.py`](../../rmc_toolkits/scaling.py),
[`workers/autoScale.js`](../../web_app/frontend/src/workers/autoScale.js)) only *consume* `config.rho0`
(and `estimate_rho0()` iterates it). That path is documented in its own section.

---

### Part B — The Detected SG symmetry finder

Part B is pure JavaScript (no React, no I/O) in the following modules under `web_app/frontend/src/`:

| Module | Role |
| --- | --- |
| [`symmetry.js`](../../web_app/frontend/src/symmetry.js) | lattice rotations, operation search and refinement, closure walk, ladder, point group, orbits (Steps 7–14), the operation estimate |
| [`siteFillings.js`](../../web_app/frontend/src/siteFillings.js) | element overlap, filling tests and closed subgroup selection (Steps 8, 9, 11, 14) |
| [`siteFillingChance.js`](../../web_app/frontend/src/siteFillingChance.js) | chance of a difference in filling: exact for few atoms, else χ² (Step 11) |
| [`gamma.js`](../../web_app/frontend/src/gamma.js) | regularised incomplete gamma function shared with the orientation engine |
| [`siteFillingText.js`](../../web_app/frontend/src/siteFillingText.js) | card, help, Copilot and CIF wording |
| [`spaceGroupSymbol.js`](../../web_app/frontend/src/spaceGroupSymbol.js) | screw/glide analysis, centering, the standard-setting search, the H–M symbol, the lower-bound check (Step 10) |
| [`spaceGroupTable.js`](../../web_app/frontend/src/spaceGroupTable.js) | the 230 groups: number, standard short symbol, crystal class, pre-2002 `e`-glide spellings |
| [`wyckoff.js`](../../web_app/frontend/src/wyckoff.js) + [`wyckoffTable.js`](../../web_app/frontend/src/wyckoffTable.js) | Wyckoff positions of the 230 groups and the letter assignment (Step 14) |
| [`symmetryModel.js`](../../web_app/frontend/src/symmetryModel.js) | structure → finder glue: the cell, the basis-size cap and operation budget, orbits and letters in the naming cell |
| [`cellFold.js`](../../web_app/frontend/src/cellFold.js) | the card's *Cell repeats*: the structure folded atom by atom into a smaller cell before the finder reads it (Step 6b) |

Tests: `web_app/frontend/src/__tests__/symmetry*.test.js`, `siteFill*.test.js` and `wyckoff.test.js` (the 230-group
fixtures in `__tests__/fixtures/spaceGroups.js`, well-known structures in
`__tests__/fixtures/symmetryStructures.js`).

**Convention**: fractional coordinates are **column vectors** and operations act as
$\mathbf x' = R\,\mathbf x + \mathbf t$. The lattice matrix $A$ stores lattice vectors as **rows**,
so a Cartesian position is $\mathbf r = A^{\mathsf T}\mathbf x$ (Å) and
$|\mathbf r|^2 = \mathbf x^{\mathsf T} G\, \mathbf x$ with $G = AA^{\mathsf T}$.

#### Step 6. Build the conventional cell

$$A_{ij} = \frac{L_{ij}}{\max(N_i,1)}$$

i.e. row $i$ of the box lattice divided by the $i$-th supercell multiplicity. This is a *declared*
conventional cell — it is whatever cell the `.rmc6f` header says the box tiles. If the RMC box was
built on a primitive cell, or on a non-standard setting, the finder analyses that cell.

**Code**: `symmetryModel.js` → `conventionalCell()`.

#### Step 6b. Cell repeats: a set-up supercell folded into the true cell (`cellFold.js`)

A run can be set up with a supercell as its "unit cell": a 2 × 2 × 2 block of the true cell, say, with
a site number for each of its eight parts. The finder then analyses that block (and often declines it:
too many translations, Step 12). The card's three **Cell repeats** say how often the true cell repeats
along a, b and c in the `.rmc6f` unit cell, whole numbers from 1 to 8 (`FOLD_RANGE`). With
**1 × 1 × 1**, the default, nothing below applies.

With other numbers $n_1 n_2 n_3$ the cell is $A_{ij} = L_{ij} / (N_i n_i)$, the supercell
$N_i n_i$, and the basis is made again from the atoms, **atom by atom**:

1. **The first places.** Every average site of the file (Step 5) is laid into the small cell,
   $w_i = (n_i\,\texttt{frac}_i) \bmod 1$, with its elements. `frac`, the circular mean, is used and
   not `mean`: where site numbers are wrong, the mean of a site lies between two places. The sites are
   then joined, the closest pairs first, by two rules in turn. A place takes at most $n_1 n_2 n_3$
   sites, whatever the rule; it is counted in **sites of the file**, not in atoms, so a site that
   every part has is a full place however few atoms it holds.
   Only **images of one another in different parts** are joined, in every rule: two sites of the
   file are such images when they lie nearer to one another in the small cell than in the file's own
   cell, by more than 0.5 Å (half of `SAME_PLACE_A`). Both distances are to the nearest image in
   their cell (item 2), so a hexagonal or oblique cell is judged as a cubic one, and no part is
   numbered for it, so a site at the cell's border is treated like any other. Two sites of the same
   part are equally far in both cells and stay two places, however close (a split site, an O–H
   pair) and however full. Not so two sites of one part near opposite faces of the small cell: each
   is as near to the other's copy in the next part as an image would be, and they are taken for
   images (O at 0.12 and H at 0.88 along an axis that repeats, 0.96 Å apart through the face: one
   mixed place). Where two positions lie about half a small cell apart, in the same part or in
   parts next to one another along that direction, the image in another part is no nearer than the
   direct way: such a tie is not taken for an image either, and the two stay two places. The test
   holds for every two sites of two places.
   1. Images within 1 Å (`SAME_PLACE_A`) are one place, whatever their elements: another element on a
      site in some parts gives one mixed place.
   2. Then, however far: a place with **fewer than half** its sites joins the nearest place of its
      own element that has **at least half** of them and still has room. A site that sits 1.5 Å off
      in one of eight parts of a 3.9 Å cell is therefore the same place as in the other seven, and
      its offset becomes displacement. The fold keeps the greatest distance over which this rule
      joined two places, from mean to mean (`fold.joinedA`, Å; 0 where it joined none), and above 1 Å the card says so:
      *Average positions up to 1.5 Å apart were laid together as one place.* It mostly ends in the place's $U$, but not where the atoms then go
      elsewhere (vacancies that all carry another site's number: the note, and a small $U$).
      Two places that each have fewer than half their sites are never joined this way. The
      rule comes last, so an atom of another element on a site meets that site's place (rule 1)
      before any far place of its own element.

      **How far.** Up to half the diagonal of the small cell, the farthest two positions in it can
      lie apart. A limit of half the cell holds only next to a filled neighbour: a site displaced
      along an axis that repeats lies, beyond half the cell, nearer the same place of the next
      cell, and where the neighbouring part fills that place the tie above keeps the site a place of
      its own, 0.125 beside 0.875, where it can be seen. Measured for a Ti site displaced by 0.2 to
      2.6 Å in one part of a 3.9 Å cell, along each axis at 2 × 2 × 2 and along a and c at
      2 × 1 × 3: one place up to 1.6 Å (with the note from 1.2 Å on), a place of its own from 1.8 Å
      on (the limit is half the cell less 0.25 Å). Along an axis that does not repeat (b at
      2 × 1 × 3) nothing contradicts: the site is joined at every distance, through the cell's face
      where that is nearer (2.0 Å off: one place, and the note says 1.9 Å). The same where the
      neighbouring parts leave the place empty (two Li positions 2.0 Å apart in a 4 Å cell, the
      sparse one in a part whose neighbours lack the other: one place, $U$ 0.21 Å², the note says
      2.0 Å).

   A pair is joined when its rule holds for the two places as the rule finds them and again for what
   they have grown into when the pair's turn comes, with the distance then between their means. In
   a file with a number for each atom two stray atoms of two places therefore do not join the places
   (Li on two positions 1.7 Å apart, each in exactly half of the cells, 50 invented boxes: all right at 0.15 Å motion, 48
   at 0.20 Å).
2. **The atoms.** Each atom goes to the nearest place where its element occurs, however far. The
   distance is the shortest among the **27 images** around the one nearest along each axis. (In a
   hexagonal or oblique cell the image nearest along each axis is not the nearest from about half
   the cell's width on.) The 27 hold the nearest image in cubic to orthorhombic, hexagonal and
   rhombohedral cells, in monoclinic cells up to about β = 115° and in triclinic cells with angles
   between 75° and 105°, unless the edges differ very much. In a more oblique cell a distance near
   half the cell's diagonal can come out too long, by up to 0.75 Å in 46 of 36 000 random pairs with
   angles between 60° and 120°. To keep this short an atom is first compared with
   the place it had, in the first pass the place of its own site: if it lies no farther from it than
   halfway to the next place that shares an element (item 3), no other place of its element can be
   nearer, by the triangle inequality; only the other atoms are compared with every place. The
   places are then averaged from their atoms (`averageSites`, the function of Step 5, with the place
   as the centre and each atom at the image found for it), and a place no atom came to is dropped.
   This is done five times (`PASSES`); the last pass's rows are the basis. A row's `frac` is the mean
   of the pass before; `mean`, `covFrac`, `dispA`, `count`, `elementCounts` and `el` are those of its
   atoms; its `referenceNumber` is the site of the file from which most of its atoms of that main
   element come (the lowest number among equals), so it is always a site that holds the element.
3. **Atoms beyond halfway.** After the last pass the fold counts the atoms that lie farther from
   their place than half the distance from that place to the nearest other place that shares an
   element (`fold.farShare`). With ordinary motion there are none. From 1 % on (`FAR_SHARE`) the card
   says so: these atoms may be counted at the next place, and places, counts and $U$ are less
   certain. It does not say that they are miscounted (in an invented box with two Na places 2 Å apart,
   one of them spread widely, 12.5 % lie beyond halfway while every atom is at its own place), and
   the share is of all atoms: one place can be off by more. Places are named too, because with a
   site number for each atom strong motion can leave a place split in two, and the number of
   places and the group are then wrong as well (a perovskite set up as 6 × 6 × 6 with 0.30 Å in each
   direction: 7 places for 5 and P1 for Pm-3m, with the note; 5 places and Pm-3m at 0.15 Å; a
   body-centred cell as 8 × 8 × 8 with 0.25 Å: 6 places for 2, with the note). A site that sits
   0.7 Å off in another direction in each part can be split too, also with one site number for each
   part (three places for one in 16 of 50 invented boxes, with the note).

What this means for a structure that does differ between the parts:

| In the file | After the fold |
| --- | --- |
| a site shifted in one part by less than about half the small cell (0.9 or 1.5 Å of 3.9 Å, in one of eight) | one full place; the shift is in its displacement, and from 1 Å on the card names the distance |
| a site shifted in one part by more, along an axis that repeats, next to a part that has the place (2 Å of 3.9 Å) | a place of its own, 0.125, beside the place it left, 0.875 |
| a site shifted in one part by any distance along an axis that does not repeat, or next to parts that lack the place | one full place, with the card's note |
| two sites of one part near opposite faces of the small cell, within 1 Å through the face | one place |
| a site missing in some parts | the place stays, partly empty (0.875, 0.375 …) |
| an atom between full places in one part | its own place, 0.125 |
| two places of one element, each in half of the parts, more than 1 Å apart | two half-full places |
| a partly filled site that every part has (4 in 10 atoms, say), or two sites 0.8 Å apart in every part | as in the file: each its own place |
| another element on a site in some parts | one mixed place |
| another element on two different sites, in one part each | two mixed places |
| one element at two places 4.8 Å apart, both in one part only | two places, 0.125 each |
| one element at two places half a cell apart, in parts 0 to 2 and 0 to 4, or in parts 0 to 2 and 3 to 7 | two places, 0.375 and 0.625 |
| two sites 0.8 to 1 Å apart in the same part or parts only (H and H, O and H) | two places |
| two sites 0.8 Å apart, one in one part and one in that part and four others | two places, 0.125 and 0.625 |
| vacancies written with the site number of another part | the atoms decide: the places, counts and $U$ of the true cell |

A real pattern between the parts is thus averaged away: it turns into thermal motion, or into a mixed
or partly empty site. That is the purpose of the fold, and its limit.

What the fold does not repair, or cannot tell apart:

- **A split site.** Two positions of one element that never share a part, one of them in fewer
  than half the parts and the other in at least half, are one place with a large $U$: that is
  the normal result of rule 2, which cannot tell them from one site displaced in some parts. More
  than 1 Å apart the card says how far apart the sites were (50 of 50 invented boxes with a number
  for each atom, the positions 1.7 Å apart, the sparse one in 30 % of the cells: one place, $U$
  0.19 Å², with the note). Within 1 Å rule 1 joins them whatever their numbers and no note is
  given (0.8 Å: $U$ 0.05 Å²); one after another it can also join sites that lie up to 1.4 Å apart
  around one place (a Ti site 0.7 Å off its place in another direction in each part). At 0.8 to
  0.9 Å such a site can come out as several places, without a note (128 of 720 invented boxes).
- **A site displaced onto another place of its element** (within reach of it, but less than half a
  cell from its own): its atoms are laid on the nearest place, as every atom is, so that place
  counts them (an O site 1.98 Å off along a face diagonal in one of eight parts: 1.125 and 0.875).
  They lie near it, so no note is given.
- **Site numbers of two sites exchanged** in part of the boxes are not repaired, because the first
  places come from the file's sites: they give two partly empty places on one spot, and the CIF is
  refused with its own sentence. Vacancies numbered as another part are repaired (below).
- **A site of another element about 0.5 Å from a full place**, in a file with a site number for each
  atom, can take an atom of that place, which is then split in two. In 100 invented boxes this
  happened in 3 at 0.08 Å motion, without a note, and in 92 at 0.15 Å, with the card's note.

**Where the atoms come from.** Folding and comparing kinds on shared sites both need every atom
in `points`. Atomic Density already requests the full box. The Dashboard normally requests up to
100 atoms (`DASHBOARD_MAX_POINTS`). It requests the full box while a repeat is set (App's
`everyAtom`) or while *Options* is open on a box with more than 100 atoms and a shared site.
When neither applies it returns to the sample. A change of limit reads the model again through
the same structure worker or Flask endpoint, with the same checks for incomplete saves.
Omitting `maxPoints` requests the maximum of 1 000 000 points in either mode.
If the read of every atom fails or
comes back short, the model on the page stays, marked *previous read*, with the card and its repeat
fields (which can be set back to 1). A server folder is asked for it again by the next Load or Live
Data poll, also while only a log grows; this holds for a re-read of the save on screen, and a
refused read of a new save clears the model as before. A picked folder is not asked again by a
Live Data poll that finds the file unchanged, as before this change: the next save of the model
reads it again, or setting the repeats to 1 × 1 × 1 and back. An answer that will not change (the
server refuses the request itself) is not asked for again either.
On a model with shared sites, changing the repeats while *Options* is open does not retry a
failed full read, so set all three repeats to 1, then close and reopen *Options* to try again.

**Who folds.** The Detected SG card folds the structure it is given (`foldStructure(structure,
foldCells)`), and the Copilot's run folds the structure the Dashboard publishes (`useCopilotRun`,
`LoadedRun.foldCells`), only once the Copilot has been opened; with it open the same structure is
folded twice. The result is one of three things:

- the folded structure;
- `{ fold: { cells, refused } }`, where the cell is not divided: `only N of its M atoms are read`
  while the page still holds the sample (or for a model of more than 1 000 000 atoms). The finder
  reads it as **"not analysed · cell not divided"** with that reason, so no group of the file's
  cell stands under the new repeats;
- the model itself, where it has more average sites than the finder reads (2000,
  `MAX_SYMMETRY_SITES`) or none: the card then shows the finder's own "not analysed" sentence.

**Time.** The fold runs on the main thread, once for each structure and division (three fields set
one after another fold three times). Measured (Node, one core of an Apple M-series laptop): 110 000
atoms on 40 sites 0.3 s, 39 000 atoms on 1456 sites 0.6 s, 266 000 atoms on 200 sites 0.9 s,
250 000 atoms on 2000 sites (the cap) 1.5 s; the three fields set one after another for 40 000 atoms
on 2000 sites, 1.4 + 1.0 + 0.9 s. The joining and the halfway distances compare every two places;
beyond that only the atoms farther from their place than halfway to the next are compared with
every place. No division is declined for its time. Repeats that do not fit the box leave many
atoms far from every place and take longer: up to 0.6 s for 110 000 atoms on 40 sites and up to 7 s
for 266 000 atoms on 200 sites, during which the page stands still; a box of 2000 sites that does
not repeat at all took 5 to 13 s, and minutes with very strong motion besides.

**Who reads the folded structure.** Only the Detected SG card (its group, ladder, shared-site comparisons and CIF, whose header
names the division) and the Copilot's `symmetry` block (ai-assistant.md). Model information, every
other page, every engine tool and the rest of the Copilot's context keep the file's cell; the
Copilot's own `detect_symmetry` and `measure_symmetry_lowering` do too. The orbits' `members` of a
folded group index the folded basis, which travels with it (`symmetry.fold.basis`). A run opened
outside the app (`openRunFolder`, the validation harness) is not folded: the repeats are not part of
its view.

**Known answers** (`cellFold.test.jsx`). The same invented box is written twice: as set up, with a
site number for each part, and with the true cell. The fold of the first must give the sites of the
second: means to 10⁻⁹, covariances to 12 decimals, counts, elements, the ladder's groups and the CIF
(which differs only by the line that names the division, and in the last digit of the origin shift in
its header, since `frac` is not a circular mean). This holds for rock salt set up as 2 × 2 × 2 (not
analysed as set up, Fm-3m folded), for a box with another element on one site and a site missing in one
part, for an oblique cell set up as 2 × 1 × 3, and for a hexagonal cell set up as 2 × 2 × 1 whose
vacancies carry the site number of another part (all of them, or 3 in 10). The rows of the table above
are tested one by one. With motion of 0.5 Å in each direction the counts stay within 2 % and the share
of atoms beyond halfway is 2 to 4 %. For the nearest image: in a hexagonal cell (a = 3.6 Å) one atom
is put 1.80 Å from its own place, 2.40 Å from the other place and 3.06 Å from the image of its own
place that is nearest along each axis; it stays with its own place, is counted beyond halfway, and
enters that place's spread with 1.80 Å. In a hexagonal cell of a = 2 Å two sites of one part 0.88 Å
apart stay two places, though along each axis the nearest image is another one. Wrong site numbers:
the 120 invented boxes whose vacancies carry the number of another part are all folded right, and
in a wider check 985 of 1 000, the other 15 with the card's note.

**Code**: `cellFold.js` → `foldStructure(model, cells)`, `foldNotes`; `browserData.js` →
`averageSites`; `Dashboard.jsx` (`everyAtom`: the read with every atom); `ModelSummary.jsx` and
`useCopilotRun.js` (the fold).

#### Step 7. Lattice point operations: integer automorphisms of the metric

**Input**: $A$ (Å), Cartesian lattice tolerance $\tau_L$ (`latticeTol`, Å; default: the pass
tolerance $\tau$).

The metric tensor is built explicitly,

$$G_{ij} = \mathbf a_i\cdot\mathbf a_j = \sum_{k}A_{ik}A_{jk} \qquad (G = AA^{\mathsf T},\ \text{Å}^2)$$

A linear map $\mathbf x \mapsto R\mathbf x$ preserves all lattice distances iff
$(R\mathbf x)^{\mathsf T}G(R\mathbf x) = \mathbf x^{\mathsf T}G\mathbf x$ for all $\mathbf x$, i.e.

$$\boxed{\,R^{\mathsf T} G R = G\,}$$

and it maps the lattice onto itself iff $R$ is an integer matrix with $|\det R| = 1$. The code
enumerates candidates **exhaustively, in a reduced basis** of the lattice:

- **Reduce** (`reduceBasis()`): an integer matrix $M$ ($\det M=+1$, rows = new basis vectors in the
  given basis) such that $A_r = MA$ is a reduced basis of the same lattice — each vector is
  repeatedly shortened by integer multiples of the others (pairwise size reduction, then
  $\mathbf b_k \pm \mathbf b_i \pm \mathbf b_j$), shortest first, until nothing shortens (the
  Minkowski conditions in three dimensions). A conventional cell is already reduced, so this only
  matters for an oblique cell.
- Every $3\times3$ matrix with entries drawn from $\{-1,0,1\}$: $3^9 = 19\,683$ patterns, iterated
  as a base-3 counter over `code = 0 … 19682`, taken as $R_r$ in the reduced basis.
- Keep those with $\det R_r \in \{+1,-1\}$ — **6960** of the 19 683 (verified by direct enumeration).
- Keep those whose **Cartesian lattice strain** (on $A_r$) is at most $\tau_L$, and carry each back to
  the given basis, $R = M^{\mathsf T}R_rM^{-\mathsf T}$ (an integer matrix, since $M$ is unimodular;
  fractional columns transform as $\mathbf x_r = M^{-\mathsf T}\mathbf x$).

**Lattice strain** (`latticeStrain()`). Used as if it were an isometry, $R$ acts on Cartesian
vectors as $M = A^{\mathsf T}RA^{-\mathsf T}$, whose Green strain is

$$E=\tfrac12\big(M^{\mathsf T}M-I\big)=\tfrac12\,A^{-1}DA^{-\mathsf T},\qquad D = R^{\mathsf T}GR-G\ [\text{Å}^2].$$

The cell edge $\mathbf a_i = A^{\mathsf T}\mathbf e_i$ is displaced by $|E\mathbf a_i| = \tfrac12|A^{-1}D\mathbf e_i|$,
and the strain of $R$ is the largest of the three (evaluated with $A = A_r$, the reduced cell's
edges — the same three edges as the given cell's for a conventional cell),

$$\varrho_L(R) = \max_i\ \tfrac12\,\big|A^{-1}D\,\mathbf e_i\big|\quad[\text{Å}].$$

It is 0 for an exact lattice symmetry and is on the **same Å scale as an atomic-position residual**
(Step 9). It is not an absolute threshold on $D$ scaled by the mean squared edge, so a long $c$ axis
does not loosen the test on $a$ and $b$ (a 2.8 % $a/b$ splitting in a cell with $c = 20$ Å is a
0.14 Å strain whatever $c$ is). A `NaN` lattice gives `NaN` strain and every $R$ is rejected.

Each surviving $R$ carries its strain into the operation's residual: $\varrho = \max(\varrho_\text{atoms},
\varrho_L)$ (Step 9). So a homogeneous strain of a higher-symmetry cell whose atoms still sit at
parent-compatible *fractional* coordinates is no longer invisible: a perovskite with $c/a = 1.004$
(0.016 Å) reads `P4/mmm` below 0.016 Å and `Pm-3m` above it, and the cubic rung of the ladder starts
at ≈ 0.016 Å. Because the accepted set of lattice operations need not compose (two operations that
each strain the cell by $\le\tau_L$ can compose to one that strains it by more), closure is not
assumed here: it is enforced on the final operation set (Step 11).

Verified by enumeration: a cubic metric ($a=10$ Å) yields exactly 48 operations; a primitive
hexagonal metric ($a=b=5$ Å, $c=8$ Å, $\gamma=120°$) yields exactly 24. The full holohedry order
(48, 24, 16, 12, 8, 4) also comes out for cubic P/F/I, tetragonal P/I, hexagonal, rhombohedral,
orthorhombic P/C/I/F and monoclinic P lattices each re-described by 59 random unimodular basis
changes (products of six random shears; $\tau_L = 10^{-6}$ Å), and the test suite pins it on four
strongly oblique cells (`symmetryObliqueCells.test.js`).

**Why $\{-1,0,1\}$ suffices — in a reduced basis.** In a Minkowski-reduced basis every lattice
automorphism has entries in $\{-1,0,1\}$ (the enumeration spglib uses after Delaunay reduction); a
conventional cubic, tetragonal, orthorhombic, monoclinic, hexagonal (six-fold
$\big[\begin{smallmatrix}1&-1&0\\ 1&0&0\\ 0&0&1\end{smallmatrix}\big]$) or rhombohedral cell is already such a
basis. In an **oblique** description of the same lattice — a tetragonal crystal on a 60° cell
($\mathbf a' = \mathbf a+\mathbf b$), a sheared cell — some automorphisms need entries of magnitude 2 or
more in the given basis. Before 0.6.0 the scan ran in the given basis, missed them, and named the
subgroup that was left with its own number (rutile on a 60° cell: `Cmmm` No. 65; a Pnma perovskite
on a sheared cell: `P-1` No. 2). Scanning the reduced basis and carrying the matrices back finds
every lattice rotation of the given cell, whatever its shape.

**What it still excludes.** Any symmetry of the structure that does not map the **declared cell's
lattice** $\mathbb Z^3$ onto itself: the finder works in the declared cell, and $A$ is divided by $N$
before the search. When the declared cell is a supercell of the crystal's own translation lattice
$\mathbb Z^3+T$ (Step 10c) — a perovskite on a $2\times2\times1$ or $\sqrt2\times\sqrt2\times2$ cell,
rocksalt on a $1\times1\times2$ cell — rotations of $\mathbb Z^3+T$ that do not preserve $\mathbb Z^3$
(the cubic 3-folds there) are never tested. The naming step detects this and reports the result
as a lower bound (`≥ <symbol>`, Step 10f).

**Output**: an array of integer $3\times3$ matrices (row-major), typically 2–48 entries.

**Code**: `symmetry.js` → `metricTensor()`, `det3()`, `inv3()`, `conjugate()`, `latticeStrain()`,
`latticeCandidates()`, `latticePointOps()` (the exported wrapper, default $\tau_L = 0.01$ Å);
`spaceGroupSymbol.js` → `reduceBasis()` (re-exported by `symmetry.js`; the naming step uses it too). The
finder passes $\tau_L = \min(\texttt{latticeTol}, \tau)$ with `latticeTol` defaulting to $\tau$.

#### Step 8. Candidate translations

The inputs are the point operations, the basis with its element counts and fractional positions,
and the Cartesian tolerance $\tau$ Å.

Two sites are potential partners if they share **at least one real element with positive
count** (`sharesElement`). A `Va` row cannot provide a match. A site with only `Va` can pair
only with itself and other such sites. This applies even in a single-cell box. A mixed
site can pair with sites of either species, so the relation need not be transitive.
`partnerIndex` builds one list per distinct set of species. The reference site $a_0$ has the
fewest partners including itself, breaking ties by `el` in code-point order and then by
`lexFrac`, the smallest wrapped $(x,y,z)$. For pure sites this selects the rarest element as
before. Every partner of $a_0$ seeds a translation.

The reference atom fixes the *seed* translations, and a seed is refined by least squares (Step 9)
to the nearest local optimum: at a tight pairing radius every seed of one operation reaches the
same one, but at the ladder's 2 Å (Step 9) a seed can settle elsewhere. So $a_0$ must not depend on
the order of the basis. Before 0.6.0 it was the first site of the rarest element in basis order (ties
by first appearance), and a shuffled basis could move the ladder's bricks: a noisy $P6_3/mmc$
(σ = 0.03 Å) had its $P6_3/mmc 	o P6/mmm$ boundary at 0.794 Å in one site order and 0.767 Å in
another. With the order-free choice the operations, residuals and bricks are the same for any order
of the basis (up to floating-point summation order in the mean offset).

For each rotation $R$ and each partner $\mathbf x_b$ of $a_0$:

$$\mathbf t = \operatorname{frac}\!\big(\mathbf x_b - R\,\mathbf x_{a_0}\big),\qquad
\operatorname{frac}(u)=u-\lfloor u\rfloor \in [0,1)$$

This is exhaustive over the possible images of $a_0$: any genuine operation $\{R|\mathbf t\}$ must
send $a_0$ to *some* compatible site, so its translation part is one of these candidates (up to
the mapping error at that site). The candidate is only a **seed**: it carries the displacement noise
of $a_0$ and of its partner, so Step 9 refines it by least squares over every site before the
operation is accepted or its residual recorded. Seeds of the same operation from nearby
starting points refine to the same translation; which atom is $a_0$ is fixed independently of the
basis order (above), so even a seed that settles in another local optimum does so in every order.

**Deduplication**: every seed is refined (Step 9). Refined translations of one $R$ closer than
$\tau$ Å to each other — $\tau$ being the **pass** tolerance, `tolMax` (1 Å unless set) in the card's ladder and headline
(Step 12) — (minimum-image Cartesian distance) are one operation at this resolution, and
the **best-fitting** one is kept: they are taken in order of residual (ties by translation) and
each is dropped if it lies within $\tau$ of one already kept. Before 0.6.0 the first one found, in
seed order, was kept and seeds near it were skipped; at the ladder's loose 1 Å a poor
near-duplicate could then shadow the true operation for good (a noisy $P4_322$: a 4-fold at 0.8 Å
residual kept, 0.7 Å from the $4_3$ at 0.2 Å, so the ladder read `P222_1` up to 0.96 Å and then a
set that was not a group, while the headline read `P4_322`).

**Code**: `symmetry.js` → `detectOperations()`; `applyR()`.

#### Step 9. Acceptance test and residual

For a candidate $\{R|\mathbf t\}$, every basis site $s$ is mapped,

$$\mathbf y_s = R\,\mathbf x_s + \mathbf t ,$$

and paired with the **nearest compatible site** (Step 8) $o(s)$ under a minimum-image Cartesian distance:

$$\boldsymbol\delta_s = (\mathbf x_{o} - \mathbf y_s) - \operatorname{round}(\mathbf x_{o} - \mathbf y_s),\qquad
d_s = \big\| A^{\mathsf T}\boldsymbol\delta_s \big\|_2$$

(the component-wise nearest-integer wrap; result in Å).

**Least-squares translation** (`refineOperation()`). With the pairing fixed, the translation that
minimises $\sum_s d_s^2$ is

$$\mathbf t \leftarrow \mathbf t + \frac1N\sum_s \boldsymbol\delta_s ,$$

because every pair shares the metric $G$. The sites are re-paired at the new $\mathbf t$ and the
step repeated until the mean offset vanishes (at most four passes). Pairing is within $2\tau$ of
the pass (the seed can be off by the noise of the two atoms that defined it; 2 Å in the card's
1 Å pass), so the pass tolerance, not only the acceptance threshold, decides which local optimum a
seed refines to; the refined operation is **accepted** iff every site then has a partner and

$$\varrho(R,\mathbf t) \;=\; \max_{s}\ d_s \;\le\; \tau \quad [\text{Å}]$$

i.e. the *worst-site* nearest-image error at the least-squares translation — an
$L_\infty$-over-sites, $L_2$-in-space measure. It is independent of the basis order (with $a_0$
chosen as above) and never
larger than the error read off a single reference pair (on the bundled demo the full-group residual
drops from 0.038 Å to 0.031 Å). `!(ϱ ≤ τ)` also rejects `NaN`.

Three properties matter for interpretation:

1. The test is a **one-way covering test**, not a bijection test: two distinct sites may map onto the
   same partner and the operation is still accepted. No permutation/injectivity check is performed.
2. Each partner must pass `sharesElement` (Step 8), and in a search with a pairing rule also that
   rule (Step 11). Distance selects the nearest compatible image
   even when another candidate has more similar fillings. Counts are compared on entire
   orbits after the position walk (Step 11).
3. The minimum image uses component-wise rounding of the fractional difference. For orthogonal cells
   this is the true minimum image; for oblique cells it can return a *larger* distance than the true
   minimum, so residuals are, if anything, over-estimated and symmetry under-detected there.

**Strict vs. non-strict comparisons.** The code is not uniform about the boundary, and the
difference is only visible at exactly the tolerance, so it is worth stating per test:

| Test | Code | Boundary |
| --- | --- | --- |
| operation acceptance (Step 9) | `if (!m \|\| !(m.worst <= tol)) return null` | **non-strict**: $\varrho = \tau$ is accepted |
| translation dedup (Step 8) | `cartDist(u, t, A) < tol` | strict |
| orbit union + stabiliser (Step 14) | `bestD = tol; if (d < bestD)`, `cartDist(...) < tol` | strict |
| Wyckoff coordinate form (Step 14) | `Math.abs(fitted - p[i]) > tol` rejects | **non-strict**: a deviation of exactly `tolFrac` fits |
| translation snap (Step 10c) | `<= tol` with `tol = 0.02` | non-strict |
| residual threshold filters (Steps 12–13) | `o.residual <= r + 1e-9` | non-strict, with $10^{-9}$ slack |

`findSpaceGroupOps` returns `{ ops: [{R, t, residual}], order = ops.length, maxResidual }` merged
with the classification of Step 10. (`maxResidual` here is the max over *accepted* ops.)

**Code**: `symmetry.js` → `matchImages()`, `refineOperation()`, `offset()`, `findSpaceGroupOps()`.

#### Step 10. Classification: centering, point group, Hermann–Mauguin symbol

`classifyOperations(ops, A)` reduces an operation set to labels.

**(a) Distinct rotation parts.** Operations are keyed by the flattened matrix string;
`nPoint = ` number of distinct $R$. This set *is* the point group of the detected space group.

**(b) Pure translations.** Operations whose rotation is the identity are collected. Their count,
`nTrans`, uses the key `Math.round(wrap01(t_i) * 1000) % 1000` per component — a fixed $10^{-3}$
fractional grid, folded mod 1 so that a translation recovered as 0.9997 and an exact 0 count once.

**(c) Centering letter** (`centeringOfOps()` → `bravaisCentering()`, `spaceGroupSymbol.js`). The
pure translations are snapped to exact fractions as a **group** (`pureTranslations()`): the $n$
pure translations (zero included) form a finite group, so each has an order $d$ dividing $n$
($d\boldsymbol\tau$ is a lattice vector), and each is snapped to $\operatorname{round}(d\boldsymbol\tau)/d$ with
the smallest such $d$ for which every component lies within 0.02 of the $1/d$ grid. $d$ is capped
at $1/(2\cdot0.02) = 25$, where neighbouring grid points are $2\cdot0.02$ apart and a snap would be a
guess. This covers every centering and any supercell fraction up to $1/25$ (fifths, sevenths, …)
with the loose tolerance a refined translation needs at a loose $\tau$ with few sites (0.0075 off
on the noisy R-3m fixture at $\tau = 0.6$ Å). A set that does not snap, or in which two
translations snap together, gives no letter. Before 0.6.0 each component was snapped to a fixed
$1/24$ grid, which holds no fifths: CsCl in a $5\times5\times5$ cell went unnamed. The **whole
set**, zero included, must equal one Bravais centering exactly:

| Letter | Translations besides 0 (fractional) |
| --- | --- |
| `P` | none |
| `A` / `B` / `C` | $(0,\tfrac12,\tfrac12)$ / $(\tfrac12,0,\tfrac12)$ / $(\tfrac12,\tfrac12,0)$ |
| `I` | $(\tfrac12,\tfrac12,\tfrac12)$ |
| `F` | $(0,\tfrac12,\tfrac12)$, $(\tfrac12,0,\tfrac12)$, $(\tfrac12,\tfrac12,0)$ |
| `R` | obverse $(\tfrac23,\tfrac13,\tfrac13)$, $(\tfrac13,\tfrac23,\tfrac23)$; reverse $(\tfrac13,\tfrac23,\tfrac13)$, $(\tfrac23,\tfrac13,\tfrac23)$ |

A translation set that is not exactly one of these — the finer lattice of a **supercell** of the
true cell (a perovskite in a $2\times2\times2$ cell has all eight $(i/2, j/2, k/2)$, which contain the F
vectors but are not an F lattice) — gives `centering = null`. Before 0.6.0 the letter came from the
mere presence of the vectors, so such cells were read as F, I or C. The letter is the centering of
the **given** cell; the symbol is named in whatever cell Step 10(f) finds, with that cell's letter.

**(d) Rotation type from determinant and trace.** Both are similarity invariants, so this is
basis-independent. With $t = \operatorname{tr}R$:

| $\det R$ | $t=3$ | $t=2$ | $t=1$ | $t=0$ | $t=-1$ | $t=-2$ | $t=-3$ |
| --- | --- | --- | --- | --- | --- | --- | --- |
| $+1$ | `1` | `6` | `4` | `3` | `2` | (falls to `2`) | (falls to `2`) |
| $-1$ | (falls to `-6`) | (falls to `-6`) | `m` | `-3` | `-4` | `-6` | `-1` |

This is the standard $t = 1+2\cos\theta$ relation for proper rotations
($\theta = 0, 60°, 90°, 120°, 180°$ → $t = 3, 2, 1, 0, -1$) and its roto-inversion counterpart
($\bar1, m, \bar4, \bar3, \bar6$ → $t = -3, 1, -1, 0, -2$). Both branches are chains of ternaries
whose final `else` is a catch-all (`2` and `-6` respectively), so an unexpected trace would be
silently mislabelled; for a genuine isometry this cannot occur.

**(e) Point-group symbol.** `pointGroupOf(rotations)` builds a histogram $h$ over the ten types and
uses `order = rotations.length`, `inv = h['-1']>0`, `nm = h['m']`:

```
if h['3'] >= 8            → cubic : order 12 → 23 ; order 48 → m-3m ;
                                    else inv ? m-3 : (h['4']>0 ? 432 : -43m)
elif h['6']>0 or h['-6']>0 → hex   : order 24 → 6/mmm ; order 12 → inv ? 6/m :
                                    (h['6']>0 ? (nm>0 ? 6mm : 622) : -6m2) ;
                                    else h['6']>0 ? 6 : -6
elif h['4']>0 or h['-4']>0 → tet   : order 16 → 4/mmm ; order 8 → inv ? 4/m :
                                    (h['4']>0 ? (nm>0 ? 4mm : 422) : -42m) ;
                                    else h['4']>0 ? 4 : -4
elif h['3']>0 or h['-3']>0 → trig  : order 12 → -3m ; order 6 → inv ? -3 :
                                    (nm>0 ? 3m : 32) ; else 3
elif h['2']>0 or nm>0      → o/m   : order 8 → mmm ; order 4 → inv ? 2/m :
                                    (h['2']>=3 ? 222 : mm2) ; else h['2']>0 ? 2 : m
else                       → inv ? -1 : 1
```

The crystal **class is derived from the rotation content itself**, not from the lattice metric —
deliberate, so that a structure whose symmetry is a proper subgroup of its lattice's holohedry (the
generic case partway up the tolerance ladder) is classified correctly.

**(f) Space-group symbol** (`spaceGroupHM()` → `spaceGroupSymbol.js`). Triclinic groups are `P1`
(No. 1) or `P-1` (No. 2) whatever cell describes them (unless item 4 marks them as a lower bound).
Every other group is named in a **standard setting**, which the RMC cell need not be:

1. **Symmetry elements** (`classifyElement()`): each operation's characteristic direction (rotation
   axis, or mirror normal), order, and — from the **intrinsic translation**
   $\mathbf t_\text{int} = \tfrac1n\sum_{k<n}R^k\mathbf t$ (independent of the origin) — whether a
   rotation is a screw $n_m$ ($m = \mathrm{round}(n\,\mathbf t_\text{int}\!\cdot\mathbf d/\mathbf d\!\cdot\!\mathbf d) \bmod n$
   along the axis $\mathbf d$, from the unreduced $\mathbf t_\text{int}$: reducing each component
   mod 1 is not a lattice translation along an axis with components of both signs) and which
   glide ($a,b,c,n,d$, or $e$) a reflection is ($\mathbf t_\text{int}$ reduced mod 1 and snapped to
   quarters). An operation stands for its coset $\{R\,|\,\mathbf t+\boldsymbol\ell\}$, and where
   the lattice projects onto the axis or plane in a fraction of its period ($\tfrac1n\sum_k R^k\boldsymbol\ell$
   not a lattice vector) the representatives differ in kind: the $[100]$ 2-fold of a hexagonal cell
   and the $2_1$ half a cell away, a cubic $\langle111\rangle$ 3-fold and its $3_1$, $3_2$, a mirror on
   a tetragonal or cubic diagonal and an $n$-glide. Which representative the finder holds is an
   accident of wrapping (noise turns an exact 0 into 0.9995), so the symbol reads **every** element
   of each coset (`cosetElements()`, $\boldsymbol\ell\in\{-1,0,1\}^3$) and the short-symbol rules
   pick the highest-priority one per position (rotation before screw, $m$ before glides). Before 0.6.0
   the held representative decided: a noisy $\{E, 2_{[100]}\}$ subgroup of $P6_3/mmc$ read `P2_1`
   No. 4 (it is `C2` No. 5 — item 2: its conventional cell is the orthohexagonal C cell).
2. **Candidate cells** (`hmSymbolInStandardSetting()`). The group is re-expressed (`applySetting()`:
   $R' = Q^{-1}RQ$, $\mathbf t' = Q^{-1}\mathbf t$, and the new cell's translations $Q^{-1}(\mathbb Z^3 + T)$
   mod 1) in a sequence of cells $Q$ (columns = new basis vectors in the old fractional basis), and
   named in the first that is conventional:
   - the given cell and its five other axis orders (`PERMUTATIONS`, all right-handed so a screw's
     handedness survives), for every crystal system;
   - cells built from the symmetry elements (`derivedBases()`), each basis vector the **shortest
     lattice vector** of the full translation lattice $\mathbb Z^3 + T$ along its direction (the
     candidates, `shortLatticeVectors()`, are $\mathbf n + \boldsymbol\tau$ with $\mathbf n$ over a
     $\pm3$ box of a **reduced** basis of $\mathbb Z^3$ — `reduceBasis()`, Step 7 — so the axes of a
     crystal on a strongly oblique cell are in reach; $\pm3$ covers the $c$ axis of an R lattice on
     a reduced rhombohedral basis):
     cubic — $a,b,c$ on the three 4-fold ($\bar4$ for $\bar43m$, 2-fold for $23$, $m\bar3$) axes;
     tetragonal — $c$ on the 4 / $\bar4$ axis, $a$ the shortest lattice vector $\perp c$ (and its
     45° diagonal), $b = 4\cdot a$; trigonal/hexagonal — $c$ on the 3-fold, $a = \pm$ the shortest
     lattice vector $\perp c$, $b = 3\cdot a$; orthorhombic — the three 2-fold axes / mirror normals
     in all six orders; monoclinic — $b$ on the unique axis and $(a, c)$ every unimodular pair from
     the two shortest lattice vectors $\perp b$ (covers the cell choices, e.g. I2/a → C2/c, and
     P2₁/n → P2₁/c), tried shortest $|a|^2+|c|^2$ first and then non-acute β — the reduced cell
     choice, so where several cell choices spell the symbol the letters are those of the reduced
     cell (the cell choices $a' = a + kc$ of P2₁/c swap which inversion centres are 2b and 2d).
     "Perpendicular" and "along" are decided by the rotations themselves
     ($R\mathbf v = \pm\mathbf v$, $\sum_k R^k\mathbf v = 0$), exactly, not by the metric.

   The new cell's translation set is $\mathbb Z^3 + T$ modulo $Q\mathbb Z^3$, generated mod 1 from
   $Q^{-1}\mathbf e_i$ and $Q^{-1}\boldsymbol\tau$ by closure (no search box), and must have
   $|T|\det Q$ members. A cell is kept only if its basis vectors are lattice vectors, it is
   right-handed, every rotation is an integer matrix in it, its translation set is exactly a
   Bravais centering (Step 10c) that a
   standard setting of the system uses (monoclinic P, C; orthorhombic P, A, C, I, F; tetragonal P,
   I; trigonal P, R obverse; hexagonal P; cubic P, I, F), every rotation has the **block form** of a
   conventional cell (`elementsFitSetting()` → `conventionalForm()`: the monoclinic $b$, or the
   tetragonal / trigonal / hexagonal $c$, is perpendicular to the other two basis vectors, so $R$
   maps it onto $\pm$ itself and the other two into their own plane — $R_{01}=R_{10}=R_{12}=R_{21}=0$,
   resp. $R_{02}=R_{12}=R_{20}=R_{21}=0$; orthorhombic rotations diagonal, cubic ones signed
   permutations), and every element lies along a direction family that may carry its type
   (`elementsFitSetting()`: a tetragonal 4-fold only on [001], cubic 3-folds only on
   $\langle111\rangle$, …). The element directions alone do not show that a cell is conventional:
   on the primitive cell $((\mathbf a+\mathbf b)/2, \mathbf b, \mathbf c)$ of a C-monoclinic lattice
   the 2-fold still runs along the second basis vector, and on
   $((\mathbf a+\mathbf b+\mathbf c)/2, (-\mathbf a+\mathbf b+\mathbf c)/2, \mathbf c)$ of an I-tetragonal
   one the 4-fold along the third, but the other vectors lean on the axis and the cell's pure
   translations are primitive where the conventional cell's are centred. Before the block-form
   check (and on 0.x) C2, Cm, Cc, C2/m, C2/c read `P2` No. 3 … `P2/c` No. 13, I4, I-4, I4/m
   `P4` No. 75, `P-4` No. 81, `P4/m` No. 83, and R3, R-3 `P3` No. 143, `P-3` No. 147 on such cells,
   with the P group's Wyckoff letters; and every monoclinic rung of a hexagonal or trigonal ladder
   was a P group — a 2-fold along $a_\text{hex}$ (or a mirror normal to it) of a P-hexagonal lattice
   has the orthohexagonal C lattice, so noisy wurtzite's `Pm` is `Cm` No. 8 and bismuth's
   `P2`, `P2/m` are `C2` No. 5, `C2/m` No. 12. Because derived cells use the full translation lattice,
   a supercell of the true cell is named in the true cell (CsCl in a $2\times2\times2$ cell: `Pm-3m`), and
   a subgroup that keeps its parent's centering is named in its own conventional cell (Ga shifted
   along [111] in the F-cubic lacunar spinel: `R3m` on hexagonal axes; tetragonally strained
   rocksalt in its F cell: `I4/mmm`).
3. **Symbol** (`hmSymbolCandidates()`): the system's ordered symmetry directions
   (`SYSTEM_DIRECTIONS`) are the positions of the Hermann–Mauguin symbol; each is filled with the
   elements along it by the short-symbol rules, and all defensible spellings are listed best-first.
   A candidate is **accepted** only if it is a tabulated standard symbol (230 groups plus the
   pre-2002 `e`-glide spellings, `spaceGroupTable.js`) **of the detected crystal class**
   (`pointGroupOfSymbol()`) and starts with the cell's centering letter. The number is looked up
   only for an accepted symbol; `Cmca`-style spellings are shown in the current form.
4. **Lower bound** (`allLatticeOpsTested()`, `latticeFullyTested()`). The finder only tries
   rotations that map the **given** cell's lattice $\mathbb Z^3$ onto itself (Step 7). When the
   given cell is a supercell of the crystal's own translation lattice $\mathbb Z^3+T$, rotations of
   that lattice which do not preserve $\mathbb Z^3$ were never tested — a perovskite in a
   $\sqrt2\times\sqrt2\times2$ or $2\times2\times1$ cell, or rocksalt in a $1\times1\times2$ cell, cannot test the
   cubic 3-folds. The check takes a primitive basis $P$ of $\mathbb Z^3+T$ (`primitiveBasis()`: its
   successive minima, which in three dimensions always form a basis), lists that lattice's
   rotations with the Step 7 scan at a strain of the group's worst residual (at least
   $10^{-3}$ Å), and requires every one, carried to the given cell ($PRP^{-1}$), to be an integer
   matrix. If one is not, the result is only a lower bound and is shown as `≥ P4/mmm`
   (`lowerBoundLabel()`), with no number and no Wyckoff letters — whatever the branch: a named
   symbol, `P1`/`P-1`, or a crystal class (`≥ 4/mmm class`). Before 0.6.0 only the naming cell's own
   rotations were checked, so rocksalt in a $1\times1\times2$ cell read `I4/mmm` No. 139.
5. **Crystal class.** If no cell gives an accepted symbol, the card shows `"<point group> class"`
   (e.g. `4/mmm class`, `classLabel()`) with no number and no letters. Positional assembly on a cell
   that is not conventional can spell another group's symbol (rocksalt on its primitive cell gives
   `Pmmm`); before 0.6.0 such spellings, and the symmorphic `centering + point group` fallback, were
   shown with that group's ITA number.

Checked on all 230 groups (the test fixtures) in all six axis orders, and on four oblique cells
(a 60° cell, a sheared cell and two strongly oblique unimodular cells: 839 group–cell pairs, exact
and with 0.005 Å noise): every group is named correctly (the two location-degenerate pairs by
Step 10g). Before 0.6.0, 753 of those 839 oblique descriptions got another group's number (rutile on
a 60° cell: `Cmmm` No. 65), because the Step 7 scan missed the rotations that need entries of
magnitude 2 there. The centred groups above on their primitive axis-keeping cells get the
conventional description's number and Wyckoff labels, and no P-named rung of the noisy
trigonal/hexagonal fixture ladders hides a centring (an independent check: along the principal
axis, the axial part $\tfrac1n\sum_k R^k\mathbf g$ of every lattice vector $\mathbf g$ is itself a
lattice vector; `symmetryHiddenCentring.test.js`).

**Code**: `symmetry.js` → `classifyOperations()`, `classifyRotation()`, `pointGroupOf()`,
`spaceGroupHM()`, `classLabel()`, `lowerBoundLabel()`, `POINT_GROUP_ORDER`; `spaceGroupSymbol.js` →
`intrinsicTranslation()`, `classifyElement()`, `cosetElements()`, `centeringOfOps()`, `bravaisCentering()`,
`applySetting()`, `derivedBases()`, `elementsFitSetting()`, `hmSymbolCandidates()`,
`hmSymbolInStandardSetting()`, `reduceBasis()`, `shortLatticeVectors()`, `primitiveBasis()`,
`allLatticeOpsTested()`, `latticeFullyTested()`, `pureTranslations()`, `twoFoldsMeet()`, `transformOps()`;
`spaceGroupTable.js` →
`SPACE_GROUPS`, `spaceGroupNumber()`, `pointGroupOfSymbol()`, `canonicalSymbol()`.

**(g) Location-degenerate pairs** (`twoFoldsMeet()`, `resolveLocationPair()`). I222/I2₁2₁2₁
(Nos. 23/24) and I23/I2₁3 (Nos. 197/199) contain the same element types along the same directions
(the I centering turns every 2-fold into a 2₁ half a cell away and vice versa), so the symbol
candidates cannot separate them; they differ in where the axes sit. In the standard setting a pure
2-fold along axis $i$, $\{R|\mathbf t\}$ with $t_i\equiv0$, fixes the line $2p_j \equiv t_j$ ($j\ne i$); the
2-folds along $a$, $b$, $c$ have a common point iff, for some choice of one pure 2-fold per axis,
their translations agree mod 1 on the shared components. They meet in I222 and I23 and never in
I2₁2₁2₁ and I2₁3, whatever the origin. Before 0.6.0 both members of each pair were reported as the
symmorphic one (with its number).

#### Step 11. Group closure: the largest closed group at each threshold

With noise, every operation of the true group has its own residual, so the operations with
$\varrho \le r$ are an arbitrary **subset** of the group — and a subset of the right *size* is not a
group. (Before 0.6.0 only the size was checked, and the ladder of the bundled demo showed sets such as
`{E, 2, m, m'}` with a missing product as "P2 (No. 3)".) Nothing is classified unless it is
**closed under composition** modulo lattice translations, with products matched within the
operations' residuals, **and exactly a group** (see "What closed means here" below).

**Products.** $\{R_a|\mathbf t_a\}\{R_b|\mathbf t_b\} = \{R_aR_b\,|\,R_a\mathbf t_b+\mathbf t_a\}$ (`composeOps()`),
matched to the detected operation $k$ with the same rotation and the nearest translation, accepted
when the Cartesian translation mismatch is at most $\varrho_a+\varrho_b+\varrho_k+10^{-5}$ Å
(`productTable()`, evaluated lazily and memoised). The bound follows from the residuals: each
operation maps every site to within its residual of a compatible site, so the product maps every
site to within $\varrho_a+\varrho_b$, and two same-rotation operations sending a site to the same
partner differ by at most the sum of all three. Translations of one rotation are at least $\tau$
apart (Step 8 dedup), so the nearest one (`nearestOperation()`) is the only candidate.

**The walk** (`groupsByThreshold()`). The distinct residuals are visited tight → loose; at each
threshold $r$ the newly admitted operations are offered, best residual first, to the current group
$H$ (which starts as the identity):

1. **Growth** (`growingGroup().extend()`): the group generated by $H$ and the candidate $x$ is built
   from generators — add $H\cdot x$, then right-multiply every new element by every generator (a
   finite set holding the identity and closed under right multiplication by the generators *is* the
   group they generate). It replaces $H$ only if every element of it has $\varrho \le r$. A candidate
   that fails waits for the operation that blocked it to be admitted; a product that does not exist
   among the detected operations blocks it for good.
2. **Elimination** (`closeUnder()`, only when there are at most 256 candidate operations): starting
   from every operation with $\varrho\le r$, repeatedly drop the one with the **worst** residual among
   those taking part in a missing product, until the set is closed. If that group is larger than
   $H$, it replaces $H$ (growth from a smaller group cannot reach a group that does not contain it).

A group closed at a tighter threshold is still a closed subset at a looser one, so the reported
group never shrinks as the tolerance loosens. Both procedures are greedy: the result is closed
within the product match, and maximal in practice, but maximality is not proven.

**Equal fillings within an orbit.** After `groupsByThreshold`, `fillingWalk` examines each distinct
position group once. `symmetryModel.js` supplies $N=N_x N_y N_z$, the unit cells in the box.
For an orbit of $m$ sites, the counts $n_{sk}$ include each real element and
$n_{s,\mathrm{empty}}=n_{s,\mathrm{Va}}+\max(0,N-\texttt{count}_s)$.
The total count includes listed vacancies, which have no separate column.
Discard columns absent everywhere. Let $K$
be the remaining number of kinds. Singletons and one-kind orbits pass automatically. The
other orbits in this candidate group share the chance limit equally. With $g$ such orbits,
`fillingsEqual` computes

$$e_k=\frac{1}{m}\sum_s n_{sk},\qquad
X^2=\sum_{s,k}\frac{(n_{sk}-e_k)^2}{e_k},\qquad
d=(m-1)(K-1),\qquad p=Q(d/2,X^2/2).$$

Reject equality only for $p<0.0026997960632602/g$ (Bonferroni, two-sided 3σ).
`gamma.js` supplies the regularised upper incomplete gamma function $Q$, using a series for the
lower tail and a continued fraction for the upper tail.

**Few atoms.** The $\chi^2$ tail is far too small when a kind has only a few atoms: two atoms missing
on one of 32 sites of 1000 cells have a chance of $999/31999=3.1$ %, where $Q$ gives 0.08 %.
`siteFillingChance.js` then sums the chance exactly, for the fixed total $M_k$ of the kind placed at
random on the $mN$ copies:

- Two kinds: exact when the rarer one has at most `EXACT_ATOMS` = 100 atoms, or at most
  `SPARSE_ATOMS` = 300 and $m\ge0.6\,M_k$ (1.7 atoms per site or fewer). $X^2$ then depends on
  $\sum_s n_s^2$ only, whose distribution is built site by site, or by the power series of $m$ equal sites when
  $m\ge0.6\,M_k$ (two sites: the hypergeometric tail).
- More kinds: each kind but the most abundant with as few atoms as that, fewer than 5 expected
  per site and at most 10 % of the copies is summed exactly on its own. The other kinds keep the
  $\chi^2$ tail over the copies they share, and the parts are convolved as independent. The small
  cross term between rare kinds is left out of both the observed value and its distribution. `x2`
  is still the full $X^2$, used only for ranking.
- A Chernoff bound comes first. If it is below $10^{-10}$, far below any limit in use, it is returned
  as $p$ and nothing is summed. If a kind that is not rare takes part, the bound holds for its $\chi^2$
  part, not for its real counts, so such a $p$ says only that the chance is negligible. The sums are divided by the chance of $M_k$ atoms in total, taken
  from the same weights so that rounding cancels. The sums of up to 100,000 pairs of values are kept exactly. Longer
  lists (five or more rare kinds), and lists joined to a $\chi^2$ part beyond 20,000 pairs, are put on
  a grid of 20,000 steps up to the observed value.
- With fewer sites than atoms the power series has terms of both signs. Single entries can then be
  wrong by up to $10^{-3}$, and negative (300 atoms, 180 sites of 4 cells). These errors have both
  signs and lie at small $\sum_s n_s^2$, so all entries stay in the sum. Against sums of positive
  terms alone, chances between 0.0002 and 0.005 were right to $10^{-10}$ and all below 0.05 to $2\times10^{-9}$
  (2 to 1000 cells, up to 300 atoms and 2000 sites). If a sum lies more than $10^{-6}$ outside 0 to 1, the
  $\chi^2$ tail is used instead. This was seen only with 3 to 6 cells and nearly even fillings, where the
  chance is close to 1: 300 atoms on 180 sites of 4 cells (3 on 39 sites, 2 on 42, 1 on 99) give 0.9997 (exact 0.99995).
- A site with more atoms than cells has no fixed number of copies, and keeps the $\chi^2$ tail.

How often equal sites fail was measured with 12,000 to 20,000 random draws in each of 229 cases: 27, 216 and
1000 cells, 2 to 384 sites, and ten mixtures of two or three kinds with 0.2 % to 50 % of the copies
for a rarer kind. The nominal rate is 0.27 %. The plain mean over the 229 cases was 0.24 %; another
choice of cases gives another mean. The highest rates lie where the $\chi^2$ tail is used. They were
calculated without random draws:

| Equal sites | Highest rate found |
|---|---|
| Two kinds, up to 384 sites | 0.39 % |
| Two kinds, 672 / 1000 / 2000 sites, just above 300 atoms | 0.44 % / 0.48 % / 0.57 % |
| Two kinds, many sets that share the limit, 2000 sites in all, any set failing | about 0.7 % (33 sets of 60 sites) |
| Three or four kinds on 2 or 3 sites of few cells | 0.76 % (2 sites of 13 cells, 12 + 12 + 2 atoms) |
| Five kinds on 2 sites of few cells | 0.80 % (2 sites of 11 cells, 8 + 8 + 2 + 2 + 2 atoms) |

Three kinds on more sites were drawn at random; the highest was 0.43 % (2000 sites of 125 cells, 301 + 301 atoms).

The table does not hold for a set in which a site has more atoms than cells. It keeps the $\chi^2$ tail,
so equal sites fail far more often when a kind has only a few atoms. With one such site (one atom too
many) and up to 6000 random draws per case: 5.2 % for 5 atoms on 192 sites of 125 cells, 1.7 % for 10
atoms, 0.8 % for 5 atoms on 8 sites, and about 10 % for 20 atoms on 2000 sites.

The test assumes that cells are
independent. Correlations between cells can change the rate.

**The search with fillings (`fillingWalk`).** The first search pairs sites by position and a shared
element, as Steps 8 to 11 describe. If every group passes the test, that is the answer. Otherwise
positions can lead the walk into a branch the fillings forbid (4 of 216 atoms swapped between the Na
and Cl sites let every Na pair with every Cl). So from the first failing group on, a second search
leaves out pairs of sites whose fillings differ at 3σ divided by the $n(n-1)/2$ pairs of sites.
It is not run if that leaves out no pair, since it would repeat the first.
At each threshold the larger of the two resulting groups holds; on a tie, the one that passed whole.

If the first search is over the operation budget (`MAX_SYMMETRY_OPS`), it is not run. `chooseRule`
takes the same limit on pairs of sites instead, and if that is over the budget too, it pairs only
sites with the same name. The structure is not analysed only when all three are over. The group by
positions alone is then unknown, so nothing is said about it. Headline and ladder use the same rule,
and a group depends on no looser threshold than its own. The orbits (Step 14) use the pairing rule
of the search their group came from.

**Closed subgroup selection.** If all orbits pass, `fillingSubgroup` keeps the original operations
in order. Otherwise start with the identity. Offer operations that fix every site first, then
the rest in increasing order of the mean two-site $X^2$ over moved sites and their images,
breaking ties by `opKey`. For each offer, add all products in both orders until closed under
the same `productTable`. Accept only if the closure stays inside the position group and all
its orbits pass, recounting $g$ for that trial. Offers known to generate the same rejected
closure can be skipped until the accepted group changes. If the resulting group is smaller
than the previous rung's, or is not exactly a group (see below), retain the previous group. This
greedy rule preserves a nondecreasing operation count without requiring consecutive groups to be nested.

**What closed means here.** The match allows $\varrho_a+\varrho_b+\varrho_k$, which can approach
3 Å on the last rungs of the 1 Å ladder. In a small cell almost any translation is that close to a
detected one, so a set can pass and still not be a group. A rung's own group — what the filling rule
leaves of the walk's set, from either search — is therefore put to the test the CIF export uses
(`exactGroup`, Step C1: the translations must close exactly after the 2-cocycle average), in
`fillingWalk()`, once for each distinct set. A set that fails is no rung, and the rung before it
stays: its operations still hold at every looser threshold. The walk itself is untouched, so every
rung that passes is the rung it was. One test then decides for the ladder, the headline, the Copilot's
tolerance question and the CIF, and the card names no group whose file is refused as "not a closed
group". `positionOnlyGroup` (Step 12) is named on the same condition: positions alone are not said to
fit a set that is not a group.

Limits. The rung before is not always the largest group that holds: the walk goes on from the
set that failed, and where both searches gave a group the larger was chosen before the test. After a
set that failed, a later rung is compared in size with the last rung that passed, so in a box with
mixed sites a group that the larger set used to hide can appear (3 new rungs in 400 such cells; the
ones seen start within 0.06 Å of the limit). `findSpaceGroupOps()` classifies the walk's last set without this test.

How often: one count over 300 random cells found a larger exact group than the rung in 13.
And `positionOnlyGroup` is read at the picked tolerance, not for the step: within one step of the bar
it can be named in the lower part only, where further up the positions' set is not a group. (It
could differ within a step before the test too, by its other conditions: 49 steps of the 400 mixed
cells at 1 Å, 4 of them "lower part only"; 47 and 6 now. A second count, of 9,000 mixed cells, gave
13 with the lower part only.)

Until this test the card and its ladder did not check closure beyond the residuals; only the export
did. In 800 random cells of one element (2–5 atoms, edges 3.5–5.5 Å; cubic, tetragonal, orthorhombic
and hexagonal) 231 of the 2647 rungs of the 1 Å ladders were not groups, the tightest from 0.48 Å, the
largest of 96 operations (177 with a 1.5 Å limit). Most read `not a group`, but 48 cells showed a numbered group there
(`P4_322` from 0.81 Å in a 4 Å cubic cell of three atoms with a 1.25 Å limit; 9 cells with a 0.8 Å
limit, 96 with 1.25 Å, 158 with 1.5 Å). With the test none is left at any of the four limits, nor in
400 such cells with mixed sites (7 with the 1 Å limit, 15 with 1.25 Å and 54 with 1.5 Å before). Every
rung whose file was written keeps its group, its lower edge, its orbits and its file; where a rung that
failed followed, it now reaches up to the next rung or the limit (146 of 1984 written rungs at 1 Å), and
the file's comment line gives that end. Where the positions' set failed, the file loses its sentence
about it (2 files in the mixed cells).

**Cardinality pre-filter.** `isValidGroup(cls)` additionally requires

$$n_\mathrm{space} \;=\; |P|\times \max(n_\mathrm{trans},1),$$

which any closed set satisfies ($|P|$ = tabulated order of the point group, `POINT_GROUP_ORDER`;
$n_\mathrm{trans}$ = distinct pure translations, keyed on a $10^{-3}$ grid **after folding mod 1**, so
0.9997 and 0 count once). `classifyOperations(ops, A)` names a set only if it passes this; closure
is tested before, on the rung. A set that fails is labelled `not a group` with no number. A rung
is an exact group, whose operations are its point group's times its pure translations, so the
label is not expected on the card any more: the 800 random cells above show none at any of the four
limits, where 149 rungs of the 1 Å ladders read it before. Before
0.6.0 it was reached through the Step 8 near-duplicates (a noisy $P4_322$ ladder ended in `not a
group`), and until the exact test through sets closed within the residuals only: a 4-site
noisy Pm structure read `not a group` (6–7 operations with two pure translations) at 0.90–0.98 Å in
a pass at that τ, and in two sweeps of noisy fixture groups at physical density in random cells
(2065 rungs) one rung of a 1 Å ladder did (a two-orbit Ccc2 from 0.98 Å to the 1 Å end).

**Code**: `symmetry.js` → `composeOps()`, `nearestOperation()`, `productTable()`, `growingGroup()`,
`closeUnder()`, `groupsByThreshold()`, `fillingWalk()`, `exactGroup()`, `isValidGroup()`.

#### Step 12. The reported space group at the selected tolerance

`spaceGroupAtTolerance(A, basis, τ, passTol, N)` produces the headline of the Detected SG card:

1. Run one detection pass (Steps 7–9) at $\tau' = \max(\text{passTol}, \tau, 10^{-3})$ Å — its
   lattice strain bound, pairing radius $2\tau'$ and near-duplicate radius $\tau'$.
   `describeSymmetry` passes `passTol = max(τ, tolMax)`, the ladder's own pass (Step 13), `tolMax` its limit (1 Å unless the user sets another); the default
   `passTol = τ` is a cheaper pass at τ alone.
2. Walk its residual thresholds $\le\tau$ and apply the orbit filling test (Step 11).
   Take the group holding at the last one. When fillings lowered the group, also return
   `positionOnlyGroup` and `fillingDifference`, but only if the position group is exactly a group
   (Step 11), has a certain number (no `≥` bound, no crystal class) and there are two sites (`namedDifference`) that have the
   same name, the position group joins them, the reported group separates them, and the joined
   sites of that name fail the test. `fillingDifference` is the largest difference between two such
   sites in one kind, empty places included, that fails the test by itself (that kind against the
   rest, 3σ divided by the $n(n-1)/2$ pairs of sites of that name and by $g$). An element goes before empty
   places that differ equally. If no kind differs that much by itself, it is left out, and the
   sentence names no numbers.
3. Classify it (Step 10).

The headline, its CIF and the comparison lines all count a group as reached exactly at its
starting tolerance (with 1e-9 Å of slack), but the group can still be missing if *Max. tolerance*
is set exactly at that start.

`maxResidual` is the **worst residual of the operations returned** (0 only when that group is the
identity alone, whose residual is exactly 0) — shown in the card's tooltip as `fits to <maxResidual>
Å`. `nSpace` is the number of operations of that group ("Operations"). On an empty basis, or when no
operation survives — not even the identity: a lattice with a non-finite entry, or a singular one,
rejects every candidate in Step 7 — the result is `undetermined` (`UNDETERMINED`: no number, point
group `—`, 0 operations, `maxResidual` `NaN`), `describeSymmetry` returns no orbits, and the ladder
is empty. Before 0.6.0 it was `P1` / No. 1 — a space-group number for a structure never analysed.

With the ladder's pass the headline is **exactly** the group the ladder shows at $\tau$: the same
operations with the same residuals (the refinement of a seed does not depend on the acceptance
threshold, and the near-duplicate merge keeps the best fit first, so the operations kept below τ
are those the ladder keeps below τ), and the same walk up to τ over the same product table. A pass
at τ alone need not agree: its smaller pairing radius drops seeds the 1 Å pass refines, and its
smaller merge radius keeps near-duplicates the 1 Å pass merges. Before 0.6.0 the card's headline ran
such a pass, and in sweeps of noisy fixture groups (physical density, random cells) about 1 brick
midpoint in 400 disagreed with its brick: a noisy P-6m2 whose ladder read `P3m1` at 0.15 Å had the
headline `Cm` there, and a 4-site Pm read `not a group` (Step 11) inside a `Pm` brick
(`symmetryHeadlineLadder.test.js`). The price is that every headline runs the ladder's 1 Å pass —
tens of milliseconds for the 52-site GaNb₄Se₈ and GaTa₄Se₈ bases.

**Left-handed axes.** The finder and the CIF assume right-handed axes, $\mathbf a\cdot(\mathbf b\times\mathbf c)>0$.
A file with left-handed axes gives the mirror image of its structure, without a note: a quartz model in
P3_121 with a and b exchanged reads P3_221. Only groups that exist as a left and a right form change
their name; for any other group only the written coordinates are the mirror image.

**Code**: `symmetry.js` → `spaceGroupAtTolerance()`, `UNDETERMINED`; glue in `symmetryModel.js` → `describeSymmetry()`.

#### Step 13. The tolerance ladder

`symmetryLadder(A, basis, tolMax, latticeTol, N)` builds the coloured brick strip from **one** detection
pass at the loosest tolerance (`tolMax`; the app passes the card's *Max. tolerance*, **1.0 Å** unless set):

1. Walk every distinct residual threshold $r_i$ with the same filling test (Step 11). The group at $r_i$ holds over
   $[r_i, r_{i+1})$; the last one extends to `tolMax`.
2. Classify each distinct group once.
3. Consecutive thresholds with the same symbol are **merged**; the merged brick keeps its first
   `from` and takes the latest `to` and `nSpace`.

The first threshold is always 0 — the identity maps every site onto itself with residual exactly 0
— so the first brick starts at 0 without being forced there. Operation counts are non-decreasing
left → right (Step 11). Each brick carries `{ from, to, spaceGroup, spaceGroupNumber, pointGroup, nSpace }`.

**One-pass caveat.** The ladder's translation dedup radius (Step 8) is `tolMax` for every rung
(the card's headline shares it, Step 12): distinct translations of one rotation closer than `tolMax` are
one operation at every tolerance.

**Code**: `symmetry.js` → `symmetryLadder()`; `symmetryModel.js` → `toleranceLadder()`.

#### Step 14. Site orbits (Wyckoff structure) and site symmetry

`siteOrbits(A, basis, ops, τ)` uses the retained operations to partition the basis into orbits with a union–find
(disjoint-set with path halving):

- For every operation of the reported group and every site $i$: map $\mathbf x_i \to \mathbf y$, find the
  **nearest compatible site** (Step 8) $j$ with $d(\mathbf y,\mathbf x_j) < \tau$, and `union(i, j)`.
- Group members by root. The orbit's `size` is its multiplicity **in the given cell**; the
  representative is its **first member in basis order** (i.e. lowest reference number).
- The **site symmetry** is the stabiliser of the representative: the distinct rotation parts $R$ of
  operations with $d(R\mathbf x_\mathrm{rep}+\mathbf t,\ \mathbf x_\mathrm{rep}) < \tau$, fed through the same
  `pointGroupOf()`. It is derived from the operations, not looked up.
- Orbits are returned largest-first.

`describeSymmetry` calls `siteOrbits` with the user tolerance $\tau$, which is at least the worst
residual of the reported group (`maxResidual`), so the orbit and stabiliser tests are at least as
generous as the group itself.

**Wyckoff letters** (`symmetryModel.js` → `lettersInSetting()`, `wyckoff.js` →
`assignWyckoffLetters()`). The table (`wyckoffTable.js`) lists the Wyckoff positions of all 230
groups in their ITA standard setting (all 1731 positions; for the groups with two origin choices, the
one the table was built from — origin choice 2 for the centrosymmetric ones, e.g. Fd-3m). Each row
was checked against the group's own operations (its coordinate expanded to exactly its
multiplicity), and its site symmetry is the stabiliser computed the same way as above, so the two
are comparable.

1. Letters are read in the **standard cell the group was named in** (Step 10f). Each orbit's members
   are carried there, $\mathbf x' = Q^{-1}\mathbf x$, together with every translation of that cell, and
   its multiplicity is scaled by the cell-volume ratio (the four Ga of a lacunar spinel in its
   F-cubic cell are one 3a orbit of R3m on hexagonal axes). With no such cell — a crystal class,
   a `≥` lower bound, or P1/P-1 in a non-primitive cell — every letter is withheld.
2. The candidates are the rows with the orbit's multiplicity **and** site symmetry. One candidate
   → that letter. Several (Pm-3m 3c and 3d are both 3 × 4/mmm) → the tie is broken by the
   **coordinate form**: a letter is kept if some member of the orbit (any lattice-equivalent
   representative) fits its form, e.g. $(x,x,0)$, within `tolFrac` $= \tau/\overline{a'}$ per
   component ($\overline{a'}$ = mean edge of the naming cell; `fitsForm()` solves for the free
   parameters by ridge-regularised least squares and checks the residual). Exactly one fit → that
   letter; otherwise none.
3. A letter is returned with the multiplicity **of the cell it is read in**,
   `wyckoffMultiplicity`, beside the given-cell `size`: a Wyckoff label pairs the two, so the Ga
   of the lacunar spinel is `3a` (never `4a`, which R3m does not have) and rocksalt on its
   primitive cell is `4a`/`4b` (never `1a`/`1b`). `orbitLabel()` prints
   `"<wyckoffMultiplicity><letter>"`.
4. No letter is ever guessed: with none, `wyckoffMultiplicity` is `null` and `orbitLabel()` shows
   `"<given-cell multiplicity> (<site symmetry>)"`.

**Origin.** The standard cell is found by a change of basis only (Step 10f), so letters that need
the coordinate form assume the structure's origin is the table's origin or an equivalent one.
Letters that multiplicity and site symmetry fix alone do not depend on the origin; a tie at a
shifted origin usually fits no form and gets no letter (diamond described with its atoms at 0 and
¼ — origin choice 1 — gets no letter for its 8-fold site, because the table uses origin choice 2).

For a mixed orbit or one with any vacancies, `orbitFilling` pools each kind's count over its members
and divides by $mN$. Both `detect_symmetry` and the run context give these fractions as `filling`,
including `empty` for both missing copies and `Va`. An all-vacancy site gives `{empty: 1}`.
Full pure real-element orbits omit the field. The optional
`position_only_group` records the group before a filling-driven lowering, under the conditions of
Step 12. An orbit's `element` is the most abundant real element of its pooled counts.
Both give fillings with four decimals.
`measure_symmetry_lowering` uses the retained parent and notes any such restriction.

The Wyckoff labels flow into the AI-assistant context
(`runContext.js` → `symmetryContext()` → `symmetry.sites`, ranked by mean displacement, capped at 12
sites), where `multiplicity` is the orbit's size in the given cell and `wyckoff` is the
naming-cell pair `` `${orbit.wyckoffMultiplicity ?? orbit.size}${orbit.wyckoff}` `` — the rule of
`orbitLabel()`, read from a field of the `symmetry` prop so the `llm/` import boundary holds.
Before 0.6.0 the context used the given-cell orbit size, so wherever the naming cell is not the given
cell the assistant was handed a label the named group does not have: `16i` for the Nb of the 5 K
GaNb₄Se₈ run at τ = 0.02 Å (P-4n2 is named in a cell half the F-cubic one; the card's pair is
`8i`), `4a`/`12b` for the R3m lacunar spinel in its F cell (`3a`/`9b`), `1a`/`1b` for rocksalt on
its primitive cell (`4a`/`4b`). Pinned by `llm/__tests__/runContextWyckoff.test.js`.

**Code**: `symmetry.js` → `siteOrbits()`; `symmetryModel.js` → `describeSymmetry()`,
`lettersInSetting()`, `orbitLabel()`; `wyckoff.js` → `wyckoffPositions()`, `parseCoordinateForm()`,
`fitsForm()`, `assignWyckoffLetters()`; data in `wyckoffTable.js`.

#### Step 15. What the card renders

- **Space group**: `symmetry.spaceGroup`, with `No. <n> · <pointGroup>` beneath, and a tooltip
  `Point group <pg> · fits to <maxResidual.toFixed(3)> Å`. The `No.` part is omitted whenever
  `spaceGroupNumber` is `null` — a crystal class, a `≥` lower bound, `undetermined` or
  `not analysed`. A skipped analysis shows its reason.
- **Fillings.** If fillings lower the group and Step 12 names two sites, the card gives the
  position-only symbol and the two fillings. Ties favour the higher maximum and then
  code-point order. Percentages use integers except within one percentage point of 0 or 100,
  where the smaller share has two significant digits, and get more decimals until the two
  numbers read differently. The card lists up to three mixed or partly empty orbits and counts
  the remainder. Orbits that read the same are one entry. A site of nothing but `Va` is not listed. The help explains the 3σ rule.
- **Operations**: `symmetry.nSpace`.
- **Space group vs. tolerance**: the ladder bricks. Brick **fill** is
  `color-mix(in srgb, var(--accent) P%, var(--panel-raised))` with

  $$\lambda = \begin{cases} \dfrac{\ln n_\mathrm{space}}{\ln n_\mathrm{space}^{\max}} & n_\mathrm{space}^{\max} > 1\\[6pt] 0 & \mathrm{otherwise}\end{cases}
  \qquad P = \operatorname{round}\!\left(12 + 74\,\lambda\right)$$

  where $n_\mathrm{space}^{\max}$ is the largest operation count over all bricks. The guard matters: a
  degenerate ladder with $n_\mathrm{space}^{\max} \le 1$ short-circuits to $\lambda = 0$, hence
  $P = 12$, instead of the indeterminate $\ln 1/\ln 1$ the bare formula implies. (Label text turns
  white above $P=50$.) Brick **width is deliberately not proportional to the tolerance range**: with
  $\ell$ bricks, the widest rung is pinned at 34 % and the remaining $\ell-1$ rungs share 66 %
  equally, because the full-symmetry rung otherwise occupies almost the whole axis. A single rung
  takes 100 %.
- Each brick's tooltip reads
  `<sg> (No. <n>) · holds <from.toFixed(2)>–<to.toFixed(2)> Å · <nSpace> ops`. Note the **two
  tooltips use different precisions**: the ladder prints 2 decimals, the headline
  `maxResidual.toFixed(3)` prints 3 — a brick labelled "holds 0.00–0.05 Å" and a headline "fits to
  0.048 Å" can be the same number at different rounding.
- Clicking a brick sets $\tau \leftarrow (\texttt{from}+\texttt{to})/2$; the brick is marked active
  when $\texttt{from} \le \tau < \texttt{to}$ — **a half-open interval, closed at `from` and open at
  `to`**. In practice this covers
  every reachable $\tau$: `bricks[0].from` is 0 (the identity's residual) and the last brick's `to` is `tolMax`, the
  bricks are contiguous, and the highlighted one is the last that starts at or below $\tau$. A pick
  above the limit reads as $\tau = \texttt{tolMax}$, the last brick, and holds again when the limit is raised.
- **Options** opens a second row with *Max. tolerance*, *Cell repeats* and the shared-site
  results below. It starts closed and names any changed settings when closed. On a phone
  the button sits beside the CIF button. The notes stay with the ladder.
- **Cell repeats**: three whole-number fields a, b, c (1 to 8, default 1 × 1 × 1), taken on Enter or
  on leaving the field like *Max. tolerance*; a value that is not a whole number in range is not taken.
  They are kept across pages and Live Data saves and return to 1 × 1 × 1 when another run opens
  (`useRunTolerance`). When they are set the note under the ladder reads `cell a × b × c Å` (the folded
  cell), or why the cell is not divided (`only 100 of its N atoms are read` at first, until the page has read every atom); the card's group, ladder, notes and CIF are then
  those of the folded structure (Step 6b), and a note under the ladder says so from 1 % of atoms
  beyond halfway to the next place on, and another where sites more than 1 Å apart were laid together.
- A **`⤓ CIF · <group>` button** under the card's title downloads the **symmetry-averaged CIF**
  (Part C) of the selected brick, the one holding $\tau$ and named in the headline. Its label
  follows the selection, and its tooltip and accessible name read "Download CIF for <group>". It
  uses the kit's save-pill look (`ui-save__trigger`) and is placed like Model information's file
  name: on its own line under the title, which leaves the card's height unchanged. At ≤ 760 px it
  sits in the title line beside *Options*. A long symbol is cut with an ellipsis. An export that throws is listed in
  the page's Problems section (`useReportIssue`, source `CIF · <group>`) until an export succeeds.

The tolerance itself is held in `SymTolContext`
([`symTolContext.js`](../../web_app/frontend/src/symTolContext.js)), a `[value, setValue]` pair
provided by [`App.jsx`](../../web_app/frontend/src/App.jsx) (`useRunTolerance(runKey, 0.2)`), so the
selection persists when switching between the Dashboard and the KDE/3D page and across a Live Data
save or a Load of the same run; it returns to 0.2 Å when another run opens. `ModelSummary.jsx` falls back to its own
local `useState(0.2)` if no provider is present.

**Code**: `ModelSummary.jsx` → `brickStyle()`, `brickWidth()`, `downloadCif()`, the JSX for
`.sym-ladder` and `.sym-cif-action`.

#### Shared sites, one kind at a time

A site is shared when its `elementCounts` lists at least two names, including explicit `Va`
rows. Missing copies alone do not supply vacancy positions. With *Options* open and a ladder,
`sharedKinds` in `cellFold.js` collects those names once each, vacancies last. With no such site
there are no comparison lines. With only a sample, the card explains why it cannot compare.

The comparison lines use the same group symbols as the headline, ladder and CIF button
(for example, `P6_3/mmc`), including in the positions-only note.

*All together* reuses the headline and its selected brick. For each kind $K$, `onlyKind` starts
from that same basis. It changes each shared site containing $K$ and leaves all other sites
as they are. On each changed site, the count becomes the number of $K$ atoms and the filling
is that count divided by the number of cells. The site's position is the arithmetic mean of
the $K$ atoms' positions, unwrapped about the site's centre by `averageSites` (Step 5) and wrapped
back into the cell. In the file cell the reference number identifies the site. In the smaller
cell each atom keeps its final place index and image from Step 6b, even if two places have the
same displayed reference number.

Vacancies on a shared site are compared only with vacancies on other shared sites, not with
a site that holds vacancies alone. The vacancy comparison gives the selected `Va` atoms a
distinct internal species name. This lets the filling test distinguish 30 % from 60 % explicit
vacancies instead of counting both the selected rows and all missing copies as empty.

For each changed basis, `ModelSummary` runs `describeSymmetry` and `toleranceLadder` at the
same pick and limit as the headline, including the same filling test. *From* is the lower edge
of the last brick starting at or below the pick, rounded to 0.01 Å. The positions-only group
comes from the picked tolerance (Step 12). Few atoms can give an uncertain mean. Closing
*Options* stops these calculations. The headline, CIF and Copilot always use all kinds together.

#### Where and how often this runs

`ModelSummary.jsx` folds its structure where the cell repeats are set (`foldStructure`, Step 6b; else the structure itself) and computes `describeSymmetry(structure, symTol, tolMax)` and `toleranceLadder(structure, tolMax)`
in two `useMemo`s — that is **two full detection passes** per structure (the ladder one re-runs only
when the structure or the limit changes; the headline one re-runs on every tolerance change). The open comparison
adds those two passes per kind. The Copilot runs its own passes on the Dashboard's model
once opened (`useCopilotRun`).

The two parts run in **different places**. Parsing and the average-structure basis (Steps 1–5,
`structureFromRmc6f`) run inside [`workers/localStructureWorker.js`](../../web_app/frontend/src/workers/localStructureWorker.js),
a Web Worker, in browser-local mode — so the $O(N_\mathrm{atoms})$ pass is off the main thread (in
Flask mode the equivalent work happens server-side in Python: the parsers and
`structure_basis.py`, about 10 % of the parse's time on the demo run). The **symmetry finder** (Steps 6–14,
`describeSymmetry` / `toleranceLadder`) is the part that runs **synchronously on the main thread**
inside `useMemo`, unlike the KDE and PCA-KDE paths, which use Web Workers.

**Cost and the basis cap.** The $3^9$ lattice scan (Step 7) is repeated on every pass. The
partner search of Steps 9 and 14 uses a **cell list** (`partnerIndex()`): compatible sites are
binned on a fractional grid whose bins are at least $r\,|\mathbf b_i|$ wide ($r$ = the matching
radius, $\mathbf b_i$ = reciprocal vectors), so an image only visits its own and the neighbouring
bins; each seed costs about $N$ times a few neighbours instead of $N\cdot\bar N_e$. Measured on a
random two-species basis (Node, one pass each): 2000 sites — `describeSymmetry` ≈ 0.1 s and the
ladder ≈ 0.1 s; 4000 sites ≈ 0.4 s + 0.2 s (before 0.6.0: 1.8 s + 5.3 s at 2000 sites, quadratic).
The closure walk (Step 11) adds $O(n\cdot\text{generators})$ product look-ups per group growth for
$n$ operations, plus the quadratic elimination only up to 256 operations; a $2\times2\times2$ supercell
of rocksalt (1536 operations) with noise takes ≈ 0.8 s per pass. The exact test of a rung (Step 11)
visits every pair of its operations. Measured (Node, median, before → with the
test): the Demo's bar (96 operations) 35 → 37.5 ms; an F-centred cubic cell (192) 42 → 58 ms; a
2×2×2 primitive cubic supercell declared as one cell (384: 48 rotations × 8 translations) 49 → 108 ms;
a triclinic cell tiled 4×6×8 and declared as one cell (384: 2 rotations × 192 translations)
0.5 → 1.2 s. The headline costs the same again.

Because all of it is synchronous on the main thread, `symmetryModel.js` refuses a basis of more than
**`MAX_SYMMETRY_SITES` = 2000** sites: `describeSymmetry` returns
`{ skipped: true, spaceGroup: 'not analysed', pointGroup: '<N> sites > 2000 limit', nSpace: '—',
maxResidual: NaN, orbits: [], reason }` (the card shows the first two as headline and subtitle;
the residual is `NaN`, never `0`, because nothing was fitted and `0` would read as an exact fit — the
LLM context omits a non-finite residual), and `toleranceLadder` returns no bricks. A box whose `.rmc6f` declares a $1\times1\times1$ supercell with
one reference number per atom (a glass, an imported P1 configuration) reaches this; it is not a
unit-cell configuration, and a symmetry search on it would only ever return `P1`.

**A server folder above the cap.** Flask's `/api/structure` counts the sites first
(`structure_basis.basis_site_count`) and above `MAX_BASIS_SITES` — the same 2000, pinned against
`MAX_SYMMETRY_SITES` by `tests/test_structure_basis.py` and, through the golden's `maxBasisSites`,
by `structureBasisParity.test.js` — sends `basis: null` with `basisOmitted: { sites, cap }` instead
of rows nothing could use (a one-site-per-atom box of 52 000 atoms was a 15 MB basis on every
request). `analyseSymmetry` takes the site count from `basisOmitted` and returns the same
description, so the card, the empty ladder, the missing CIF button, the Copilot's `symmetry`
context and its two symmetry tools (offered, answering "Not analysed: …") match a browser-loaded
copy of the same file (`structureBasisCap.test.jsx`). Two things the browser derives from the rows
are not sent: the sampling noise floor (`noise_floor_A` in the context, and
`measure_symmetry_lowering`'s default tolerance), which is null in the browser too when every site
has one copy — the usual case above the cap — but not for a large cell with several copies per site;
and the "Pooled over N sites" note of `analyze_displacement_directions` for an element.

The site cap alone does not bound the time. If such a box is **crystalline**, every lattice rotation
holds with every pure translation of its repeat unit, so the candidate operations grow with the
square of the box: a $4\times4\times4$ rocksalt box (512 sites) has $48\times256 = 12\,288$, and the
ladder of a noisy $3\times3\times3$ one (216 sites, 5184) took over a minute (Node). Before either pass, `symmetryModel.js` therefore asks
`operationEstimate(A, basis, tol, limit)` (`symmetry.js`) for the lattice rotations admitted at the
tolerance (Step 7) times the pure translations $\{I\,|\,\mathbf t\}$ of the structure there
(Steps 8–9 for the identity alone, stopped as soon as the product passes `limit`). It is judged at
the ladder's loosest tolerance, $\max(\tau, \texttt{tolMax})$, for the headline as well, so the card either
analyses a structure at every tolerance or says why not. Above **`MAX_SYMMETRY_OPS` = 384** — twice
the 48 × 4 = 192 a correctly declared cell can reach (F centring), enough for a $2\times2\times2$
supercell of a primitive cubic cell — `describeSymmetry` returns the same `skipped` shape with
`pointGroup: '≥ <t> translations per cell'` and a reason naming the supercell, and
`toleranceLadder` returns no bricks.

---

### Part C — The symmetry-averaged CIF of a ladder brick

The card's CIF button downloads the selected brick's structure as a CIF (`symmetryCif.js` → `brickCif()`):
[`averageStructure.js`](../../web_app/frontend/src/averageStructure.js) computes it and
[`cifWriter.js`](../../web_app/frontend/src/cifWriter.js) writes it. It is the RMC model folded into
one cell and **averaged, not idealized**. Each site's arithmetic mean over its box copies (Step 5) is
averaged over the orbit of the picked group. What the group fixes (special positions, the
site-symmetry form of $U$) comes out exact; a free coordinate keeps its measured value. The export
runs on the main thread on demand (≈ 35 ms on the demo run beyond the finder's own pass) and has no
Python counterpart.

**Tolerance.** The brick's lower edge, $\tau_\mathrm{CIF} = \texttt{from} + 10^{-6}$ Å
(`brickTolerance()`), not the midpoint the click selects. It is the tightest tolerance at which the
group holds, so the orbits and site symmetries (`siteOrbits`, Step 14) contain exactly what the
group needs. A looser value would also merge sites that are merely close, such as the two halves of
a split site. The $10^{-6}$ is there because Step 14's tests are strict ($<\tau$).
`analyseSymmetry(structure, τ_CIF)` (`symmetryModel.js`) returns the group's operations $\{R_g|\mathbf t_g\}$
in the `.rmc6f` cell $A$, the orbits, the Wyckoff letters and the `setting` it was named in (Steps 10–14).

#### Step C1. Exact operations (`exactGroup`)

The detected translations are least-squares estimates (Step 9), so a product of two operations
matches a third only within the residual. With the detected lifts $\mathbf t_g$ (as returned,
in $[0,1)$) and $gh$ the operation nearest $\{R_gR_h\,|\,R_g\mathbf t_h+\mathbf t_g\}$ (same rotation,
nearest translation through $A$), the products define an integer 2-cocycle and its average:

$$n(g,h) = \operatorname{round}\!\big(\mathbf t_g + R_g\mathbf t_h - \mathbf t_{gh}\big),\qquad
\mathbf s_g = \frac1{|G|}\sum_h n(g,h).$$

$\mathbf s$ satisfies $\mathbf s_g + R_g\mathbf s_h - \mathbf s_{gh} = n(g,h)$ **exactly** when the products $gh$ are those of a group (the closure is
tested on the averaged operations, below): it is an exact
group modulo the lattice, with denominators that divide $|G|$. The detected translations differ from it by
a coboundary plus noise, $\mathbf t_g - \mathbf s_g \approx (R_g - I)\,\mathbf o$, and summing over the
group gives $\mathbf o = -\frac1{|G|}\sum_g(\mathbf t_g - \mathbf s_g)$ (the fixed-subspace part of the
origin drops out: $\frac1{|G|}\sum_g R_g$ projects onto it). The exact group nearest the detected one,
on the data's own origin, is

$$\hat{\mathbf t}_g = \mathbf s_g + (R_g - I)\,\mathbf o .$$

`defect` $=\max|\mathbf t_g + R_g\mathbf t_h - \mathbf t_{gh} - n(g,h)|$ measures the detected set's
closure error. A set is not a group when a product's rotation is missing,
when the defect is $\ge \tfrac14$, or when the exact operations are not all distinct or do not close.
Both are tested without a tolerance: $|G|\,\mathbf s_g$ is a vector of integers and two exact
translations of one rotation differ by $\mathbf s$ alone (the origin term cancels), so "the same
translation" is $|G|\,\mathbf s_g \equiv |G|\,\mathbf s_h$ and "the product is a member" is
$|G|(\mathbf s_g + R_g\mathbf s_h) \equiv |G|\,\mathbf s_m$ for a member $m$ of that rotation, modulo
$|G|$ (a set of codes for each rotation, one look-up for each pair). The walk of Step 11 matches products within the residuals
only, so each rung is put to this same test before the card names it (`exactGroup` is in
`symmetry.js` for that; Step 11, "What closed means here"). The export keeps its own refusal ("do
not form a closed group") as a guard.

**Where the elements end up.** Step 9 fits each translation by least squares over **all** sites, each
reference site counting once. A distortion carried by a few sites therefore pulls the symmetry
elements part of the way towards it. On the distorted lacunar spinel picked as F-43m, the four Ga of
52 sites shift by $\mathbf s$ along [111]; the elements move $\tfrac{4}{52}\mathbf s$ and Ga stays
$\tfrac{48}{52}\mathbf s$ off its 4a site. This is the least-squares symmetrization (FINDSYM's too),
not an artefact; the test `pools a distortion the group averages away into U` pins it.

#### Step C2. Origin (`chooseOrigin`)

$\hat{\mathbf t}$ is exact but in general irrational. The coordinates are shifted by $\boldsymbol\delta$
($\mathbf x' = \mathbf x + \boldsymbol\delta$, which changes every translation to
$\hat{\mathbf t}_g + (I - R_g)\boldsymbol\delta$). The shift chosen is the smallest one (Cartesian,
through $A$) under which every translation, read in the output cell ($Q^{-1}\cdot$), has a
crystallographic denominator (1, 2, 3, 4, 6, 8, 12, 16, 24, 48: `niceDenominator`, $10^{-6}$).
The candidates are:

- $\boldsymbol\delta = 0$;
- the data's own origin with every detected translation snapped to the 1/48 grid,
  $\boldsymbol\delta = \overline{\operatorname{snap}(\mathbf t)} + \mathbf o$. For a box built on a
  standard origin this is the answer, with $|\boldsymbol\delta|$ of the order of the noise (0.0005 Å
  on the demo run);
- the origin moved onto each symmetry element ($\boldsymbol\delta = -\mathbf f$, with $\mathbf f$ the
  ridge least-squares point of $(I - R)\mathbf f = \hat{\mathbf t} - \mathbf w$, $\mathbf w$ the
  intrinsic screw/glide part $\frac1n\sum_{k<n}R^k\hat{\mathbf t}$), and onto the intersection of the
  elements of every pair of distinct rotations. This is where International Tables places its origins,
  and it covers a box cut on any origin, including groups with no special position (P2₁2₁2₁ on its
  screw axes; tested).

When no candidate passes, $\boldsymbol\delta = 0$ and the operations print with decimals (`nice: false`,
noted in the header). This grid origin is only a stepping stone: for a named group, Step C2b moves
the structure on to ITA's own origin.

#### Step C2b. ITA's origin (`itaOrigin.js` → `itaOriginShift`)

For a group named in a standard cell, the exact operations (in that cell, on the grid origin) are
matched to **ITA's own operations** for the same setting (`itaOperations.js`). The settings are the
Wyckoff table's: unique axis b and cell choice 1 for monoclinic groups, **origin choice 2** for the 24
groups ITA gives two origins, and hexagonal axes for R. The table's 230 generator sets close to
exactly spglib's operation sets (`itaOperations.test.js` against
`tests/generate_ita_operations_fixture.py`). A shift $\mathbf p$ ($\mathbf x' = \mathbf x + \mathbf p$)
maps the group onto ITA's when every ITA generator $\{R_g|\boldsymbol\tau_g\}$ is one of the shifted
operations:

$$(I - R_g)\,\mathbf p \equiv \boldsymbol\tau_g - \mathbf t_g + \mathbf c_g \pmod{\mathbb Z^3},$$

with $\mathbf t_g$ our translation for $R_g$ and $\mathbf c_g$ any centring vector. Both groups must
have the same rotations and the same centring, or nothing is matched. The stacked integer matrix
$M = [I - R_g]$ is brought to diagonal form $UMV = D$ by unimodular row and column operations
(`diagonalForm`). With $\mathbf q = V^{-1}\mathbf p$ the congruences decouple, $D_{ii}q_i \equiv (U\mathbf r)_i$,
and are solved by $q_i = ((U\mathbf r)_i + m)/D_{ii}$, $m = 0 \ldots D_{ii}-1$. Where $D_{ii} = 0$
(a polar direction) $q_i$ is free; a zero row of $D$ that meets a non-integer $(U\mathbf r)_i$ means
no solution. This lists every solution exactly, the ITA origins equivalent under the group's
normalizer included, for every choice of centring vectors. Each candidate is then checked against
the full group.

Of the valid shifts, the one used moves the structure **least counted from the `.rmc6f` origin**:
the total shift $Q^{-1}\boldsymbol\delta + \mathbf p$ is reduced modulo the lattice and centring and
loses its component along any direction all rotations fix (G-orthogonal projection), so nothing moves
along a polar axis. A box built on an ITA origin therefore stays where it is (demo F-4̄3m: Ga on 4c,
0.0005 Å). Diamond built on origin choice 1 moves by $\tfrac18\langle111\rangle$ onto choice 2.
Matching costs ≤ 3 ms per group. On a match the CIF lists ITA's operations themselves, and every orbit's
Wyckoff letter is read straight from the table: the one row of its multiplicity whose coordinate
form one of its images fits to $10^{-6}$. Two positions never share a point, so at most one fits.
With no standard cell, or no match, the grid origin of Step C2 stays and the header says the listed
operations are authoritative.

#### Step C3. Orbit average (`averageOrbit`)

For each orbit (Step 14) with members $s$ (mean $\mathbf y_s + \boldsymbol\delta$, fractional covariance
$V_s$, $n_s$ copies), the representative is member 0. Every exact operation $g$ (pure translations
included) carries it to the member $s(g)$ nearest $g\,\mathbf y_r$, and that member is carried back:
$\mathbf b_g = R_g^{-1}(\mathbf q_{s(g)} - \hat{\mathbf t}_g)$, with $\mathbf q$ the lattice image nearest
$g\,\mathbf y_r$. Then

$$\bar{\mathbf x} = \frac{\sum_g n_{s(g)}\,\mathbf b_g}{\sum_g n_{s(g)}},\qquad
\bar V = \frac{\sum_g n_{s(g)}\big(R_g^{-1}V_{s(g)}R_g^{-\mathsf T} + (\mathbf b_g-\bar{\mathbf x})(\mathbf b_g-\bar{\mathbf x})^{\mathsf T}\big)}{\sum_g n_{s(g)}} .$$

The terms are permuted by the representative's stabilizer, so $\bar{\mathbf x}$ is exactly on its special
position and $\bar V$ has exactly its site-symmetry form. An explicit projection (the mean of
$h\bar{\mathbf x}$ and $h\bar Vh^{\mathsf T}$ over the operations $h$ that keep $\bar{\mathbf x}$ within
$\tau_\mathrm{CIF}$) guards the round-off. $\bar V$ is the **pooled second moment** of every atom of the
orbit about the symmetrized position: the within-site spread plus the scatter of the member means.
A distortion the picked group averages away therefore appears in $U$, not in the positions. Its
population normalization (÷ $N$) differs from the PCA page's $n-1$ by $1/n$ (≤ 1 % above 100 copies).
`maxShift` / `rmsShift` report how far the member means lie from their symmetrized positions (Å,
through $A$); a member no operation reaches (`unmatched`, rare, but seen below the
default 0.2 Å too) does not enter the average, and the file's header says so.

#### Step C4. Output cell, metric, $U_{ij}$, occupancy

The standard cell is the `setting` the symbol was named in (Step 10f), with columns $Q$ in $A$'s
fractions. Without one (a crystal class, a `≥` lower bound) the output cell is the `.rmc6f` cell
($Q = I$), and the CIF carries no symbol and no number. Positions map as $Q^{-1}\bar{\mathbf x}$ and
covariances as $Q^{-1}\bar VQ^{-\mathsf T}$. The operations go through `applySetting` (with the
exact pure translations), are ordered identity-first, and are listed coset by coset with the smallest
translation of each coset. The cell rows $A' = Q^{\mathsf T}A$ give $G_0 = A'A'^{\mathsf T}$, which is
**averaged over the point group**, $G = \frac1{|P|}\sum_R R^{\mathsf T}G_0R$, so a cell that holds the
group only within the tolerance is written with the group's own metric. Each orbit is written once,
at the image (of all its images under the output operations) that fits its tabulated Wyckoff form
when it has a letter, else the lexicographically smallest. The multiplicity is the number of distinct
images. On ITA's origin the letter is the exact table match of Step C2b; otherwise the finder's
letter is kept only when its multiplicity still matches.

$$U_{ij} = \frac{V_{ij}}{a^*_i a^*_j},\quad a^*_i=\sqrt{(G^{-1})_{ii}};\qquad
U_\mathrm{eq} = \tfrac13\operatorname{tr}(VG).$$

The CIF takes the operations and orbits from `analyseSymmetry` at the brick tolerance.
Only the members retained together by Step 11 contribute to a site's average.
Occupancy per element is $\sum_{s}\texttt{elementCounts}_s[e] / (\text{members}\times\prod_i N_i)$: a
mixed site is several rows at one position, and a site with missing copies is below 1.
Listed `Va` atoms retain their own rows, occupancy and contribution to $U$. A site described
in a filling comment as 60 % empty can therefore have a `Va` row of occupancy 0.6000.
The card's element list and totals also include those atoms. $Z$ is the gcd
of the cell's atom counts when they are integers, else the gcd of the multiplicities.

**Atoms per cell, file against box (`atomCountErrors`).** The occupancy divides by the orbit's
members, but the file repeats a site once per *image*. The two numbers differ when the average puts
close sites on one position (atoms are lost) or spreads one site over several (atoms are gained). For
a Pb site split over two half-filled positions 0.30 Å apart, `P4mm` at the default 0.2 Å has two
members and one image, and would hold half the Pb. So for every orbit and every element the file's
$\text{images}\times\text{occupancy}$ is compared with the box's
$\sum_s\texttt{elementCounts}_s[e]\,/\prod_i N_i$ times the cell ratio, twice. With the exact occupancy
the two must agree to $10^{-6}$ relative, so no lost or gained position can hide in the rounding. With
the occupancy **as printed** (Step C5) the comparison guards the printing: it may be off by half a unit
of the last digit, and for a share adjusted in Step C5 by the amount of that adjustment as well, but
never by more than 0.5 %. A larger difference in either refuses the export, and the message lists it
("Pb 0.5 instead of 1"). Each orbit is judged by itself, so a loss on one cannot hide a gain on another. A box with atoms that have no reference number is refused too: they
are on no average site.

A split held under one reference number exports. With two reference numbers, a tighter brick exports
when its group keeps the two positions apart. When they coincide, or already merge in the ladder's
first brick, no tolerance helps, so the message advises a tighter tolerance only after checking that
the first brick can be written (`refusalAdvice`).

The check is about the number of atoms only. Equal counts do not show that the coordinates, the
site each atom is on, or $U_{ij}$ are right.

#### Step C5. The file (`writeCif`)

CIF 1.1, ASCII only (Å, ×, ≥ are spelled out). The file calls itself an "average-structure model of an
RMC configuration" (the header's first line and `_audit_creation_method`; never a refined structure:
the local-symmetry interview, 2026-10-24). A header comment records the source (and, for a structure folded by the card's
*Cell repeats*, Step 6b, the division, since the sites, the supercell and "the .rmc6f unit cell" of the
lines below are then the smaller cell's), the group,
its ladder range, $\tau_\mathrm{CIF}$, the operation count and worst residual, the cell
transformation, $\boldsymbol\delta$, the largest and rms symmetrization shift, and the definitions of
$U$ and the occupancy. `writeCif` includes the card's filling notes as ASCII comments
under the same conditions (`3 sigma`). Then come `_cell_*`, `_space_group_crystal_system`,
`_space_group_name_H-M_alt` and `_symmetry_space_group_name_H-M` (CIF spelling: `P 21/c`,
`F d -3 m :2` for origin choice 2, `R 3 m :H`), `_space_group_IT_number` /
`_symmetry_Int_Tables_number`, the
`_space_group_symop_operation_xyz` loop, the `_atom_site_*` loop (label, type, multiplicity,
Wyckoff letter or `?`, x y z to 6 decimals, occupancy to 4 decimals or, below 0.01, to three
significant digits (one atom among 21,952 sites is 0.0000456), $U_\mathrm{eq}$,
`Uani`, or `Uiso` when
$U_\mathrm{eq}\le10^{-8}$ Å²) and the `_atom_site_aniso_*` loop. The file is named
`<rmc6f stem>_<symbol>.cif`.

**Occupancies of a mixed site (`occupancyTexts`).** A site with an element below 0.01 prints all its
elements with the decimals that element needs (the most any of them needs). If rounding then takes the
printed total above 1 while the true total is not, the most abundant element gives up the excess in the
last digit. So 7999 Na and 1 K on one site of an 8000-cell box print as 0.999875 and 0.000125. Some CIF
readers refuse a site whose total is above 1. A total below 1 (vacancies) is never raised. Sites with
every occupancy at 0.01 or above keep four decimals and are not adjusted, so three rounded-up shares
can still print a total of 1.0001. The counts in `_chemical_formula_sum` are rounded separately, from the
unrounded occupancies: they agree with the printed occupancies within rounding, not exactly.

**Tests.** `averageStructure.test.js` checks every export for an exactly closed group, translations
on the 1/48 grid, position and $U$ invariance under each site's stabilizer, and an atom within the
reported shift of every site mean. It runs rocksalt, wurtzite and P2₁2₁2₁ on arbitrary origins,
rutile's measured 4f x, R3m on its hexagonal cell, a supercell, a primitive cell, a lower bound,
mixed occupancy, P1 identity, the pooled distortion and every rung of the demo ladder (each on ITA's
origin, every site lettered). It also runs all 230 groups as noisy models on random origins: each is
written on ITA's origin with exactly ITA's operations and a letter for every site. A further case
checks that diamond built on origin choice 1 lands on choice 2's 8a. `cifAtomCount.test.js` reads
written files back with its own CIF expander and compares the atoms per cell with the box. It covers
split and fully occupied pairs, six noisy boxes that lose or gain atoms, errors that cancel between
elements and between sites of one element, an error of a fifth, rare elements, the advice, and four
ladders whose loose rungs were not groups: the last exact group stays to the limit, the headline agrees
and every rung's file is written. Two boxes with mixed sites hold the rest: a group that the fillings
leave of a rough set stays, and positions are not said to fit such a set. `cifAsWritten.test.js` checks that the count uses the printed occupancies.
`itaOrigin.test.js` checks the diagonal form, the solver on all 230 groups, the nearest origin and polar axes; `itaOperations.test.js`
checks the table against spglib. `cifWriter.test.js` checks the spelling (`:2`, `:H`), the CIF 1.1
syntax and a read-back of the demo F-43m file.
`ModelSummaryCif.test.jsx` checks that the button follows the selection, the download, and the
Problems row, including the refusal of a file that would lose atoms.

### Parameters and defaults — model summary and symmetry

| Name | Where | Default | Units | Meaning |
| --- | --- | --- | --- | --- |
| `symTol` ($\tau$) | `App.jsx` `useRunTolerance` (reset per run), `ModelSummary.jsx` fallback, `Dashboard.jsx` fallback | `0.2` | Å (Cartesian) | atomic-position tolerance for accepting an operation |
| `tol` | `spaceGroupAtTolerance()` | `0.2` | Å | same, function-level default |
| `tol` | `findSpaceGroupOps()` | `0.1` | Å | never used from the app (callers always pass) |
| `tolMax` | `LADDER_TOL_MAX`; the card's *Max. tolerance* sets 0.05–1.5 | `1.0` | Å | loosest tolerance the ladder explores; also the pass radius of the headline and the CIF, and where the operation budget is judged, so another limit can change a rung below it |
| `tolMax` | `symmetryLadder()` signature | `1.5` | Å | never used (callers pass `1.0`) |
| cell repeats | `cellFold.js` `NO_FOLD`, `FOLD_RANGE`; `App.jsx` `useRunTolerance` (reset per run) | `1 × 1 × 1`, each 1–8 | — | how often the true cell repeats along a, b, c in the `.rmc6f` unit cell (Step 6b) |
| `SAME_PLACE_A` | `cellFold.js` | `1` | Å | sites within it that are images of one another in different parts are one place, whatever their elements; half of it is the margin by which images must be nearer in the small cell than in the file's own |
| `PASSES` | `cellFold.js` | `5` | — | times every atom is laid on its nearest place and the places are averaged again |
| `FAR_SHARE` | `cellFold.js` | `0.01` | share of atoms | from here on the card names the atoms beyond halfway to the next place of their element |
| `latticeTol` ($\tau_L$) | `findSpaceGroupOps`, `symmetryLadder`, `spaceGroupAtTolerance` | $\tau$ (the pass tolerance) | Å | largest Cartesian lattice strain $\varrho_L(R)$ of an admitted point operation (Step 7); the strain is also a floor on that operation's residual. Not forwarded by `symmetryModel.js`, so it follows $\tau$ |
| `tol` | `latticePointOps()` signature | `0.01` | Å | exported wrapper only; the finder calls `latticeCandidates()` with $\tau_L$ |
| `tol` | `siteOrbits()` signature | `0.1` | Å | never used (`describeSymmetry` always passes `symTol`) |
| translation snap | `pureTranslations()` (`spaceGroupSymbol.js`) | grid $1/d$, $d$ = the smallest order dividing the group order $n$ with every component within `0.02`; $d\le25$ | cell fractions | pure translations are snapped as a group before the exact Bravais match (Step 10c) |
| lattice-completeness strain | `spaceGroupHM()` → `allLatticeOpsTested()` | the group's worst residual, at least `1e-3` | Å | strain up to which a rotation of the translation lattice counts in the lower-bound check (Step 10f) |
| translation-key granularity | `classifyOperations()` | `1e-3` | cell fractions | rounding used to count distinct pure translations (no fold of 1000 → 0) |
| Wyckoff coordinate tolerance | `assignWyckoffLetters()` (from `describeSymmetry`) | $\tau/\overline{a'}$ | cell fractions | per-component fit to a tabulated coordinate form, in the naming cell |
| threshold epsilon | `symmetryLadder`, `spaceGroupAtTolerance` | `1e-9` | Å | float-safety slack on `residual ≤ r` |
| $\tau$ floor (detection) | `spaceGroupAtTolerance()` | `1e-3` | Å | `Math.max(tol, 1e-3)` for the full detection pass |
| resultant floor | `structureFromRmc6f()` | `1e-6` | dimensionless | floor on $\bar R$ inside $\sqrt{-2\ln\bar R}$ |
| `maxPoints` | `Dashboard.jsx` (Flask query and `localStructureWorker` post) | `100` | atoms | default sample limit, raised to 1 000 000 for the full reads of Step 6b |
| `maxPoints` = `STRUCTURE_MAX_POINTS` | `StructurePage.jsx` (Flask query and worker post) | `1000000` | atoms | KDE/3D page — effectively stride 1, no subsampling |
| `MAX_STRUCTURE_POINTS` | `web_app/backend/app.py` | `1_000_000` | atoms | server-side clamp: `max(100, min(maxPoints, 1e6))` |
| brick fill span | `ModelSummary.jsx` `brickStyle()` | `12 %`–`86 %` accent | — | $P = 12 + 74\lambda$ with $\lambda=\ln n/\ln n_{\max}$, and $\lambda = 0$ when $n_{\max}\le1$ |
| widest-brick width | `ModelSummary.jsx` `brickWidth()` | `34 %` | — | remaining `66 %` split evenly |
| search space | `latticePointOps()` | $3^9=19\,683$ | — | 6960 have $\lvert\det R\rvert=1$ |
| `MAX_SYMMETRY_SITES` | `symmetryModel.js` | `2000` | sites | larger bases are not analysed (`skipped: true`), and the ladder is empty |
| `MAX_SYMMETRY_OPS` | `symmetry.js` | `384` | operations | Lattice rotations × pure translations (`operationEstimate`, at $\max(\tau, \texttt{tolMax})$) above which a structure is not analysed (`skipped: true`) and the ladder is empty; with mixed sites, only if all three pairing rules of Step 11 are above it at $\min(\max(\tau,\texttt{tolMax}), 1.0)$ |
| `MAX_SYMMETRY_WORK` | `symmetryModel.js` | `1e7` | site pairs | at a `tolMax` other than 1.0, the site pairs a search may compare (lattice rotations × those of the pure translations); above it the structure is not analysed and the reason asks for a smaller *Max. tolerance* |
| `ALPHA` | `siteFillings.js` | `0.0026997960632602` | probability | divided among multi-site orbits with two or more kinds; in the second search, among all pairs of sites |
| `EXACT_ATOMS` | `siteFillingChance.js` | `100` | atoms | a kind with at most this many atoms can be summed exactly (Step 11) |
| `SPARSE_ATOMS` | `siteFillingChance.js` | `300` | atoms | the same on many sites, at least 0.6 per atom (Step 11) |
| `ERROR` | `siteFillingChance.js` | `1e-6` | — | a summed chance this far outside 0 to 1 gives way to the $\chi^2$ tail (Step 11) |
| `EXPECTED`, `DILUTE` | `siteFillingChance.js` | `5`, `0.1` | atoms per site; share of the copies | with three or more kinds, a kind is summed exactly only below both |
| `ELIMINATION_MAX_OPS` | `symmetry.js` | `256` | operations | the quadratic elimination of Step 11 runs only up to this many candidate operations |
| $\tau_\mathrm{CIF}$ | `symmetryCif.js` `brickTolerance()` | brick `from` $+10^{-6}$ | Å | tolerance of a brick's CIF: orbits, site symmetries and the stabilizer projection (Part C) |
| closure defect limit | `symmetry.js` `exactGroup()` | `0.25` | cell fractions | a detected set whose products miss by this much is no rung and is not exported |
| atom-count match | `averageStructure.js` `atomCountErrors()` | exact occupancy `1e-6`; printed: half the last digit (plus a share's own adjustment), at most `0.005` | relative | file against box, per orbit and element; a larger difference refuses the export |
| translation grid | `averageStructure.js` `niceDenominator()` | divisors of 48, within `1e-6` | cell fractions | the denominators the CIF's operations are put on by the origin shift (Step C2) |
| ridge | `averageStructure.js` `leastSquaresPoint()` | `1e-10` | — | keeps the point-on-an-element solve well posed along a rotation axis or mirror plane |
| CIF digits | `cifWriter.js` | x y z 6, cell 5, angles 4, $U$ 5, occupancy 4 (below 0.01: three significant digits, as is a formula count below 0.01) | — | fixed-point output; `Uiso` (no aniso row) when $U_\mathrm{eq}\le10^{-8}$ Å² |
| ITA settings | `itaOperations.js` | origin choice 2 (24 groups), hexagonal R, monoclinic b / cell choice 1 | — | the settings Step C2b matches to; the Wyckoff table's |
| match tolerance | `itaOrigin.js` | `1e-6` | cell fractions | a shifted translation equals ITA's; also the Wyckoff form fit on ITA's origin |

### Caveats / what this is not

- **This is not spglib, and not FINDSYM.** It is a bounded approximation written for interactive use
  in a browser, with **no external space-group database** (no spglib tables, no WASM); it rests on
  the in-repo tables listed at the top of Part B (`SPACE_GROUPS`, `POINT_GROUP_SYSTEM`,
  `SYSTEM_DIRECTIONS`, `BRAVAIS`, `STANDARD_CENTERING`, `POINT_GROUP_ORDER`, the Wyckoff table). Use it
  to see *how* symmetry changes with tolerance on a disordered configuration, not to produce a
  published space-group assignment.
- **A group that cannot be named is shown as its crystal class.** The symbol is built positionally
  and accepted only when it is a tabulated symbol of the detected class and centering (Step 10f);
  otherwise the card shows e.g. `4/mmm class` with no number and no Wyckoff letters.
- **Supercells of the true cell give a lower bound.** Rotations are found on any basis of the given
  cell's lattice (Step 7, in a reduced basis), but only those that map that lattice onto itself. A
  symmetry of the crystal's own translation lattice that does not — the cubic 3-folds of a
  structure modelled in a $\sqrt2\times\sqrt2\times2$, $2\times2\times1$ or $1\times1\times2$ cell — is never
  tested, and the result is marked `≥ <symbol>` with no number (Step 10f). The cell handed to the
  finder is the `.rmc6f` box divided by its declared supercell, so this happens only when that
  declared cell is itself a supercell.
- **Lattice strain is measured on the atom scale.** A point operation is admitted when the Cartesian
  displacement it implies for the cell edges, $\varrho_L$ (Step 7), is within $\tau$, and that
  strain is a floor on the operation's residual. A strained cell therefore reads as the lower
  symmetry below its strain and as the higher one above it, and the ladder shows where. The strain
  is measured on the three cell edges; an atom far from the origin of a large cell can be displaced
  more by the same strain than an edge-length figure suggests. There is still no separate knob: the
  user-adjustable parameters are $\tau$, set by clicking a ladder brick, and the ladder's limit, *Max. tolerance*.
- **The answer is tolerance-dependent by design.** An RMC configuration is disordered; the basis is
  a circular mean over supercell copies, and residual displacements of 0.05–0.5 Å are normal. There
  is no "correct" $\tau$ — the ladder exists precisely because the reported group is a function of
  $\tau$, and the default 0.2 Å is a UI convenience, not a physical constant.
- **The acceptance test is a covering test, not a bijection.** Distinct sites may map onto the same
  partner without being rejected. There is no check that an accepted operation permutes the basis.
- **Maximality is heuristic.** A rung is an exact group (Step 11), but not always the largest one among the candidates. The largest closed set at a threshold is found greedily (growth, plus
  elimination for up to 256 operations), not by enumerating subgroups, and where that set is not a
  group the rung before stays although a larger group may hold: at loose tolerances in a small
  cell the ladder can stop early.
- **Minimum image is component-wise.** `cartDist()` rounds each fractional component independently,
  which is exact for orthogonal cells and can over-estimate distances for strongly oblique ones.
- **Translation dedup radius equals the detection tolerance.** At the ladder's `tolMax = 1.0` Å,
  distinct translations less than `tolMax` (1 Å by default) apart are merged for *every* rung. On a small cell this can
  suppress real centering vectors.
- **The headline pays for the ladder's pass.** The card's headline is walked from the ladder's
  own detection pass at `tolMax` (Step 12), so it is exactly the ladder's group at $\tau$, and every τ change
  reruns that pass. A direct `spaceGroupAtTolerance(A, basis, τ)` call without `passTol` runs a
  cheaper pass at $\tau$ and can differ from the ladder at a brick midpoint.
- **A merged brick shows its loosest rung's operation count.** Merging keeps `from` and takes the
  latest `to` and `nSpace` (Step 13).
- **The CIF uses a tolerance $10^{-6}$ Å above the brick's lower edge.** If the brick is
  narrower than that, the file can contain the next group's structure under the selected group's name.
- **Wyckoff letters assume the table's origin.** Letters are read in the standard cell the group is
  named in, for all 230 groups, but no origin shift is searched: a tie between positions of equal
  multiplicity and site symmetry is broken only if the structure's origin is the table's (or an
  equivalent one), and otherwise left without a letter (Step 14).
  The Copilot can show or drop a Wyckoff letter as the tolerance changes within a single brick.
- **No origin shift.** The standard cell is found by a change of basis only; the origin stays where
  the `.rmc6f` puts it. Space-group names do not depend on the origin, Wyckoff letters do (Step 14).
  The CIF export (Part C) does shift it: onto ITA's own origin (Step C2b), the equivalent one nearest
  the `.rmc6f` origin. Only a group with no standard cell keeps a grid origin, and its file says that
  its listed operations are authoritative.
- **The CIF is a least-squares symmetrization.** Its symmetry elements sit where the finder's
  least-squares translations put them (each reference site weighted once), and a distortion the
  picked group averages away goes into $U_{ij}$, not into the positions (Part C, Steps C1 and C3).
- **Header input is unvalidated.** Neither the `Lattice` numbers nor the `Supercell` multiplicities
  are checked. A non-finite or singular lattice gives `NaN` strains, every candidate operation is
  rejected (Step 7), and the card shows `undetermined` with 0 operations, no ladder and `NaN` cell
  edges (Step 12). A zero or non-integer
  supercell entry is guarded in the *cell* division but not in the *fold into one cell*, giving a
  collapsed one-site basis and a spurious high-symmetry answer (Steps 1 and 5).
- **Small differences in filling can go undetected.** A passing orbit means the counts are
  compatible at the box's sampling resolution (Step 11). The rate of false splits is approximate,
  0.24 % on average over 229 simulated cases where 0.27 % is meant, and 0.80 % at the highest found
  (Step 11). If a site has more atoms than cells and a kind has only a few atoms, it can reach 5 % (192 sites)
  to 10 % (2000 sites). A site with no atoms at all has no reference row, so the test cannot reconstruct a completely missing site.
- **Many sites with different fillings are slow.** When fillings lower the group, a second search can
  take as long as the first. With 672 sites (1000 cells) the card takes 4 to 5 s, about as long
  as with equal fillings, if a few sites differ, and 10 to 12 s if every site lacks a random 0 to 39 atoms.
  A faulty file with many sites at the same position can also hold up the symmetry search
  even below the site and operation limits.
- **Orbits and site symmetries are evaluated at a looser radius than the group.** `siteOrbits` is
  called with the raw $\tau$, not with the `maxResidual` at which the group was accepted (Step 14).
- **No cell volume, no number density** is reported by this page (see the note after Step 5).
- **A server folder and a picked folder give the same card.** Through 0.7.0 Flask/server-directory
  mode had no Detected SG card, because `/api/structure` returned no basis; it now returns the basis
  `structure_basis.py` computes, the browser's rows to round-off (Step 5), and the server's demo basis
  gives the browser's ladder, orbits and CIF byte for byte. The finder still runs in the browser in
  both. Since 0.6.0 both runtimes also share one atom-line grammar, read coords-only lines and
  capitalize element tokens the same way (Step 2).
- **What the tests pin.** `symmetry.test.js` recovers all 230 fixture groups (built from ITA
  generators) from their atoms, names rocksalt, perovskite, diamond, hcp and an I4/mcm perovskite,
  and checks the point-group and space-group tables; `symmetrySettings.test.js` names the 230
  groups in all six axis orders and well-known structures in centred, primitive, rhombohedral and
  supercell cells, with the principal axis off $c$, and as subgroups of a centred parent;
  `symmetryObliqueCells.test.js` pins the lattice-rotation count on oblique bases, naming on oblique
  and strongly oblique cells, the lower bound and the translation snap; `symmetryFinder.test.js`
  covers basis-order independence, lattice strain, closure of every rung (the bundled GTS_250K demo,
  a noisy lacunar spinel) and class-consistent symbols; `symmetryRepresentatives.test.js` checks
  that a symbol does not depend on the lattice representative of a translation, and that every
  noisy trigonal, hexagonal and cubic subgroup is named after a group with the same element types
  per coset (rotation or screw, mirror or glide); `symmetryHiddenCentring.test.js` names the
  centred groups C2 … C2/c, I4 … I4/m, R3 and R-3 on primitive cells that keep the axis as a basis
  vector (with the conventional description's Wyckoff labels) and checks that no P-named rung of a
  noisy trigonal or hexagonal ladder hides a centring; `symmetryHeadlineLadder.test.js` that the
  card's headline is the ladder's group at every brick midpoint and that the bricks do not move
  with the order of the basis; `symmetryDuplicates.test.js` checks that of two
  near-duplicate operations the better-fitting one is kept, so the ladder reaches the group the
  headline finds whatever the site order;
  `symmetryWyckoff.test.js` and `wyckoff.test.js` check every Wyckoff row against its group's
  operations, the demo's letters and letters in permuted settings, and
  `symmetryWyckoffLabels.test.js` that a letter is paired with the multiplicity of the cell it is
  read in; `symmetryLimits.test.js`, `symmetryPerformance.test.js` and
  `symmetryUndetermined.test.js` cover the basis cap, the operation budget and an unanalysable
  lattice. The two GaNb₄Se₈ runs are gitignored, so they are not
  in the suite; every rung of their ladders was checked by hand to be closed and to have the
  element types of the group it is named after.
