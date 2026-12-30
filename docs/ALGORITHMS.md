# Algorithms and Math Reference

A transparent, code-anchored account of **every mathematical operation the RMCProfile Workbench
performs on your data**, organised by app page. It exists so a scientist can audit how a plot, a
density map, a symmetry label, a scaled dataset, or a direction map on screen was actually produced:
which array was read, which window was cropped, which estimator was fitted, which tolerance decided
a branch, and which number is an approximation of another number. The app is
[browser-first](../README.md) — raw run files are read locally and never uploaded to any project
server — so most of what is described here executes in a Web Worker on the reader's own machine, and
the Python package is the reference implementation those workers were ported from.

Companions: [AGENTS.md](../AGENTS.md) (architecture map, conventions, current state) ·
[REFERENCE.md](REFERENCE.md) (setup, backend API, file formats) ·
[STOG_SCALING_PLAN.md](STOG_SCALING_PLAN.md) (the Auto StoG design + validation record) ·
[SCALING_PROCEDURE.md](SCALING_PROCEDURE.md) (the scaling procedure as a user-facing recipe).

---

## How to read this document

| | |
|---|---|
| **Math** | LaTeX, rendered natively by GitHub. `$…$` inline, `$$…$$` display. |
| **Anchoring** | Every step names a **file and a function** (`sine_transform()` in [`rmc_toolkits/transforms.py`](../rmc_toolkits/transforms.py)). Line numbers appear only for constants, thresholds and specific branches — the citations that go stale first. Tests are cited by node id. |
| **Two engines** | [`rmc_toolkits/`](../rmc_toolkits) is the **reference implementation**; the browser workers under [`web_app/frontend/src/workers/`](../web_app/frontend/src/workers) are hand-written **ports**. These ports are parity-tested against **Python goldens**: `autoScale.js` (committed fixture, `tests/generate_autoscale_fixture.py`), `localKdeWorker.js` (`kde_parity_fixture.json`, written by `tests/generate_kde_fixture.py` and checked by `kdeParity.test.js` to $10^{-6}$ of the peak on slabs below the 6000-point fit cap), `triplets.js` (`triplets_fixture.json`), `clusters.js`, `modulations.js` and `distortion.js` (`clusters_fixture.json`, `modulations_fixture.json`, `distortion_fixture.json`), `orientation.js` (`orientation_fixture.json`, written by `tests/generate_orientation_fixture.py` and checked by `orientationParity.test.js`: full payloads on synthetic clouds and demo-run sites, to $10^{-9}$ relative) and the site table of `pcaKde.js` (`pca_sites_fixture.json`, `tests/generate_pca_sites_fixture.py` → `pcaSitesParity.test.js`). A Python test re-runs each of the last two generators and fails when its fixture is stale. The shared `.rmc6f` parser and the plot readers have goldens too (`rmc6f_coords_only_fixture.json`, `plot_parity_fixture.json`). `gpuKde.js` is checked by a float32 emulation of its shader (`gpuKdeEmulation.test.js`; no test runs a real GPU). `pcaKde.js`'s KDE volume is pinned against its *own* in-language reference (a brute-force multivariate KDE written inside `pcaKde.test.js`) and mirrors the Python regression scenarios (`pcaKdeRegressions.test.js` ↔ `tests/test_pca_regressions.py`) — **no shared golden file connects the volume to Python** (its site table has one, above). |
| **Grades** | *Reference-grade* = the Python path (float64, SciPy/LAPACK, contourpy), reached through `rmc-autoscale`, a Flask route against a server-side **directory**, or `rmc_toolkits` called directly. *Visualization-grade* = the browser port (float32 on the WebGPU branch, a different pseudo-random subsample above the fit caps, a Jacobi eigensolver, an exact but separately implemented $\chi^2$ quantile, a cruder contour tracer). Quote a browser number only where a section records a measured cross-engine bound and your number is inside it. See [notation.md §3d](algorithms/notation.md#3d-reference-grade-vs-visualization-grade). |
| **Precedence** | **The code wins.** Where this document and the source disagree, the source is correct and the document is a bug. |
| **Symbols** | One consolidated table, with the symbol *collisions* listed rather than silently merged: [algorithms/notation.md](algorithms/notation.md). |

---

## Signature equations

One equation per analysis page, as the code computes it; each links to its full derivation.

**Fit residual** — the chip on each dashboard chart:

$$R=\sqrt{\frac{\sum_i\bigl(y^{\mathrm{calc}}_i-y^{\mathrm{expt}}_i\bigr)^2}{\sum_i\bigl(y^{\mathrm{expt}}_i\bigr)^2}}$$

normalized by the experiment. RMCProfile writes these CSVs as `(x, calculated, experimental)`; a
header that names the roles overrides that order. Labelled "Rwp" but **unweighted**, so it is not
the crystallographic $R_\mathrm{wp}$; recompute from the columns before quoting it in a paper.
Points where either column is non-finite are skipped, and if none remain — or the denominator is
zero — the chip reads **—**.
→ [derivation](algorithms/run-dashboard.md#step-5--compute-the-numbers)

**G(r) error ribbon** — the xPDF chart's ±1σ: RMCProfile's transform of its F(Q) (a rectangle rule,
no $2/\pi$, no $\rho_0$; reproduced to $1.5\times10^{-14}$ on the demo before anything is drawn),
and the input file's σ propagated through it with the run's renormalisation $s$:

$$G(r)=\sum_k \Delta Q\,Q_k\,F_k\sin(Q_k r),\qquad \operatorname{Cov}[G(r),G(r')]=\sum_k(\Delta Q\,Q_k\,s\sigma_k)^2\sin(Q_k r)\sin(Q_k r')$$

The ribbon is the diagonal; neighbouring r points are strongly correlated, and the caption says so.
No σ column in the input file, no ribbon — never an assumed σ.
→ [derivation](algorithms/run-dashboard.md#the-gr-error-ribbon-fourier-transform-error-propagation)

**Termination ripples** — the Copilot's `check_ripples`, from the run's files and first principles:
cutting the transform at $Q_\mathrm{max}$ convolves each peak with the kernel
$K(x)=\sum_k w_k\cos(Q_k x)$ (FWHM $3.79/Q_\mathrm{max}$ for a rectangle); its ripples repeat every
$2\pi/Q_\mathrm{max}$, a peak at $r_0$ having them between about $r_0 \pm (n+\tfrac12)\pi/Q_\mathrm{max}$ and
$r_0 \pm (n+1)\pi/Q_\mathrm{max}$: where $\tan(Q_\mathrm{max}\Delta r - \varphi) = Q_\mathrm{max}\Delta r$, $\approx (n+\tfrac12)\pi + \varphi$, with
$\tan\varphi = Q_\mathrm{max}\sigma^2/\Delta r$, the next asymptotic term of a Gaussian of width $\sigma$
cut at $Q_\mathrm{max}$ (near the first for a sharp peak, toward the second for a broad one). Whether the box is *asked* to fit
ripples is how RMCProfile makes the model it compares, established on its own files: an X-ray F(Q)
fitted in r is compared through the same transform (matched); a neutron G(r) without `CONVOLVE`
against the untruncated histogram (high risk); with `CONVOLVE :: Q_c` against the D-space sinc of
$Q_c$ (matched only if $Q_c$ is the data's $Q_\mathrm{max}$ with no window; unknown when the files do
not say). It does not judge whether a given peak is a ripple (that reading is on the branch
`wip/joint-fit`, not shipped).
→ [derivation](algorithms/run-dashboard.md#termination-ripples-the-copilots-check_ripples)

**Atomic density** — a 2-D Gaussian KDE over the supercell folded into one unit cell, with
bandwidth $\mathbf H$ scaled from the covariance $\mathbf C$ of the slab's atoms (SciPy's
convention; the same kernel in the browser and in Python):

$$\rho(\mathbf p)=\frac{\kappa}{n}\sum_{i=1}^{n}\frac{\exp\!\left[-\tfrac12(\mathbf p-\mathbf p_i)^{\!\top}\mathbf H^{-1}(\mathbf p-\mathbf p_i)\right]}{2\pi\sqrt{\det\mathbf H}},\qquad \mathbf H=f^2\mathbf C$$

$\kappa$ corrects for the neighbour images tiled around the cell to restore periodicity.
→ [derivation](algorithms/structure.md#step-6--the-gaussian-kernel-bandwidth-matrix-and-normalization)

**Thermal ellipsoids** — the anisotropic displacement tensor is the displacement covariance, and the
drawn surface is its $\chi^2$ probability ellipsoid:

$$U_{ab}=\frac{1}{n-1}\sum_n u_{na}u_{nb},\qquad\text{semi-axes } k(p)\,\sigma_a,\quad k(p)=\sqrt{F^{-1}_{\chi^2_3}(p)}$$

The crystallographic 50 % convention is $k=1.5382$. $U$ is Cartesian — there is no conversion to
$U_\mathrm{cif}$ or $\beta_{ij}$ anywhere.
→ [derivation](algorithms/pca-ellipsoid.md#step-3--covariance-and-eigen-decomposition)

**Displacement directions** — amplitude discarded, directions binned in solid angle on a Goldberg
sphere of $10\nu^2+2$ cells, each count divided by that cell's *exact* solid angle $\Omega_m$:

$$\mathbf u_i=\frac{\Delta\mathbf r_i}{\lVert\Delta\mathbf r_i\rVert},\qquad \rho_m=\frac{M_m}{\bigl(\sum_{m'}M_{m'}\bigr)\Omega_m},\qquad \mathcal E_m=4\pi\rho_m$$

The plotted enhancement $\mathcal E$ is dimensionless: 1 is isotropic, and 1.8 means "this direction
is 1.8× more likely than chance".
→ [derivation](algorithms/displacement-directions.md#step-6--the-histogram)

**Bond angles** — the angle at the central atom B of every A–B–C triplet whose two bonds fall
inside their windows, divided by the *exact* isotropic fraction of each bin:

$$\theta=\arccos\frac{\mathbf r_{BA}\cdot\mathbf r_{BC}}{\lVert\mathbf r_{BA}\rVert\lVert\mathbf r_{BC}\rVert},\qquad S_k=\frac{N_k/N}{\bigl(\cos\theta_k-\cos\theta_{k+1}\bigr)/2}$$

Because $(\cos\theta_k-\cos\theta_{k+1})/2=\sin\theta_c\,\sin(\Delta/2)$, this is the bin-centre
$1/\sin\theta_c$ correction scaled so that $S=1$ is randomly oriented bonds; a peak above 1 is real
structure. RMCProfile's `triplets` `norm/sin(theta)` column has the same shape on another scale
($=S\cdot\sin(\Delta/2)/\Delta_{\deg}\approx S\cdot\pi/360$). Neighbours are found by a linked-cell
search carrying explicit periodic-image shifts — exact for triclinic cells and for boxes smaller
than the cutoff.
→ [derivation](algorithms/bond-geometry.md#step-6--the-histogram-and-its-three-normalizations)

**Polyhedral distortion** (the AI Copilot's `polyhedral_distortion`; no page) — per coordination
polyhedron of $n$ centre–ligand bonds $l_i$ (the same neighbour search), Baur's bond-length
distortion index and, for octahedra and tetrahedra, Robinson's quadratic elongation and bond-angle
variance over the $m$ cis angles (12 or 6; $\theta_0$ = 90° or arccos(−1/3)):

$$\mathrm{DI}=\frac1n\sum_i\frac{\lvert l_i-\bar l\rvert}{\bar l},\qquad \langle\lambda\rangle=\frac1n\sum_i\left(\frac{l_i}{l_0}\right)^2,\qquad \sigma^2_\theta=\frac{1}{m-1}\sum_{i=1}^{m}(\theta_i-\theta_0)^2$$

with $l_0$ the centre-to-vertex distance of the regular polyhedron of the same volume (Baur 1974,
*Acta Cryst.* B30, 1195; Robinson, Gibbs & Ribbe 1971, *Science* 172, 567). 0, 1 and 0 for a regular
polyhedron; summarised over the configuration's polyhedra and over the average structure's, so a
static distortion separates from thermal spread.
→ [derivation](algorithms/ai-assistant.md#step-21--polyhedral-distortion-baurs-di-robinsons-quadratic-elongation-and-angle-variance-polyhedral_distortion)

## The pages

Ordered as the app's nav orders them (`web_app/frontend/src/App.jsx`). The **Auto StoG** tab is
gated behind `SHOW_AUTO_STOG = false` in the shipped build; the reference documents the code as
written.

| Page | What it computes | Reference |
|---|---|---|
| *(shared)* | Symbols, units, coordinate frames, symbol collisions, citation conventions, reference-grade vs visualization-grade | [Notation and conventions](algorithms/notation.md) |
| **Auto StoG** | Absolute-scale $(a,b)$ for a measured $S(Q)$: composition constants, sine-transform pair with Lorch/low-$Q$ correction/Fourier filter, level sweep + closed-form affine fit + self-consistent loop, $\rho_0$ estimate, and the written stog/RMCProfile file family | [Auto StoG](algorithms/auto-stog.md) |
| **Dashboard** | Run-folder detection and parsing, the "Rwp"/R-value metrics, the SVG plot renderer (ticks, zoom, hover, export), the G(r) error ribbon (RMCProfile's transform of F(Q) reproduced, F(Q)'s σ propagated with its full covariance), the termination ripples the Copilot's `check_ripples` reads (how RMCProfile truncates each model, the data's Q range and window, the r-resolution), the model summary and the client-side space-group finder | [Run Dashboard](algorithms/run-dashboard.md) |
| **Atomic Density** *(the nav label; this reference calls the page **Structure**, and the page heading itself reads "KDE And Folded Unit Cell")* | Supercell folded into one cell: the 2-D Gaussian KDE slice (CPU + WGSL), contours and colour mapping, the Slab In Cell projection, and the Three.js folded unit-cell view | [Structure](algorithms/structure.md) |
| **Bond Geometry** | Bond angles at a central atom over the periodic configuration: linked-cell neighbour search with explicit image shifts, the three angle curves (counts, per-degree density, exact sin-corrected), bond-length histograms, coordination statistics, and the page's partial-g(r) helper and folded-cell bond view | [Bond Geometry](algorithms/bond-geometry.md) |
| **PCA Ellipsoid** | Per-site displacement clouds: covariance, eigen-decomposition, ADP readouts, $\chi^2$ probability ellipsoid, separable 3-D Gaussian KDE + marching-cubes isosurface, wall projections, Mardia non-Gaussianity and per-axis kurtosis, and the PCA↔crystal frame algebra | [PCA Ellipsoid](algorithms/pca-ellipsoid.md) |
| **Displacement Directions** | Directions only, amplitude discarded: Goldberg (hex + 12 pentagon) sphere tiling, exact solid-angle histogram, enhancement, calibrated peak/map/asymmetry/anisotropy significance tests, antipodal asymmetry, orientation tensor, and the sphere/axis-view rendering | [Displacement Directions](algorithms/displacement-directions.md) |
| **Volume Fit** | The measured 3D scattering volume beside the fitted one: which files belong to the run, file layout and index order, scale and offset, $R_w$ recomputed against the run's own sums, logarithmic runs shown as intensity, the planes HK, HL and KL at true angles without interpolation | [volume-fit.md](algorithms/volume-fit.md) |
| **AI Copilot** | The run context built *before* any model call: cell/composition, symmetry orbits, per-site PCA summary, average-structure neighbour distances, $g(r)$ peak extraction, residuals, convergence heuristics, character budget. The tool loop: which analyses the Copilot may run, their summaries, deterministic checks and budgets, the Outcome verdict; the engines only the Copilot reads (cluster distortion, displacement modulations, polyhedral distortion). And exactly what leaves the device | [AI Copilot](algorithms/ai-assistant.md) |
| **Copilot validation** | Synthetic configurations with planted local structure (dev and held-out test), the arms with and without the Copilot, the fixed scoring and its tolerances, the default analyses' results; the tool and skill review | [Validation](algorithms/copilot-validation.md) · [Review](algorithms/copilot-review.md) |

---

## Pipeline at a glance

```mermaid
flowchart TD
  SQ["Measured S(Q) file, optional stog.inp"]
  RUN["RMCProfile run folder: .rmc6f, .csv, .log"]

  PSQ["Parse columns, KEY :: header, stog.inp"]
  FZ["Composition to Faber-Ziman coefficients"]
  ENG["Auto StoG engine: crop, level sweep, closed-form a and b, Huber IRLS, self-consistent filter loop"]
  EXP["Outputs: a, b, diagnostics, rho0 estimate, classic stog file family, provenance JSON"]

  PRUN["Detect plot kind, parse series, parse .rmc6f atoms and lattice"]

  DASH["Dashboard"]
  MET["Rwp per file, R-value series, interactive SVG plots, PNG SVG ZIP export"]
  SYM["Model summary and detected space group, tolerance ladder"]

  STR["Structure"]
  KDE["2D KDE density slice, contours, colour map"]
  SLAB["Slab In Cell projection and folded 3D unit cell"]

  PCA["PCA Ellipsoid"]
  ADP["Covariance, eigenframe, ADP tensor, probability ellipsoid, Mardia non-Gaussianity"]
  VOL["Separable 3D KDE, isosurface, wall projections"]

  DIR["Displacement Directions"]
  ORI["Goldberg tiling, solid-angle histogram, enhancement, calibrated significance tests, antipodal asymmetry, orientation tensor"]

  AI["AI Copilot"]
  CTX["Summary-statistics context JSON, tool loop with checked analyses, convergence heuristics, watchdog badge"]

  SQ --> PSQ
  PSQ --> FZ
  FZ --> ENG
  PSQ --> ENG
  ENG --> EXP
  EXP -.-> RUN

  RUN --> PRUN
  PRUN --> DASH
  PRUN --> STR
  PRUN --> PCA
  PRUN --> DIR
  PRUN --> AI

  DASH --> MET
  DASH --> SYM
  STR --> KDE
  STR --> SLAB
  PCA --> ADP
  PCA --> VOL
  DIR --> ORI
  AI --> CTX
```

The dotted edge is the workflow link, not a code path: Auto StoG writes the RMCProfile-ready
`.sq`/`.gr` family that an RMCProfile run later consumes. That family is **not** re-readable as a
chart on the Dashboard — `isDashboardPlotFile` in `Dashboard.jsx` drops every file with
`plotKind === 'stog'` on all three load paths, and Flask's file listing (`SUPPORTED_PATTERNS` in
`app.py`) does not even return `.gr`/`.fq` (only `*.sq` and literal `scale_ft.*`) —
[run-dashboard.md](algorithms/run-dashboard.md#caveats--what-this-is-not).

---

## Where each computation runs

| Computation | Python package (`rmc_toolkits/`) | Flask backend (`web_app/backend/app.py`) | Browser worker / module |
|---|---|---|---|
| S(Q) + `stog.inp` + `KEY :: ` parsing | `parsers.py` (`read_stog_inp`, `read_dat_header`) | `parsers.py` via `_resolve_scaling_source()` | `workers/autoScale.js` |
| Faber-Ziman coefficients (Sears table, 89 elements) | `scattering.py` | via engine call | `workers/autoScale.js` → `faberZiman()` |
| Keen conversions, sine-transform pair, Lorch, low-$Q$ correction, Fourier filter, low-$r$ enforcement | `transforms.py` | via engine call | `workers/autoScale.js` |
| Auto StoG fit: level sweep, closed-form $(a,b)$, Huber IRLS, self-consistent loop, first-shell detection + data-located low-$r$ window, automatic enforcement cutoff, `estimate_rho0` | `scaling.py` | `/api/scaling/preview`, `/api/scaling/run` (**no** $\rho_0$ self-consistency) | `workers/autoScale.js` + `autoScaleWorker.js` — **always**, in both runtimes |
| stog output family + provenance JSON | `scaling_cli.py` (`rmc-autoscale`) | shares the CLI writer (8 data files byte-identical; provenance differs) | `AutoStogPage.jsx` → `writeStogXy` / `buildZip` |
| Run-file detection, series parsing, `fit_rwp` (normalized by the experimental column) | `plots.py`, `parsers.py` | `/api/plot`, `/api/plot/data`, `/api/plot/metadata` | `browserData.js` (parity golden `plot_parity_fixture.json`) |
| Plot rendering | `plots.py` (matplotlib — not used by the SPA) | PNG endpoint | `InteractivePlot.jsx` (SVG), `figureExport.js`, `zipArchive.js` |
| Space-group detection + tolerance ladder | — | — | `symmetry.js`, `symmetryModel.js`, `spaceGroupSymbol.js`, `spaceGroupTable.js`, `wyckoff.js` (**browser only**, main thread; no Python source of truth). Its input, the average-structure basis, comes from either runtime (the *Average-structure basis* row below), so the card exists for a server folder too |
| 2-D KDE density slice + contours | `kde.py` (`_FixedCovarianceKDE`, a `scipy.stats.gaussian_kde` subclass with the slab-atom kernel; contourpy) | `/api/kde/slice` | `workers/localKdeWorker.js`, `workers/gpuKde.js` (WGSL), `workers/slabSelection.js` (shared slab test, labels, σ and thickness in Å) |
| Per-site clouds, ADP, separable 3-D KDE | `pca_kde.py` | `/api/pca/sites`, `/api/pca/kde` | `workers/pcaKde.js`, `workers/pcaKdeWorker.js` |
| Isosurface extraction | — | — | `workers/marchingCubes.js` (**browser only**) |
| Orientation histogram on the Goldberg sphere | `orientation.py` | `/api/pca/orientation` | `workers/orientation.js` |
| Cluster distortion against a shuffle null. When the element shares a site, testing a kind requires 20 clusters with a matching shuffle partner and at least 8 joint cells per bond. Each matching group of at least 8 clusters has its own average-shape test. The bar for g tested groups is √(25 + 4 ln g) sampling errors. The summary identifies the size of the group supplying the reported edges if it covers only part of the analysed kind. A regular average requires complete coverage and the sentence spans all groups’ average edges ([Step 18](algorithms/ai-assistant.md#step-18--cluster-distortion-against-a-shuffle-null-analyze_clusters), the AI Copilot's `analyze_clusters`; no page) | `clusters.py` | `/api/clusters` | `workers/clusters.js` (parity-tested vs Python goldens, `clusters_fixture.json`) |
| Displacement waves and cell enlargement ([Step 19](algorithms/ai-assistant.md#step-19--displacement-modulations-order-that-enlarges-the-cell-analyze_modulations), `analyze_modulations`). Each element on a shared site has its own permutation test on occupied cells. Sites with one species enter the Fourier and neighbour tests separately. | `modulations.py`, `site_waves.py` | `/api/modulations` | `workers/modulations.js` (parity-tested vs Python goldens, `modulations_fixture.json`) |
| Bond-angle (triplet) distribution | `triplets.py` (`rmc-triplets` CLI; `bond_angle_summary` is the payload contract, `bond_angle_summary_from_file` the file entry point) | `/api/triplets` | `workers/triplets.js` (parity-tested vs Python goldens), UI in `BondGeometryPage.jsx` |
| `.rmc6f` atoms + lattice → folded unit cell | `parsers.py` (`read_cell_vectors`, `read_atom_indices`, the shared atom-line grammar `classify_rmc6f_atom_line` → `iter_rmc6f_atoms` / `parse_rmc6f_atoms` with `Rmc6fParseReport`, and `find_run_configuration` for which `.rmc6f` a run folder means) | `/api/structure` (samples by site above `MAX_STRUCTURE_POINTS`) | `browserData.js` → `structureFromRmc6f()` (atom lines via `parseRmc6fAtoms()` / `classifyAtomLine()` in `rmc6f.js`, the same grammar), run off the main thread by `workers/localStructureWorker.js` (instantiated in `Dashboard.jsx`, `StructurePage.jsx` and `BondGeometryPage.jsx`) |
| Average-structure basis (one site per reference number: circular-mean `frac`, `mean`, `covFrac`, `dispA`, counts) — the symmetry finder's, the CIF export's and the Copilot's symmetry tools' input | `structure_basis.py` (`structure_basis`, `read_structure_basis`; `MAX_BASIS_SITES` = the finder's 2000-site cap) | `/api/structure` → `basis` (above the cap `null`, with `basisOmitted: {sites, cap}`) | `browserData.js` → `structureFromRmc6f()`'s `basis` (parity-tested vs Python goldens, `structure_basis_fixture.json`) |
| PCA↔crystal frame algebra | — | — | `pcaCrystalFrame.js` — `unitCellVectors()` is on the **production UI path** (imported by `useSiteCloud.js`; drives the crystal-frame axis rods, the shadow box and the axis-framing cameras in `PcaKdePage.jsx`); `crystalOrientationRows` → `principalAxisOrientation` → `crystalPcaTransforms` render the *Crystal orientation* table, and `projectVolumeOntoFrame` computes the crystal-frame walls |
| AI Copilot context, pair correlations, convergence heuristics, the agent loop | — | — | `src/llm/` (**browser only** for the model requests; the analyses the Copilot runs on a server folder go through the Flask routes above, on a browser-loaded run through the workers) |

**For the Structure and PCA pages the engine is chosen by the run *source*, not by the build mode.**
`StructurePage.jsx` branches on `Boolean(localRun)` alone, and `requestPca()` in `useSiteCloud.js`
routes to the shared worker whenever a local `.rmc6f` *text* is loaded. So a full Flask session that
opens the bundled **Demo** run — or any folder picked through the browser file picker — reads
**JavaScript** numbers; only a typed backend **directory** goes through the HTTP routes. Proof from
the code in [structure.md](algorithms/structure.md#structure-page--kde-density-slices) and
[pca-ellipsoid.md](algorithms/pca-ellipsoid.md#pca-ellipsoid-page--displacement-clouds-adp-tensors-and-the-separable-3d-kde);
summarised in [notation.md §3c](algorithms/notation.md#3c-the-two-runtime-modes). The KDE **volume
line** on the PCA page prints `· browser` or `· server` (from `kde.browserPcaKde`,
`PcaKdePage.jsx`), so the provenance is on screen once a volume has been computed — the ADP and
eigenvalue statistics on their own carry no provenance marker.

---

## Limitations and approximations at a glance

Consolidated from every page's *Caveats* section. Each line links to the section that explains it.

**Sampling and subsampling**

- Structure KDE fits **at most 6000** slab points (deterministic pseudo-random), so its pointwise noise grows as $\sqrt{N/6000}$; the kernel itself is fitted to all the slab's source atoms and does not depend on the subsample — [structure.md](algorithms/structure.md#step-5--deterministic-pseudo-random-subsampling-to-6000-fit-points).
- PCA clouds are subsampled above 20 000 points — for pooled clouds and for a single site in a box of ≥ 28 cells per edge — and the two engines draw **different** subsamples — [pca-ellipsoid.md](algorithms/pca-ellipsoid.md#caveats--what-this-is-not).
- The Displacement Directions engine subsamples **nothing** and has no RNG. The page opens at $\nu=10$ (~1 count/cell; the user's choice, 2026-10-24; from plan item 2.5 until then at Auto, its own `recommendedFrequency`); a finer manual $\nu$ over-bins, where the calibrated readouts keep their false-alarm rates but real lobes are much harder to detect, and a coarse one names a direction only to within its cell — [displacement-directions.md](algorithms/displacement-directions.md#caveats-1).

**Visualization path vs reference path**

- The browser Structure KDE is a visualization path. Below the 6000-row fit cap (slab atoms plus their periodic images) its CPU branch reproduces the SciPy reference to $10^{-6}$ of the peak (golden-tested); above it the runtimes sum different subsamples, and maps differ by several percent of the peak (5.6–8.5 % measured on the demo run). The GPU branch is float32 (emulated: ~$3\times10^{-6}$, and $2\times10^{-4}$ for needle kernels; no test runs a real GPU) — [structure.md](algorithms/structure.md#caveats--what-this-is-not).
- KDE density units are fractional (not Å⁻²; the cell carries unit mass for the a/b/c presets only, and for oblique normals the section integral varies with the slice, 0.24–1.18 measured), the colour scale is per-slice (the scale beside the map gives its range), and the colormaps are 5-anchor approximations of the matplotlib maps — [structure.md](algorithms/structure.md#caveats--what-this-is-not).
- Contours are drawn only when the grid resolves the atoms (grid-summed linear density ≥ $10^{-6}$), in both runtimes and both scales. A map whose kernel falls between all grid nodes is flagged `unresolved` and is neither contoured nor painted; a kernel narrower than $10^{-10}$ (fractional units, e.g. `bw=1e-200`) is not evaluated and gives the flagged finite zero map. Before 0.6.0 the Flask path dropped every contour in log mode when the peak density was below 1, and both paths contoured such round-off — [structure.md](algorithms/structure.md#step-9--contour-extraction).
- The PCA engines are each pinned to their own reference, **not to each other**: no golden-file parity test between `pca_kde.py` and `pcaKde.js`; the known difference is the subsample draw above 20 000 points (the browser $\chi^2_3$ quantile is exact since 0.6.0) — [pca-ellipsoid.md](algorithms/pca-ellipsoid.md#caveats--what-this-is-not).
- Coordinates-only `.rmc6f` files are read by both runtimes' structure parsers, but server-mode PCA cannot reconstruct their sites; the fold-and-cluster site reconstruction is a browser-only **heuristic** governed by a distance knob — [pca-ellipsoid.md](algorithms/pca-ellipsoid.md#step-1--parse-rmc6f-into-per-site-displacement-clouds).

**Port-parity tolerances (measured, not assumed)**

- Auto StoG: level rel. err. $<10^{-9}$; $(a,b)$, the $\rho_0$ self-consistency estimate and its concordance rel. err. $<10^{-10}$; `converged`/`iterations` exactly equal — the engines agree to round-off (≤ $10^{-13}$ on the fixture, ≤ $5\times10^{-13}$ on every real run in `data/stog_tests`, refusals included). The pre-0.6.0 ~$10^{-4}$ $\rho_0$ gap was the JS filter omitting `s0Target` inside the loop, now fixed — [auto-stog.md](algorithms/auto-stog.md#cross-engine-agreement-browser-vs-python).
- PCA site table (`site_ellipsoids` ↔ `siteEllipsoids`): held to one golden, `pca_sites_fixture.json` (all 52 demo-run sites, and synthetic isotropic, split, zero-spread and mixed-occupancy sites at two probabilities): integers, booleans and nulls exactly, floats to $10^{-9}$ relative + $10^{-12}$, each site's axes eigenspace by eigenspace to $10^{-9}$. Measured: floats ≤ $3.4\times10^{-11}$ relative (a near-zero kurtosis), axes ≤ $5\times10^{-14}$.
- PCA ellipsoid KDE volumes have **no measured, enforced port-parity bound**. Python is pinned to SciPy (`tests/test_pca_kde.py::test_volume_matches_scipy_gaussian_kde`, `rtol=1e-9, atol=1e-12`) and the JS engine to the test's own brute force ($<10^{-9}$): two *parallel* suites, no shared golden — [pca-ellipsoid.md](algorithms/pca-ellipsoid.md#caveats--what-this-is-not). (The $5\times10^{-16}$ figure quoted for the orientation frame is a **Python-vs-Python** check — `site_orientation_histogram`'s covariance against `site_ellipsoids`' on a synthetic $8^3$ site — not a cross-engine number.)
- Cross-engine orientation parity is guarded in CI by one generated golden, `orientation_fixture.json` (`tests/generate_orientation_fixture.py`; checked by `orientationParity.test.js`, and by `tests/test_orientation_fixture.py` so it cannot go stale): 21 full payloads (the RNG-free golden cloud at the settings the suites used to pin by hand, the 8-well ⟨111⟩ model, isotropic, one-sided, prolate in the PCA frame, a map too sparse for its test, singly occupied pairs, three demo-run sites and the pooled Ga cloud; $\nu$ = 2–10), the `recommendedFrequency` table, the tie-resolved cells of the axes and the 26 ⟨100⟩/⟨110⟩/⟨111⟩ directions, `neighbors` checksums and the $\nu=38$ polygon starts, and Pearson's exact null moments. Integers, booleans and nulls compare exactly, floats to $10^{-9}$ relative + $10^{-12}$, p-values to $10^{-9}$ relative, the axis sets eigenspace by eigenspace to $10^{-9}$ (a degenerate pair, the 8-well model's, by its projector; JS `regularizedGamma`/`normalQuantile` are pinned to SciPy separately). Measured on the fixture: floats ≤ $6\times10^{-13}$ relative, p-values ≤ $3\times10^{-12}$. Measured on both GaNb₄Se₈ runs (104 sites × 7 settings): all integer and boolean fields identical, all floats ≤ $3\times10^{-13}$ relative. The full-array comparison ($\le 9\times10^{-16}$ on the tiling at $\nu=4$) was a one-off dev-machine verification — [displacement-directions.md](algorithms/displacement-directions.md#parity-python-engine-vs-javascript-port).
- Structure KDE and bond angles: see the golden fixtures above (KDE $10^{-6}$ of the peak below the fit cap; bond angles exact integer histograms and $10^{-9}$ floats).
- G(r) error ribbon (`ft_uncertainty.py` ↔ `ftUncertainty.js`/`ftUncertaintyRun.js`): one golden, `ft_uncertainty_fixture.json` (the demo run and twelve synthetic run folders, every outcome), compared by the rule above in the browser and against Flask's `/api/plot/data`; its propagation leaves RMCProfile's box convolution out, checked exactly to change σ(r) by under 1 % (0.19 % at r ≤ 20 Å on the demo grids) — [run-dashboard.md](algorithms/run-dashboard.md#the-gr-error-ribbon-fourier-transform-error-propagation).
- Termination ripples (`ripples.py` ↔ `ripples.js`/`ripplesRun.js`): one golden, `ripples_fixture.json` (the Demo and seven synthetic run folders, every risk, status and transform source), compared by the rule above in the browser and against Flask's `/api/ripples` — [run-dashboard.md](algorithms/run-dashboard.md#termination-ripples-the-copilots-check_ripples).
- Anything not in a parity table has not been checked — [notation.md §3d](algorithms/notation.md#3d-reference-grade-vs-visualization-grade).

**Termination ripples**

- `check_ripples` does not say whether a given peak or shoulder is a ripple: a ripple moves with Q_max and a real feature stays, so a second Q_max decides. The position rule is the rectangle kernel's: a sharp peak has its extrema at about $r_0 \pm (n+\tfrac12)\pi/Q_\mathrm{max}$, a broad one moves them outward toward $r_0 \pm (n+1)\pi/Q_\mathrm{max}$ (up to 0.04 Å in the tests), as $\tan(x - \varphi) = x$ gives. A neutron G(r)'s window is the stog / Auto StoG files' word, else assumed none and marked so. RMCProfile's model functions were established on 6.7.9.1 (the histogram) and 6.9.0-rc.0 (the histogram, `CONVOLVE`'s sinc, `R_CUTOFF`, the X-ray real-space transform; with QMIN > 0 a smooth term remains unidentified) — [run-dashboard.md](algorithms/run-dashboard.md#caveats--what-this-is-not-3).

**Tolerance dependence in the symmetry finder**

- Trigonal and hexagonal settings require a threefold rotation taking a to b, so the standard cell has equal basal edges and γ = 120°. If a step of the bar is narrower than the rounding of the CIF, the file can contain the next group's structure under the selected group's name.
- It is **not spglib and not FINDSYM**: there is no external space-group database, and the finder runs only in JavaScript. Screw axes and glides are read from each operation's intrinsic translation, so non-symmorphic groups are named as themselves (`Fd-3m`, `Pnma`, `I4/mcm`, and R groups on obverse hexagonal axes). A reported operation set is **an exact group**: closed under composition within its operations' residuals and then put to the exact test of the CIF export, so the card names no group whose file is refused as not closed. It is found greedily (not by subgroup enumeration); at loose tolerances in a small cell the last exact group stays where a larger one may hold. The group is named in a standard setting that the finder searches for from its own symmetry elements: the given cell, its axis orders, or a conventional cell built on the elements (a centred or primitive cell, or the true cell of a supercell). A symbol is accepted only if it is tabulated, belongs to the detected class and centring, and sits in a conventional cell; otherwise the card shows the crystal class with no number. For a lower bound (`≥ P4/mmm`), the finder pools sites joined by verified translations and searches the primitive cell. It keeps the bound unless the new numbered group retains the old point group. A successful search counts operations in the standard cell and writes that cell to the CIF. Still missing: no origin shift (letters that need the table's coordinate form assume the structure's origin is the table's, so the same F-43m structure can read Ga 4c or 4d depending on the origin its `.rmc6f` uses; a tie that fits no form gets no letter, never a guessed one) and no idealized structure. The CIF button downloads the selected group's **symmetry-averaged CIF**: the per-site arithmetic means and covariances averaged over each orbit through the exactified operations (the 2-cocycle average), written in the naming cell with the point-group-averaged metric. Special positions and the site-symmetry form of U_ij are exact, while free coordinates keep their measured values. U_ij pools every atom of the orbit about its symmetrized position. For a named group the structure is moved onto International Tables' own origin, the equivalent one nearest the `.rmc6f` origin, solved exactly against a table of ITA operations that is pinned to spglib. The CIF then carries ITA's operations, `:2` for origin choice 2, and a Wyckoff letter for every site. No file is written when the operations are not a closed group, or when its atoms per cell would differ from the box's on any site or element (a split site merged onto one position, for example); equal counts do not prove the structure right — [run-dashboard.md](algorithms/run-dashboard.md#part-b--the-detected-sg-symmetry-finder), [Part C](algorithms/run-dashboard.md#part-c--the-symmetry-averaged-cif-of-a-ladder-brick).
- The lattice test is a **Cartesian strain on the τ scale** (`latticeStrain()`, the largest displacement of a cell edge, in Å), not a hard-wired metric tolerance, and that strain is a floor on each operation's residual. A pseudo-cubic cell therefore reaches its cubic rungs only at a τ comparable to its distortion: a perovskite with c/a = 1.004 reads `P4/mmm` below 0.016 Å and `Pm-3m` above it. The user sets τ by clicking a ladder brick, and the ladder's limit in *Max. tolerance* — [run-dashboard.md](algorithms/run-dashboard.md#part-b--the-detected-sg-symmetry-finder).
- The finder runs **synchronously on the main thread**. A basis of more than 2000 sites, or a structure whose lattice rotations × pure translations at the ladder's limit (1 Å unless set) exceed 384 (a crystalline box declared as a 1×1×1 supercell), is reported `not analysed`, with no ladder — [run-dashboard.md](algorithms/run-dashboard.md#where-and-how-often-this-runs).
- The answer is tolerance-dependent **by design** — an RMC configuration is disordered; read the ladder, not a single symbol — [run-dashboard.md](algorithms/run-dashboard.md#caveats--what-this-is-not-2).
- The card's **Cell repeats** fold a box that was set up with a supercell as its unit cell into the true cell, atom by atom: each atom goes to the nearest place of its element, however far. A real pattern between the parts of the set-up cell is averaged away, into thermal motion or a mixed or partly empty site, and with very broad motion (0.5 Å in each direction) neighbouring places take a few per cent of each other's atoms, which the card then says. A site that sits off in fewer than half the parts is laid on its place in the others, however far (the card names the distance from 1 Å on), except beyond about half the small cell next to a part that has the place, where it stays a place of its own; a split site with one sparse position is therefore one place with a large U. Site numbers exchanged between two sites are not repaired. Only the card, its CIF and the Copilot's symmetry block read the folded cell — [run-dashboard.md](algorithms/run-dashboard.md#step-6b-cell-repeats-a-set-up-supercell-folded-into-the-true-cell-cellfoldjs).

**Estimators, heuristics and models presented as numbers**

- "Rwp" is **unweighted** and normalized by the *experimental* column (RMCProfile's (x, calculated, experimental) order, or the roles the header names), and is per-file. A degenerate residual — no point finite in both columns, or a zero denominator — reports as the chip **"Rwp —"** rather than a number; a *partly* NaN column still yields a value, computed over silently fewer rows than the file has — [run-dashboard.md](algorithms/run-dashboard.md#caveats--what-this-is-not).
- The R-value curve is the χ² of the last `.log` column, one fit term named by its header (`X_ray_(R)1`, the X-ray real-space term in the demo), not the total; rows must match the header's column count, a half-written last line is dropped and non-finite rows stay as gaps — [run-dashboard.md](algorithms/run-dashboard.md#step-5--compute-the-numbers).
- Plot classification is **by filename only** — no file's content is inspected, so a renamed file plots as something else and an unrecognized name is silently ignored (the "Loaded N plot files" panel counts only *chartable* files) — [run-dashboard.md](algorithms/run-dashboard.md#caveats--what-this-is-not).
- There is **no decimation** in the plot renderer: every point is drawn, so a very long series costs rendering time (the axis domain is a one-pass scan, no longer an argument spread that threw `RangeError`) — [run-dashboard.md](algorithms/run-dashboard.md#caveats--what-this-is-not-1).
- Auto StoG's absolute scale is **not certifiable from inside the data**: a smooth low-$Q$ deficiency is absorbed into a biased $a$ with all residual diagnostics clean, and `density_limit_satisfied` is one-sided — [auto-stog.md](algorithms/auto-stog.md#caveats--what-this-is-not-2).
- The low-$Q$ correction is a **model** (linear $S(Q)$ on $[0,Q_\mathrm{min}]$ with a supplied $S(0)$), the transform is trapezoid quadrature with hard truncation at $Q_\mathrm{max}$, and the $r$ grid is ~11× oversampled relative to $\pi/Q_\mathrm{max}$ — [auto-stog.md](algorithms/auto-stog.md#caveats--what-this-is-not-1).
- Several physics parameters can be filled in silently ($\rho_0$, $r_0$, the $Q$ window, a 0.05 Å⁻³ seed); a wrong $\rho_0$ tracks $a$ roughly 1:1 — read the provenance JSON — [auto-stog.md](algorithms/auto-stog.md#caveats--what-this-is-not-2).
- Auto StoG fits the density limit only below the first coordination shell, which it locates from the data (the smallest-$r$ shell of either sign, confirmed on its own refit). When that shell starts within ~0.55 Å of $r_\mathrm{cut}$ (bonds shorter than ~1.75 Å at the default $r_\mathrm{cut}=1.0$ Å: Si–O, P–O, B–O, C–O), or when no shell can be confirmed (degenerate density limits such as some Mn₃Sn configurations), the run **stops with an error** naming the $r_\mathrm{cut}$ or $r_0$ to set, instead of fitting across the shell; a fit with $a \le 0$ is never returned or written — [auto-stog.md](algorithms/auto-stog.md#step-8--r_0-detection-the-first-shells-g-flank-and-the-refinement-pass).
- The Sears table is **neutron, natural-abundance, real-part-only**; x-ray use requires setting $\langle b\rangle^2$ and $\langle b^2\rangle$ by hand, and isotopic $b$ overrides are a library-only knob — [auto-stog.md](algorithms/auto-stog.md#caveats--what-this-is-not).
- A KDE is a smoother, not a model: the isosurface is kernel-broadened by $\sqrt{1+f^2}$ (+10.2 % at $n=216$) while the drawn ellipsoid is not; neither engine corrects for it, and the isosurface tooltip states the factor; the isosurface and ellipsoid levels default to the same 50 % — [pca-ellipsoid.md](algorithms/pca-ellipsoid.md#caveats--what-this-is-not).
- `U` is **Cartesian** — no $U_\mathrm{cif}$/$\beta_{ij}$ conversion anywhere (convert with $\mathbf U_\mathrm{cif}=\mathsf D^{-1}\mathsf A^{-\top}\mathbf U_\mathrm{cart}\mathsf A^{-1}\mathsf D^{-1}$); non-Gaussianity is Mardia's multivariate kurtosis, normalised to the marginal κ of an elliptical distribution (a symmetric split site reads negative; per-axis κ is shown only for resolved axes); wall projections are per-plane normalised and not comparable between walls — [pca-ellipsoid.md](algorithms/pca-ellipsoid.md#caveats--what-this-is-not).
- A principal axis is a **line, not an arrow**, and near-degenerate eigenvalues make individual axes meaningless (the `degenerate` flag catches only the extreme case; `axisResolved` flags axes inside a near-degenerate pair) — [pca-ellipsoid.md](algorithms/pca-ellipsoid.md#caveats--what-this-is-not-1).
- Goldberg cells are **not equal-area** ($-36\%$ to $+18\%$ at $\nu=10$); this is compensated in `density`/`enhancement` but raw `counts` print the icosahedron onto the map, and smoothing adds a small icosahedral artefact — [displacement-directions.md](algorithms/displacement-directions.md#caveats).
- `zScore` ignores the amplitude weight, mixes smoothed with raw quantities and is a local, uncorrected value (read `peakSignificance`). The red ± asymmetry flag is $z > 3$ SD of the exact inversion-symmetric (conditional-binomial) null and does fire at the default resolution. It sees only skewness about each site's own mean, so a coherent off-centring shared by every copy is invisible. On sparse maps the map test mostly counts atoms sharing a cell, and it is withheld below 0.1 expected coincident pairs — [displacement-directions.md](algorithms/displacement-directions.md#caveats-1).
- The Copilot's $g(r)$ peak finder is a **cue extractor**, not a refinement (grid-snapped, zero-baseline FWHM, first two peaks below 6 Å), and its neighbour distances are average-structure distances that degenerate to a lattice repeat for a single-site element — [ai-assistant.md](algorithms/ai-assistant.md#caveats--what-this-is-not).
- Selecting a cloud provider discloses, under the user's own API key, the summarized context (including up to 12 Wyckoff-orbit `frac` triples) and, with analyses on, the summary of every analysis the Copilot runs, including all orbits' coordinates from `detect_symmetry`. Local providers keep everything on the machine — [ai-assistant.md](algorithms/ai-assistant.md#data-flow--precisely-what-leaves-the-device).
- The Copilot's **Outcome** chip is the model's self-assessment. The step cards' checks are the computed verdicts — [ai-assistant.md](algorithms/ai-assistant.md#step-17--the-copilot-tool-loop-analyses-checks-budgets-verdict).

**Bond Geometry**

- App requests are refused above $5\times10^7$ angles (`APP_MAX_ANGLES`, exact count before any angle is formed); the 15 Å rmax cap bounds only the neighbour search, and for A = C with distinct windows the budget bounds the angles, not the candidate pairs — [bond-geometry.md](algorithms/bond-geometry.md#step-8--the-two-app-boundaries-and-their-caps).
- `sin_corrected` has the shape of RMCProfile's `norm/sin(theta)` on another scale (× sin(Δ/2)/Δ ≈ π/360 to convert) — [bond-geometry.md](algorithms/bond-geometry.md#step-6--the-histogram-and-its-three-normalizations).
- Two $10^{-9}$ tolerances (bin edges in degrees, window bounds in Å) make ideal configurations deterministic; they never move a displaced configuration's numbers — [bond-geometry.md](algorithms/bond-geometry.md#caveats).
- `lengths.count` counts B-centred bond vectors (twice the bonds when the end element is the central one); `uniqueBonds` counts each bond once — [bond-geometry.md](algorithms/bond-geometry.md#step-7--the-summary-payload).
- The angle histogram is unweighted, and the folded-cell sticks are average-structure bonds — [bond-geometry.md](algorithms/bond-geometry.md#caveats-1).

**Geometry and display conventions that are not what they look like**

- Everything geometric on the Structure page happens in **fractional space**: the kernel is bw² × the covariance of the slab's atoms, so its shape follows how the slab's sites are laid out, cubic cells included (an isotropic Ga site in GaNb₄Se₈'s element-filtered layer is drawn 2 : 1; the page prints the kernel's σ in Å and flags sub-grid, unresolved and > 3 : 1 kernels); the custom plane is a Miller triple $(hkl)$ and is labelled as one; and the periodic wrap is exact only out to the margin $m$ — [structure.md](algorithms/structure.md#caveats--what-this-is-not).
- Every Structure panel superimposes all $N_1N_2N_3$ supercell copies; the 3-D view has no bonds, no chemical radii and no lighting; the "slab" is two lids, not a solid — [structure.md](algorithms/structure.md#caveats--what-this-is-not-1).
- Both 2-D projections are oblique for a general cell, the Python library's default in-plane axes for a custom normal differ from the page's (the app sends its frame, so both runtimes draw in it), and the `b` preset triad is left-handed — [structure.md](algorithms/structure.md#caveats--what-this-is-not-1).
- The crystal-mode shadow box is **not a unit cell** (Gram–Schmidt on $\mathbf a,\mathbf b$; $\mathbf c$ is never read), and $[u\,v\,w]\neq(hkl)$ for a non-isotropic metric — [pca-ellipsoid.md](algorithms/pca-ellipsoid.md#caveats--what-this-is-not-1).
- Hover readouts are rounded to 4 significant digits, the hover search is x-only and unbounded, NaN gaps are bridged silently, and series identity is the label string — [run-dashboard.md](algorithms/run-dashboard.md#caveats--what-this-is-not-1).

**Computed but not displayed (or displayed but not reachable)**

- The fractional↔PCA matrices (`fracToPca`/`pcaToFrac`) and the direction cosines are computed on the Crystal-orientation path but not printed; the table shows the angles and [u v w] of the acute-sense representative — [pca-ellipsoid.md](algorithms/pca-ellipsoid.md#step-10--what-is-displayed-and-what-is-computed-but-not).
- `dispA` (the Cartesian rms displacement of a reference site through the full cell metric) exists only in the browser structure parser and never appears in a panel — [pca-ellipsoid.md](algorithms/pca-ellipsoid.md#step-11--a-different-displacement-measure-dispa).
- Several orientation quantities are computed and returned but never rendered — [displacement-directions.md](algorithms/displacement-directions.md#step-14--computed-but-not-displayed).
- `chi_q` (the second-to-last log column) is parsed in Python and never displayed; the convergence badge is off by default — [run-dashboard.md](algorithms/run-dashboard.md#caveats--what-this-is-not).
- The **Auto StoG tab is not in the shipped build** (`SHOW_AUTO_STOG = false` in `App.jsx`), and a ticked "Enforce low-r" is skipped (with a note) only when no first shell is detected *and* no r₀ is given — a given r₀ anchors the cutoff otherwise (manual, pinned-window or FZ runs; an unpinned density-mode auto-fit stops with an error instead) — [auto-stog.md](algorithms/auto-stog.md#caveats--what-this-is-not-3).

---

## Reproducing these numbers yourself

### Python package (the reference implementation)

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r web_app/backend/requirements.txt   # web app
pip install -e .                                   # rmc_toolkits package (editable)
```

```python
from rmc_toolkits import (
    load_unit_cell_positions, make_plot, oriented_kde_slice, plot_to_png,
    read_structure, write_frac_from_rmc6f,
)

demo = "web_app/frontend/public/demo"  # bundled GaTa4Se8 250 K example run

# Note: with no explicit destination this writes `Frac_coord_GTS_250K.txt` *beside the input*,
# i.e. into the tracked demo folder. Point it at scratch space to keep the tree clean.
frac_path = write_frac_from_rmc6f(
    f"{demo}/GTS_250K.rmc6f", "/tmp/Frac_coord_GTS_250K.txt", overwrite=True
)
structure = read_structure(demo, frac_path=frac_path)  # pairs it with GTS_250K.rmc6f by stem

# The reference-grade Atomic Density map: the call /api/kde/slice makes (fractional positions,
# periodic images, slab and bandwidth as the page's sliders). This equals
# GET /api/kde/slice?dir=demo&element=Se&z=0.12&dz=0.08&bw=0.03 exactly. (kde_slice, on
# Cartesian positions without periodic images, is a lower-level variant, not the app's map.)
positions = load_unit_cell_positions(f"{demo}/GTS_250K.rmc6f", element="Se")
payload = oriented_kde_slice(
    positions.fractional_positions, center=0.12, thickness=0.08, normal=(0, 0, 1), bw=0.03
)

png_bytes = plot_to_png(make_plot(f"{demo}/GTS_250K_FQ1.csv"))
```

Lower-level helpers are exported too (`read_rmc_csv`, `read_chi_log`, `read_cell_vectors`,
`iter_rmc6f_atoms` / `parse_rmc6f_atoms`, `find_run_configuration`, `fit_rwp`, …); the PCA,
orientation, bond-angle and scaling engines are `rmc_toolkits.pca_kde`, `rmc_toolkits.orientation`,
`rmc_toolkits.triplets`, `rmc_toolkits.scaling` + `rmc_toolkits.transforms`. Their main entry
points are re-exported from the package root (`rmc_toolkits.__all__` is the list); the other
public helpers, such as `sine_transform()`, import from their module. Full list in
[REFERENCE.md](REFERENCE.md#python-package-usage).

### `rmc-autoscale` CLI (Auto StoG, reference-grade)

Console entry point installed by `pip install -e .`
([`rmc_toolkits/scaling_cli.py`](../rmc_toolkits/scaling_cli.py); module form
`python -m rmc_toolkits.scaling_cli`). Outputs default into `autoscale/` beside the input and
nothing is overwritten without `--force`; an output that would land on the input data file or the
stog.inp is refused even with `--force` (in `--data` mode, `--out-dir` = the data folder needs an
`--out-stem`). So are two outputs naming one file, an output path that is a directory and an
output folder that cannot be created; all of these are checked before any computation, and the
family is written through temporary files renamed into place only after every write succeeded.

```bash
rmc-autoscale --help                      # every flag, grouped as in the reference
rmc-autoscale stog.inp                    # classic stog.inp mode; auto-fit is the default
rmc-autoscale stog.inp --manual           # classic-stog parity run (uses the inp's yscale/yoffset)
rmc-autoscale --data sofq.dat --qmin 0.5 --qmax 28 --formula SrTiO3 --rho0 0.0853
rmc-autoscale --data sofq.dat --qmin 0.5 --qmax 28 --formula SrTiO3 --estimate-rho0
```

`--amplitude density|fz` selects the amplitude criterion, `--c1-mode sweep|joint` the high-$Q$
architecture, `--lorch/--no-lorch`, `--robust/--no-robust`, `--despike`,
`--low-q-correction/--no-low-q-correction` and `--sigma/--no-sigma` control the conditioning, and
`--out-dir`/`--out-stem`/`--force` control the written family. `--estimate-rho0` requires
$\langle b^2\rangle$ (via `--b-sq-avg`, or `--formula` when $\langle b\rangle^2$ also comes from it).
It seeds $\rho_0 = 0.05$ Å⁻³ when no density source exists, so the example above runs on a
headerless file. It confines the estimate to 0.005–0.25 Å⁻³, refuses a root where the density
limit fails, and has **no** HTTP counterpart.

The classic-named outputs follow the Fortran stog conventions since 0.6.0: `scale.gr` / `<stem>.gr`
hold the unfiltered $g(r)$ and `scale_ft.gr` / `<stem>_ft.gr` hold $g_\mathrm{filtered}(r)$ plus a
third column $r\,[g(r)-1]$; only the `_rmc` files are Keen $G_K$ / $D$ / $F_K$. Without a
`stog.inp` or `--enforce-cutoff`, the RMCProfile files are enforced automatically at the foot of the
first shell (`auto_enforcement_cutoff`), and an auto fit with $a \le 0$ is never written.

### Bond-angle (triplet) distribution — the Bond Geometry page and the `rmc-triplets` CLI

> Full derivation, parity data and page reference:
> [algorithms/bond-geometry.md](algorithms/bond-geometry.md). This section keeps the CLI
> summary.

Console entry point installed by `pip install -e .`
([`rmc_toolkits/triplets_cli.py`](../rmc_toolkits/triplets_cli.py); module form
`python -m rmc_toolkits.triplets_cli`). Nothing is overwritten without `--force`. The RMCProfile
`triplets`-style workflow: name an A–B–C
triplet with **B the central atom**, bound the two bond lengths (inclusive windows, Å), and
histogram the angle at B over $[0°, 180°]$.

```bash
rmc-triplets --help
rmc-triplets data/5K_try1 --triplet Se Nb Se --bond12 2.2 2.9 --plot se_nb_se.png
rmc-triplets config.rmc6f --triplet O Ti O --bond12 1.7 2.3 --bond23 1.7 2.3 --bin-width 0.5
```

The engine (`rmc_toolkits/triplets.py`, module docstring is the math reference) finds neighbours
with a linked-cell search carrying **explicit periodic-image shifts** — exact for any cell shape,
triclinic included, and for boxes smaller than the cutoff, where multiple images of one atom are
genuine distinct neighbours (`tests/test_triplets.py` pins exact agreement with a brute-force
all-images reference). The CSV carries three curves: raw `counts`; `density`, a per-degree
probability density with unit integral; and `sin_corrected`, the count fraction divided by the
*exact* isotropic bin fraction $(\cos\theta_1-\cos\theta_2)/2$ — equal to
$\sin\theta_c\sin(\Delta/2)$, i.e. the bin-centre $1/\sin\theta_c$ correction scaled so random bonds
read exactly 1 (RMCProfile's TRIPLETS `norm/sin(theta)` is the same curve
$\times\sin(\Delta/2)/\Delta_\text{deg}\approx\pi/360$; the CSV header prints the exact factor). When A
and C are the same element each physical triplet counts once — every unordered pair of distinct
bond images with one bond in each window, either assignment (with equal windows: every unordered
pair); different end elements count every (A-bond, C-bond) pair. Angles within $10^{-9}$° of a bin
edge bin on the edge and bonds within $10^{-9}$ Å of a window bound are inside, so ideal
configurations bin deterministically and identically in both engines. Angles are streamed, never
all held (except for `--dump-angles`); the app boundaries refuse a request above `APP_MAX_ANGLES`
$=5\times10^7$ angles, counted exactly before any angle is formed. A run folder resolves to the
same `.rmc6f` the app analyses (`parsers.find_run_configuration`).

The same engine backs the **Bond Geometry** page, through the Flask `/api/triplets` route
(cached per file signature and parameters by `_FileCache` in `app.py`) and, in the browser, through `workers/triplets.js` — a
line-for-line port parity-tested against Python goldens (exact integer histograms, 1e-9 float
agreement). `bond_angle_summary` is the payload contract shared by all three. The page adds a
partial-$g(r)$ window helper and the folded-cell bond view on top of that payload; it computes no
geometry of its own. Its angle-range highlight (`angleHighlight.js`, browser runs only) walks the
engine's own triplet loop (`visitAngleTriplets`, the loop `bondAngleSummary` histograms) and folds
each triplet onto the average sites: apex site in the cell, each end at its site's image
$\mathbf m = \operatorname{round}(\Delta\mathbf u - (\mathbf f_e - \mathbf f_a))$, with
$\Delta\mathbf u$ the bond in unit-cell fractions. A range covers whole bins, so its count is the
histogram's; the page drops an answer whose per-bin counts differ from the payload's. Each site triplet $t$ keeps its count per bin
$n_t(b)$ and its total $N_t=\sum_b n_t(b)$; a range $R$ draws it with share
$s_t=\sum_{b\in R} n_t(b)/N_t$ (a hovered bin: $R$ one bin), at strength $\sqrt{s_t}$ (radius and
colour, opaque), not at all when $s_t<0.02$ (`MIN_HIGHLIGHT_SHARE`; still counted). A site bond takes the
largest $s_t$ of the drawn triplets using it; past 750 triplets the largest shares are kept (ties
nearest the cell centre). Each drawn triplet's angle is also a flat wedge at its apex, from one bond to
the other, of radius 0.35 × its shorter bond (`components/angleArcs.js`; the same triplets and $s_t$,
one wedge per angle, a light fill and a darker rim along the arc, both of opacity ∝ $\sqrt{s_t}$); a
straight angle, which has no plane, bends towards the cell axis least along its bonds. The bonds
outside the drawn triplets are thin and grey, paler with distance from the eye.

### Test suites

```bash
source .venv/bin/activate
MPLCONFIGDIR=/tmp/rmc_toolkits_matplotlib python -m unittest discover -s tests

# Frontend unit tests (vitest)
cd web_app/frontend && npm test

# Lint frontend
cd web_app/frontend && npx eslint src
```

| Suite | What it pins |
|---|---|
| `tests/test_transforms.py`, `tests/test_scaling.py`, `tests/test_scaling_cli.py`, `tests/test_scattering.py`, `tests/test_huber_irls.py`, `tests/test_stog_a_*.py` (first-shell detection, window placement, enforcement, `stog.inp` r0 rule, API), `tests/test_stog_b_*.py` (readers, Q order, coefficients, despike, σ, aliasing, FZ conditioning and its SE calibration, ρ₀ range, classic file conventions, r = 0 filter, low-Q basis) | The Auto StoG engine, its transforms, the Faber-Ziman table, and the written file family (incl. skip-if-absent Fortran-run parity) |
| `tests/test_kde.py`, `tests/test_kde_decline.py`, `test_kde_bandwidth_source.py`, `test_kde_slab_faces.py`, `test_kde_contours.py`, `test_kde_kernel_diagnostics.py`, `test_kde_parity_fixture.py`, `test_kde_scipy_compat.py`, `test_kde_unresolved.py` | Structure KDE: reference slice, decline rules, kernel source, slab faces, contour gate, diagnostics, golden, SciPy-version support, unresolved maps |
| `tests/test_pca_kde.py`, `tests/test_pca_regressions.py`, `tests/test_pca_api.py` | Separable-KDE equality against `scipy.stats.gaussian_kde`, the circular unwrap, Mardia non-Gaussianity, zero-spread and mixed sites, display-only `cubicBox`, the routes |
| `tests/test_orientation.py`, `tests/test_orientation_fixes.py`, `tests/test_orientation_fixture.py`, `tests/test_pca_sites_fixture.py` | Goldberg tiling and solid-angle histogram; calibrated significance, ties, recommended frequency; the committed orientation and site-table goldens are still what the engines compute |
| `tests/test_triplets.py`, `tests/test_triplets_api.py` | Bond-angle engine (brute-force reference, counting rules, budget, tolerances) and `/api/triplets` |
| `tests/test_clusters.py`, `tests/test_clusters_api.py`, `tests/test_modulations.py`, `tests/test_site_waves.py` (fixtures from `tests/generate_clusters_fixture.py`, `tests/generate_modulations_fixture.py`) → `src/workers/__tests__/clusters.test.js`, `modulations.test.js` | The cluster-distortion and modulation engines, `/api/clusters`, and their browser ports against the Python goldens |
| `tests/test_parsers*.py` (incl. `_rmc6f_grammar`, `_demo_run`, `_json_transport`, `_plot_payload`, `_structure_choice`), `tests/test_coords_only_fixture.py`, `tests/test_plots.py`, `tests/test_package_api.py` | Parsing (shared `.rmc6f` grammar, `.log` reader, Rwp roles, run-folder rule), plot titles, the committed demo run, the exported API surface |
| `tests/test_site_labels.py` | The check of the atom labels: its sentences word for word, the distance as the length of the displacement $U$ is computed from, `labelWarnings` of the API (also with a third of the atoms labelled) and the committed golden `siteLabels.test.js` reads |
| `tests/test_structure_basis.py`, `tests/test_structure_basis_fixture.py` | The average-structure basis's conventions on hand-worked configurations (edge-straddling centre, unwrapped mean, ÷ n covariance, full-metric `dispA`, first atom's species, coords-only atoms left out, `Math.round` ties), `/api/structure`'s `basis` (same read, `[]` for coords-only, a non-finite basis is a 400) and the committed golden |
| `tests/test_backend_api.py`, `test_backend_cache.py`, `test_backend_contract.py`, `test_backend_validation.py` | The Flask routes, file-signature caches, the documented route contract (every route in REFERENCE.md) and parameter validation |
| `tests/generate_autoscale_fixture.py` → `src/__tests__/autoScale.test.js`; `tests/generate_kde_fixture.py` → `src/workers/__tests__/kdeParity.test.js`; `tests/generate_triplets_fixture.py` → `triplets.test.js`; `tests/generate_coords_only_fixture.py` → `coordsOnlyParity.test.js`; `tests/generate_plot_parity_fixture.py` → `src/__tests__/plotParity.test.js`; `tests/generate_orientation_fixture.py` → `src/__tests__/orientationParity.test.js`; `tests/generate_pca_sites_fixture.py` → `src/__tests__/pcaSitesParity.test.js` (both compared by `goldenCompare.js` ↔ `tests/golden_compare.py`); `tests/generate_structure_basis_fixture.py` → `src/__tests__/structureBasisParity.test.js` (1e-12; also the server basis's ladder, orbits and CIF against the browser's) | The Python→JS golden fixtures and the measured cross-engine tolerances (regenerate with `PYTHONPATH=. python tests/generate_*.py` from the checkout under test) |
| `src/__tests__/autoScale*.test.js` | The Auto StoG port's regressions (Huber, placement, first shell, ρ₀, readers, σ, …) |
| `src/workers/__tests__/pcaKde.test.js`, `pcaKdeRegressions.test.js`, `pcaKdeProbabilityScale.test.js`, `pcaKdeWorker.test.js`, `orientation.test.js`, `orientationFixes.test.js`, `localKdeWorker.test.js`, `localKdeKernel.test.js`, `gpuKdeEmulation.test.js`, `gpuNonFiniteFallback.test.js`, `kdeBandwidthSource.test.js`, `slabFaces.test.js`, `logContours.test.js`, `kernelDiagnostics.test.js`, `millerPlane.test.js`, `slabThickness.test.js`, `unresolvedMap.test.js`, `marchingCubes.test.js`, `marchingCubesSampling.test.js`, `triplets.test.js`, `tripletsWorker.test.js` | The browser ports against their own references and the Python regression scenarios |
| `src/__tests__/pcaCrystalFrame.test.js`, `pcaCrystalFrameProjection.test.js`, `orientationSphere.test.js`, `rmc6f.test.js`, `rmc6fGrammar.test.js`, `browserData.test.js`, `demoRun.test.js`, `rwpColumns.test.js`, `chiLog.test.js`, `symmetry*.test.js`, `wyckoff.test.js`, `averageStructure.test.js`, `cifAtomCount.test.js`, `cifWriter.test.js`, `itaOperations.test.js`, `itaOrigin.test.js`, `appLiveData.test.jsx`, `useSiteCloudReload.test.jsx`, `src/components/__tests__/DashboardServerStructure.test.jsx`, `structureBasisCap.test.jsx` | Frame algebra, sphere-mesh helpers, `.rmc6f` parsing, run assembly, the symmetry finder, Live Data reloads, the symmetry-averaged CIF, the Detected SG card and its CIF for a server folder, and above the site cap the same "not analysed" card, context and tools as the browser |
| `src/llm/__tests__/`, `src/__tests__/copilot*.test.js`, `useCopilotViewer.test.jsx` | The AI Copilot: context construction, pair correlations, convergence heuristics, the provider client and context guard, the agent loop, ask_user and the Workbench's questions, the answer checks, skills, the dock; the host tools, cards and view tools on the demo run, and the replays of the skills and checks |

Tests that need the gitignored `data/` runs (GaNb₄Se₈, the `stog_tests` family) skip when they are
absent; the committed demo run (`web_app/frontend/public/demo`) and the synthetic fixtures run
everywhere, so CI exercises the parsers, the KDE golden and the plot parity on real RMCProfile
output. CI (`.github/workflows/tests.yml`) runs the Python suite on 3.10 with the dependency floors
pinned (numpy 1.22, SciPy 1.8, matplotlib 3.6, contourpy 1.0.7) and on 3.11 and 3.13 with the latest
releases, plus the frontend lint, vitest and build. The test files are spread over machines and
processors, and the last job checks that each one ran exactly once (`scripts/ci/`).

---

## Source of truth

**If this document and the code disagree, the code wins.** The reference was derived by reading the
following, grouped by module:

| Group | Files |
|---|---|
| Python engines | [`rmc_toolkits/`](../rmc_toolkits) — `parsers.py`, `plots.py`, `kde.py`, `pca_kde.py`, `orientation.py`, `transforms.py`, `ft_uncertainty.py`, `ripples.py`, `scaling.py`, `scattering.py`, `scaling_cli.py`, `triplets.py`, `triplets_cli.py`, `clusters.py`, `modulations.py`, `site_waves.py` |
| Flask API | [`web_app/backend/app.py`](../web_app/backend/app.py) (routes, data-root guard, `_number()` validation, `_FileCache` file-signature caches) |
| Browser workers | [`web_app/frontend/src/workers/`](../web_app/frontend/src/workers) — `autoScale.js`, `autoScaleWorker.js`, `localKdeWorker.js`, `gpuKde.js`, `slabSelection.js`, `pcaKde.js`, `pcaKdeWorker.js`, `orientation.js`, `triplets.js`, `clusters.js`, `modulations.js`, `localStructureWorker.js`, `requestGuards.js`, `marchingCubes.js` |
| Frontend pages | [`web_app/frontend/src/components/`](../web_app/frontend/src/components) — `AutoStogPage.jsx`, `Dashboard.jsx`, `InteractivePlot.jsx`, `StructurePage.jsx`, `PcaKdePage.jsx`, `OrientationPage.jsx`, `OrientationView.jsx`, `BondGeometryPage.jsx`, `FoldedCellPanel.jsx`, `SiteStructurePanel.jsx`, `ModelSummary.jsx`, `sceneAxes.js` |
| Frontend modules | [`web_app/frontend/src/`](../web_app/frontend/src) — `App.jsx` (nav order, `SHOW_AUTO_STOG`, Live Data `configEpoch`), `browserData.js`, `ftUncertainty.js`, `ftUncertaintyRun.js`, `ripples.js`, `ripplesRun.js`, `ripplesFlask.js`, `grRibbon.js`, `plotDomain.js`, `useSiteCloud.js`, `symmetry.js`, `symmetryModel.js`, `spaceGroupSymbol.js`, `spaceGroupTable.js`, `wyckoff.js`, `wyckoffTable.js`, `pcaCrystalFrame.js`, `orientationSphere.js`, `rmc6f.js`, `siteLabel.js`, `moveStats.js`, `colormaps.js`, `atomColors.js`, `figureExport.js`, `zipArchive.js` |
| AI Copilot | [`web_app/frontend/src/llm/`](../web_app/frontend/src/llm) — `context/`, `copilot/`, `focus/`, `watchdog/`, `prompts/`, `provider/`, `useAssistant.js`, `useCopilot.js`, `components/`; the host side in `src/` — `copilotTools.js`, `copilotRipples.js`, `copilotCards.js`, `copilotViewTools.js`, `copilotSkills.js`, `viewer3d.js`, `useCopilotViewer.js`, `cameraPose.js` |
| Tests | [`tests/`](../tests) and `web_app/frontend/src/**/__tests__/` |
| Project docs consulted | [AGENTS.md](../AGENTS.md), [README.md](../README.md), [QuickStart.md](../QuickStart.md), [REFERENCE.md](REFERENCE.md), [STOG_SCALING_PLAN.md](STOG_SCALING_PLAN.md), [SCALING_PROCEDURE.md](SCALING_PROCEDURE.md), [CHANGELOG.md](CHANGELOG.md) |

This reference describes release **0.7.0** and the unreleased changes on `main` listed in the changelog. Line-number citations are pointers into the source as
it stood then, not permanent addresses; function names and file paths are the durable part of every
citation.
