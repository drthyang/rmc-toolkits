# Agent Guide

Onboarding for AI agents and new contributors. Human users want [README.md](README.md) /
[QuickStart.md](QuickStart.md). This file is the "pick up where we left off" record: architecture,
key files, conventions, and current state. Full chronological history lives in
[docs/CHANGELOG.md](docs/CHANGELOG.md); forward plans in [docs/ROADMAP.md](docs/ROADMAP.md), and the
Copilot's plan before the validation's live runs in [docs/AGENT_PLAN.md](docs/AGENT_PLAN.md).
Per-page math and data flow — every formula, default, threshold, and approximation, anchored to the
function that implements it — lives in [docs/ALGORITHMS.md](docs/ALGORITHMS.md); read the relevant
page section before changing an engine, and update it when the math changes.

## What this project is

Post-processing for **RMCProfile** modeling outputs, in three layers. RMCProfile performs atomistic
configuration optimization under experimental constraints; avoid calling those runs
"refinements" (Rietveld-style parameter refinement is a different workflow). The app also covers
the *pre*-processing step: **Auto StoG** (`rmc_toolkits/scaling.py` + the
`rmc-autoscale` CLI + the Auto StoG tab, which the shipped build hides with `SHOW_AUTO_STOG = false`
in `App.jsx`) automatically scales measured total-scattering S(Q) and writes the classic
stog/RMCProfile-ready file family — see
[docs/STOG_SCALING_PLAN.md](docs/STOG_SCALING_PLAN.md) for the verified math and validation record.

1. **`rmc_toolkits/`** — pure-Python package (parsing, plots, KDE, PCA ellipsoid, displacement
   directions, bond angles, Auto StoG). The source of truth; new app code should call into this,
   not the legacy scripts.
2. **`web_app/`** — Flask API (`backend/app.py`) + React/Vite SPA (`frontend/`).
3. **`src/`** — original standalone research scripts, kept for CLI workflows.

The same React app ships in two runtime modes:
- **Flask mode** — backend serves the built SPA and provides server-side file browsing, the
  reference-grade engines (SciPy KDE, PCA, orientation, bond angles) and Live Data. The
  `.rmc6f` → `Frac_coord` conversion (`POST /api/convert/frac`) is an API/library capability:
  no mounted page calls it.
- **Static mode** (`VITE_STATIC_MODE=true`) — GitHub Pages build. No backend; the browser parses
  files locally and computes KDE in a Web Worker (WebGPU + CPU fallback).

## Architecture map

```
.claude/skills/<name>/SKILL.md   the AI Copilot's skills (methods, the user's own since the interviews of 2026-10-24, docs/SKILL_INTERVIEWS.md; the skill lint, src/__tests__/skillLint/, binds their numbers and rules to the code, and its allow-list holds only lines that await a code PR), Claude Code skills shared with the in-app agent: rmc-fit-assessment, coordination-shells, local-symmetry, displacement-anisotropy, local-order (validation batch 1), each with small reference files beside it

rmc_toolkits/
  parsers.py     RMC CSV/log (read_chi_log: the last column, every χ² term after Time/moves_acc/moves_gen and their total, the rows per log), STOG parsing (incl. stog.inp / STOG xy / .dat headers), .rmc6f metadata + atom iteration, Frac*.txt conversion, structure loading (read_structure pairs Frac/rmc6f by stem), shared .rmc6f atom-line grammar (classify_rmc6f_atom_line / parse_rmc6f_atoms / Rmc6fParseReport), robust .log reader (read_chi_log), Rwp column roles (rwp_columns / fit_rwp), the one run-folder rule (find_run_configuration)
  structure_basis.py the average-structure basis (structure_basis / read_structure_basis): one site per reference number — circular-mean `frac`, the arithmetic `mean` unwrapped about it, population `covFrac` (÷ n), `dispA` through the full metric, `count`, `elementCounts`, `el` = the majority real element (site_species, ties by code point) — the steps of browserData.js `structureFromRmc6f` in its order (source of truth for the server path: /api/structure's `basis`, what the Detected SG card, its CIF and the Copilot's symmetry tools read for a server folder); `MAX_BASIS_SITES` (2000 = symmetryModel.js `MAX_SYMMETRY_SITES`, pinned by test_structure_basis.py and the golden's `maxBasisSites`) and `basis_site_count`: above the cap the route sends `basis: null` + `basisOmitted: {sites, cap}`
  site_labels.py do the site and cell labels fit the positions? (label_report → report_sentences, `labelWarnings` of /api/structure, /api/pca/sites, /api/pca/kde, /api/pca/orientation, /api/clusters, /api/modulations and /api/distortion; same average and unwrap as pca_kde; the sentences live here and in `siteLabels.js` only, parity: site_labels_fixture.json)
  plots.py       plot-kind detection, matplotlib figures, Rwp/chi metrics, PNG serialization
  kde.py         unit-cell position loading + server-side KDE slice (_FixedCovarianceKDE: gaussian_kde with the slab-atom kernel H = bw²·C), decline messages / warnings (+ contours) (source of truth)
  pca_kde.py     per-site RMC displacement clouds → PCA/thermal-ellipsoid stats + separable 3D KDE volume (source of truth)
  orientation.py displacement-direction distribution: Goldberg (hex + 12 pentagon) sphere tiling, solid-angle histogram, enhancement/z-score, orientation tensor; calibrated peak (Poisson + Šidák), map (exact-moment X²), antipodal (conditional binomial) and Bingham tests (source of truth)
  transforms.py  Keen-2001 conversions, sine-FT pair, Lorch, omitted-low-Q correction (cancellation-free low-Q basis), Fourier filter (r = 0-safe, gpdf_slope_at_zero), stog low-r enforcement (pure numpy, no I/O)
  ripples.py     Fourier termination ripples (source of truth; the Copilot's check_ripples, no page), first principles only: how RMCProfile makes the model each fitted dataset is compared with, established on its own files (an X-ray F(Q) fitted in r: the same rectangle transform of the model F(Q), matched; NEUTRON_REAL_SPACE_DATA without CONVOLVE: the untruncated histogram Σ w_ij[g_ij − 1], risk high; with CONVOLVE :: Q_c: the D-space sinc of Q_c, the baseline below R_CUTOFF, matched only against data of that Q_max with no window, else unknown; XRAY_REAL_SPACE_DATA: the rectangle transform on its QMIN–QMAX grid; evidence tests/fixtures/rmcprofile_model_gr.json, RMCProfile 6.9.0-rc.0 on a synthetic box), fit_space_risk; the data's own transform (the caller's qmax/window, an Auto StoG provenance or stog input naming the file, CONVOLVE, the X-ray block, the run's F(Q) reproduced), the input file mapped onto the fitted one; resolution (Nyquist π/Q_max, the kernel's FWHM and main lobe on the run's grid and window, the ripple period 2π/Q_max); assess_dataset, ripples_for_run (the run folder) → {datasets}, the payload of /api/ripples, ported by src/ripples.js (golden ripples_fixture.json, tests/generate_ripples_fixture.py). Whether a given feature is a ripple is not judged: the strong-peak fit, predicted ripples, low-r level and feature readings are on branch wip/joint-fit, not shipped
  ft_uncertainty.py the G(r) error ribbon (source of truth): RMCProfile's own transform of an X-ray F(Q) (rmc_ft: Σ ΔQ·Q·F·sin(Qr), a rectangle rule, no 2/π, no ρ₀, plus the run's fitted offset), the chain from the .dat's input file (renormalisation s, offset, CONVOLVE's box convolution at the PDFpartials' last r: box_convolution), the two reproduction tests (reproduce_transform / reproduce_input, RMC_FT_TOLERANCE 1e-6 of max |·|), σ from the input file's own third column only (usable_sigma's rule) propagated exactly (rmc_ft_sigma, rmc_ft_covariance: Toeplitz − Hankel, correlation_summary), the left-out box convolution checked exactly (convolution_sigma_change, CONVOLUTION_CHECK_LIMIT 1 %); assess_ft_uncertainty (arrays → payload {status propagated|unavailable|failed, reason, sigma, transform, reproduction, convolutionCheck, correlation, sources}), ft_uncertainty_for_run (the run folder), run_datasets (the .dat's data blocks), file_sigma_column (a G(r) file's own σ column); payload of /api/plot/data's `uncertainty`, ported by src/ftUncertainty.js
  scaling.py     Auto StoG engine: level sweep, closed-form (a,b) fit (Huber IRLS, rows scaled by √w), self-consistent filter loop, FZ amplitude mode + its conditioning (fz_limit_fit: a_fz standard error, a_fz_reliable), first-shell detection (smallest-r shell, either sign) + data-located low-r window (_place_low_r_window, first_shell_candidates), automatic enforcement cutoff at the first-shell foot (first_shell_foot / auto_enforcement_cutoff), aliasing limit (alias_limit = π/max ΔQ), estimate_rho0 (density from amplitude-criteria concordance), diagnostics (no I/O)
  scattering.py  Faber-Ziman coefficients from a chemical formula (Sears table, 89 elements)
  scaling_cli.py rmc-autoscale CLI: stog.inp/--data → engine → classic stog output family + provenance JSON (all scaling file I/O); resolve_coefficients (⟨b⟩²/⟨b²⟩ from one source), usable_sigma, refuse_failed_fit, stog_inp_closest_approach = the stog.inp line-22 r0 rule — all shared with the API
  triplets.py    bond-angle (triplet) distribution engine, RMCProfile triplets-style: A-B-C with B central, per-bond length windows, linked-cell periodic search with explicit image shifts (triclinic-safe), exact per-bin sin(θ) correction; bond_angle_summary is the JSON payload contract shared by /api/triplets and workers/triplets.js (with coordinationSummary {mean, modal, modalShare, unbondedShare}: coordination_summary, the lowest count winning a tie, what the Bond Geometry page and compute_bond_angles read — the tool returns it as information, and refuses on it only where the run reads no shell to compare), bond_angle_summary_from_file the uncached file entry point (source of truth); angles streamed (PAIR_CHUNK) with an exact-count work budget (APP_MAX_ANGLES) checked by a count-only search at both app boundaries; EDGE_SNAP_DEG / WINDOW_TOL make ideal geometries deterministic
  triplets_cli.py rmc-triplets CLI: .rmc6f or run folder (same .rmc6f as the app) → angle histogram CSV (+ optional PNG plot / raw-angle dump)
  clusters.py    cluster-distortion engine (the AI Copilot's analyze_clusters; no page): finite clusters of one element bonded within a window (average-site templates unless the requested element shares a site with another name including Va, then joint-occupation mean bonds, occupied atom walk, network at half the visible atoms when any are present, at least 20 testable clusters per kind (each bond seen in at least 8 cells and a shuffle partner with matching places, bonds and neighbours), average shape tested separately in each group of at least 8 clusters, bar √(25 + 4 ln g) for g tested groups, the group with the largest spread/error supplies the numbers and its size in `ideal.clusters` when it covers only part of the analysed kind, regular only with complete coverage, the regular summary spans all groups’ average edges, docs/algorithms/ai-assistant.md Step 18), the selected clusters measured in the configuration and compared with a shuffle null (each atom keeps its own site's displacements, from a random other cluster; counter-based lowbias32 permutations identical in both engines) and, for the shape statistics, a shape null that keeps each cluster's own breathing (shapeNull; review L2): edge ladder/width, shape rms, breathing sd, tetrahedral E/T2 modes and T2 trigonality, gyration-axis families <100>/<110>/<111>, the average cluster's own bonds and their sampling errors, outliers; and its own `verdict` (also for an extended network, an empty window or too few eligible clusters): Findings {answer, because, evidence} — distorted, lessDistorted, breathing, rigid, staticDistortion, splitMemberSites, trigonalLean, favouredAxes, window.* — read from the unrounded statistics by the rules it echoes (`CLUSTER_RULES`: CLUSTER_Z, CLUSTER_EFFECT, TRIGONALITY_EFFECT, AXIS_ENHANCEMENT, STATIC_SPREAD_SE, CLUSTER_OUTLIER_FRACTION, MIXED_SIZE_SHARE, SPLIT_SITE_*), each Evidence record recomputable (`evidence_clears`); the app's one split rule (`split_site_evidence` / `is_split_site`, on site_ellipsoids rows) (source of truth; payload of /api/clusters and workers/clusters.js)
  site_waves.py  displacement waves on shared sites (two or more names including Va). `occupied_waves` / `occupiedWaves` tests one real element on one site's occupied cells, retaining the first passing shuffle probability, alternative wavevectors, unresolved patterns and identifiable amplitudes. See Step 19, `tests/test_site_waves.py` and `tests/calibrate_site_waves.py`.
  modulations.py displacement-modulation (superstructure) engine (the AI Copilot's analyze_modulations; no page): shared sites go to `site_waves.py` before pooling (`sharedSites`, plus `siteRefs` for the moving sites counted in the Fourier rows). One atom gives `not_testable`. Both engines charge the same `SHUFFLE_WORK_LIMIT` per call, through the decisive shuffle. Exhaustion gives `too_long` for the unfinished and later questions and preserves the Fourier results (Step 19). On a site with one species, the Fourier transform of the displacements over the supercell's cell grid, power normalised to 1 for independent displacements, averaged per element; the zone-boundary points and the strongest modes (±q once) against the empirical background of all q ≠ 0 (ratio to the median, percentile) — order that enlarges the cell, which the folded average cannot show; each point's `polarisation` (`mode_polarisation`: the leading axis of the real part of the element's cross-spectral tensor at q, whose trace is the power, as a Cartesian `direction` and a direct-lattice `uvw`, the closest crystal axis acute, with its `share` λ₁/tr; `element_spectrum`); and its verdict: each tested point's calibrated `sigma` against independent cells, each cell's own correlations kept (F1: `independent_cell_null`, the eigenvalues of the cells' covariance as the weights of a χ² sum, `null_tail` its Lugannani–Rice tail), Šidák over the family (every element with displacements, whichever the call names, F3; +∞ as SIGMA_MAX = 40, −∞ as null), `kind`, `ordered`, `because`, `bar`; each element's `nullDof` and `diffuse` (plan 4.4, `diffuse_order`: a rank test of the power over the compared modes against the 13 neighbour-cell lags, with the strongest neighbour-cell correlation and its phase) and `verdict` {cellDoubling, generalOrder, longWave with `decidedBy` and the `nearest` miss; diffuseOrder with one Evidence record}; the payload's `family` and `rules`; one long-wave predicate (`is_long_wave`) (source of truth; payload of /api/modulations and workers/modulations.js)
  distortion.py  polyhedral-distortion engine (the AI Copilot's polyhedral_distortion; no page): a centre element's coordination polyhedra — its ligands within an inclusive window from the triplets engine's own search (`_neighbor_bonds`, the same WINDOW_TOL; never a second search), the polyhedra of the most common count n among centres with a ligand (the lowest on a tie), the rest counted — measured by Baur's DI (any n) and, for octahedra and tetrahedra, Robinson's quadratic elongation ⟨λ⟩ (l₀ of the regular polyhedron of the same volume: an octahedron's from its trans diagonals, |d₁·(d₂×d₃)|/6) and bond-angle variance σ²θ over the cis angles (12 of an octahedron: the 15 less the trans matching with the largest angle sum, `OCTAHEDRON_MATCHINGS`, ties within TRANS_TIE_DEG to the first; θ₀ 90° or arccos(−1/3)), each as {count, mean, sd, p10, median, p90}, for the configuration and for the AVERAGE structure (`structure_basis` site means, a site counting as its majority species; `reason` no_basis / no_centre_sites / coordination_differs), so a static distortion separates from thermal spread; refusals: a bad window, an unknown element, no polyhedra (none, or n = 1), and with `max_bonds` (APP_MAX_BONDS = 10⁶ at the app boundaries) a window holding more bonds, counted before any is stored (source of truth; payload of /api/distortion and workers/distortion.js; docs/algorithms/ai-assistant.md Step 21)

web_app/backend/app.py    Flask API; `server_settings()` (bind 127.0.0.1, debug off unless RMC_TOOLKITS_HOST / RMC_TOOLKITS_DEBUG opt in); `_refuse_foreign_requests()` (Host, Origin and Sec-Fetch-Site checked on every request, `access_settings()`) and `_limit_framing()` (CSP `frame-ancestors`); data-root guard; `_number()` numeric-parameter validation (bad input → 400); StrictJSONProvider (NaN → null in data series) + `_strict_result_response()` / `_require_finite_scaling()` / `_require_finite_basis()` (a non-finite computed result → 400); /api/structure returns the average-structure `basis` (structure_basis.py) from the same read, or above `MAX_BASIS_SITES` only `basisOmitted: {sites, cap}`; /api/plot/data gives an xPDF transform its G(r) error ribbon as `uncertainty` (`_ft_uncertainty`: ft_uncertainty_for_run, cached on the transform and its companions' signatures, the input file read only inside the data roots, a read failure a `failed` payload, never a 500) and a column naming an uncertainty becomes the experimental series' `sigma` (`_xpdf_sigma`); file-signature LRU caches (`_FileCache` keyed on `_file_signature()` = (st_mtime_ns, st_ctime_ns, st_size, st_ino); a torn read is never cached → 409) for KDE, PCA, triplets, clusters, distortion, scaling, the ribbon and the ripples; /api/ripples (`ripples_for_run` over a run's fit files, every argument validated, keyed on every file the call may read); /api/distortion (`MAX_DISTORTION_WINDOW` = 8 Å, the engine's APP_MAX_BONDS, every engine argument in the cache key); /api/scaling/preview|run share the CLI writer

web_app/frontend/validation/     the Copilot validation (no app code imports it; run with vite-node): planted-truth cases split dev (cases.js) / held-out test — SEALED: the test definitions and their arm A records live in validation/holdout/, which builders and agents never open, print, grep or import; only holdoutLoader.js `loadTestCases()` imports it, on run.js's `--final` path or with `RMC_VALIDATION_HOLDOUT=1` (CI sets it; locally the tests that need it skip), cases.js keeps only the public `TEST_CASE_IDS`, and holdoutGate.test.js + the holdout scan (split.test.js, holdoutLists.js) enforce it — plus a judgment subset (judgmentCases.js; judgment-spec.md is what the author of its held-out matches reads), each opened as the run `rmc_run` through the run module's in-process adapter (runFolder.js `loadRun` → src/openRunFolder.js, view `HARNESS_VIEW` = the app's `DEFAULT_VIEW`, optional PCA table for a dev check), the VERDICT schema and fixed scoring, arm A (default pages) and A+ (engine sweep, no model; where the app has a rule A+ calls the app's function — `SWEEP_RULES`: isSplitSite, clusterElementsOf, lowerGroupTolerance, directionResolved, directionTier, diffuseOrder), the live harness for arms B/C (harness.js: the turn module's second adapter — each question through runTurn with the case's run, compute-only tools (liveArmTools: read through the effects list, compute only, so no view or change tool, less LIVE_ARM_EXCLUDED — check_ripples, added after the 0.8.0 gate; no approve port), the simulated user, the arm's skills and method (arm C: the turn's method 'off', no method anywhere) and a model port, run.js building it with providerModel and spend.js meteredModel) with transcripts (each record keeps its `view`, its context sections, every request as sent and its run policy — runPolicy.js: server, window, limits, temperature, reply cap, guard decisions, final round's tool_choice form; `preflight` refuses a run on an LM Studio model loaded below 48k), provenance and a spend cap, the supervisor findings schema, and the decisions on the validation one JSON file per record (findings/decisions/<id>.json, `parseFindingFiles`) — docs/algorithms/copilot-validation.md

web_app/frontend/src/
  main.jsx                       React entry point (mounts App)
  App.jsx                        shell, run-folder selection, page nav (Auto StoG hidden: `SHOW_AUTO_STOG = false`; Dashboard, Atomic Density, Bond Geometry, PCA Ellipsoid, Displacement Directions), Live Data (`configEpoch` → the analysis pages' and the Dashboard's `dataEpoch` prop); the AI Copilot dock (`CopilotChat`, rendered once as the app grid's last child, `.app-copilot`: a column right of the pages or a sheet row under them) with its run (`useCopilotRun`: the eight run props passed whole, and the engine tools; the view is the shared tolerance, the PCA table and Live Data) and the view tools (`buildViewTools`), its card catalog (`buildCopilotCards`, `COPILOT_PAGES`), the plot marks it hands back (`copilotMarks` → Dashboard `cardMarks`), `runKey` (the open run's identity), `configKey` (its configuration: `configEpoch`, or a browser-loaded run's open model and `.rmc6f` signature) and the page-request channel (`pageRequest` → the Bond Geometry / Displacement Directions pages' `request` prop, for a step's "Show in <page>")
  components/FirstScreen.jsx     before a run is open: one line (what to open, Demo, where files are read) + `?`; App.jsx shows it for the Dashboard in the static build, and for every page in Flask mode while the server answers "Directory not found" for the default folder `data` and the user has asked for no folder
  symTolContext.js               shared Detected-SG tolerance, ladder limit and cell repeats ([symTol, setSymTol, tolMax, setTolMax, foldCells, setFoldCells]) so they survive page switches and Live Data saves; `useRunTolerance(runKey, initial)` puts it back at the card's default when another run opens
  cellFold.js                    the card's Cell repeats: `foldStructure(model, cells)` folds a box that was set up with a supercell as its unit cell into the true cell, atom by atom, from a structure read with every atom (first places from the file's sites by two joining rules, each only for images of one another in different parts, which are sites nearer in the small cell than in the file's own by more than 0.5 Å: within 1 Å whatever their elements, then, however far, a place with fewer than half its sites onto one of its element with at least half; a site off by more than about half the small cell stays a place only along an axis that repeats, next to a part that has the place; then every atom to the nearest place of its element among the 27 images around the nearest per axis, five passes of `browserData.averageSites`; a place's number is the file's site most of its main element's atoms come from), `fold.farShare` (atoms beyond halfway to the next place) and `fold.joinedA` (the greatest distance over which the far rule joined sites) with `foldNotes`, the card's sentences for both, `fold.refused` above the point limit; the model itself at 1 × 1 × 1 and above the finder's site cap; no fold is declined for its time (docs: run-dashboard.md Step 6b). The Detected SG card (`ModelSummary`) folds the structure it shows and the Copilot's run the one the Dashboard publishes (`useCopilotRun`, `LoadedRun.foldCells`); nothing else reads a fold
  modelFile.js                   which .rmc6f is open and whether it is another one than before: `listedModel` (a server folder, from its listing), `serverConfiguration` (App's one test for a new configuration), `withReadModel` / `markUnread` (a picked folder's unchanged model file is not read again, a failed read is)
  browserData.js                 static-mode local file parsing + run assembly (makeRunFromEntries; chooseStructureFile / pickStructureFile mirror parsers.find_run_configuration, code-point tie-breaks); the Dashboard's plot files, one source for the screen and the Copilot's run module: `dashboardPlotFiles` (isDashboardPlotFile + compareDashboardPlotFiles), `chartedRValueFile` (the visible logs' χ² history, with every χ² term and their total: `chiTermsPlotData`, `combineChiTerms`), `parseDashboardPlotFile`; a run's `allFiles` (every picked file, for the G(r) ribbon's .dat and input file), `plotDataVersion` (an xPDF plot's version with the files its ribbon reads), `readRmcCsv`, and an xPDF file's own σ column as its experimental series' `sigma` (`xpdfSigma` ⟷ app._xpdf_sigma)
  rmc6f.js                       shared .rmc6f atom-line grammar + parse report (classifyAtomLine, parseRmc6fAtoms, readRmc6fCellVectors) — mirror of parsers.py; keep in sync
  ftUncertainty.js               port of rmc_toolkits/ft_uncertainty.py (pure: the transform, the box convolution, the reproduction tests, σ, the covariance as an entry accessor, the correlation summary, runDatasets, fileSigmaColumn, assessFtUncertainty); parity golden ft_uncertainty_fixture.json (tests/generate_ft_uncertainty_fixture.py → ftUncertaintyParity.test.js)
  ripples.js                     port of rmc_toolkits/ripples.py (pure); parity golden ripples_fixture.json (tests/generate_ripples_fixture.py → ripplesParity.test.js)
  ripplesRun.js                  a browser-loaded run's ripple assessment: ripplesForRun reads the files beside the fit files from every picked file as ripples_for_run does (results kept per file versions and qmax/qmin/window); ripplesSource(allFiles) is the LoadedRun's `ripples` (openRunFolder, useCopilotRun)
  ripplesFlask.js                a server folder's ripple source: /api/ripples (path repeated, qmax/qmin/window; URLSearchParams)
  copilotRipples.js              the Copilot's check_ripples (effect 'compute'; dataset, qmax, window): renders the engine's codes (RISK_SENTENCES, REASON_SENTENCES), one r-resolution line per real-space dataset (ripple period, r₀ ± (n + ½)π/Q_max, the kernel's FWHM), its dataShape, the verdict (the risk only) and the next step (how to test a suspect feature); built by buildCopilotTools when the run has a ripple source and a fit file; the dock only — validation/harness.js LIVE_ARM_EXCLUDED leaves it out of the live arms (protocol 2026-11-01.1 unchanged)
  ftUncertaintyRun.js            a browser-loaded run's G(r) ribbon: ftUncertaintyForRun reads the files beside <stem>_FT_XFQ<n>.csv from every picked file (makeRunFromEntries' `allFiles`) as ft_uncertainty_for_run does, one payload kept per set of file versions; attachFtUncertainty puts it on each parsed xPDF plot's plotData.uncertainty (the Dashboard's parse rounds, openRunFolder, the model-visible helper)
  grRibbon.js                    which σ an xPDF plot draws (the file's own `sigma`, else the propagated one, the other a toggle), its caption, ? help lines and Problems rows; components/GrRibbon.jsx draws the caption (CardNote + InfoBadge) and the σ toggle
  plotDomain.js                  one-pass axis domains, null-tolerant hover search (nearestFiniteIndex), plot payload checks
  plotDataCache.js               Flask mode's /api/plot/data, one request per file and version (refreshKey), shared by InteractivePlot and the run the Dashboard publishes for the Copilot; masked points (JSON null) back to NaN; a failure is not kept
  symmetry.js                    browser-only space-group finder: strain-tested lattice rotations, least-squares-refined operations, closure walk whose rungs are exact groups (exactGroup, the CIF export's test too), tolerance ladder, orbits
  pointGroups.js                 crystal systems, point group facts, orders and subgroups (isPointSubgroup), pointGroupOfSymbol, shared with the Copilot
  symmetryOrbit.js               cell transforms and averageOrbit, shared by the primitive search, CIF and site shifts
  spaceGroupSymbol.js / spaceGroupTable.js   H-M symbol, standard-setting search, centring from the full translation lattice, 230-group table
  wyckoff.js / wyckoffTable.js   Wyckoff letters (1731 ITA positions) read in the naming cell
  siteFillings.js                real-element partners (Va-only sites pair together), orbitIndices, fillingsEqual (homogeneity test combining Va and missing copies, 3σ shared across testable orbits), pairRules (which sites a search may pair), forbidsPairs (whether a rule leaves out any pair), namedDifference (whether the note is shown, and the kind and two shares it names), fillingSubgroup (closed extensions on the position walk's product table). symmetry.js fillingWalk applies it once per distinct group for both ladder and headline, with a second search without clearly unequal pairs from the first failing group on
  siteFillingChance.js           p of that test: exact sums when a kind has few atoms (up to 100, or 300 on many sites), chi-square otherwise
  gamma.js                       logGamma and regularizedGamma, shared by siteFillingChance.js and workers/orientation.js
  siteFillingText.js             all filling notes and templates for the card, help, CIF and Copilot, including the detect_symmetry description and method anchor
  symmetryModel.js               structure → finder glue, unit-cell count, pooled orbit fillings and optional position-only group, 2000-site cap (`MAX_SYMMETRY_SITES`; a server folder's `basisOmitted` count gives the same 'not analysed' description) and 384-operation budget, orbitLabel(); analyseSymmetry() exposes the operations, orbits and naming cell
  siteLabels.js / useLabelIssues.js   the browser's copy of site_labels.py (`labelWarnings`), and the hook that lists them in a page's Problems section ("Atom labels")
  averageStructure.js            symmetry-averaged structure of a picked group (no Python counterpart): the exact operations of symmetry.js exactGroup (2-cocycle average), chooseOrigin (smallest shift putting the operations on the 1/48 grid), symmetryAveragedStructure (standard cell, point-group-averaged metric, U_ij, occupancies); refuses a set that is not an exact closed group (exactGroup) and a file whose atoms per cell differ from the box's on any orbit or element (atomCountErrors)
  cifWriter.js                   CIF 1.1 text of that structure (ASCII; H–M spelling, symop triplets, atom_site + aniso loops, provenance header: an "average-structure model of an RMC configuration", never refined — the local-symmetry interview, 2026-10-24)
  itaOperations.js               the 230 groups' operations in their ITA standard settings (Wyckoff table's: origin choice 2, hexagonal R, monoclinic b / cell choice 1) as compact generators + itaOperations() closure; pinned to spglib (itaOperations.test.js ← tests/generate_ita_operations_fixture.py); the symmetry tests' fixture reads it too
  itaOrigin.js                   itaOriginShift: the shift onto ITA's origin by exact congruence solving (unimodular diagonalForm), the equivalent origin nearest the .rmc6f one, none along a polar axis
  symmetryCif.js                 ladder brick → CIF: brickTolerance (the lower edge in the selected cell) + filename; what ModelSummary's CIF button calls
  symmetryShift.js               the coherent shift of a symmetry lowering (the Copilot's measure_symmetry_lowering): each average site's distance from the parent group's positions (averageOrbit), the free origin fixed by the geometric median of the shifts
  siteLabel.js                   siteSpecies (majority, ties by code point, only browserData.js excludes Va, used by workers/pcaKde.js and re-exported by workers/distortion.js), mixed-occupancy site label (composition) shared by the PCA Ellipsoid and Displacement Directions pages
  colormaps.js                   colormap LUTs for the KDE canvas
  atomColors.js                  the one element-colour map per model (CPK/Jmol table + fallbacks, placed by abundance, similar colours separated in OKLab incl. simulated colour-blind vision; speciesCounts, elementColorNote) — every page that draws atoms
  plotPalette.js                 InteractivePlot series colours (its own module for Fast Refresh)
  figureExport.js                PNG/SVG figure export (a chart's visible legend drawn in a strip above it) and downloadBlob/sanitizeFilename
  kdeSliceFigure.js              what stands around the KDE Slice map, drawn on its canvas: axis names and ticks (planeAxis: the in-plane lattice direction, else the vector's own components), the colour scale of the drawn vmin..vmax, the caption above the map; it never chooses a range
  figureNames.js                 saved figures' file names: the run's stem first (figureRun, runFilename), one name per figure in a ZIP (distinctNames)
  zipArchive.js                  dependency-free store-only ZIP writer ("Save all figures", Auto StoG export)
  moveStats.js                   per-atom sampling ratios from the .rmc6f move counters (Model information card)
  structureReport.js             whether a structure read looks mid-write (Live Data keeps the previous summary)
  orientationSphere.js           pure helpers for the orientation sphere (cell mesh/outline typed arrays, relief radii, colorbar gradient) — unit-tested, no Three.js
  directionSettings.js           the Displacement Directions page's settings (plan item 2.5): `DIRECTION_DEFAULTS` (ν = 10, count, Crystal, no cut, smoothing 4×: the user's choice, 2026-10-24; smoothing a display setting only), `FREQUENCY_OPTIONS` ('auto' = the engine's recommendedFrequency, the tool's tiling), `directionReadoutRequest` (the analysis settings at smoothing 0: what every readout comes from, and at Auto what analyze_displacement_directions asks; arm A builds its request with it from its own settings, pinned in armA.js at protocol 2026-10-24.6) and `directionMapRequest` (the same, smoothed: what is drawn), `autoResolutionLabel` (`Auto · ν=n (cells)`)
  useDirectionHistogram.js       the page's two orientation requests for the selected site (readout + map, landing together; a smoothing change asks for the map only, reusing the readout); returns `{ readout, map, loadedRef, loading, error }`
  pcaCrystalFrame.js             pure crystallographic-frame math (3×3 algebra, unit-cell vectors from the supercell lattice, fractional ⟷ PCA transforms, per-PC angles to a/b/c + [u v w], `crystalOrientationRows` (the Crystal orientation table), `projectVolumeOntoFrame` (crystal-frame wall marginals by line integrals through the volume)) — unit-tested, no Three.js
  serverReads.js                 the analysis pages' requests to the local server: `readServer(ask, { pageRef, onAnswer, onFailure })` asks until an answer, a refusal (400) or cancel; `usable(kind)` passes on only an answer that has the fields the pages draw (lists and numbers; not what is in the lists), so a cut-off body or another reply is a failure, while wrong values inside a list still reach the page (a page that draws another field unguarded adds it there); `watchServerFiles` passes each check to Bond Geometry; `retryFailedReads(files, isLoad)`, called by the Dashboard's check of the folder, asks again for what failed on the page in view, at the pace the Dashboard's own requests keep (`takeCheck`). A new Flask fetch on an analysis page goes through it
  useModelPartials.js            Bond Geometry follows the open model's partials when they change or return. Its own listing and partials requests for a server folder wait until the page shows. Once opened, Bond Geometry reads picked partials immediately, even while hidden.
  useSiteCloud.js                shared hook: .rmc6f text loading, worker/API request routing, per-site ellipsoid table, selected site (one app-lifetime worker → shared parse cache across the PCA Ellipsoid and Orientation pages); `dataEpoch` in its request dependencies reloads in place on a Flask Live Data save. The routing itself is the exported `requestAnalysis(kind, params, { rmc6fText, directory, worker, signal })`, the analysis request seam (its interface in its doc comment: `kind` a key of `ANALYSIS_ROUTES`, else "unknown request kind" before any work; params flat scalars that never override kind/text/dir/id; a refusal names the parameter; the cancel semantics), which the Copilot's run engine (useCopilotRun.js) calls with its own worker and an abort signal
  copilotRun.js                  the run as the Copilot sees it, the module's pure core (no React, no I/O, no worker): `copilotRun(loaded, view)` → CopilotRun `{ props, tools, elements, engine, view }` from a LoadedRun `{ name, files, structure, structurePath, settings, engine }`; `props` = CopilotChat's eight run props, frozen, passed whole; `DEFAULT_VIEW` (`toleranceA` 0.2 = the Detected SG card's default, `hiddenPlots`, `pcaSites`, `liveData`, `ladder`) and `normalizeView` (JSON-safe; RangeError on a non-positive tolerance); one pure function per field (runPlotFiles, whose partials are the open model's own (browserData `modelPartials`, the Bond Geometry page's rule too), runRValueFile, runLadder, runSymmetry, runElements, runEngineTools) so an adapter can memoize each on its own inputs
  useCopilotRun.js               the run module's browser adapter (App): the run the Dashboard publishes, the `<stem>.dat` read, the engine (the Copilot's own pcaKdeWorker, terminated on abort, text read lazily; or Flask), each field memoized on its own inputs (a new PCA table replaces `props`, never `tools` or `engine`); name only and no data until the Copilot is opened and the Dashboard has published
  openRunFolder.js               the run module's in-process adapter (Node, tests, the validation harness): `readRunFolder(entries)` → LoadedRun through makeRunFromEntries and the Dashboard's parses, the workers' handlers in-thread (imported dynamically; the PCA worker's through its `inProcessEngine`); `openRunFolder(entries, view)` = copilotRun over it. **No app module may import it** (eslint `no-restricted-imports` + a dynamic-import rule for src/**, tests exempt): the worker modules install `self.onmessage` on a window
  volumeRun.js, volumeFiles.js   Volume Fit: which 3D volumes a run has (the control file's DIFFUSE_SCATTERING3D blocks, read as RMCProfile reads them) and their files, from a picked folder or GET /api/volume; volumeFit.js + workers/volumeReader.js read the pair (h5wasm, in a worker), volumeSlice.js cuts planes and exp()s logarithmic runs, volumeMap.js says which voxel a pixel shows and its colour
  copilotTools.js                the AI Copilot's engine tools (host side of the llm tool contract; `buildCopilotTools({ request, structure, elements, plotFiles, runSettings })`, `request` = the run module's engine, the plot files and run settings the props' own, so the tools read the clarifier's shell catalogue): list_sites, analyze_displacement_directions, compute_bond_angles, polyhedral_distortion, analyze_clusters, analyze_modulations (through the engine: a Copilot-only worker that Stop/timeout terminates, or Flask; in-thread in Node), detect_symmetry (describeSymmetry), measure_symmetry_lowering (symmetryShift.js) — both on the structure's average-structure basis — and check_ripples (copilotRipples.js, over the run's ripple source): a browser-loaded run's (structureFromRmc6f) or a server folder's (/api/structure), offered only when it has one; list_sites gives the per-axis kurtosis on resolved axes, PC1 as [u v w] and, for a split site (`isSplitSite`, imported from the cluster engine: the one rule), its static displacement ± sampling error (`splitDisplacement`; docs/algorithms/ai-assistant.md Step 20), and in its facts every site's split / flat-topped flag (the disorder check); analyze_displacement_directions labels its peak a finding, a hint or nothing (`directionTier`, asking the neighbouring resolution for a candidate — ν − 1 at the Auto ν, the Auto ν at Auto ± 1); analyze_modulations renders `shared_sites` through `patternText`. On sites with one species it reads the diffuse verdict through `isDiffuseOrder` (antiphase: order between cells) and `isCorrelatedMotion` (in phase: neighbouring cells moving together, correlated motion, not order), its facts' `diffuse` the passing ones; analyze_clusters and analyze_modulations only render their engines' verdicts (data shaping + `CLUSTER_SENTENCES` / `MODULATION_SENTENCES`, keyed by (finding, because), an entry for every code; `facts` map the answers); compute_bond_angles refuses a window that cuts the coordination shell unless window_confirmed — the one cut rule, the Workbench's (the shell module's windowCut, approved by the user 2026-10-19: the CN margin wherever a window meets a shell, the engine's counts, 60 % / 50 %, only where the run reads no shell to compare), for each of its shellWindows, naming the CN shortfall by path (`shell_ab.cn_in_window` of `shell_ab.cn`) and returning the counts' modal share and unbonded share as information — adds the sin θ-corrected histogram and reads a whole ~6/~4-neighbour shell against an ideal octahedron/tetrahedron; polyhedral_distortion (`summarizePolyhedra`; approved by the manager on the user's delegation, 2026-10-24: the user's interview answer 7, extended networks judged by angle spreads and a standard distortion index, never the cluster null) renders the engine's DI, ⟨λ⟩ and σ²θ for the configuration and the average structure, refusing a cut window by compute_bond_angles' rule (its one shellWindows entry, windowCut, unless window_confirmed), no facts; tools return `facts` for the answer checks and declare `shellWindows` for the Workbench's window question; pure summarizers + deterministic checks, tested on the demo run (copilotTools.test.js). The tools only compute — they never change a page, the shared tolerance or a file
  copilotCards.js                `COPILOT_PAGES` (the pages a Copilot step can open, with their tab labels) and the cards the AI Copilot can point at (llm `cards` prop): one per Dashboard plot (`plot:<file>`), the χ² history, Detected SG, and every analysis page's cards, with page, kind/file, marks, view3d; every id is a `data-copilot-card` in its page (copilotCards.test.js checks)
  copilotSkills.js               the Copilot's skills for the llm `skills` prop: bundles .claude/skills/*/SKILL.md (Vite reads them from the repo root: server.fs.allow; the Docker build copies them) and loads the reference files lazily
  copilotViewTools.js            the Copilot's host view tools: orient_3d_view (look down [uvw] / a,b,c / PC1-3, centre, ring, select a site, reset) and current_view; view tools change only what is on screen
  copilotChangeTools.js          the Copilot's change tool: set_bond_geometry (effect 'change', llm copilot/effects.js) sets the Bond Geometry page's controls — end1, apex, end2, r12_min, r12_max, distinct_bc, r23_min, r23_max, bin_width, each optional, the others kept; a strict schema (additionalProperties: false) with the boxes' ranges and the run's elements — through the page's controller, after the user's Apply on its approval card (the turn's approve port; Auto approves at once), then the page computes as Compute does; refused in plain words (no run open, a run the page cannot read, values the page cannot compute: bondGeometryInputs.js changedInputs); { unchanged } when the page already shows exactly that; not applied when the page's stamp moved while the card waited (stale); each applied change the agent's entry in the app's change history, and `undo(change)` puts the earlier inputs back while the page still holds the agent's on the same run and configuration (computed again when the page showed a result before, else the result taken off). Its method advice points to the coordination-shells skill for the windows. Offered in the dock only: the validation's arms are compute-only
  copilotHostTools.js            the host's tools for the dock as App passes them (CopilotChat's `tools`): the run's engine tools, the view tools and the change tool — one function for App and the tests that capture what the dock sends
  bondGeometryInputs.js          the Bond Geometry page's inputs, pure: the controls (DEFAULT_INPUTS, strings as typed), the boxes' ranges (BOND_GEOMETRY_LIMITS: windows 0–15 Å, bins 0.1–45°; the page reads them too), sameInputs / requestOf / sameRequest (the page's stale test), changedInputs (a change merged onto the boxes, refused in plain words naming the box and the argument), describeChange (the approval card's line and details) and toolInputs (the boxes as the tool's arguments)
  bondGeometryTabs.js            the Bond Geometry hero card's tabs as the Copilot's highlights reach them: grTabForFocus (which tab a data-copilot-focus on the card or its g(r) panel asks for)
  bondWindowCheck.js             the Bond Geometry page's warning for a window that cuts a shell, pure: windowWarning(result, { partials, structure }) → { line, details } or null, by llm's windowCut (imported, never copied) and then only where each sentence is true of the engine's own count: it falls short too, neighbours lie just outside an end, and two windows on one pair are judged together; known misses in docs/algorithms/bond-geometry.md; the page's words only, nothing the Copilot reads
  bondNetwork.js                 the folded cell's bonds, pure: findSiteBonds (a linked-cell search over the 27 images of the average sites, the bonds the panel's earlier all-pairs loop drew), buildBondNetwork (capped at MAX_DRAWN_BONDS = 1500, those nearest the cell centre, counted), bondRadius, cloudOpacity
  bondGeometryControl.js         the Bond Geometry page's controller as the change tool reaches it: registerBondGeometry / getBondGeometry / waitForBondGeometry (the page registers while mounted), the controller's state() / stamp() / apply(inputs, { compute, clear }) (the page's own setters, then Compute once the boxes hold exactly those inputs), and createChangeHistory (the agent's changes: actor 'agent', before, after, epoch, for Undo)
  viewer3d.js                    crystal-direction math for the view tools (parseDirection, [uvw] ⟷ Cartesian, nearestLowIndex, viewUp: c up, b up down c) and the 3D-view registry (registerViewer / waitForViewer)
  useCopilotViewer.js            a Three.js panel joins that registry under its card id (orbitViewer: describe, lookAlong, centerAt, reset over its OrbitControls)
  cameraPose.js                  readPose / applyPose / turnTo: the 650 ms slerp of a camera turn (immediate under reduced motion), exact final pose, damping flushed
  api.js                         frontend API base URL config (VITE_API_BASE_URL)
  uiScale.js                     root type size / 15px (2K / 4K scale) for code that draws in CSS px: canvas text, the 'fit' plot viewBox
  llm/                           experimental AI Copilot (it replaced the chat-only AI Assistant) — local LLM (Ollama/LM Studio) or cloud (OpenAI/Gemini/Anthropic) that runs the analyses itself; see its README
    context/                     dashboard state → compact LLM context JSON (symmetry + per-site displacements, pair correlations, char budget); shells.js: the run's one shell reading (`shellCatalogue(run)` → `{ elements, pairs, shell(centre, partner), window(centre, partner, [lo, hi]) }`, memoised per partials data + structure + run settings; frozen Shells: window, peaks in shell, CN both ways, the first peak alone, a joined shell's split (its parts' CN, share and mean distance; long − short ± its sampling error), the 0.2 Å cuts, separation, the constraint pile-up (constraint-limited above `CONSTRAINT_LIMIT_FRACTION`, 5 % of the peak); `cnMatches`; the one cut rule, `windowCut(reading, counts)` — the CN margin (`cnMarginCut`) where a window meets a shell, the counts (`countsCut`) only where there is none to compare — which the clarifier asks on and compute_bond_angles refuses on; `averageStructureBonds` / `averageShellCheck`: the average structure's first shell for a pair (site-mean distances from the shortest to 0.5 Å beyond it), against which find_gr_peaks cross-checks its window, warning past the first peak's FWHM (the coordination-shells interview, 2026-10-24); docs/algorithms/ai-assistant.md Step 9) — the context, find_gr_peaks, the clarifier, the verification (its gate's finite clusters, `clusterElementsOf` / `CLUSTER_CN_MAX`, and the centres of polyhedra no finite cluster holds, `networkCentresOf` / `POLYHEDRON_COUNTS`, which "no order" asks polyhedral_distortion on where offered; its answer checks, `cnMatches`), compute_bond_angles and arm A+ read it
    provider/client.js           OpenAI-compatible client (models, SSE streaming incl. reasoning and tool-call fragments with extra_content, HTTP status and parsed error body on errors (httpError), connection hints)
    provider/contextGuard.js     the context guard: planCopilotChat decides each request before it is sent (the model port calls it in prepare; the plan goes into the request as sent) and streamCopilotChat(request, { plan }) sends it; never sends a request the model would cut — Ollama (detected by /api/version) through its native /api/chat (ollama.js, NDJSON) with num_ctx sized from a conservative prompt estimate + num_predict inside it; refuses a turn the model's maximum, or LM Studio's loaded context (/api/v0/models), cannot hold; cloud and other servers unchanged
    provider/model.js            the model port, the seam between a turn and whatever answers it: prepare(intent) → sent, stream(sent), a bare function = stream with prepare the identity (asModelPort); providerModel(settings, { session }) its production adapter, where every provider quirk lives: prepare (async) detects the server, puts tool_choice in its form (toolChoiceForm / TOOL_CHOICE_FORMS: body, omitted, tools_withheld — Ollama has no tool_choice, so its final request goes without tools) and adds the guard's plan (`sent.plan`), or throws ContextLimitError before anything is sent; stream sends under the plan and raises ToolsUnsupportedError from the provider's response (isToolsUnsupported: Ollama's and OpenAI's shapes, the text pattern as its one fallback); the 'warmer' retry at ANTI_REPEAT_TEMPERATURE 0.6 or above; two settings only when given: `temperature: null` sends no temperature at all, the retry included, and `maxTokens` caps each reply (max_tokens; on Ollama a ceiling on numPredict) — validation/models.js sets both for Claude Sonnet 5.5 (protocol 2026-10-24.6); the dock gives `temperature: null` to a model that takes none (useCopilot.js copilotModel; provider/sampling.js) and never a reply cap; `sent` never holds the API key; validation/spend.js meteredModel decorates a port
    provider/replyEnd.js         whether a reply arrived whole: `readReplyEnd`, the one decision the agent loop and the watchdog's request share, from the finish reason in any spelling (`readFinishReason`), how the stream ended, and the calls as they arrived; no call of an incomplete reply runs
    provider/sampling.js         which models take no temperature: `takesNoTemperature({ baseUrl, model })` — a `claude-` model id or api.anthropic.com (current Claude models answer a temperature with HTTP 400) — and `temperatureFor(settings, t)`, null for those; the dock (copilotModel), the watchdog (its 0) and the settings drawer (the field greyed out) use it, local models keep 0.2 and the warmer retry; the connection test sends no temperature (GET /models)
    provider/contextMeter.js     the context meter's numbers, the guard's own (THY-76): `meterLimits(plan)` the window the guard refuses at (Ollama's maximum, LM Studio's loaded context, a Claude model's published window in `CLOUD_MODELS`) and its reply reserve, `contextUsage` (used = estimate + reserve; 100 % = the refusal line), `meterLevel` (amber 70 %, red above 90 %), `probeLimits` (the guard's probes, local servers only), `requestCost` (Claude prices); the dock's ContextMeter.jsx shows it, turn.js `requestPreview` / `historyWindow` give the next request and what its history leaves out
    copilot/                     the turn module (turn.js: runTurn(spec) → events, describeTurn(spec); one question from the run props, a model port, the caller's tools, an ask-user port, the skills and the history: it builds the context, ask_user and read_skill, the prompt, the history window, the clarifier and one verification (turnChecks: `createVerification`, with the method, the caller's `config.phrasings` and `config.limits.maxEvidenceGates` when set), and ends with exactly one done / stopped / failed; the dock and the validation harness are its two adapters; `config.method` 'full' | 'off' — method.js: 'off' is the validation's arm C, decided in planTurn: no skills, no EVIDENCE_RULES or method sentence of TOOL_RULES / ASK_RULES, no inference part of the domain rules (prompts/system.js GROUND_RULES: each part a definition, an inference or conduct), each tool through toolAsSent without its `method` advice), the agent loop (agentLoop.js, the turn's internal module: streams the model and runs the calls — calls per round, questions, per-call time and character budgets, the retry without tools on the port's ToolsUnsupportedError (the type, never the text), prepare under the stall clock; view tools never cached; calls a model port and emits each request as sent; records each tool step with the turn's `verification`; reports each event to the turn policy and does what its step says; it picks which constructor answers a call, never its status, and forwards the ToolResult as tool_end — `status` (severityOf), `resultStatus`, `note`, `choice`, `ref`, `analysis`: the event stream is the transcript, no store), the turn policy — what ends a turn (turnPolicy.js: `createTurnPolicy({ limits, clock, tools, judge }).next(event)` over start / reply / round / no_tools → ask | run | end; it owns the rounds, the turn's time, no progress, the one reminder and the warmer retry, the last-request note, the answer the gate withdrew, the empty endings and the one `done` shape, and judges each answer through the verification's `judge`; `STOPPED_BY`, the endings with `cutShort` and the dock's note, and `stoppedByFailure`, which the dock, the computed Outcome and the harness read), tool-call assembly + argument validation incl. arrays/objects (toolCalls.js), the tool contract + executeToolCall (tools.js: run(args, { signal, focus, askUser }) → { data, checks, facts, choice }, cards(args), view, interactive; how every call ends — one ToolResult `{ resultStatus, args, data, checks, error, facts?, ms, cached, note, choice? }`, RESULT_STATUSES ok | refused | error | unknown_tool | skipped, decided by its constructors (executeToolCall, skippedCall over the closed SKIP_REASONS, unknownToolCall, repeatedCall, withNote, questionResult, toolResult; invariants checked, a TypeError otherwise), severityOf / ran, toolMessage and compactToolMessage (the bytes the model reads: ref, error, note, checks, data); method advice kept apart — a spec's `method` beside its description, a check's built with methodCheck — which the turn's method 'off' leaves out), the shape of each tool's data (dataShape.js: the notation of a spec's `dataShape` and its checker — the paths references name, never sent to the model; a tool's output and its dataShape change together, src/__tests__/toolDataShapes.test.js), tools over the run props (runTools.js), highlight_cards (viewTools.js), ask_user — a clarifying question the turn waits on, at most two per request (askUser.js; the card is components/QuestionCard.jsx), the questions the Workbench asks itself where the run data show a choice changes the result (clarify.js: the run's shell catalogue, context/shells.js, asking on its CN-margin reading; beforeTurn / beforeCall over tools' shellWindows), read_skill and the skills' prompt index (skills.js; tools may carry their own resultBudget and keep: true), the verification — "is this answer verified?" (verification/: `createVerification` → `record(step, show)` / `judge(text, …)`; THY-18's evidence gate over the claim catalogue CLAIMS (claims.js: a conclusion is sent back unless its analysis ran this turn and answered — a refused call backs none; under method 'off' in words that name no analysis, OFF_NUDGE / OFF_REFUSED_NUDGE), the checks on the answer over the facts catalogue FACTS (facts.js; a finding lowers the Outcome to 'not verified'), numbers by reference filled before anything is read, and an answer whose references name no value sent back once with what each path reaches (repair.js, the reference repair, `canRepair` on any reply, the last request too; never a near miss filled), the computed Outcome (verdict.js, `isAnalysis` the one definition of an analysis; outcome.js the model's Outcome line, its grade only as `claimed`), the reading code (reading.js, phrasings.js)), the reference store (references.js: tool messages carry a `ref`, the answer's {{r2.path}} are filled from the engine — the path written from the tool message's root, {{r2.data.path}}, names the same value (`MESSAGE_DATA_KEY`; no tool's data has a top-level `data` key, toolDataShapes.test.js) — and `explain(path)` says what a path that gives no value reaches; turnState fills the earlier segments with it, `turnReferences`), the turn reducer (turnState.js: the footer counts tool_end.analysis; each step keeps resultStatus, note and choice, and questionReply reads a question's state from them for the card and the screen reader)
    copilot/effects.js           the one list of tool effects (COPILOT_TOOL_EFFECTS: every Copilot tool by name — 'compute', 'view' or 'change'), effectOf / isChangeTool / toolsWithEffects; the dock reads its tools through it with every effect (DOCK_EFFECTS), the validation harness compute only (harness.js liveArmTools). A change tool asks the turn's approve port before it changes anything, runs with no time limit while its card waits, never from the cache, is not an analysis, and returns a `change` record (applied, declined, unchanged, stale) the step keeps and the model never reads (tools.js CHANGE_STATUSES); the turn offers one only with an approve port
    prompts/                     shared system prompt, the Copilot prompt + message builder (copilot.js: copilotSystemPrompt, buildCopilotMessages, HISTORY_MESSAGES = 8 memory messages; ANSWER_RULES, the dock's answer shape — the conclusion first, then at most five numbers, no field-by-field restating or tables unless asked — sent with the view tools only, so the validation's arms read their prompt unchanged), watchdog message builders (templates.js)
    watchdog/                    convergence heuristics (source of truth: every χ² term of the .log and their total, converged only when none still falls beyond 3 × its noise over the last tenth — `seriesTrend`, `judgeConvergence`, `chiSeries`; the user's rule, 2026-10-24) + LLM-narrated badge hook
    useAssistant.js              shared hook: settings, connection probe/auto-connect, run context
    useCopilot.js                the dock's adapter of the turn module: React state (turns, the live turn, the error), Stop, the question card (the ask-user port), the focus effects, the tools-unsupported models (passed to the turn as toolsEnabled), the history it hands the turn (turnHistory: only the questions asked under the current configKey), the configuration dividers (configurationBreaks), the runKey reset; describeTurn for the composer's status line and tool list; the context meter (`meter`: the live request, the next request, the last answer's peak, a refusal, the cost), Summarize and continue (`summarize`: earlier answers re-sent within SUMMARY_ANSWER_CHARS, no model call) and each answer's memory note (what its history drops or shortens)
    focus/                       the card-focus controller (focus.js: data-copilot-focus primary/secondary/running/preview on the host's [data-copilot-card], page switch + wait + scroll, cleared by a click outside the dock, a new question or a collapse) and card references in answers (cardRefs.js: `[label](card:<id>)`, `[[id]]`)
    components/                  CopilotChat (the dock: docked side panel ≥ 1080 × 541 (laptops, monitors, landscape tablets), else a bottom sheet; resizable, collapses to a rail with an unread dot, state in `rmc-llm-dock-v1`; dockLayout.js its pure size rules; owns the focus controller; Esc collapses) + connection bar, settings drawer (analyses switch; Changes: Ask first | Auto, the panel's state, never saved), CopilotView (Thinking panel, ToolStep cards with Show in <page>, QuestionCard, ChangeCard — a change's approval card: one line, the details behind "?", Apply / Decline, then how it went, with Undo once applied —, card chips, Outcome chip, live region; a long finished answer shows its lead with the rest behind Show details, answerParts.js), MarkdownMessage (never a raw {{…}}: referenceDisplay.js fills references from the turn's results while the text streams, holds back one still being written, and marks any other "number missing"; a number the model typed before its own reference shows once, copilot/echoedReferences.js, the dock's display only), WatchdogBadge
  ui/                            the UI kit — every shared look: ui.css (ui- classes, loaded once from main.jsx right after index.css) + thin components (Page, Card/CardHeader, ControlsBar/Control/Switch, Segmented, Pill/ToolButton/IconButton/PrimaryButton, Chip, StatRail/Stat/StatCard, Banner/Hint/EmptyState, InfoBadge, SaveMenu, the Problems section: Issues.jsx + issueStore.js); see ui/README.md
  components/
    AutoStogPage.jsx             Auto StoG tab (hidden in the shipped build: `SHOW_AUTO_STOG = false`) — pre-processing, fully client-side in BOTH runtimes and independent of the run folder: page-local S(Q) upload (± stog.inp) → grouped params (fieldsets with ? help) → worker auto-scale (+ rho0 self-consistency estimate when rho0 is empty) → readout + S(Q)/GK/D(r) plots → zip export. Does NOT call /api/scaling/* (those remain for API/CLI use)
    Dashboard.jsx                all-plots run dashboard; once the Copilot is open (`wantAssistantData`) it publishes its run (`onRunChange`: { files, structure, structurePath, hiddenPlots }) for useCopilotRun; in Flask mode its structure (/api/structure, basis included) is re-read on `dataEpoch`, the latest request's answer applied if its save matches the listing; both modes request every atom (up to 1 000 000) and reuse them for Options and cell repeats; a re-read of the save on screen that fails keeps the model, marked, and one that comes back short is asked for again as a failed read is; in Flask mode, with the Copilot open, it fetches every plot file's /api/plot/data (hidden ones included, the charted χ² log for its run's whole history) through plotDataCache.js and publishes the files with `plotData` / `parseError`, as a picked folder's; an xPDF card draws its G(r) error ribbon (grRibbon.js / GrRibbon.jsx: the band, the σ toggle, the caption whose ? help holds the reproduction residuals and tolerance, a failure also in the Problems section), its data asked for at `plotDataVersion` in Flask mode and attached by attachFtUncertainty on each parse round of a browser-loaded run
    ModelSummary.jsx             Model information + Detected SG cards (parse warning, move counters, tolerance ladder, Options for the limit, repeats and shared-site comparisons via `cellFold.js` `onlyKind` using the final place index and image when folded; a brick click selects, the `⤓ CIF · <group>` button under the title downloads the selected group's symmetry-averaged CIF)
    InteractivePlot.jsx          browser-native SVG plot renderer (hover, legend, drag-zoom; opt-in angle-axis/step options, legend={false} + actionsTarget to move Save into a card header, and `ribbon` {series, sigma, label}: a ±σ band under one series, inside the y range, in the legend, ± σ in the readout)
    AppFooter.jsx                the footer shared by the workspace pages (kit ui-footer class)
    FoldedCellPanel.jsx          Bond Geometry's folded unit cell with the detected bonds over the atom cloud: shaded tubes in their bond-role colours, one instanced mesh per window, elements outside the bonds faded (bondNetwork.js); the angle-range highlight drawn by share (angleHighlight.js), each triplet's angle a shaded wedge at its apex (angleArcs.js), the other bonds thin and grey
    angleArcs.js                 the highlight's angle wedges: one merged flat mesh (light fill, darker rim) in the angle plot's blue, each wedge at 0.35 of its shorter bond, opacity by share (vertex alpha), fewer segments on a software renderer
    bondTubes.js                 the folded cell's bond tubes: instanced capsules (caps pushed out in the shader so they stay round), Phong + darkened edges, ends BOND_END_GAP short of each site, per-bond radius/colour/opacity, optional fade with view depth; fewer segments, no MSAA on a software renderer
    StructurePage.jsx            KDE slice, Slab In Cell, Three.js 3D view  ← most complex component
    PcaKdePage.jsx               PCA Ellipsoid tab: site picker, ADP table, Three.js isosurface + ellipsoid + wall projections; unit-cell picker via SiteStructurePanel
    OrientationPage.jsx          Displacement Directions tab (the nav label; the code says "orientation"; own workspace page — not a PCA product): owns the options (top controls bar, PCA-page style; they open at `DIRECTION_DEFAULTS`, ν = 10 and smoothing 4×, with the engine's ν in the Auto choice's label, and stay as page state) and the two results (`useDirectionHistogram`) + the 3:6.5:6.5 equal-height grid (Axis views : sphere : SiteStructurePanel), height viewport-clamped for 16:9; an App `request` prop (a Copilot step's Show in) selects the step's site and resolution
    VolumeFitPage.jsx            Volume Fit tab, lazy-loaded, only for a run with a 3D diffuse volume (useRunVolumes.js in App): reads the pair when first shown, owns view/plane/slice/colour limits; VolumeMap.jsx is the canvas with its marks (docs/algorithms/volume-fit.md)
    BondGeometryPage.jsx        Bond Geometry tab (beside Atomic Density): Model information card (ModelSummary with showSymmetry={false}), the controls bar as a form (Enter computes), then a hero + right-column grid — the angle distribution (fixed 0–180° axis, step curve, no reference line — the axis says random = 1; KPI rail under its header, its coordination tile the engine's coordinationSummary) with the partial-g(r) window helper as its third tab (sin-corrected | density | g(r); the Copilot's `bond-windows` id is that tab panel, and a highlight on it or on `bond-angles` brings its tab forward, bondGeometryTabs.js) beside the folded-cell bond view; one colour system (element chips; BOND_COLORS in plotPalette.js for the A–B / B–C roles); empty/computing/stale/no-angles/error states inside the cards; compute-on-demand via useSiteCloud requestPca('triplets') → worker or /api/triplets; an App `request` prop (a Copilot step's Show in) fills the triplet and windows (`tripletInputsFromRequest`) and computes once the boxes hold exactly that request; the controller it registers while mounted (bondGeometryControl.js) is the one way the Copilot's change tool (set_bond_geometry) reads and sets the inputs: through the page's own setters, then Compute (compute() resolves with its outcome)
    OrientationView.jsx          renders display:contents → its two panels drop into the page grid: the Axis-views mini panel (three fixed-angle a/b/c | PC1/2/3 views, click to snap) and the sphere panel (flat-shaded Goldberg cells, amplitude relief, only the selected frame's axis rods, header Crystal|PCA toggle + Reset + Save, per-cell hover, colorbar + asymmetry/significance strip); draws `result` (the smoothed map) and prints every readout from `readout` (the raw histogram, `DirectionReadouts`; the peak ± its cell radius), never the drawn map's own peak
    SiteStructurePanel.jsx       clickable unit-cell site picker (thermal-ellipsoid markers, bonds, a/b/c gizmo) shared by the PCA Ellipsoid and Orientation pages; sized by UnitCellPanel.css (shared with FoldedCellPanel)
    sceneAxes.js                 shared axis palettes (PC tricolor, a/b/c) + triad/rod builders for every Three.js panel
    pageVisibility.js            isDisplayed(element): false inside a hidden workspace page; every Three.js panel's render loop draws nothing while its page is hidden; onceDisplayed(element, callback): when that page shows
    useSceneRenderer.js          the WebGL renderer of one 3D view (every Three.js panel gets its own here): open / close (dispose + forceContextLoss), `state` ok | lost | unavailable from the canvas's context events, `redraw` ("Draw again": a new scene, `build` in the panel's effect dependencies, then restoreCamera), assertDrawn (a save of a stopped view throws); LostView.jsx is the line and the button over the stage
    PlotViewer.jsx, FileExplorer.jsx   UNUSED — imported nowhere (PlotViewer's "Generate Frac_coord" button was the only UI caller of /api/convert/frac)
  workers/
    localStructureWorker.js      off-thread structureFromRmc6f for browser-parsed runs (a picked folder or the Demo, in either runtime) on the Dashboard, Atomic Density and Bond Geometry pages; maxPoints read as /api/structure reads it
    localKdeWorker.js            static-mode KDE worker (same kernel, decline rules, warnings and slab test as kde.py; GPU-or-CPU density map, contours); parity-tested against Python goldens (kdeParity.test.js ← tests/generate_kde_fixture.py)
    gpuKde.js                    WGSL compute-shader density map + shouldUseGpu heuristic + cached device init
    slabSelection.js             shared slab membership (isInSlab, SLAB_FACE_TOLERANCE), Miller-plane labels, the custom-slice frame (freePlaneBasis) and the /api/kde/slice orientation query that carries it (kdeSliceQuery: ux..vz, so Flask draws in the page's frame), kernel σ and slab thickness in Å — pure, used by the KDE worker and StructurePage
    pcaKde.js                    static-mode PCA-KDE engine (JS port of pca_kde.py): 3×3 Jacobi eigensolver, per-site clouds, separable volume + projections; the site table parity-tested against the generated Python golden (pcaSitesParity.test.js ← tests/generate_pca_sites_fixture.py)
    autoScale.js                 static-mode Auto StoG engine (JS port of scaling.py + transforms.py + stog parsers + Faber-Ziman); parity-tested against Python goldens (autoScale.test.js)
    autoScaleWorker.js           off-thread runner for autoScale.js (transferable buffers); runAutoScaleJob() is the testable core
    requestGuards.js             Flask-boundary rules for every worker: requestNumber() (= app._number), assertFiniteResult() (= _strict_result_response), requestObject() (null message → error); `ANALYSIS_ROUTES` (kind → Flask route, the analysis seam's one kind table: requestAnalysis routes by it, the PCA worker accepts its keys) + `analysisRoute(kind)`
    orientation.js               static-mode displacement-orientation engine (JS port of orientation.py: Goldberg hex+pentagon sphere tiling, solid-angle histogram); parity-tested against the generated Python golden (orientationParity.test.js ← tests/generate_orientation_fixture.py); the audit's rules in orientationFixes.test.js (incl. JS regularizedGamma/normalQuantile pinned to scipy)
    triplets.js                  static-mode bond-angle engine (port of triplets.py; parity-tested against Python goldens in triplets_fixture.json — regenerate with tests/generate_triplets_fixture.py)
    clusters.js                  static-mode cluster-distortion engine (port of clusters.py, its verdict and the split rule `isSplitSite` included; parity-tested against Python goldens in clusters_fixture.json — regenerate with `PYTHONPATH=. python tests/generate_clusters_fixture.py`, which refuses a case where a decided statistic sits within 1e-6 of its threshold)
    modulations.js               static-mode displacement-modulation engine (port of modulations.py and site_waves.py, a separable DFT for fftn, its verdict and σ (`zoneBoundarySigma`, `generalModeSigma`, `isLongWave`; the independent-cell null `independentCellNull` with its own n × n Jacobi eigenvalues and `nullTail`), diffuse order (`diffuseOrder`) and polarisations (`modePolarisation`, `elementSpectrum`; pcaKde.js's Jacobi eigensolver) included; parity-tested in modulations_fixture.json — regenerate with `PYTHONPATH=. python tests/generate_modulations_fixture.py`)
    distortion.js                static-mode polyhedral-distortion engine (port of distortion.py over triplets.js's exported `neighborBonds`; parity-tested in distortion_fixture.json, refusals' messages included — regenerate with `PYTHONPATH=. python tests/generate_distortion_fixture.py`, which refuses a bond within 1e-7 Å of a window bound or an octahedron whose trans matchings tie within 1e-6°; `tests/test_distortion_fixture.py` fails when it is stale)
    pcaKdeWorker.js              static-mode PCA-KDE worker (parses clouds once — each site keeps its atoms' cell indices — and answers 'sites'/'kde'/'orientation'/'triplets'/'clusters'/'modulations'/'distortion' requests off-thread; 'distortion' reads the average-structure basis of the same text through structureFromRmc6f, cached with the clouds by full text and clustering threshold); `inProcessEngine(source)`: the same handler in-thread behind requestAnalysis's interface (openRunFolder and the tests' engines)
    marchingCubes.js             isosurface extraction over a scalar field (Lorensen-Cline tables) for the Three.js KDE surface; `sampleFieldTrilinear` (NaN outside the grid — never clamp)
```

## Key conventions & gotchas

- **`z` / `dz` are fractions of the unit cube's projection range along the slice normal** at the
  API/slider boundary. They equal cell-edge fractions only for the `a`/`b`/`c` presets; for (111)
  the range is √3. The KDE works entirely in fractional coordinates: nothing in `kde.py` or
  `/api/kde/slice` converts to Ångström, and Å enter only at draw time (`StructurePage.jsx`,
  through `unitCell.unitVectors`). The real slab thickness is `dz·(|h|+|k|+|l|)·d_hkl`, printed on
  the map (`slabThicknessAngstrom()` in `workers/slabSelection.js`). Flask clamps `z` to [0, 1] and
  echoes the clamped value as `z` and `center`; `dz` is echoed as given (the page's sliders never
  leave that range, so the browser echoes its inputs). The Flask payload's
  `depth`/`depthThickness` are absolute depth-projection units. Keep
  that contract when touching KDE code (docs/algorithms/notation.md §3b).
- **Structure KDE: one kernel, one slab test, two runtimes.** `kde.py` (source of truth) and
  `localKdeWorker.js`/`gpuKde.js` draw the same kernel `H = bw²·C`, where `C` is the covariance of
  the slab's *source atoms* (one row per atom, periodic images excluded; `_source_atom_rows` /
  `makeSlab`). They decline the same slabs with the same `message` (`KDE_MESSAGES`,
  `COVARIANCE_CONDITION_LIMIT = 1e-10`) and attach the same `warnings`: `subgrid` (minor σ below
  half a grid step), and `unresolved` when the grid-summed linear density is below
  `UNRESOLVED_MASS_LIMIT = 1e-6`. An `unresolved` map is neither contoured nor painted. A kernel with
  σ below `KERNEL_MIN_SIGMA = 1e-10` (in-plane fractional units, e.g. `bw = 1e-200`) is not
  evaluated at all: both engines return the finite zero map with its kernel, flagged `subgrid` +
  `unresolved` (HTTP 200). Slab membership is `|d − z_c| ≤ dz/2 + SLAB_FACE_TOLERANCE (1e-9)` in
  `kde.py` and `workers/slabSelection.js`; the page's Slab-In-Cell highlight uses the same helper.
  `kde.py` evaluates through `_FixedCovarianceKDE`, a `scipy.stats.gaussian_kde` subclass that sets
  the covariance attributes of every SciPy release (`cho_cov` for ≥ 1.10, `inv_cov`/`_norm_factor`
  for older ones) and checks itself at construction. On a SciPy it cannot drive, it declines with the
  Python-only `engine` message rather than failing the request. `kdeParity.test.js` checks the
  worker against Python goldens: re-run `PYTHONPATH=. python tests/generate_kde_fixture.py` whenever
  `kde.py` changes. The kernel's shape follows the slab's site layout; that is a known, documented
  artefact (docs/algorithms/structure.md), not a bug to regularise away.
- **The G(r) error ribbon is RMCProfile's own transform, reproduced — or no ribbon.**
  (`ft_uncertainty.py` ⟷ `ftUncertainty.js`, docs/algorithms/run-dashboard.md, "The G(r) error
  ribbon".) RMCProfile writes `X_ray_exp_renorm` as Σ ΔQ·Q·(F_Expt + c)·sin(Qr): a rectangle rule, no
  2/π, no ρ₀, no Lorch, c its fitted offset; its F(Q)_Expt is the .dat's input file × the fitted
  scale s, box-convolved at the PDFpartials' last r under CONVOLVE, minus c. Both steps are proven on
  the run's own files before σ is used (the demo's G(r) to 1.5e-14 of max |G|; two local runs' F(Q)
  to 5e-15; `RMC_FT_TOLERANCE` = 1e-6). σ comes only from the input file's own third column, clean
  by `usable_sigma`'s rule, times s — never made up: none, or the file absent, and the panel says
  "F(Q) carries no uncertainties: …". The propagation is exact for the transform (the full
  covariance ½[P(r − r′) − P(r + r′)]; the ribbon its diagonal; the caption says the points are
  correlated) and leaves the box convolution out, checked exactly to change σ by < 1 %. A `failed`
  ribbon is a Problems row; an `unavailable` one only the caption. Change both engines together and
  regenerate `PYTHONPATH=. python tests/generate_ft_uncertainty_fixture.py`. `compare_fit` calls a
  G(r)'s residual feature above noise only against σ(r) (`ABOVE_NOISE_SIGMA` = 3), with the
  reproduction residual, the tolerance and the correlation in its `noise`, and says so when there is
  no σ(r).
- **Termination ripples: RMCProfile's model functions are established, not assumed**
  (`ripples.py` ⟷ `ripples.js`, docs/algorithms/run-dashboard.md, "Termination ripples"). An X-ray
  F(Q) fitted in r is compared through the same rectangle transform of the model F(Q) (matched); a
  neutron G(r) without `CONVOLVE` against the untruncated histogram (risk high: the box is asked to
  make the data's ripples); with `CONVOLVE :: Q_c` against the D-space sinc of $Q_c$ (matched only
  against data of that Q_max with no window; `unknown` when the run's files do not say how the data
  were transformed — never `low`). `tests/fixtures/rmcprofile_model_gr.json` (RMCProfile 6.9.0-rc.0 on
  a synthetic box) keeps CI on it. The engine decides (codes); `check_ripples` renders, and does not
  judge whether a given feature is a ripple (that work is on branch `wip/joint-fit`, not shipped).
  Change both engines together and regenerate `PYTHONPATH=. python tests/generate_ripples_fixture.py`.
  The tool is the dock's only: a compute tool added after the 0.8.0 live gate goes on
  `LIVE_ARM_EXCLUDED` (validation/harness.js) until a protocol bump gives it to the arms.
- **Rwp is `None`/`null` when it is undefined, never `0`.** `rwp()` exists twice — `parsers.py`
  (source of truth) and `browserData.js` (static-mode port) — and the two must agree exactly; keep
  them in sync. It sums only the points where *both* the observed and fitted columns are finite
  (a masked region reaches the readers as NaN). The observed column is the EXPERIMENT: RMCProfile
  writes (x, calculated, experimental), and `fit_rwp()`/`fitRwp()` pick the roles with
  `rwp_columns()`/`rwpColumns()` (a header naming exp/obs vs calc/rmc/fit wins, positional order
  otherwise). It returns the unavailable sentinel for the two degenerate cases: no such point, and a
  zero denominator. Neither is a fit quality, and `0` in that slot reads as a *perfect* one — the
  dashboard chip renders the sentinel as "—".
- **KDE fit is subsampled to 6000 slab points** (deterministic pseudo-random, to avoid RMC
  atom-order aliasing); the kernel is fitted to all the slab's source atoms, not the subsample.
  Static-mode KDE is a *visualization* path — the server-side SciPy path is the reference for
  publication values (below the cap the browser CPU branch matches it to 1e-6 of the peak).
- **GPU KDE must always degrade gracefully.** Missing `navigator.gpu`, no adapter, device/shader
  error, lost device, a non-finite read-back, or sub-threshold work all fall back to the CPU loop,
  which evaluates the same kernel in float64. GPU is used only when `grid*grid*samples >= 2_000_000`.
- **PCA-KDE is separable, not approximate.** `pca_kde.py` samples the 3D KDE on a grid aligned with
  the cloud's principal axes; with SciPy's `H = factor²·C` bandwidth, `C` and `H` are both diagonal
  in that frame, so the Gaussian factorizes into three 1D kernels and the volume is their tensor
  product (`N·3·grid` exponentials, contracted via BLAS, instead of `N·grid³`). The result equals
  `scipy.stats.gaussian_kde` to round-off — `tests/test_pca_kde.py` and the JS
  `pcaKde.test.js` both assert exact agreement against the full estimator. `pcaKde.js` is a straight
  port (a 3×3 Jacobi eigensolver with a relative stopping test stands in for `eigh`); keep the two in
  sync when touching either.
- **PCA displacement convention**: an atom's offset is `coords − cellIndices/supercell`, unwrapped
  over the *supercell* period about its own site's circular mean per axis (`o −= round(o − centre)`,
  `_circular_site_centres` / `circularMean`). Never fold about zero: that tears a site at x = ½ in a
  one-cell-thick box, or near x = 1 in a two-cell box, into halves a box edge apart. The offset is
  then mean-subtracted per reference site and mapped to Cartesian Å through the full supercell
  `latticeVectors`. Clouds pooled by element are meaningful because each site is already centred on
  its own average position. Pooling selects atoms by their OWN element (`atom_elements` /
  `atomElements`, also in the browser orientation histogram via `displacementCloud`), and a
  mixed-occupancy site is labelled by its majority species (ties to the alphabetically first) with
  `elementCounts` + `mixed`; the pages name it by its composition (`siteLabel.js`).
  A pooled cloud is **site-major** in both engines (sites by reference number, file order within a
  site — `displacement_cloud` stable-sorts the file's cell-by-cell rows), because above
  `MAX_PCA_FIT_POINTS` (20 000) the KDE fits the rows ONE draw picks by position:
  `fit_subsample_indices` ⟷ `fitSubsampleIndices` (mulberry32 seeded `seed mod 2³²`, a partial
  Fisher–Yates with `floor(u·(n−i))` in float64, the first `limit` positions sorted ascending). Keep
  the two bit-identical; `pca_kde_fixture.json` pins the stream, the indices and two above-cap volumes
  (regenerate with `PYTHONPATH=. python tests/generate_pca_kde_fixture.py`).
- **PCA statistics conventions (0.6.0)**: `nonGaussianity` is Mardia's multivariate excess kurtosis,
  (b₂ − 15)/5. It is rotation- and affine-invariant, and it equals the marginal κ of any elliptical
  distribution. A symmetric split site is NEGATIVE. Per-axis κ means something only where
  `axisResolved` holds (eigenvalue gap > 3 SE, `AXIS_RESOLUTION_SIGMAS`). A site with λ₁ <
  `ZERO_SPREAD_VARIANCE` (1e-8 Å², e.g. an `*AVERAGE.rmc6f`) is `zeroSpread`: its axes, anisotropy
  and κ are null and the KDE refuses it. `cubicBox` only sizes the display box (`boxHalfWidths`); the
  volume, mass, iso levels and PC walls are always sampled on the per-axis box. `_shape_statistics`
  (pca_kde.py) and `shapeStatistics` (pcaKde.js) are line-for-line ports; keep them in sync — the
  generated `pca_sites_fixture.json` holds every site row of both engines to one golden (regenerate
  with `PYTHONPATH=. python tests/generate_pca_sites_fixture.py`). The browser χ²₃ quantile is exact
  (`chiSquare3Quantile`).
- **Orientation histogram bins are hexes + exactly 12 pentagons, area-normalized.** A sphere cannot
  be tiled by hexagons alone (Euler), so `orientation.py` uses a Goldberg polyhedron (10ν²+2 cells)
  and divides every count by the cell's exact solid angle — never plot raw counts, or the 12
  pentagons print the icosahedron onto the map. `enhancement = 4π·density` is 1 for an isotropic
  site. `zScore` (and `peakZScore`) come from raw counts only (never after smoothing) and are
  *local, uncorrected* values, never significances. Every significance readout is a calibrated
  one-sided normal deviate, with tails floored at 1e-300: `peakSignificance` (exact Poisson tail of
  the peak cell's raw count, Šidák-corrected over all C cells), `mapSignificance` (Pearson's X²
  against a gamma matched to its exact multinomial mean, variance and skewness — not χ²_{C−1}, which
  is badly anti-conservative below ~0.1 atom per cell; `null` below `MAP_TEST_MIN_PAIRS` = 0.1
  expected coincident pairs), `antipodalAsymmetryZ` and `orientationAnisotropySignificance`
  (Bingham χ²₅); the legacy `significance` is an RMS z, not σ. The map is deliberately **never
  antipodally folded**: a +u/−u imbalance about the site mean (skewness from odd-order anharmonicity
  or unequally occupied opposite wells) is the signal the ellipsoid cannot show; a coherent
  off-centring shared by every copy moves the site mean and is invisible here. `antipodalAsymmetry`
  is tested against its exact inversion-symmetric null (per antipodal pair X ~ Bin(T, ½): `…Null` ±
  `…NullSd`, flag `antipodalAsymmetrySignificant` = z > 3). Exact Voronoi ties go through a
  centrosymmetric hemisphere fold and then to the lowest cell index (`ASSIGN_TIE_TOL`); tied peak
  cells go to the lowest index within `PEAK_TIE_RTOL = 1e-9`; neighbour/polygon cycles start at their
  smallest index. `recommended_frequency` floors to ≥ 12 points per cell. The peak cell is picked on
  the *smoothed* enhancement, so with smoothing on the peak's cell, direction and σ move with it:
  the Displacement Directions page reads every readout from a smoothing-0 request
  (`directionSettings.js`, plan item 2.5), smoothing only the map it draws; it opens at ν = 10,
  smoothed 4× (2026-10-24), and at Auto (`recommended_frequency`, the tool's tiling) the page,
  arm A (pinned there, protocol 2026-10-24.6) and analyze_displacement_directions read the same
  numbers. A cell names a direction only to within its size: both engines return the peak cell's
  circumscribed radius, `peakCellRadiusDeg` (the largest angle from its centre to its vertices, so
  every direction assigned to it lies within it: 37.38° at ν = 1, 19.35–20.91° at
  ν = 2); the tool and the page give the peak "± R°, the cell radius at ν = n", the tool calls a
  direction unresolved above `LOW_INDEX_CONE_DEG` (15°, `directionResolved`) and names no family
  then, and arm A+ takes PC1 there. The tool labels the peak (`directionTier`, the user's tiers,
  2026-10-24): a **finding** at ≥ 3σ unrounded, ≥ 1.2× isotropic and held at the neighbouring
  resolution (`neighbourFrequency`: ν − 1, ν + 1 at ν = 1; held = ≥ 3σ there with the two peaks on
  one axis within the two cells' radii, `directionHolds`), a **hint** at ≥ 3σ under 1.2×, at
  2.5–3σ or not held, **nothing** below 2.5σ; the answer check and arm A+ read the finding only. `workers/orientation.js` is
  a straight port: keep the two in sync, with the same construction order so cell indices agree. The
  values both engines must share live in ONE generated golden, never copied into the two suites:
  `orientation_fixture.json` (full payloads incl. demo-run sites, tie-family cells, neighbour
  checksums, the `recommendedFrequency` table, Pearson's null moments), checked by
  `orientationParity.test.js` in the browser and `tests/test_orientation_fixture.py` in Python.
  Regenerate it whenever the engine's output changes:
  `PYTHONPATH=. python tests/generate_orientation_fixture.py`. The site table (`site_ellipsoids` ↔
  `siteEllipsoids`) has its own: `PYTHONPATH=. python tests/generate_pca_sites_fixture.py` →
  `pca_sites_fixture.json` (`pcaSitesParity.test.js`, `tests/test_pca_sites_fixture.py`). Both
  compare by one rule (`goldenCompare.js` ↔ `tests/golden_compare.py`): integers, booleans and nulls
  exactly, other numbers to 1e-9 relative + 1e-12, p-values to 1e-9 relative, eigenvector sets
  eigenspace by eigenspace (a degenerate one by its projector).
- **Principal axes in the crystal frame: angles are Cartesian, `[u v w]` is fractional.** The PCA
  axes and the unit-cell vectors live in the same Cartesian basis, so ∠a/∠b/∠c (`pcaCrystalFrame.js`)
  are honest angles between directions for any cell, oblique included. `[u v w] = M⁻ᵀ·axis` is a
  *direct-lattice* direction — in an oblique cell it is NOT normal to the like-indexed (h k l) plane,
  so never present it as one. An eigenvector's sign is arbitrary, so a direction and its negative are
  the same axis: `crystalOrientationRows` picks the sense that makes the closest crystal axis acute,
  and the PCA Ellipsoid table shows that representative.
- **Render failures.** Each `IssueScope` and the Copilot panel have a `RetryBoundary`
  (`ui/Issues.jsx`). The shared React class lives in `llm/ui/ErrorBoundary.jsx` so the Copilot
  can also guard each answer and Outcome note without importing the host. A failed page retries
  on **Load**, **Try again** or a change in its data. If the Dashboard or PCA page fails, App drops
  what it published and ignores its old callback. A failed panel loses its conversation.
- **Errors are never silent: the Problems section.** Each working page lists every error and
  warning on it in one compact section at its top (`PageIssues`, kit `ui-issues`; App.jsx wraps the
  app in `IssueStoreProvider`, each page in `IssueScope`, and places the section above the Auto StoG
  page, which cannot place it itself). Report with `useIssue` (a condition), `useIssueSet` (a list) or
  `useReportIssue` (a one-off failure, until the same action succeeds, it is dismissed, or another
  run opens) — never with a page-level danger/caution banner, and never by swallowing a rejection.
  `SaveMenu` lists every failed figure save; `IssueWatcher` lists any uncaught error or rejected
  promise on the page on screen. Nothing renders when a page has no problem. Cards may keep their
  own state cue (a failed chart, a 3D error badge, the Bond prompt); the section is the full list.
  `ui/__tests__/issues.test.jsx` pins the store, the section and the watcher.
- **One element-colour map per model.** Every page that draws atoms calls
  `buildElementColors(elements, counts)` with the model's full species list and whole-model atom
  counts (`structure.elementCounts`, or `speciesCounts(sites.sites)` on the site pages), so an element
  has one colour everywhere. Never colour atoms from `ELEMENT_COLORS` directly or from a partial
  element list (a slab, a filter): the separation step depends on the whole set.
  `atomColors.test.js` pins the thresholds, the abundance rule and cross-page agreement on the demo.
- **`StructurePage.jsx` canvases render conditionally** (`{structure && (...)}`). Effects that attach
  listeners to those canvases must depend on `structure` (or the canvas ref), not `[]` — otherwise
  they run at mount before the canvas exists and never attach. (This was the slab-drag bug, fixed
  2026-06-21.)
- **Slab In Cell drag**: cursor→slice mapping inverts the 2D plane projection in `makePlaneMapper`
  (`invert()`); the band geometry is published each render into `slabGeometryRef` for the pointer
  handlers. Drag updates `zCenter` live.
- **Three.js atom palette** is a Nature-style scheme; each element gets a distinct color shared by
  the slab and 3D views via a legend above them. Every Three.js view calls
  `renderer.forceContextLoss()` after `dispose()` on teardown, so rebuilds and remounts do not pile
  up WebGL contexts.
- **rho0 self-consistency is criteria concordance, not a new fit.** The density-limit amplitude
  depends on rho0 (C2 rows scale with `-4·pi·rho0·r`) — degenerate with the scale from low-r alone;
  the Q→0 Faber-Ziman amplitude does not (needs only ⟨b²⟩ + the measured level). `estimate_rho0`
  (scaling.py, JS port in `autoScale.js` — keep in sync) root-finds
  `a_fz/a_density(rho0) = 1` by fixed-point iteration. It REQUIRES a composition, confines rho0 to
  `RHO0_PHYSICAL_RANGE` = [0.005, 0.25] Å⁻³ and accepts a concordant root only where
  `density_limit_satisfied` holds (else `converged=False` with a `reason` — and `stopped` when a trial
  density could not be fitted — which the CLI and page quote when they refuse it). Both engines run
  the same deterministic iteration (since 0.6.0 the JS auto loop filters with the same S(0) target as
  Python), so the iterated rho0 agrees to round-off: `autoScale.test.js` asserts 1e-10 relative with
  `converged`/`iterations` equal (measured ≤ 1e-13 on the parity fixture).
- **Auto StoG first shell and low-r enforcement.** `detect_first_peak_onset` returns the FIRST
  coordination shell (smallest r, either sign: inverted negative-b shells such as Ti–O or Mn–Sn
  count), not the strongest |g| feature; a flank that reaches the search start is not a shell.
  Without `r0`/`r_fit_max`, `autoscale` locates the density-limit window from two trial fits
  (`START_WINDOW_WIDTHS`) and refits on [lo, onset − 0.25]; a candidate onset is accepted only when
  its own refit re-detects it (±0.15 Å, at most `MAX_WINDOW_REFITS` = 4 refits), and `r0_detected`
  is the onset the window was built from, so the window top is always `r0_detected − 0.25`. It
  raises instead of fitting across a first shell that starts within ~0.55 Å of `r_cutoff` (bonds
  < ~1.75 Å at the default 1.0 need a lower `r_cutoff`), when no shell can be confirmed, and when a
  refit gives a ≤ 0 — a fit with a non-physical scale or a window across the first shell is never
  returned. The automatic enforcement cutoff is `auto_enforcement_cutoff` = min(foot, anchor − 0.25)
  with anchor = min(detected onset, given r0) — never the onset itself (that zeroed 6–9 % of the
  first shell) and never above a given r0. `scaling._place_low_r_window` ↔ `autoScale.js
  placeLowRWindow` and `first_shell_candidates` ↔ `firstShellCandidates` are straight ports: keep
  `autoScale.js` in exact parity (fixture `expected.detector|window|enforcement`) and regenerate with
  `PYTHONPATH=. python tests/generate_autoscale_fixture.py` from a worktree (without it the editable
  install imports the main checkout). The real-data sweep regression is opt-in:
  `RMC_TOOLKITS_FULL_SWEEP=1 python -m unittest tests.test_stog_a_placement` (~2–5 min).
- **Huber IRLS scales rows by √w** in `_solve_affine` and `fz_limit_fit` (and their JS twins), so the
  fixed point is Huber's M-estimator (c = 1.345); `a_fz_rel_se` is its sandwich standard error.
  Before 0.6.0 rows were scaled by w (a redescending estimator). `a_fz_reliable = True` is necessary,
  not sufficient.
- **Classic-named Auto StoG outputs follow the Fortran conventions.** `scale.gr` / `<stem>.gr` hold
  the unfiltered g(r) (≈1 at large r), and `scale_ft.gr` / `<stem>_ft.gr` hold g_filtered(r) plus a
  third column r·[g−1]. Only the `_rmc` files are Keen G_K / D / F_K. Before 0.6.0 they held g−1 and
  4πρ0 r(g−1).
- **⟨b⟩² and ⟨b²⟩ come from one source.** `scaling_cli.resolve_coefficients` (CLI + API) and JS
  `resolveCoefficients` (page) pair a composition's ⟨b²⟩ only with an agreeing ⟨b⟩² (within 2 %);
  the CLI prints its warnings and `/api/scaling/*` return them as `warnings`. `ScalingConfig` /
  `makeConfig` reject ⟨b²⟩ < ⟨b⟩² (S(0) > 0).
- **Q order and failed fits.** `crop_sq` / `cropSq` drop non-finite rows, sort to ascending Q and
  raise on duplicate or overlapping Q (concatenated banks). The public transforms raise on
  non-increasing grids. An auto fit with a ≤ 0 carries `fit_failure`, is never converged, and is
  never written (CLI `refuse_failed_fit`, /api/scaling/run, page worker). Despike runs once, and
  `n_despiked` is the true count.
- **One shell reading per pair, per run** (architecture candidate #6, 2026-10-19). The first
  coordination shell of every pair in the partials file is read once, in
  `src/llm/context/shells.js` (`shellCatalogue`), and every reader takes it from there: the
  context's `pair_correlations`, `find_gr_peaks` (its `peaks_A` stay the caller's display below
  `r_max`; the shell block does not depend on it), the clarifier, the verification (its evidence
  gate's finite clusters, `clusterElementsOf`; its answer checks, `cnMatches`),
  `compute_bond_angles`' refusal (`windowCut`) and arm A+'s cluster windows and Jahn–Teller split.
  One rule per quantity: peaks below 8 Å, the closing minimum to max(8, r₁ + 3) Å; windows rounded
  to 0.01 Å and each CN integrated (trapezoid of the linear interpolant) over exactly the window
  quoted with it; the first peak alone only with ≥ 2 resolved peaks, to the minimum of the
  smoothed g between the first two (approved 2026-10-19; never r ± FWHM, which overcounted into
  the second peak: the Demo's Ta–Se 3.86 → 3.25); separation on `SEPARATION_G_FRACTION` (2 %), the
  constraint pile-up on its own `CONSTRAINT_LIMIT_FRACTION` (5 % of the peak at the cut: the peak is
  constraint-limited, nothing on its low-r side is interpreted; the user's rule, 2026-10-24; one
  fraction for both until then; the old FWHM edge clause is gone). A joined shell's split
  (plan item 4.2): parts cut at each inter-peak minimum (2 + 2 + 2 keeps three), CNs summing to the
  shell's, long − short = the last part's r²g mean − the first's ± the configuration's sampling
  error, counts in the direction the join decided; only joined shells (a deep trough between the
  parts) have one — `find_gr_peaks`' `first_shell.split`, and arm A+'s Jahn–Teller magnitude. What left each reader:
  runTools.js its pile-up/overlap constants, r + 3 range and CN glue; clarify.js
  `buildShellCatalog`, its trapezoid and CN-change constants; pairCorrelations.js `firstShell`,
  `extractPeaks`, `elementDensity`, `gJustAbove` and `PAIR_FLAG_FRACTION` (now shells.js);
  armA.js its own `firstShell`; copilotTools.js `MODAL_COORDINATION_SHARE`,
  `UNBONDED_APEX_FRACTION` and its modal-share arithmetic (the engines' `coordinationSummary`).
  One cut rule (approved by the user, 2026-10-19; protocol 2026-10-19.18): `windowCut` — a window
  that meets its shell is cut when it holds fewer partner atoms than the whole shell by ≥
  max(0.5, 15 % of its CN), whatever its coordination counts, which decide only where the run reads
  no shell to compare (no partials, no closed shell, no density, a window apart from the first
  shell). The clarifier asks on it and `compute_bond_angles` refuses on it, so they agree on every
  window (`validation/run.js shell-cuts` shows them beside the old counts rule; 15 of the 149
  record windows changed verdict). Since the skill fact sync the coordination-shells skill states
  this rule (the counts as its fallback) and the Demo's first peak as the catalogue reads it
  (2.21–2.65 Å, 3.25), both bound by the skill lint. `shellReading.test.js` checks every reader
  against the catalogue on the Demo and the dev cases.
- **One verification module: "is this answer verified?"** (architecture candidate #4,
  2026-10-19). `src/llm/copilot/verification/` holds the evidence gate, the checks on the answer,
  numbers by reference and the computed Outcome behind one factory and two operations:
  `createVerification({ context, catalog, offered, phrasings, maxSendBacks, method })`,
  `record(step, show)` once per tool step (refs r1, r2, … in record order, none for a step with an
  error, whose facts are dropped; `show(ref)` builds the tool message and the ref resolves to
  exactly its data) and `judge(text, { canSendBack, rounds, stoppedBy, cut })` → `{ sendBack }`,
  `{ done }` or null (blank text with no answer standing). judge's order is fixed inside: fill the
  references (`{{ctx}}` from the shown context), decide a send-back on the FILLED text (needs
  `canSendBack`, an unmet claim not sent back yet, fewer than `maxSendBacks` = 2), run the checks,
  add the unfilled-reference and missing-evidence findings, compute the Outcome. One verification
  serves one turn: record or judge after `done` throws. The internals are data: CLAIMS
  (`claims.js`, send-back order: what, scope 'run' | 'always', phrasings, `backedBy` through
  `anyOf` / `firstOffered` / `allOf`, prompt) and FACTS (`facts.js`, check order: from, shape in the
  dataShape notation, reads, contradicts; `lowering` has none yet; the user's two rules of 2026-10-24:
  `long-wave` in the modulation row — order claimed at a box-scale q, every |q_i| ≤ the engine's
  `long_wave_q` — and `single-configuration`, the `distribution` row — a distribution's numbers quoted
  without saying they come from one configuration). EVIDENCE_RULES stays written by
  hand; `verificationCatalogue.test.js` binds it to CLAIMS byte for byte (`evidenceSentence`) and
  pins what it does not say (`promptGaps`). What left: `evidence.js` and `answerAudit.js` (gone);
  `verdict.js`, `outcome.js`, `contextAuditFacts` and `shownContext` (moved inside); the loop's
  `auditContext` / `evidence` / `referenceContext`, its reference store, step log, facts and gate
  state, `ranCalls` and `finish`; `DEFAULT_LIMITS.maxEvidenceGates` (now `DEFAULT_MAX_SEND_BACKS`;
  `config.limits.maxEvidenceGates` still sets it, and the run policy states it, `TURN_LIMITS`);
  `references.js` lost its unused `add`. The app's catalogue reads prose only: the verdict schema's
  words are the harness's (`validation/verdict.js` `VERDICT_PHRASINGS`, the turn's
  `config.phrasings`). The dock footer counts `tool_end.analysis` (`isAnalysis`), as the Outcome
  does. Tests at the interface: `verification.test.js`, `answerChecks.test.js`;
  `verificationFacts.test.js` checks the real tools' facts on the Demo against FACTS.
  The interview answer checks (2026-10-24, approved by the user) add, for coordination-shells: the
  coordination row's window check (every CN or bond angle carries its window in Å; `windowsIn`),
  its reading of "n A per B" and of a clause stating the whole shell's window; the polyhedra row in
  CLAIMS (distorted polyhedra: `polyhedral_distortion` where the run offers it, else
  `analyze_clusters`; EVIDENCE_RULES says so), and `anyOf` asking for the first analysis the turn
  offers; for local-symmetry: the groups row's subgroup check (a group–subgroup relation against the
  ladder's comparable counts — index |G|/|H| in the cell, t / k from the translations per cell and the
  point group — or the point groups alone, `pointGroups.js` `isPointSubgroup` /
  `pointGroupOfSymbol`) and the modulation row's cell-doubling check (a doubling the box, the
  context's supercell, is odd along, or along axes no ordered zone-boundary point doubles).
- **One turn policy: what ends a turn** (architecture candidate #10, 2026-10-19).
  `src/llm/copilot/turnPolicy.js` owns every counter that ends a turn and the order of the steps:
  `createTurnPolicy({ limits: { maxRounds, maxTurnMs, maxNoProgressRounds }, clock, tools, judge })`
  → `next(event)`, the events `start { waitedMs }`, `reply { text, calls, looped, cut }`,
  `round { progressed, waitedMs }` and `no_tools`, the steps `ask { round, why, toolChoice, retry,
  notes, sendBack }`, `run` and `end { done, say }`. The turn starts when the policy is created (a
  Workbench question before the first request is `start`'s wait); turn time is read at most once
  per event, never in round 0. The policy decides when (a send-back only with tools on, before the
  last request and with time left; the `stoppedBy` an answer is judged under; the withdrawn answer
  stands, judged with `canSendBack` false; the judge never gets blank text), the verification what
  (and its own send-back cap). It builds the one `done` shape on every path: `{ type, text, rawText,
  outcome, rounds, stoppedBy, cut, reason, audit, references, gates }` (the empty-final Outcome keeps
  only status, note and body). `STOPPED_BY` is the one set of endings (answer, max_rounds,
  no_progress, empty, stopped, error: `cutShort` and the dock's note) and `stoppedByFailure` maps a
  thrown turn ('stopped' for an AbortError, else 'error', a stall included): turn.js puts it on
  `stopped` / `failed`, `useCopilot` closes a turn on it, `CopilotView` shows the row's note,
  `verdict.js` reads `cutShort`, and the harness records `record.stopped_by` from every terminal
  event (`record.final` unchanged; no protocol bump). What left: the loop's rounds, startedAt,
  waitedMs total, noProgressRounds, stalled, emptyNudges, warmer, finalNoted and why, both
  turn-time tests, the stoppedBy derivation and the two inline `done` literals (EMPTY_FINAL,
  EMPTY_STALLED, EMPTY_REASONS, emptyNudge, noProgressNote and the toolBudgetNote import moved
  verbatim); `CopilotView`'s STOP_NOTES; the dock's and verdict.js's inline endings. Still the
  loop's: `maxCallsPerRound` and `maxQuestions` (they refuse a call, never end a turn) and
  `DEFAULT_LIMITS`. Tests: `turnPolicy.test.js` (rows of events → steps) and
  `src/__tests__/turnEndings.test.jsx` (every ending through the dock and the harness alike).
- **How a call ends is the tool contract's; the event stream is the transcript** (architecture
  candidate #11, 2026-10-19). Every call ends as one ToolResult (`src/llm/copilot/tools.js`):
  `resultStatus` is one of RESULT_STATUSES — `ok`, `refused` (the tool's own `fail` check, no
  error: it ran and counts as an analysis, but backs no claim — the user's decision A5, 2026-10-24:
  the gate sends the claim back, a window cut with both fixes), `error`, `unknown_tool`, `skipped` (the
  loop's refusals: SKIP_REASONS `call_limit`, `one_question`, `question_limit`) — beside `note` (the
  app's, sent with the result; a Workbench question's is the text the model read in its place) and
  `choice` (a question the user answered: `{ source, index, confirmed }`, `confirmed` the clarifier
  choice's flag, never its label). The constructors check the invariants (an error exactly for
  `error` / `unknown_tool` / `skipped`, with no data, ref or facts; a fail check exactly for
  `refused`; a repeat only of `ok` / `refused`; a choice only on `ok`) and throw a TypeError. The
  loop forwards the result as `tool_end` and records it with the verification (`record` takes the
  ToolResult with the tool's name and kind; `executed` is `ran`, `status` is `severityOf`): no
  other module re-derives a status from an error's text or a data field. The dock (`turnState`,
  `QuestionCard`, `CopilotView`, `ToolStep`) and the harness (each record step's `result_status`,
  `note`, `choice`, `ref`, `analysis`; `safety` read from the status, `refused_calls` added; a step
  running at a stop listed as stopped) read the same events. The tool message is
  `toolMessage(result)`: its bytes depend only on the ref, the error, the note, the checks and the
  data, in that order — never the status or the choice. Pins:
  `src/__tests__/modelVisible/toolMessages.test.js` (every tool message no other snapshot covers,
  raw), `validation/__tests__/__snapshots__/records/` (the scripted runs' records, the added keys
  left out), `tools.test.js` (every status and the invariant table) and
  `src/__tests__/toolOutcomes.test.jsx` (one turn reaching every status through the dock and the
  harness: the drift list). Protocol 2026-10-19.13 took the two stricter readings the transcript
  made possible: "asked before" in `unsafe_actions` counts only a question that reached the user,
  and number provenance credits only what the model was told (never a Workbench question's card).
- **Triplets constants are mirrored.** `APP_MAX_ANGLES` (5×10⁷), `EDGE_SNAP_DEG` and `WINDOW_TOL`
  (both 1e-9) exist in both `rmc_toolkits/triplets.py` and `workers/triplets.js` and are pinned
  equal through `triplets_fixture.json`. Regenerate the fixture with
  `PYTHONPATH=. python tests/generate_triplets_fixture.py` — run as a script it otherwise imports
  whichever `rmc_toolkits` is installed (e.g. an editable install of another checkout). When A and C
  are the same element each physical triplet counts once (one bond in each window, either
  assignment). `lengths12.count` / `lengths23.count` (CLI `bond12_count`) are B-centred (2× the
  bonds when the end element is the central one); `lengths12/23.uniqueBonds` (CLI
  `unique_bonds12/23`) count each bond once. The budget bounds the
  angles formed, not the n² candidate pairs of an A = C request with distinct windows.
- **The cluster and modulation engines decide; the tools render.** `cluster_distortion` and
  `displacement_modulations` (and `workers/clusters.js` / `workers/modulations.js`) return their own
  verdicts: Findings `{answer, because, evidence}` (clusters; Evidence records whose `clears` is
  recomputable from the record) and, for Fourier rows, each tested point's `sigma` / `ordered` /
  `because` / `bar` with each element's `{cellDoubling, generalOrder, longWave}`. They are read from
  the unrounded statistics by mirrored constants, echoed in the payload (`CLUSTER_RULES`,
  `MODULATION_RULES`). A null `answer` means the question is inapplicable, undefined or only
  partly tested (`staticDistortion` on shared sites). The evidence gives the bar used and
  every number is finite or null (σ = +∞ is `SIGMA_MAX` = 40, −∞ is null). `analyze_clusters` /
  `analyze_modulations` only shape the data and say each finding through `patternText` on shared-site waves (grouping `too_long` by element) and otherwise their sentence tables (an
  entry for every `because`, checked by a test); arm A+ maps the answers to claims. The split rule
  (`isSplitSite`) lives in the cluster engine and `list_sites` imports it. Change a rule in both
  engines, regenerate both fixtures (their generators refuse a case where a decided statistic sits
  within 1e-6 of its threshold), and keep the model-visible snapshots unchanged unless the change
  is approved (docs/algorithms/ai-assistant.md, Steps 18–19).
- **One `.rmc6f` atom-line grammar in both runtimes** (parsers.py ⟷ rmc6f.js): `id element [label]`
  then exactly 7 (`x y z ref cx cy cz`) or 3 (coords-only) fields, validated (Fortran `D` exponents,
  cell indices inside the supercell, any Atoms-marker spelling, bare-CR files); non-finite lines are
  skipped and counted; the count is compared with the header's `Number of atoms:`
  (`Rmc6fParseReport` / `report`, surfaced as `parseWarning` by /api/structure, /api/pca/sites,
  /api/pca/orientation, /api/triplets, /api/convert/frac and the workers; /api/pca/kde has none).
  Element tokens are capitalized alike (`SE` → `Se`).
  `iter_rmc6f_atoms` yields full-layout atoms by default; position-only consumers (KDE loader,
  triplets loader, /api/structure) pass `include_coords_only=True`. Zero parseable atoms is an error
  naming what was found (HTTP 400). The committed demo run is exercised by
  `tests/test_parsers_demo_run.py` and `__tests__/demoRun.test.js`; coords-only parity by
  `rmc6f_coords_only_fixture.json` (`tests/generate_coords_only_fixture.py`); Flask ⟷ browser plot
  parity by `__tests__/fixtures/plot_parity_fixture.json` (regenerate with
  `python tests/generate_plot_parity_fixture.py`).
- **One run-folder rule.** Which `.rmc6f` a folder means is `parsers.find_run_configuration()` —
  used by the backend's `_find_rmc6f()` and the `rmc-triplets` CLI — and `chooseStructureFile()` in
  the browser: the configuration a run output names (by priority, then lower-cased name), else the
  first by name; 0-byte / marker-less candidates never hide a usable one; ties break in code-point
  order in both runtimes.
  In a picked folder, the browser prefers the shallowest folder in both cases.
- **One average-structure basis in both runtimes** (structure_basis.py ⟷ browserData.js
  `structureFromRmc6f`): one row per reference number, sorted by it,
  `{el, referenceNumber, frac, dispA, count, elementCounts, mean, covFrac}` — `frac` the per-axis
  circular mean of each copy's unit-cell fraction `((x·N) % 1 + 1) % 1`, offsets wrapped by
  `Math.round`'s rule (ties towards +∞: `_round_half_up`), `mean` the arithmetic mean unwrapped
  about `frac`, `covFrac` the population covariance (÷ n, diagonal floored at 0), `dispA` through
  the full metric, `el` the most numerous real element (ties to the code-point first symbol,
  Va only if alone). Positions, moments, raw counts, distortion and PCA keep Va as a species.
  Coords-only atoms are left out (`[]` for a coords-only file). Python takes the browser's
  floating-point steps in its order (file order through `bincount`), so the two agree to ~1e-16;
  `structure_basis_fixture.json` holds them to 1e-12, and the server's demo basis to the browser's
  ladder, orbits and CIF byte for byte. Change both together and regenerate with
  `PYTHONPATH=. python tests/generate_structure_basis_fixture.py`. `/api/structure` returns it from
  the same read, so the Detected SG card, its CIF and the Copilot's symmetry tools exist for a
  server folder. Above `MAX_BASIS_SITES` (= `MAX_SYMMETRY_SITES` = 2000, pinned in both suites)
  it sends `basis: null` + `basisOmitted: {sites, cap}`, and `analyseSymmetry` turns that count
  into the browser's own "not analysed" description, so the card, the Copilot's symmetry and its
  two (refusing) symmetry tools match a browser-loaded copy (`structureBasisCap.test.jsx`). Not
  sent without the rows: the noise floor (the browser's comes from `dispA`/√copies, null for
  one-copy sites) and `analyze_displacement_directions`' pooled-site count.
- **Backend parameters and caches.** Every numeric query/JSON parameter goes through `_number()` in
  `app.py`: it must be finite, integral where required, and inside its per-parameter range, and a
  violation is a ValueError → HTTP 400 in every route. Every parsed-file cache is a `_FileCache`
  keyed on `_file_signature()`, never `st_mtime` alone. docs/REFERENCE.md lists every route with its
  ranges; update it when you add a route (tests/test_backend_contract.py enforces this).
- **One request contract for the analysis adapters.** `requestAnalysis` (useSiteCloud.js) is the
  seam; its adapters are a worker (pcaKdeWorker), Flask, and `inProcessEngine` (pcaKdeWorker.js,
  Node and tests). What each kind accepts and refuses is one hand-written fixture,
  `src/__tests__/fixtures/analysis_requests.json` (the 128-atom configuration, the routes, each
  numeric parameter's `limits` with the Copilot tool property that sends it, and the cases),
  replayed on the worker and in-process adapters by `analysisRequests.test.js` and on Flask by
  `tests/test_analysis_requests.py`; `test_backend_contract.py` checks every limit is in its
  REFERENCE.md row. The caps stay where they are (app.py, the worker and engines, the tool-schema
  literals): every copy is checked against the fixture, so change a cap in all of them and in the
  fixture together. A case where the adapters still differ is `{flask, worker}` with a `kept`
  reason, and their number is fixed in the JS test (8 outcomes, 10 names, 1 read by the worker
  only): a new difference shows in review. Cancel: an aborted signal rejects with AbortError on
  every adapter; whether the computation stops is the adapter's (the Copilot's worker is
  terminated by useCopilotRun, the pages' shared worker never gets a signal, a Flask route and the
  in-process handler compute to their end).
- **Non-finite numbers: data series → `null`, computed results → 400.** `app.py` installs
  `StrictJSONProvider`: a NaN in a parsed data series (a masked CSV region, a NaN log row) reaches the
  browser as JSON `null` (`allow_nan=False` guards every response), and the frontend treats null as a
  gap (`plotDomain.js` `nearestFiniteIndex` / `plotPayloadError`). A KDE-slice, PCA-KDE or
  orientation *result* that comes out NaN/Infinity for finite but extreme parameters is refused with
  HTTP 400 by `_strict_result_response()`, which runs the stdlib encoder with `allow_nan=False`
  itself, so it does not depend on the installed provider; the scaling routes do the same through
  `_require_finite_scaling()`, and `/api/structure` for its `basis` through `_require_finite_basis()`
  (its points stay data). Never send a computed result through the nulling path.
- **Flask-mode Live Data reloads the analysis pages in place.** `App.jsx` watches the `.rmc6f`
  signature in `/api/files` on every Load and every Live Data poll, and bumps `configEpoch` when it
  or the open model changes (a log can open another `.rmc6f`). App's own listing decides it, once per
  change (`modelFile.js` `serverConfiguration`; the open model from the listing, by the server's rule,
  corrected by the Dashboard's structure answer); only while App has none does one the Dashboard asked for
  itself count. A Load lists the folder once: App hands its listing to the Dashboard (`listing`). Both
  ask through `listFolder()` (`serverReads.js`), which drops a listing that a later one overtook. The Atomic Density, Bond Geometry, PCA Ellipsoid and Displacement Directions pages take
  it as a `dataEpoch` prop in the dependencies of their backend fetches (`useSiteCloud`'s
  `requestPca` and site table, the structure and partials requests). A server save keeps the site
  table visible during loading. Reading a new file in a picked folder clears the table, as does
  opening another run. The Copilot checks the structure and table against the listing's selected
  `modelSave` (path, modification time in nanoseconds and size) or against each other when the
  listing failed (`matchesSave` in `modelFile.js`). Atomic Density and Bond Geometry share
  `readServerStructure` in `serverReads.js`. Like the Dashboard they mark the previous model
  during a write (409 or short atom count). Bond Geometry withholds a conflicting table.
  Bond Geometry drops its computed distribution (never recomputed unasked).
  Healthy pages stay mounted (docs/algorithms/notation.md
  §3c). The Dashboard takes it too and re-reads its structure (its plots follow its own check, on the
  same Loads and polls): the model card, the
  Detected SG card and basis may keep a previous complete read, marked as such (`DashboardServerStructure.test.jsx`). The AI Copilot gets the configuration
  as `configKey` (`configEpoch` here; for a browser-loaded run, static-mode Live Data included,
  its open model's path and its `.rmc6f` files' signature,
  `configurationSignature`): a new one is not a new run, so the conversation stays on screen, but a
  divider ends the earlier answers ("New configuration saved — earlier answers were about the
  previous one") and the next question's history holds only the questions asked under the current
  configuration — the model never reads an answer about the previous one as current. The Detected
  SG pick (`useRunTolerance`) survives a save or a Load of the same run and returns to
  `DEFAULT_VIEW.toleranceA` when another run opens (`runKey`), so one run's pick never sets the
  next run's card or Copilot context (`__tests__/appStateLifecycle.test.jsx`). The card's cell
  repeats (`cellFold.js`) live in the same state and return to 1 × 1 × 1; the card and the Copilot
  fold the structure the page shows (App reads none itself), and `symmetrySites` reads the folded sites for
  questions and sampling noise. On primitive steps the displayed orbits index `symmetry.pooled`
  and `fileOrbits` retains the original site indices.
- **A brick's CIF is averaged, not idealized** (`averageStructure.js`, docs: run-dashboard.md Part C).
  Equal neighbours share one brick across cell changes. The bar shows the last count and
  `primitive` marks any use of pooled sites. The headline uses the selected tolerance.
  `brickCif` uses the lower edge in the selected cell plus 1e-6 Å, capped at half the
  interval for a primitive search. It reads the per-site `mean` / `covFrac` /
  `count` / `elementCounts` that `structureFromRmc6f` adds to each basis site (in Flask mode
  `/api/structure`'s `basis`, the same rows from `structure_basis.py`). The operations are
  made exact by the 2-cocycle average, the origin is put on the 1/48 grid, and then, for a named
  group, moved onto ITA's own origin (`itaOrigin.js`), the equivalent one nearest the `.rmc6f` origin
  (never along a polar axis). The CIF then lists ITA's operations, spells origin choice 2 (`:2`) and
  reads every Wyckoff letter exactly from the table; only a group with no standard cell keeps the grid
  origin with its own (authoritative) operations. `itaOperations.js` must stay equal to spglib's sets
  (`itaOperations.test.js`); regenerate the fixture with
  `PYTHONPATH=. python tests/generate_ita_operations_fixture.py` (spglib, dev only).
  Positions and U are averaged over each orbit and projected onto the site symmetry, so they are
  exact where the group fixes them and measured elsewhere. U is the pooled second moment about the
  symmetrized position (÷ N, unlike the PCA page's n − 1), so it includes any distortion the group
  averages away. The symmetry elements sit where the finder's least-squares translations put them.
  Export alone rechecks the expanded sites with their printed occupancies at 0.0005 Å.
  Higher symmetry goes in a header comment only. The selected group, cell and operations stay.
  `averageStructure.test.js` pins exactness and faithfulness for every case; keep it passing when
  touching the finder's operations, orbits or `setting`.
  Two things refuse the export with a message in the page's Problems section: operations that are
  not an exact closed group (a guard: the finder puts every rung to the same test, `exactGroup`, and
  reports no other), and atoms per cell that differ from the box's on any orbit or element
  (a split site merged or multiplied at a loose tolerance). `cifAtomCount.test.js` reads the files
  back with its own expander. The count uses the occupancies as printed (`cifWriter.js`
  `occupancyTexts`: four decimals; a site with an element below 0.01 prints more, and never a total
  above 1 unless the true one is). The check does not prove the structure right; never say it does.
- **What the Detected SG card's number rests on.** The finder and CIF both check closure
  with `exactGroup`. At each tolerance only a lower bound permits a primitive search.
  A numbered result must contain the bound's point group to replace it.
  A symbol or ITA number is accepted only when it belongs to the detected class and
  centring in a standard setting. Otherwise the card shows the crystal class, a "≥" lower bound,
  "undetermined" or "not analysed" (number null, no Wyckoff letters). Wyckoff labels are
  `wyckoffMultiplicity` + letter (naming-cell multiplicity, `orbitLabel()`), not the given-cell orbit
  size — the assistant context uses the same rule. The finder is browser-only (main thread) and has
  no Python source of truth.
- **Backend data-root guard**: relative paths resolve under `RMC_TOOLKITS_DATA_ROOT` (default repo
  root); absolute paths are rejected unless inside the root or a natively-picked folder.
- **Backend host and origin guard**: every request's `Host` must be `localhost`, an IP address (not
  `0.0.0.0`, `[::]` or an IPv6 form of an IPv4 address, which browsers do not label) or a configured name, and its `Origin`, when sent, the server's own page, a page on this machine or a
  configured origin; else 403 (`RMC_TOOLKITS_ALLOWED_HOSTS`, `RMC_TOOLKITS_ALLOWED_ORIGINS`). Keep
  every check: an origin rule alone misses a foreign name pointed at this machine, and another site's
  images and frames send no `Origin` (refused by `Sec-Fetch-Site`, unless `Referer` is an allowed
  page). Only the server's own and configured pages may frame the app. `/api/convert/frac` writes
  only `Frac*.txt`. Tests: `tests/test_backend_access.py`.
- **Package root exports**: the main entry points of every engine (parsers, structure basis, KDE,
  PCA, orientation, triplets, polyhedral distortion, scaling, transforms) are re-exported from `rmc_toolkits`, and
  `__all__` is the list; `tests/test_package_api.py` checks that every `__all__` name resolves. Not everything public is
  there: helpers such as `transforms.sine_transform` / `low_q_correction_basis`,
  `scaling.crop_sq` / `validate_enforcement` and the CLI internals import from their modules. Add
  a new user-facing function to `__all__`.
- **Device layouts: size in rem, tier by the header.** The root type size (`index.css`) is 15px up
  to a 1080p-class window and grows to 17px at 2560 × 1310 and 21px at 3840 × 2030 of browser
  content (the smaller of a width and a height term), so every rem scales on 2K / 4K monitors
  while laptops, tablets and phones stay at 15px. New sizes that should follow it are rem, not px;
  code that draws in CSS px multiplies by `uiScale()` (`uiScale.js`: StructurePage canvas text,
  InteractivePlot `fit`). Viewport heights go through `--viewport-h` (100dvh where supported) and
  edges that can meet a notch or home indicator add `--safe-top/right/bottom/left`
  (`viewport-fit=cover`). The header tiers live in `App.css` (≥ 1600 full row; 1320–1599 one
  tightened row, sized for MacBook Air 13" / Pro 14", a 1366 laptop and iPad Pro 13" landscape;
  761–1319 two rows; ≤ 760 three rows). The tiers above 760 (the header's 1599/1319, the pages'
  980/1100/1200, PCA's 1099/1279 statistics and Directions' 940–1200 two-up,
  the 1500 three-column dashboard, the footer, `.ui-kbd`) are **container queries** on
  `.main-content` (`container: workbench`), because the docked AI Copilot takes width from the
  pages: write new content-width rules as `@container workbench (…)`, nest an aspect-ratio or
  height condition as `@media (…) { @container workbench (…) {…} }`, and keep phone tiers (≤ 760,
  ≤ 540 tall) as media queries (the Copilot never docks there and docked leaves the pages ≥ 760
  px). A sheet's height is taken off `--viewport-h` inside `.main-content` (`--copilot-sheet-h`).
  At ≤ 760 wide or ≤ 540 tall the `.main-content` shell scrolls instead
  of each `.ui-page`, and the sticky header pins by its tab row using `--header-pin` /
  `--header-pinned-h`, which `App.jsx` measures — keep the tabs the header's last row there.
  A control reached with a key or focused by the app scrolls clear of that strip (`scroll-margin-block`,
  App.css); one being pressed gets no margin (`data-pressing`, inputModality.js), or the page would
  jump under the finger. (WebKit does not scroll an input the app focuses clear of the strip, so Bond Geometry scrolls the box Compute finds empty itself: `scrollIntoView({ block: 'nearest' })` after `focus()`.)
  WebGL canvases inside `.pca-canvas` / `.pca-structure` are absolutely positioned so their last
  pixel size never props a panel open. Stat rails never wrap raggedly: on a phone they are a
  two-column grid, and wider up `StatRail` measures whether its stats fit on one line and, if
  not, breaks at the bands a page marks with `<Stat band>` (`ui/statRows.js`; Model information
  marks the atom counts and the move counters). Touch screens (`pointer: coarse`) get `--h-touch`
  (44px) fields, selects, header buttons and tabs, a 44px invisible hit area (`::after`) on the
  kit's small buttons, and bigger range thumbs on a 44px-tall range box; phones and portrait tablets get 16px field text (iOS focus zoom).
  Check a layout change at the device content sizes listed in `src/ui/README.md` ("Verifying a
  change").
- **One UI kit; page CSS only places.** Every border, colour, radius, shadow, type size and
  control geometry lives in `src/ui/ui.css` (`ui-` classes over the `index.css` tokens); page and
  component stylesheets keep layout only (grids, flex sizing, order, outer margins, size clamps,
  canvas sizing) keyed by page hook classes (`pca-layout`, `geom-layout`, `orient-*`,
  `analysis-layout`, …). Domain visualizations keep their look in their component CSS, token-only
  (InteractivePlot marks/legend/tooltip, the ModelSummary ladder, OrientationView colorbar and
  axis views). The other look rules outside `ui.css` are listed exceptions: the app shell in
  `App.css` (`.app-container` background, the `.app-header` bar's border and background, the
  `.brand-mark` / `.brand-copy` lockup — token-only), the PCA statistics-column dividers in
  `PcaKdePage.css` (positioned from that page's grid gap — token-only), the llm module's own
  `components/*.css`, and the unused `FileExplorer.css` / `PlotViewer.css` (not on the kit).
  Selector *shapes* are part of the look — `index.css`'s `button:hover:not(:disabled)` (0,2,1) and
  `button:focus-visible` (0,1,1) interact with kit rules — so `ui.css` never uses `@layer`,
  `:where()` or `!important` (the app's one `!important`, on the InteractivePlot legend swatch,
  predates the kit). In `ui.css` an `is-*` state is styled only compounded with a `ui-` class;
  outside it, a state rule compounds with its component's own class (`.workspace-page.is-hidden`
  in `App.css`, `.sym-brick.is-active` in the ModelSummary ladder; the llm module scopes its
  states to its own `llm-*` classes) — never a bare `.is-*` rule. Adding a variant or component: `src/ui/README.md`.
- **`src/llm/` import boundary**: the AI Copilot module receives run data **only as props**
  (`runName`, `plotFiles`, `rValueFile`, `structure`, `symmetry`, `runSettings`, `pcaSites`,
  `liveData`). Shared pure modules include `pointGroups.js`, `siteLabels.js` and `siteFillingText.js`.
  Keep host UI and run access outside the module. The host builds those props in one
  module, the run as the Copilot sees it (`copilotRun.js`, with its browser adapter
  `useCopilotRun.js` and its in-process adapter `openRunFolder.js`, which the validation harness
  uses), and App passes `copilotRun.props` whole; add a run prop there, not in App or the
  Dashboard. The engines reach it the same way: the host builds the
  tool objects (`copilotTools.js`, the contract in `llm/copilot/tools.js` and the llm README) and
  passes them as the `tools` prop of `CopilotChat` (the dock the host renders once, beside its
  pages), with `pages`/`onOpenPage(key, params)` for a step's Show in / Open button (`params` =
  the tool's optional `pageParams(args)`; a view tool's page switch passes null), `runKey` (a new
  run restarts the conversation), `configKey` (a new configuration of the run ends the earlier
  answers with a divider and keeps them out of the model's memory), `onOpenChange`, `cards`, `onMarks`, `onLayoutChange` and `skills`
  (the host's bundled `.claude/skills`, `copilotSkills.js`).
  Inside the module one question is one turn of `llm/copilot/turn.js` (runTurn): it takes the run
  props, a model port (`llm/provider/model.js`), the tools (never `ask_user` or `read_skill`, which
  it adds itself), an ask-user port, the skills and the history, and builds everything else (the
  context, the prompt, the checks); the dock (`useCopilot.js`) and the validation harness
  (`validation/harness.js`) are its two adapters, so a change to what a question sends is made
  once, in the turn, never in one adapter.
  Analysis tools compute and return `{ data, checks }`; none may navigate, change shared state or
  write a file — the user presses Show in. View tools (below) change only what is on screen, and
  the one change tool (below) changes the Bond Geometry inputs after the user approves. Each tool's
  effect is in one list, `llm/copilot/effects.js`. Cell math
  is duplicated from `ModelSummary.jsx` on purpose. This keeps the module extractable — don't
  "clean up" the duplication by adding host imports. The R-value series it receives is **ln(χ²) of
  the last .log column** (named in `plotData.chiColumn`, e.g. `X_ray_(R)1` — one fit term, not the
  total; browserData applies `Math.log`), with every χ² term of the logs and their total beside it
  (`plotData.chiTerms`: `names`, `series`, `total`, `segments`, ln, from both runtimes; the convergence
  verdict reads them all); the context builder labels it so the model reads it correctly, and reads
  `non_gaussianity` as Mardia's kurtosis (sites ranked by its magnitude).
  It uses the UI kit by **class-name strings only**, never kit JS — exactly one class, `ui-pill`
  (a step's Show in / Open button); the dock, rail and sheet are the module's own look
  (`CopilotChat.css`), placed by the host in its own grid track (App.css `.app-copilot`, by
  `data-mode`), never over a page. A kit token its own CSS reads keeps the old literal as a fallback
  (`var(--warning, #9a4608)`), so an extracted copy still renders. **View tools** (the
  maintainer's decision): `highlight_cards` (module, from the `cards` prop),
  `orient_3d_view` and `current_view` (host, `copilotViewTools.js`) may open a page, scroll, give a
  card its breathing edge (`data-copilot-focus`, Copilot.css), mark a plot, turn a 3D camera, ring
  sites, and select a site as a click would — never change data, an analysis input, the shared
  tolerance or a file. A page card the Copilot may point at carries `data-copilot-card="<id>"`
  with the id from `copilotCards.js`; a new 3D view registers through `useCopilotViewer(id, …)`.
  **Change tools** (the user's decision, 2026-11-01: the Bond Geometry inputs, the only thing the
  Workbench lets a user change, MATERIA-style): `set_bond_geometry` (host,
  `copilotChangeTools.js`) sets the page's controls through the page's own setters, as the user's
  typing and Compute click would, and nothing else — never data, the shared tolerance or a file.
  It asks first: the dock's approval card (one plain line, the details behind "?", Apply /
  Decline), unless the user switched the drawer's Changes to Auto (never saved: a reload is back
  at Ask first); a declined change returns `{"declined": true}`; a change whose page moved while
  its card waited is not applied (the page's stamp: its run and configuration, its boxes, the
  result shown); an applied change is the agent's (`actor: 'agent'` in the app's change history)
  and its card has Undo. A new change tool goes on the effects list as `'change'`, takes the
  approve port, returns its `change` record and an `undo`; the validation's arms never get one
  (compute-only, `liveArmTools`; pinned by `validation/__tests__/computeOnly.test.js` and
  `src/__tests__/toolEffects.test.js`).

## Run & test

```bash
# Backend (venv with numpy scipy flask flask-cors matplotlib). Binds 127.0.0.1:5000 with debug off.
# Env (server_settings() in app.py; table in docs/REFERENCE.md): PORT, else RMC_TOOLKITS_PORT;
# RMC_TOOLKITS_HOST (0.0.0.0 = every interface); RMC_TOOLKITS_DEBUG=1 (local only, never on a
# network); RMC_TOOLKITS_DATA_ROOT (default: repo root); RMC_TOOLKITS_ALLOWED_HOSTS and
# RMC_TOOLKITS_ALLOWED_ORIGINS (names / other pages it answers). A malformed value stops the server.
source .venv/bin/activate
RMC_TOOLKITS_PORT=5050 python web_app/backend/app.py

# Frontend dev
cd web_app/frontend
VITE_API_BASE_URL=http://localhost:5050 npm run dev

# Static-mode dev (no backend)
VITE_STATIC_MODE=true npm run dev

# Tests (tests that need the gitignored data/ runs skip when they are absent)
MPLCONFIGDIR=/tmp/rmc_toolkits_matplotlib python -m unittest discover -s tests

# Lint frontend
cd web_app/frontend && npx eslint src

# Frontend unit tests (vitest — engine ports + Python goldens, components, src/llm)
cd web_app/frontend && npm test
```

CI (`.github/workflows/tests.yml`) runs the Python suite on a matrix — Python 3.10 with the
dependency floors pinned exactly (numpy 1.22.4, SciPy 1.8.1, matplotlib 3.6.3, contourpy 1.0.7),
3.11 and 3.13 with the latest releases — plus the frontend lint, vitest and build, on every push/PR
to `main`. The test files are spread: Vitest over three machines (`scripts/ci/vitest.shard.config.mjs`),
each Python environment over its machine's processors (`scripts/ci/python_tests.py`), by the times in
`scripts/ci/test-times.json`, which place a file and never decide whether it runs. The last job
(`scripts/ci/check_run.py`) is green only when every other job succeeded and the machines' reports show
each test file on the disk exactly once. A new test file needs no entry anywhere; a Python one goes
directly in `tests/` and writes only to temporary folders or to a folder of its own under `results/`,
since the files run side by side. Reports and logs are public: file names, counts and times, never
another Vitest report as an artifact. When the machines' times drift apart, refresh the times (the
command is at the top of `check_run.py`). A newer push to a PR cancels its older run; runs on `main`
are never cancelled. `.github/workflows/pages.yml` deploys the static dashboard, and only after that Tests run
has passed for the same commit (it starts from the finished Tests run; a manual run is refused
without one). The `rmc_toolkits` package is
pip-installable (`pip install -e .`, see `pyproject.toml`; floors numpy ≥ 1.22, scipy ≥ 1.8,
matplotlib ≥ 3.6, contourpy ≥ 1.0.7) and exposes `__version__` (0.8.1 on main, the last release).

The repo's sample data lives in `data/` (GaNb₄Se₈ runs, gitignored). Point the run folder at a
subdirectory containing a `.rmc6f` (e.g. `data/5K_try1`) to exercise the KDE/3D page. The committed
demo run (`web_app/frontend/public/demo`, GaTa₄Se₈ 250 K) backs the parser, KDE-golden and
plot-parity tests, so those run in CI.

> The machine's Anaconda Python has a broken numpy and no Flask — always use the dedicated `.venv`.
> Golden generators (`tests/generate_*.py`) import whichever `rmc_toolkits` is installed: run them as
> `PYTHONPATH=. python tests/generate_….py` from the checkout under test.

## Current known issues

- **iPhone Safari static mode** (2026-06-17): unreliable after selecting a local run folder; desktop
  static mode works. Likely in the mobile folder-selection / file-enumeration path (the atom-line
  parser, once suspected, was replaced by the shared grammar in 0.6.0 and reports what it skips). Keep
  the local Flask workflow as the supported path for mobile until a unified run-source abstraction
  lands.
- `src/RMC_3D.py` imports Mayavi and runs work at import time. `src/STOG_plot.py` also has
  top-level plotting, but STOG should stay hidden until a dedicated preprocessing workflow returns.
- The GaNb₄Se₈ runs and the `data/stog_tests` family (Mn₃Sn, FeCoSn) are gitignored. Their tests —
  Auto StoG real-data detection/enforcement/ρ₀, the PCA/orientation real-data checks, the 5 K
  triplets cross-checks — skip in CI; only the committed demo run and synthetic fixtures run there.
- With Live Data **off**, a Flask request that meets a newer save leaves it for **Load new model**
  or **Load** (notation.md §3c).
- Flask-mode Live Data sends `/api/files` twice per 3 s tick (the Dashboard's poll and App's
  configuration watcher). Left as is.
- Maintainer decisions deferred beyond 0.6.0 are listed in [docs/ROADMAP.md](docs/ROADMAP.md)
  ("Candidates after 0.6.0").

## Next best steps

1. Commit trimmed fixtures of the GaNb₄Se₈ and `stog_tests` runs so the real-data tests run in CI
   (the committed demo run already covers the parsers, the KDE golden and plot parity).
2. Refactor `src/RMC_plot.py` and `src/RMC_3D.py` into thin wrappers with no import-time work.
   Defer `src/STOG_plot.py` unless preprocessing becomes a visible workflow again.
3. ~~Make browser `.rmc6f` parsing tolerant + diagnostic~~ **DONE in 0.6.0** — one validated grammar
   in both runtimes with a parse report against the header count.
4. Symmetry finder: a Python port or an spglib cross-check in CI (the finder is browser-only), and
   moving it into a Web Worker so the 2000-site / 384-operation caps can be raised. The card could
   use the CIF's ITA origin for its own Wyckoff letters (the table and solver exist now:
   `itaOperations.js`, `itaOrigin.js`). ~~For the CIF export: the basis (with its moments) in Flask
   `/api/structure`, so the card and the CIF exist in server-folder mode~~ **DONE (plan 4.5)** —
   `structure_basis.py` → `/api/structure`'s `basis`: the card, its CIF and the Copilot's
   `detect_symmetry` / `measure_symmetry_lowering` exist for a server folder.
5. Structure KDE: the physical-kernel option (isotropic in the real plane, width in Å) that removes
   the slab-layout kernel artefact; oblique-slice normalisation; an `[uvw]` input mode.
6. χ² history: plot every χ² column and the total (the chart still draws the last `.log` column only).
   ~~Have the watchdog classify on the total~~ **done** (the user's rule, 2026-10-24): the badge, the
   Copilot's `assess_convergence` and its context judge every χ² term and their total (converged only
   when none still falls beyond 3 × its noise over the last tenth; `plotData.chiTerms` from both
   runtimes; decision record `validation/findings/decisions/2026-10-24-fit-assessment-interview.json`).
7. Displacement Directions: ~~decide the default resolution (Auto instead of ν = 10)~~ **decided**
   (plan item 2.5, 2026-10-19; since 2026-10-24 the page opens at ν = 10, smoothed 4×, the user's
   choice, while the tool and arm A keep Auto: `2026-10-24-directions-page-defaults.json`): the page
   takes every readout from the raw histogram (`directionSettings.js`; decision record
   `validation/findings/decisions/2026-10-19-directions-auto-resolution.json`); the peak direction is
   given ± its cell's circumscribed radius (engines, tool, page; unresolved above 15°, where arm A+
   takes PC1). Still open: remove or rename the legacy `significance` / `peakZScore` payload
   fields before an API freeze.
8. ~~PCA: identical subsamples in both engines above 20 000 copies~~ **DONE** — the JS draw
   (mulberry32 + partial Fisher–Yates) ported to Python over the same site-major cloud;
   `pca_kde_fixture.json` holds the volumes above the cap to one golden.
9. Bond Geometry: pair A = C distinct-window requests as (w12 bond, w23 bond) so the work, not only
   the angle count, is bounded by `APP_MAX_ANGLES`.
10. Add the z-distribution histogram and global x-z projection panels to match `src/RMC_KDE.py`;
    `/api/project/scan` summaries.
11. ~~Thermal-ellipsoid ("PCA_KDE") view~~ **DONE** — `rmc_toolkits/pca_kde.py` (source of truth) +
    `workers/pcaKde.js` (static mode), `/api/pca/sites` + `/api/pca/kde`, and the **PCA Ellipsoid**
    tab (`PcaKdePage.jsx` + `marchingCubes.js`). Possible follow-ups: element-pooled clouds in the
    picker (the engine already supports `element=`), a per-site ellipsoid overlay in the main
    structure view, CSV export of the volume, U_cif/β_ij beside the Cartesian tensor, and
    comparing two sites side by side. The displacement-*orientation* view (`orientation.py` +
    `workers/orientation.js` + `/api/pca/orientation`, UI in `OrientationPage.jsx` /
    `OrientationView.jsx`) landed 2026-07-24. Reference: Maksim Eremenko's PCA_KDE utilities at
    <https://github.com/MaximEremenko/Utilities/tree/main/RMCProfileUtilities/PCA_KDE>.

12. AI Copilot phase 2 ([docs/COPILOT_PLAN.md](docs/COPILOT_PLAN.md) §9, §11): Show in for the
    PCA Ellipsoid and Atomic Density pages (only Bond Geometry and Displacement Directions take a
    `request` today); the Copilot now changes what is on screen through its view tools (card
    focus, plot marks, 3D cameras, site selection), and the Bond Geometry inputs through its one
    change tool, `set_bond_geometry`, after the user approves (the approval card, Auto, Undo);
    more tools (KDE slice statistics, CIF export behind a user confirmation); marks on the Bond
    Geometry angle plot; persisted conversations. Ollama and LM Studio have been checked with real
    models (llm README, *Tested with real models*); the cloud providers (OpenAI, Gemini, Anthropic)
    still need keys: their dialect handling is unit-tested on recorded shapes only.

See [docs/ROADMAP.md](docs/ROADMAP.md) for the full phased plan.
