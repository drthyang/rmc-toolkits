# Setup & Reference

Everything beyond [using the hosted app](https://drthyang.com/rmc-toolkits/): running the
dashboard locally, self-hosting, the Python package, the backend API, and supported file formats.
For a guided tour of the app itself, start with [QuickStart.md](../QuickStart.md); for the
mathematics behind each page — every formula, default, and approximation, anchored to the code —
see [ALGORITHMS.md](ALGORITHMS.md).

## Repository Layout

| Path | Purpose |
| --- | --- |
| `rmc_toolkits/` | Reusable package: parsing, plots, KDE, PCA ellipsoid, displacement directions, bond angles, Auto StoG; the `rmc-autoscale` and `rmc-triplets` CLIs. |
| `web_app/backend/app.py` | Flask API server with data-root guarding. |
| `web_app/frontend/` | React + Vite single-page app. |
| `web_app/frontend/public/demo/` | Bundled GaTa₄Se₈ 250 K demo run (the app's **Demo** button). |
| `web_app/frontend/src/llm/` | The AI Copilot module ([its guide](../web_app/frontend/src/llm/README.md)). |
| `web_app/frontend/validation/` | The Copilot's validation harness ([protocol and results](algorithms/copilot-validation.md)). |
| `.claude/skills/` | The Copilot's skills (written methods), shared with Claude Code. |
| `src/` | Original standalone CLI/desktop scripts. |
| `tests/` | `unittest` suite for the package and backend. |
| `docs/` | Changelog, roadmap, architecture notes, the Demo QA and the [demo script](demo-script.md). |
| `docs/ALGORITHMS.md` + `docs/algorithms/` | Per-page math reference: every operation, anchored to the code. |

## Setup

> Only needed to run the Flask backend, use the Python package, or develop locally. **To just use
> the dashboard, open the [hosted app](https://drthyang.com/rmc-toolkits/) — nothing to install.**

```bash
# Python (from repo root)
python3 -m venv .venv
source .venv/bin/activate
pip install -r web_app/backend/requirements.txt   # web app
pip install -e .                                   # rmc_toolkits package (editable)

# Frontend (Node 20.19+ or 22.12+, for Vite 7)
cd web_app/frontend
npm install
```

## Run Locally

Most users don't need this — the [hosted app](https://drthyang.com/rmc-toolkits/) covers
monitoring and visualization entirely in the browser. Run the Flask backend only when you want
server-side file browsing or the reference-grade SciPy/NumPy engines on your own machine.
(`.rmc6f` → `Frac_coord` conversion is an API and library call, `POST /api/convert/frac` /
`write_frac_from_rmc6f`; no page of the app offers it.)
To self-host on a network, use Gunicorn or the Docker image ([Hosting The
Dashboard](#hosting-the-dashboard)), not the development server below.

Build the frontend once, then serve it from Flask:

```bash
cd web_app/frontend && npm run build && cd ../..
source .venv/bin/activate
python web_app/backend/app.py        # http://127.0.0.1:5000/
```

On macOS, port 5000 may be taken by AirPlay Receiver — use another port:

```bash
RMC_TOOLKITS_PORT=5050 python web_app/backend/app.py
```

By default the backend only serves paths under the repo root. To browse another data root:

```bash
RMC_TOOLKITS_DATA_ROOT=/absolute/path/to/data python web_app/backend/app.py
```

`python web_app/backend/app.py` is the Flask development server. It listens on `127.0.0.1`
(this machine only) with debug mode off, and its first log line states the bind address. The
environment variables that change that:

| Variable | Default | Effect |
|---|---|---|
| `PORT`, else `RMC_TOOLKITS_PORT` | `5000` | Port (1–65535). `PORT` wins when both are set. |
| `RMC_TOOLKITS_HOST` | `127.0.0.1` | Bind address. `0.0.0.0` listens on every interface; open the app at `localhost` or the machine's IP address, not at `0.0.0.0`. |
| `RMC_TOOLKITS_DEBUG` | off | `1`/`true`/`yes`/`on` enables Flask debug mode (auto-reload + interactive debugger). |
| `RMC_TOOLKITS_DATA_ROOT` | repo root | The folder the API may read (see above). |
| `RMC_TOOLKITS_ALLOWED_HOSTS` | none | Host names the server is opened by, comma-separated (`runs.example.org,lab-server`), beside `localhost` and IP addresses. |
| `RMC_TOOLKITS_ALLOWED_ORIGINS` | none | Origins of pages served elsewhere that may call the API, comma-separated (`https://pages.example.org`). |

A malformed value stops the server with an error naming the variable. Anyone who can reach the
server can read every file under the data root through the API, so bind a network address only
on a network you trust; for network hosting prefer Gunicorn or the Docker image (below).
**Never set `RMC_TOOLKITS_DEBUG` on a network-reachable server**: the Werkzeug debugger runs
arbitrary Python for whoever reaches it. It is for local development only.

**Which pages the server answers.** The API has no login, so the server checks every request (under
Gunicorn and Docker too) and answers **403**, naming the setting, when a check fails:

- **Host.** The `Host` header must be `localhost`, an IP address, the name in `RMC_TOOLKITS_HOST` or
  a name in `RMC_TOOLKITS_ALLOWED_HOSTS`. `0.0.0.0`, `[::]` and IPv6 forms of an IPv4 address
  (`[::ffff:127.0.0.1]`) are refused: they reach this machine, but browsers do not mark a foreign
  page's requests to them. An IPv6 link-local address with a zone (`fe80::1%en0`) is not accepted
  either; use `localhost` or another address.
- **Origin.** When a request carries an `Origin` header (a browser adds it to a script's call to
  another origin and to every POST), it must be the server's own page, a page on this machine
  (`localhost`, `127.x.x.x`, `[::1]`, any port, so the Vite dev server works) or an origin in
  `RMC_TOOLKITS_ALLOWED_ORIGINS`.
- **Embedding.** Images, scripts and frames of another site carry no `Origin`. The server refuses a
  request the browser marks `Sec-Fetch-Site: cross-site`, unless it opens the app as its own page (a
  link) or its `Referer` is one of the pages above.
- **Framing.** Every answer carries `Content-Security-Policy: frame-ancestors 'self'` plus the
  origins in `RMC_TOOLKITS_ALLOWED_ORIGINS`: no other page can show the app in a frame. That includes
  a page on another port of this machine (a notebook, say), until you list its origin.

So a plot or the app embedded in another site's page stops showing until that page's origin is listed.

**Not covered.** In these cases a page of another origin can still show a plot as an image and tell
from an image error whether a file exists; it cannot read the data, make a POST or frame the app:

- The server can be reached over plain `http` by a name it answers to or a network address
  (`http://lab-server:5000`, `http://192.168.1.20:5000`), even if you only ever open it at
  `localhost`: a container published on the network counts. Browsers send `Sec-Fetch-Site` only to
  `https` addresses, `localhost`, `127.x.x.x` and `[::1]`. To close this, publish the port on this
  machine only (`docker run -p 127.0.0.1:5000:5000 …`), or offer only `https` on the network.
- The page is on a sibling subdomain, over `https` too: browsers call `other.example.org` and
  `runs.example.org` the same site.
- The browser is from before 2023 and does not send the header.

Clients that are not browsers (curl, scripts) send none of these headers and are served as before.
None of this is a login: anyone who can reach the port can still read the data root. The converter's
check for names that differ only in case misses a few rare Greek letters.

In the app, use `Select Folder` to pick a run folder and toggle `Live Data` for auto-refresh.

### Frontend development

```bash
cd web_app/frontend
VITE_API_BASE_URL=http://localhost:5050 npm run dev   # http://localhost:5173/
```

To open the dev server from another device (`npm run dev -- --host`), list its address for the
backend, for example `RMC_TOOLKITS_ALLOWED_ORIGINS=http://192.168.1.20:5173`.

## Hosting The Dashboard

Two ways to deploy:

- **GitHub Pages (static)** — how the public app at
  [drthyang.com/rmc-toolkits](https://drthyang.com/rmc-toolkits/) is served, and the
  recommended way to share it. Users select a local run folder in the browser; data stays on their
  machine, no Python server required. Plot parsing, `.rmc6f` model summaries, the slab view,
  browser-side KDE (WebGPU + CPU fallback), and the 3D view all run client-side. Live Data works in
  Chromium browsers (Chrome, Edge, Arc, Opera) via the File System Access API. Deployed automatically
  from `main` by `.github/workflows/pages.yml`, once the tests have passed for that commit.
- **Flask web service** — full-featured: server-side file browsing, structure sampling, the
  reference-grade engines (SciPy KDE, PCA, orientation, bond angles), the conversion and Auto StoG
  API routes, and Live Data. The included `Dockerfile` builds the frontend and serves it via
  Flask/Gunicorn:

  ```bash
  docker build -t rmc-toolkits-dashboard .
  docker run --rm -p 5000:5000 -v /absolute/path/to/runs:/app/data rmc-toolkits-dashboard
  ```

  The image builds from a clean clone and contains no run data: the local `data/` folder is
  excluded by `.dockerignore`, and the image has an empty `/app/data` for you to mount run folders
  on (writable, so Frac conversion and Auto StoG outputs can be written next to the runs). The
  data root is `/app` (`RMC_TOOLKITS_DATA_ROOT`), so mounted runs appear under `data/` in the file
  browser. For a public deployment (Render, Fly.io, Railway, a VPS), the container honors the
  provider's `PORT` and falls back to `5000`; set `RMC_TOOLKITS_DATA_ROOT` to point elsewhere.

  The container answers at `localhost` and at the machine's IP address (not at `0.0.0.0`, which
  Gunicorn's first log line shows: that is where it listens). **To open it by a name, list the name**, otherwise every page is a 403: `docker run -e RMC_TOOLKITS_ALLOWED_HOSTS=runs.example.org …`
  (the same variable for Gunicorn below, and in a provider's settings).

  **Behind a reverse proxy**, let the proxy pass the `Host` header on (nginx:
  `proxy_set_header Host $http_host;`) and list the public name in `RMC_TOOLKITS_ALLOWED_HOSTS`. A
  proxy that sends its own `Host` instead (nginx's default) gives a blank page or a 403 until two
  settings are made: `RMC_TOOLKITS_ALLOWED_ORIGINS=https://runs.example.org`, the public address, and,
  when the proxy reaches the server by a name (`http://rmc-backend:5000`),
  `RMC_TOOLKITS_ALLOWED_HOSTS=rmc-backend`.

  Without Docker, run the same production server from the repository root (Gunicorn is in
  `web_app/backend/requirements.txt`; Flask debug mode is never on under it):

  ```bash
  RMC_TOOLKITS_DATA_ROOT=/absolute/path/to/runs \
    gunicorn --bind 0.0.0.0:5000 --timeout 120 web_app.backend.app:app
  ```

  Either way the whole data root is readable by anyone who reaches the port: put it behind your
  own authentication or firewall on anything but a trusted network.

To test the static build locally:

```bash
cd web_app/frontend
VITE_STATIC_MODE=true VITE_BASE_PATH=/ npm run build
npm run preview
```

## Python Package Usage

```python
from rmc_toolkits import (
    load_unit_cell_positions, make_plot, oriented_kde_slice, plot_to_png,
    read_structure, write_frac_from_rmc6f,
)

demo = "web_app/frontend/public/demo"  # bundled GaTa4Se8 250 K example run

# With no destination the Frac file is written beside the input (into the tracked demo folder);
# point it at scratch space. read_structure pairs it with GTS_250K.rmc6f by stem.
frac_path = write_frac_from_rmc6f(
    f"{demo}/GTS_250K.rmc6f", "/tmp/Frac_coord_GTS_250K.txt", overwrite=True
)
structure = read_structure(demo, frac_path=frac_path)

# The Atomic Density map, as /api/kde/slice computes it: fractional positions folded into one
# cell, a c-slab centred at 0.12 of the cell edge and 0.08 thick, bandwidth factor 0.03. The
# result equals GET /api/kde/slice?dir=demo&element=Se&z=0.12&dz=0.08&bw=0.03.
positions = load_unit_cell_positions(f"{demo}/GTS_250K.rmc6f", element="Se")
payload = oriented_kde_slice(
    positions.fractional_positions, center=0.12, thickness=0.08, normal=(0, 0, 1), bw=0.03
)

png_bytes = plot_to_png(make_plot(f"{demo}/GTS_250K_FQ1.csv"))
```

`oriented_kde_slice` is the path the app and the API use: fractional coordinates, periodic
images across the cell faces, any slice normal. `kde_slice` is a lower-level, non-periodic variant
that takes Cartesian Å positions and an x/y window; it is valid only for a c-slice of an
orthogonal cell, and near a cell face it sees fewer atoms than the app does.

Lower-level parser helpers are also exported: `read_rmc_csv`, `read_exafs_csv`, `read_chi`,
`read_chi_log`, `read_atom_indices`, `read_cell_vectors`, `iter_rmc6f_atoms` /
`parse_rmc6f_atoms` / `classify_rmc6f_atom_line` (the `.rmc6f` atom-line grammar shared with the
browser, with its `Rmc6fParseReport`), `find_run_configuration` (which `.rmc6f` of a run folder the
app and the CLIs analyse), `frac_lines_from_rmc6f`, `rwp` / `fit_rwp` / `rwp_columns`. The engines
are exported too: `pca_kde_volume`, `site_ellipsoids`, `site_orientation_histogram`,
`bond_angle_summary` / `bond_angle_summary_from_file`, `autoscale`, `estimate_rho0` and the main
`transforms` conversions. `rmc_toolkits.__all__` is the list of what the package root exports;
other public helpers import from their modules (for example
`from rmc_toolkits.transforms import sine_transform`).

## Command-line tools

`pip install -e .` installs two console scripts (module forms `python -m rmc_toolkits.scaling_cli`
and `python -m rmc_toolkits.triplets_cli`). Both print their full flag list with `--help` and
their version with `--version`, check every destination before computing, never overwrite an
existing file without `--force`, and write their outputs whole or not at all.

**`rmc-autoscale`** — Auto StoG: absolute scale and offset of a measured S(Q), the STOG-compatible
Fourier filter, and the classic stog / RMCProfile file family plus `<stem>_provenance.json`.

```bash
rmc-autoscale stog.inp                    # classic stog.inp mode; auto-fit is the default
rmc-autoscale stog.inp --manual           # classic-stog parity run (the inp's yscale/yoffset)
rmc-autoscale --data sofq.dat --qmin 0.5 --qmax 28 --formula SrTiO3 --rho0 0.0853
rmc-autoscale --data sofq.dat --qmin 0.5 --qmax 28 --formula SrTiO3 --estimate-rho0
```

Direct data mode needs `--qmin`, `--qmax`, a density (`--rho0`, `--mass-density` + `--formula`,
or a `NUMBER_DENSITY ::` header) and ⟨b⟩² (`--b-avg-sq` or `--formula`). Fit options:
`--amplitude density|fz`, `--c1-mode sweep|joint`, `--r0`, `--r-fit-min/--r-fit-max`,
`--r-cutoff`, `--rmax`, `--nr`, `--lorch`, `--robust`, `--despike`, `--low-q-correction`,
`--sigma`. `--scale A --offset B` fixes the scaling instead of fitting it (`--manual` alone
keeps a stog.inp's yscale/yoffset). Low-r enforcement of the RMCProfile files is on in every mode
(`--enforce-cutoff`, `--peak-window`, `--no-enforce`). Outputs go to `autoscale/` beside the input (`--out-dir`, `--out-stem`); an output that would
land on the input data file or the stog.inp is refused even with `--force`. A `WARNING` line says when
noise or cut-off ripples probably pull the fitted scale down, or when `--lorch` with the robust fit
gives a scale that the plain fit does not, or when a low-r window set by hand puts fitted points
below `--r-cutoff`; no number changes
([how it is estimated, and what it cannot see](algorithms/auto-stog.md#when-noise-or-cut-off-ripples-pull-the-scale-down-rmc-autoscale-only)).

**`rmc-triplets`** — bond-angle distribution of an A–B–C triplet with B central, as the Bond
Geometry page computes it; the argument is an `.rmc6f` or a run folder (the same configuration
the app picks).

```bash
rmc-triplets web_app/frontend/public/demo --triplet Se Ta Se --bond12 2.3 2.9 \
    --output /tmp/se_ta_se.csv --plot /tmp/se_ta_se.png
rmc-triplets config.rmc6f --triplet O Ti O --bond12 1.7 2.3 --bond23 1.7 2.3 --bin-width 0.5
```

`--bond12 RMIN RMAX` (required) and `--bond23` (default: the same window) are inclusive Å
windows; `--bin-width` is in degrees; `--output` (default `triplets_<A-B-C>_<config>.csv` in the
current folder), `--plot` and `--dump-angles` name the outputs. The CLI has no angle cap (the app's
5×10⁷ limit applies only to the page and `/api/triplets`).

Flags, defaults and the math behind both tools:
[ALGORITHMS.md › Reproducing these numbers yourself](ALGORITHMS.md#reproducing-these-numbers-yourself).

## Backend API

All endpoints are under `/api`. Relative paths resolve under `RMC_TOOLKITS_DATA_ROOT`; absolute
paths are rejected unless inside the configured root or a folder selected via the native picker.

**Parameter validation.** Every numeric query-string or JSON-body parameter is parsed by
`_number()` in `web_app/backend/app.py`: it must be a finite number (text, lists, objects,
booleans, `NaN` and `±Infinity` are rejected), integer parameters must be integral, and each value
must lie in its documented range. A violation is **HTTP 400** with an `error` message naming the
parameter; a missing or blank parameter takes its default. Grid sizes are the exception: they are
clamped to the engine's limits instead of rejected (and `z` is clamped to [0, 1] and echoed as
`center`). The KDE-slice, PCA-KDE and orientation routes also refuse to serialize a result that
came out `NaN`/`Infinity` for finite but extreme values (e.g. a PCA-KDE `extent` or `bwScale` of
`1e300`): that is a 400 too, never a 200 whose body is invalid JSON or whose map is all `null`.
That check runs the strict stdlib encoder itself (`_strict_result_response()`), so it holds
whatever JSON provider the app installs: writing a non-finite value as `null` is right for a masked
*data series* (a gap in a chart), never for a computed density. The scaling routes apply the same
rule to their fitted `a`/`b` and output series (a manual `a = b = 1e308` is a 400, and nothing is
written). A KDE-slice bandwidth so small that the kernel cannot be evaluated (σ below $10^{-10}$
in-plane fractional units, e.g. `bw=1e-200`) is not an error: both runtimes return the finite zero
map with its `kernel`, flagged `subgrid` + `unresolved`. A bandwidth so large that forming
`bw²·C` overflows (e.g. `bw=1e300`) is a 400 naming `bw`. Error statuses: 400 bad parameter or unusable input (including a
plot file that cannot be parsed or decoded, a JSON body that is not an object or is nested too
deeply, and a non-string
`path`/`kind`/`mode`/`formula`/`outDir`… field), 403 path
outside the data roots, or a host name or page the server does not answer
([which pages](#run-locally)), 404 missing file/folder, 409 output exists (`/api/scaling/run` without
`force`) or source file still being written (see below), 500 unexpected failure. Every API error
is JSON: an unknown `/api/*` path is a 404 and a wrong method a 405 (with its `Allow` header), not
Flask's HTML error page; other unknown paths serve the built app (`index.html`), or a JSON hint
when the frontend is not built.

**The static-mode workers apply the same rules** (`workers/requestGuards.js`: `requestNumber()`
mirrors `_number()`, `assertFiniteResult()` mirrors `_strict_result_response()` with its exact
message). What the seven analysis routes (`/api/pca/sites`, `/api/pca/kde`, `/api/pca/orientation`,
`/api/triplets`, `/api/clusters`, `/api/modulations`, `/api/distortion`) and the PCA worker accept and refuse is one
fixture, `web_app/frontend/src/__tests__/fixtures/analysis_requests.json`, replayed against both
(`tests/test_analysis_requests.py`, `analysisRequests.test.js`); the few requests where they still
differ (a fractional or blank `grid`, a negative `minAmplitude`, numeric text for `bwScale`,
`extent` or `referenceNumber`, a null `probability`, a blank `binWidth`) are listed there with the
reason each stays. The PCA worker requires an integer orientation `frequency` and an integer `smoothing`
in [0, 64], refuses a KDE or orientation result holding `NaN`/`Infinity`, and rejects an unknown
request `kind`; the Auto StoG worker requires a finite, non-zero `a` and a finite `b` in manual
mode and refuses a non-finite fit (as `_require_finite_scaling()`); the structure worker reads
`maxPoints` as an integer clamped to [100, 10⁶], as `/api/structure` does. Every worker answers a
null or malformed message with an error, so the page's request always settles.

**Caching and freshness.** The KDE-slice, PCA (`sites`/`kde`/`orientation`), triplets, clusters,
distortion and scaling routes keep small in-process LRU caches of parsed files (`_FileCache` in `app.py`;
`/api/modulations` reuses the sites cache). Every cache key
is the file's signature `(st_mtime_ns, st_ctime_ns, st_size, st_ino)` from `_file_signature()`,
never `st_mtime` alone, so a file rewritten within the same whole-second mtime (sshfs/SFTP mounts,
`scp -p`, rsync from a coarse filesystem) is re-parsed. The signature is taken again after each
parse: a parse of a file that changed while it was being read is never cached — it is re-read once
under the new signature, and if the file changes again (a writer still busy) the request fails
with **409** and a "changed while it was being read" message instead of returning a torn result.

**Model saves.** Every `.rmc6f` entry with file metadata in `/api/files` and every successful
structure or model analysis response below includes `modelSave`. This string identifies the
file by path, modification time in nanoseconds and byte count. Compare it as a string to keep
the timestamp exact. Changing permissions alone leaves it unchanged. The server uses the full
signature above for its caches and checks `/api/structure` across the read, returning **409**
if the signature changes.

The table lists all 18 API routes. A `dir` parameter names a run folder (the backend picks its
`.rmc6f` by output-stem match, else the first alphabetically); `path` names one file. Booleans in
query strings are true for `1`/`true`/`yes`. JSON-body booleans (`lorch`, `robust`, `force`,
`overwrite`, `inspect`, …) must be `true`/`false`, `0`/`1`, or one of the words
`1`/`true`/`yes`/`on` and `0`/`false`/`no`/`off` (any case; missing or blank = the default);
anything else is a 400 naming the field — `"maybe"` is no longer read as false, nor an object as
true. Defaults are in parentheses.

| Method & path | Parameters (default; accepted range) | Returns |
| --- | --- | --- |
| `GET /api/health` | — | `status`, active `dataRoot`. |
| `GET /api/files` | `dir` (`.`) | Sub-folders plus files matching the supported patterns: `name`, `path`, `type`, `plotKind`, `modified` (`st_mtime`, seconds), `size` (bytes), and `modelSave` for `.rmc6f` files. Live Data polls this. |
| `POST /api/dialog/folder` | JSON `dir` (`.`): where the native picker opens | `path`, `name` of the chosen folder, which becomes an allowed data root; 400 when cancelled. |
| `GET /api/plot` | `path` | One supported file rendered as a PNG. |
| `GET /api/plot/metadata` | `path` | `kind`, `title`, `metrics` (`rwp`, `final_chi_r`). |
| `GET /api/plot/data` | `path` | Metadata plus `xLabel`, `yLabel` and `series` (`label`, `x`, `y`; a NaN point is `null`) for the SVG plots, and for a `.log` file `chiColumn`, the χ² column charted (the last one), and `chiTerms` — every χ² term of the run's logs (the columns after `Time moves_acc moves_gen`) and their total, in ln: `names` and `series` (null when the logs name different terms), `total` (the ln of each row's sum of terms) and `segments` (rows per log); null for a log whose line 1 names fewer than four columns — what the AI Copilot and the watchdog judge convergence on (the chart draws `series`); 400 for an unsupported file. An xPDF transform (`<stem>_FT_XFQ<n>.csv`) also carries `uncertainty`, its G(r) error ribbon (`rmc_toolkits.ft_uncertainty.ft_uncertainty_for_run`, from `<stem>.dat`, the input data file it names — read only inside the data roots —, `<stem>_XFQ<n>.csv` or `_FQ<n>.csv` and `<stem>_PDFpartials.csv`): `status` (`propagated`, `unavailable` or `failed`), `reason` (why there is no ribbon), `sigma` (σ(r) on the file's r grid, or null), `transform`, `reproduction` (`tolerance`; `gr` and `fq`: `residual`, `rms`, `pass`, the fitted `offset` and `scale`), `convolutionCheck`, `correlation` and `sources` (docs/algorithms/run-dashboard.md, "The G(r) error ribbon"); a file that cannot be read gives a `failed` payload, never an error. A column of an xPDF file whose header names an uncertainty is not a series: it is the experimental series' `sigma` when clean. |
| `POST /api/convert/frac` | JSON `path` (a `.rmc6f`), `outputPath` (a `Frac*.txt` file; default next to the source), `overwrite` (false; a strict boolean) | `path`, `name` of the written `Frac_coord_<stem>.txt`, and `parseWarning` (atom lines the shared grammar skipped, or null); 409 if it exists and `overwrite` is false. A file with no full-layout atom line (none parsed, or coordinates-only lines), an `outputPath` not named `Frac*.txt` (a link counts as the file it leads to), or that would replace a file whose own name differs (`FRAC_A.TXT` on a disk that ignores case), or that is a directory, and a bad header are 400s. The file is written through a temporary sibling renamed into place, so a failed conversion never replaces an existing one. |
| `GET /api/structure` | `dir`; `maxPoints` (1 000 000; integer, clamped to [100, 1 000 000]) | Atoms folded into one unit cell (sampled per site above `maxPoints`), `totalAtoms`, `elementCounts`, `atomIndices`, `supercell`, `latticeVectors`, the `.rmc6f` move counters `moves` (`generated`, `tried`, `accepted`, `accumulatedTimeS`) when the header has them, the parse report `parseReport` with its one-line `parseWarning` (or `null`), `labelWarnings` (sentences about site and cell labels that do not fit the positions: `[]` means the labels fit, and a warning is a question, not a verdict), and `basis`, the average-structure basis from the same read (`rmc_toolkits.structure_basis`, the rows `structureFromRmc6f` gives a browser-loaded run): per reference number, sorted, `el` (the first atom's species), `referenceNumber`, `frac` (per-axis circular mean of the unit-cell fraction, in [0, 1)), `mean` (the arithmetic mean unwrapped about it), `covFrac` (population covariance, unit-cell fractions²), `dispA` (rms displacement, Å, full metric), `count` and `elementCounts` over every copy; `[]` when no atom carries a reference number (a coords-only file). The Detected SG card, its CIF export and the AI Copilot's `detect_symmetry` / `measure_symmetry_lowering` read it. Above `MAX_BASIS_SITES` = 2000 sites (the space-group finder's cap, `MAX_SYMMETRY_SITES`, above which every reader reports "not analysed") `basis` is `null` and `basisOmitted` is `{sites, cap}`; otherwise `basisOmitted` is `null`. An invalid header or a file with no parseable atom is a 400, and so is a basis that is not finite (a coordinate too large to fold into the cell). Unlike the other routes, its keys are not sorted: `elementCounts`, `atomIndices` and each basis row's `elementCounts` list the species in the order the `.rmc6f` first lists them, as `structureFromRmc6f` does. Includes `source` and `modelSave`. |
| `GET /api/kde/slice` | `dir`; `element` (all; case-insensitive; an element the file lacks is a 400 naming those it has, and a file with no parseable atom is a 400); `orientation` `a`/`b`/`c` (`c`), any other value = custom normal `nx`, `ny`, `nz` (0, 0, 1; finite, not all zero) with an optional in-plane frame `ux`, `uy`, `uz`, `vx`, `vy`, `vz` (all six or none; each axis non-zero and orthogonal to the normal and to the other, within 10⁻⁶; ignored for the presets; the page always sends it, and without it the library's own frame is used, which for e.g. (1 1 0) is the page's rotated by 90°); `z` (0.5; finite, clamped to [0, 1]); `dz` (0.08; 0 < dz ≤ 1); `bw` (0.03; > 0, SciPy `gaussian_kde` scalar factor); `grid` (120; integer, clamped to [16, 400]); `levels` (8; integer in [0, 64]); `log` (false) | Density grid, `extent`, contour polylines, `slabCount`, `fitCount`, slab/plane geometry, `kernel` (`covariance`, `sigmaMinor`, `sigmaMajor`; in-plane fractional units; `H = bw²·C`, `C` the covariance of the slab's atoms), `message` (why nothing was drawn — the same texts as the browser worker, plus `engine` when the server's SciPy cannot evaluate the kernel), `messageCode` (that reason's `KDE_MESSAGES` key, `null` when drawn) and `warnings` (`subgrid`, `unresolved`). **`z` and `dz` are fractions of the unit cube's projection range along the slice normal** (equal to cell-edge fractions only for the `a`/`b`/`c` presets). `z` is clamped to [0, 1], and the payload's `z` and `center` echo the clamped value; `dz` is echoed as given. `depth`/`depthThickness` are in depth-projection units. The slab, bandwidth and grid stay in fractional coordinates, with no conversion to Å. The KDE fit uses at most 6000 rows — slab atoms plus their periodic images within the kernel margin, so at larger `bw` a few thousand atoms already reach the cap; above it the server and the browser sum different subsamples (maps differ by several percent of the peak). Includes `source` and `modelSave`. |
| `GET /api/pca/sites` | `dir`; `probability` (0.5; 0 < p < 1) | Per-site displacement tensor and thermal ellipsoid table (`sites`: per site also `nonGaussianity` — Mardia's multivariate excess kurtosis — `excessKurtosis` with `axisResolved`, `zeroSpread`, `elementCounts` and `mixed`), `referenceNumbers`, `elements`, `totalAtoms`, `latticeVectors`, `supercell`, `parseWarning` (atom lines the `.rmc6f` grammar skipped — non-finite coordinates, unparsed lines, a header count mismatch — or `null`), `labelWarnings` as in `/api/structure` (`[]`: the labels fit). Includes `source` and `modelSave`. |
| `GET /api/pca/kde` | `dir`; `referenceNumber` (integer) or `element` (pools that element's sites; neither pools every atom); `bw` (`scott`; `scott`, `silverman` or a number > 0); `bwScale` (1.0; > 0); `grid` (48; integer, clamped to [8, 128]); `extent` (3.0; > 0, box half-width in kernel-broadened σ); `cubicBox` (false: only sizes the display box `boxHalfWidths`; the volume is always sampled on the per-axis box `halfWidths`); `probability` (0.5; 0 < p < 1); `projections` (true) | PCA frame, ellipsoid, and the separable 3D KDE volume (+ three wall projections), with the captured `mass`, `nonGaussianity`, `axisResolved` and `boxHalfWidths`; `labelWarnings` as in `/api/pca/sites`. A zero-spread site (λ₁ < 10⁻⁸ Å², e.g. an average configuration) is a 400. A volume that captures less than 10⁻⁶ of the density (every kernel between the grid nodes: a tiny `bw`/`bwScale` or a huge `extent`) is a 400, not an all-zero volume. Includes `source` and `modelSave`. |
| `GET /api/pca/orientation` | `dir`; `referenceNumber` or `element` as above; `frequency` (auto: the recommended value; integer in [1, 64]); `weight` (`count`; `count`, `amplitude`, `amplitude2`); `minAmplitude` (0 Å; ≥ 0); `minAmplitudeQuantile` (0; in [0, 1)); `smoothing` (0; integer in [0, 64]); `frame` (`cartesian`; or `pca`); `geometry` (true: include cell polygons) | Goldberg-cell histogram of displacement directions: `enhancement`, `zScore` (local, uncorrected), peak direction with `peakSignificance` (exact Poisson tail, Šidák over all cells) and `peakCellRadiusDeg` (the peak cell's circumscribed radius, the bound within which the direction is named), `mapSignificance` / `mapPValue` (Pearson's X² against its exact-moment isotropic reference; `null` below 0.1 expected coincident pairs) with `mapNullSd`, `mapNullSkewness`, `mapExpectedPairs`, `antipodalAsymmetry` against its exact null (`…Null`, `…NullSd`, `…Z`, `…Significant` at z > 3), `orientationAnisotropySignificance` (Bingham); the legacy `significance` (an RMS local z) and `peakZScore` are kept but are not significances. `parseWarning` and `labelWarnings` as in `/api/pca/sites`. Includes `source` and `modelSave`. |
| `GET /api/triplets` | `dir`; `end1`, `apex`, `end2` (elements, case-insensitive; `apex` is the central atom); `r12Min` + `r12Max` (required, Å, inclusive; 0 ≤ `r12Min` < `r12Max` ≤ 15); `r23Min` + `r23Max` (optional pair, default = the 1-2 window; 0 ≤ `r23Min` < `r23Max` ≤ 15); `binWidth` (1.0°; ≥ 0.05) | Bond-angle histogram, bond-length statistics (`count` = B-centred bond vectors, `uniqueBonds` = physical bonds), coordination histogram and its `coordinationSummary` (`mean`, `modal` — the lowest count on a tie —, `modalShare`, `unbondedShare`; null without central atoms) (payload of `triplets.bond_angle_summary`), `parseWarning`. A spec that would form more than `APP_MAX_ANGLES` = 5×10⁷ angles is a 400 naming the count, before any angle is formed. The 15 Å, 0.05° and 5×10⁷ caps are API limits; the engine itself is unrestricted. Includes `source` and `modelSave`. |
| `GET /api/clusters` | `dir`; `element` (case-insensitive); `rMin` + `rMax` (required, Å, inclusive; 0 ≤ `rMin` < `rMax` ≤ 8): the bond window that links the element's atoms into finite clusters in the average structure | Cluster distortion against a shuffle null (payload of `clusters.cluster_distortion`): the cluster templates (reference sites, cell offsets, edges, average-structure edge lengths and their sampling errors), the selected cluster kind, observed statistics (edge ladder, ladder width, shape rms, breathing sd; tetrahedra: E/T2 mode rms and T2 trigonality; gyration-axis fractions near <100>/<110>/<111>) with the null's mean, sd and z over 200 shuffles, and `shapeNull` (`mean`, `sd`, `z` of the shape statistics against a null that keeps each cluster's own breathing), outliers (bonds outside the window, contacts between clusters), `extended` when the window links an infinite network, `parseWarning`, `labelWarnings` as in `/api/structure` (`[]`: the labels fit), and the engine's `verdict` (always): Findings `{answer, because, evidence}` for distorted, lessDistorted, breathing, rigid, staticDistortion, splitMemberSites, trigonalLean, favouredAxes and the window, with the rules it applied (`rules`; each evidence record carries the `bar` it was held to, higher in z for the questions behind distorted; docs/algorithms/ai-assistant.md, Step 18). When the element shares a site, `kinds` lists all finite cluster kinds with `members`, `edges`, `neighbours` and `clusters`. The response adds `singleAtoms`, `networkAtoms` and `bondLengthsForeign` (count, mean and sd per foreign element). The verdict gives `too_few_clusters` if bonds exist but no finite kind qualifies and the network holds fewer than half the atoms. Groups of eight or more supply average edges and errors. Without such a group `ideal` is absent. The shuffle statistics are empty below 20 exchangeable clusters. Asking for `Va` on a shared site returns 400 (`Va is an empty place`). No page uses this endpoint. Includes `source` and `modelSave`. |
| `GET /api/distortion` | `dir`; `centre`, `ligand` (elements, case-insensitive); `rMin` + `rMax` (required, Å, inclusive; 0 ≤ `rMin` < `rMax` ≤ 8): the bond window of the centre's ligands | Polyhedral distortion of the centre's coordination polyhedra (payload of `distortion.polyhedral_distortion`): `centres`, the `coordination` histogram and its `coordinationSummary` (as `/api/triplets`), the `polyhedron` measured (the most common `coordination` n among centres with a ligand, the lowest on a tie; `shape` `octahedron` for 6, `tetrahedron` for 4, else null; `idealAngle` 90° or arccos(−1/3); `cisAngles` 12 or 6) and `skipped` (centres with another count); `configuration` and `average` each with `polyhedra` and the summaries (`count`, `mean`, `sd`, `p10`, `median`, `p90`) of `bondLength`, Baur's `distortionIndex` and, for octahedra and tetrahedra, Robinson's `quadraticElongation` and `angleVariance` (deg²) and, for octahedra, `transAngle`; `average` (the average-structure basis's centre sites, a site counting as its majority species) adds `sites` (per centre site: `referenceNumber`, `element`, `mixed`, `copies`, `coordination`, sorted `bondLengths`, its own indices) and `reason` (`no_basis`, `no_centre_sites`, `coordination_differs`, or null); `rules`, `parseWarning`, `labelWarnings` as in `/api/structure` (`[]`: the labels fit) (docs/algorithms/ai-assistant.md, Step 21). An unknown element, an inverted window, a window with no polyhedra (no centre with a ligand, or one ligand the most common count) and a window holding more than `APP_MAX_BONDS` = 10⁶ bonds (counted before any is stored) are 400s. The AI Copilot's `polyhedral_distortion`; no page uses it. Includes `source` and `modelSave`. |
| `GET /api/volume` | `dir` (`.`); `data`, a measured 3D volume (`.h5`, `.hdf5` or `.nx`) by its path below `dir`, as the run's control file names it; `part` (with `data`; `data` or `calc`) | For the Volume Fit page. Without `data`: `control`, the control file `<stem>.dat` of the model the server opens (`name`, `text` with its byte-order mark, `problem`: why `text` is null when it is larger than 1 MB), or null; and `files`, the names of the HDF5 files in that folder and of the text volumes that have a `_calc.dat`, not of those in its subfolders. With `data`: the bytes of that file, or of the `<name>_calc.h5` beside it. Served only if both files exist, are regular files inside the data roots (links followed) and begin as an HDF5 file. A path that is absolute or holds a backslash is a 400; one that leaves the data roots is a 403, whether or not there is such a file. A link put in the place of a file or folder during the request is not followed, neither for the names nor for the files (Windows cannot open a path step by step: there a second look at the path stands in for that, for the files only). A file that changes while it is sent ends short of its `Content-Length`, so the download fails. |
| `GET /api/ripples` | `path` (repeated, at most 16, one folder: the run's fit files `<stem>_FT_XFQ<n>.csv`, `_PDF<n>.csv`, `_Xray_PDF<n>.csv`, `_FQ<n>.csv`, `_SQ<n>.csv`); `qmax` (0 < Q ≤ 200), `qmin` (< `qmax`) and `window` (`none` \| `lorch`): the caller's word on a real-space dataset whose files do not give its transform | Fourier termination ripples, from the run's files and first principles (payload of `ripples.ripples_for_run`, the browser's `src/ripplesRun.js`, golden `ripples_fixture.json`): `datasets` (per fit file: `status` `assessed` \| `unavailable` \| `failed` and `reason`; `kind`, `number`, the `.dat` `block`; `fit` — how RMCProfile makes the model it compares, `risk` `high` \| `matched` \| `unknown` \| `none` and `because`; `transform` (`qMin`, `qMax`, `dQ`, `nQ`, `rule`, `window`, `source`, `windowKnown`, the reproduction or the input map); `resolution` (`nyquistStep`, `fwhm`, `mainLobe`, `ripplePeriod`); `processing` (Auto StoG / stog)) (docs/algorithms/run-dashboard.md, "Termination ripples"). A bad argument is a 400 naming it; a file outside the data roots a 403; an input file the `.dat` names outside them reads as absent. The AI Copilot's `check_ripples` in Flask mode; no page uses it. |
| `GET /api/modulations` | `dir`; `element` (optional, case-insensitive; every element when absent or `all`) | `modulations.displacement_modulations` separates sites with multiple species names (including `Va`) from sites with one. In a file with shared sites, `sharedSites` gives one row per real element and shared site with `outcome`, `pAnyWave`, `waves` (`wavevectors`, `firstJudged`, `amplitudeA` with a signed doubling vector or size and its error, or null), `wavevectorNotTold`, `strongerNotJudged`, `notJudged`, `untested`, `total` and `moreMayExist`. The shuffle counts each atom of that element separately, including repeats in one cell. One atom gives `not_testable`. Only a site of `Va` alone makes `Va` available as an element. A size without a direction is the continuous peak for motion along a line and √2 times the radius for circular motion. Rankings sort by exact value, then by grid index within groups tied to the first value at relative tolerance 10⁻⁹ (in a wave's names, the fitted wavevector comes first in its group). The per-call budget of 30 billion shuffle work units applies in element name order, then increasing site number regardless of file order. An unfinished question and all later questions give `too_long`, `pAnyWave: null` and `waves: []`. Asking for one element can finish more of its sites without changing the correction. Shared sites give no neighbour verdict. The Fourier rows in `elements` are independent of this budget and gain `siteRefs` listing only the sites counted in `sites`. For sites with one species, each element has the zone-boundary points (½,0,0)…(½,½,½) the supercell can hold and the five strongest modes (±q once), each with its ratio to the median power over all q ≠ 0, its percentile, its `polarisation` (`direction`, a Cartesian unit vector; `uvw`, the same as a direct-lattice [u v w], largest component 1; `share` of the power at q along it; null without power), and the verdict: its calibrated `sigma` (null for −∞, 40 for +∞), `kind`, `ordered`, `because`, `bar`; per element `verdict` (`cellDoubling`, `generalOrder`, `longWave`); `family` (the points and modes the corrections counted and their `elements`, every element moving on a site it fills alone, whichever `element` names) and `rules`; `untestable` zone-boundary points (an odd supercell axis), `parseWarning`, `labelWarnings` as in `/api/structure` (`[]`: the labels fit; Step 19). The AI Copilot's `analyze_modulations`; no page uses it. Includes `source` and `modelSave`. |
| `POST /api/scaling/preview` | JSON `path` (a `stog.inp` or an S(Q) data file); `kind` (`auto`: a `.inp` or a name containing `input` is read as a stog input, a `.inp` that fails to parse is a 400 with its parse error, and any other name falls back to data; `inp`, `data`); `inspect` (false: only parse the source). Numeric overrides, each a finite number: `qmin` (≥ 0), `qmax`, `rho0`, `bAvgSq`, `bSqAvg`, `massDensity`, `rCutoff` (≥ 0; data mode 1.0), `rmax` (data mode 50), `nr` (data mode 5000; integer), `r0`, `rFitMin`, `rFitMax`. Text: `formula`, `c1Mode` (`sweep`), `amplitude` (`density`). Booleans (strict, as above): `lorch` (data mode false), `lowQCorrection` (true), `robust` (true), `despike` (false), `useSigma` (true). `mode` (`auto`; `manual` takes `a`, a finite non-zero number, and `b` (0; finite), falling back to the `stog.inp` values); low-r enforcement controls `enforce` (boolean), `enforceCutoff` (finite, ≥ 0 and below `rmax`), `peakWindow` (`[rmin, rmax]`, two finite numbers with rmin ≤ rmax) — defaults in [auto-stog.md](algorithms/auto-stog.md) | `source`, `dataFile`, `kind`, `mode`, the parsed `inp` and data `header`; `result` (`a`, `b`, `converged`, `iterations`, `history`, `lowRRms`, `c1TailMean`); `diagnostics` (the CLI's diagnostics summary); `provenance`; `enforcement` (`cutoff`, `peakRmin`, `peakRmax`, or `null`); plot `guides`; `warnings` (the coefficient warnings the CLI prints, e.g. a `formula`'s ⟨b²⟩ left unused because its ⟨b⟩² disagrees with `bAvgSq`; `[]` when none); and `series`, the S(Q)/G_K(r)/D(r) curves (+ low-r–enforced versions). A `stog.inp` supplies every value not overridden; data mode requires `qmin`, `qmax`, a density (`rho0`, `massDensity` + `formula`, or a `NUMBER_DENSITY ::` header) and ⟨b⟩² (`bAvgSq` or `formula`). |
| `POST /api/scaling/run` | As `preview`, plus `outDir` (`<source folder>/autoscale`), `outStem`, `force` (false) | Writes the classic stog file family + `<stem>_provenance.json` (the `rmc-autoscale` CLI writer: with a stog.inp and no `outStem`, the file names the stog.inp declares and `<stog.inp stem>_provenance.json`; otherwise `<stem>.sq`, `<stem>.gr`, … with `stem` = `outStem` or the data file's stem); returns `a`, `b`, `mode`, `outputs`, `outDir`, `diagnostics` and `warnings` (as `preview`). 409 when an output exists and `force` is false; 400 (even with `force`) when an output would overwrite the input data file or the stog.inp, when two outputs name one file (names compared case-insensitively), when an output path is a directory, or when an output folder cannot be created (a path component is a file). These checks run before any computation, and the family is written through temporary files renamed into place only after every write succeeded, so a failed run leaves no partial family. |

## Supported File Patterns

- Real-space PDF/G(r): `*_FT_XFQ1.csv`, `*_PDF1.csv`, `*_Xray_PDF1.csv`, the calculated-only
  `*_PDF1_Dummy.csv` and `*_Xray_PDF_Dummy1.csv`, `*_PDFpartials.csv`; also any other `.csv` with `PDF` in its
  name that does not end as another RMCProfile output does (`box_PDF1_old.csv`)
- Reciprocal-space S(Q): `*_FQ1.csv`, `*_SQ1.csv`
- RMCProfile EXAFS dataset outputs: `*-EXAFS-*_Q_OUTPUT.csv` (`k` vs `χ(k) k²`) and
  `*-EXAFS-*_R_OUTPUT.csv` (`r` vs Fourier-transform components)
- Bragg profiles: `*_bragg.csv`, `*_bragg_<bank>.csv`
- The ending decides, whatever the run's name holds; every ending, plotted or not, is listed in
  [run-dashboard.md](algorithms/run-dashboard.md), Step 2
- χ² logs: `*.log` (the run's `<stem>-NN.log` files; the last column is charted)
- Structure files: `*.rmc6f`, `Frac*.txt`

Most RMCProfile CSV parsers expect first-row labels followed by numeric rows. RMCProfile EXAFS
dataset Q-output files may include a descriptive title row before the column header;
`read_exafs_csv` handles that layout.

## Legacy CLI Scripts

```bash
pip install numpy matplotlib scipy seaborn
python src/RMC_plot.py --dir web_app/frontend/public/demo          # shows the plots
python src/RMC_KDE.py [--el Mn]
python src/RMC_3D.py            # needs mayavi
```

`RMC_plot.py` checks `*PDF*.csv` with `detect_plot_kind` before plotting G(r) or its partials.
A run named `box_PDF` still gets its F(Q) and Bragg plots once each.

`RMC_plot.py --save` writes one PNG per plot (`GTS_250K_FQ1.png`, `R-value.png`, …) into the
`--dir` folder, so save from a copy rather than the tracked demo folder:

```bash
cp -r web_app/frontend/public/demo /tmp/rmc_demo
python src/RMC_plot.py --dir /tmp/rmc_demo --save --no-show
```

`RMC_KDE.py` and `RMC_3D.py` expect `Frac*.txt` plus `.rmc6f` in the working directory.

## Tests

```bash
source .venv/bin/activate
MPLCONFIGDIR=/tmp/rmc_toolkits_matplotlib python -m unittest discover -s tests

# Frontend unit tests (vitest: engine ports and their Python goldens, components, AI Copilot)
cd web_app/frontend && npm test
```

## License and Citation

Released under the [GNU Affero General Public License v3.0](../LICENSE) © 2026 Tsung-Han Yang.

The AGPL is a strong copyleft license: you may use, study, modify, and redistribute this
software, but derivative works must also be released under the AGPLv3. Notably, if you run a
modified version as a **network service**, you must offer its complete source code to the users
of that service (AGPL §13). If you use rmc-toolkits in published research, please cite it.

HDF5 files are read with [h5wasm](https://github.com/usnistgov/h5wasm), software developed by the National
Institute of Standards and Technology (NIST), which contains the HDF5 library of The HDF Group. Their
licences are in [`web_app/frontend/public/licenses/h5wasm.txt`](../web_app/frontend/public/licenses/h5wasm.txt)
and are published with the site.
