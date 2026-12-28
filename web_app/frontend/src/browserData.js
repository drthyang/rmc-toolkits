// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { siteSpecies } from './siteLabel.js';
import { fileSigmaColumn, FT_FILE_RE } from './ftUncertainty.js';
import { isAtomsMarker, LINE_BREAK, parseFortranNumber, parseRmc6fAtoms, readRmc6fCellVectors, rmc6fParseWarning } from './rmc6f.js';
import { labelWarnings } from './siteLabels.js';

const SUPPORTED_NAMES = new Set(['scale_ft.gr', 'scale_ft.sq', 'scale_ft_rmc.fq', 'stog_input.dat']);

export const isStaticMode = () => {
    if (import.meta.env.VITE_STATIC_MODE === 'true') return true;
    if (import.meta.env.VITE_STATIC_MODE === 'false') return false;
    if (import.meta.env.DEV && !import.meta.env.VITE_API_BASE_URL) return true;
    return window.location.hostname.endsWith('github.io');
};

// File System Access API (window.showDirectoryPicker) powers static-mode Live Data.
// Chromium-only (Chrome/Edge/Arc/Opera); Firefox/Safari fall back to <input webkitdirectory>.
export const supportsFileSystemAccess = () => (
    import.meta.env.DEV && !import.meta.env.VITE_API_BASE_URL
        ? false
        : typeof window !== 'undefined' && typeof window.showDirectoryPicker === 'function'
);

export const WATCH_INTERVAL_MS = 3000;

// Stable fingerprint of a run's files; a change signals the dashboard should reload.
export const fileSignature = (items) => items
    .map((file) => `${file.path}:${file.modified ?? ''}:${file.size ?? ''}:${file.plotKind ?? ''}`)
    .sort()
    .join('|');

// The run's configuration as one string: the fileSignature of its .rmc6f
// entries alone, so a plot or .log that changes leaves it as it was. A Flask
// /api/files listing and a browser-loaded run's files give it alike; App.jsx
// compares it to tell that a new configuration was saved (configEpoch, and
// the AI Copilot's configKey).
export const configurationSignature = (items) => fileSignature(
    (items || []).filter((file) => file?.type === 'file' && /\.rmc6f$/i.test(file.name || ''))
);

// What RMCProfile writes after a run's name, with its plot kind; null: an output
// that is not plotted. The first match wins, so _FT_XFQ<n> stands before
// _XFQ<n>. Mirrors _OUTPUT_ENDINGS in plots.py.
const OUTPUT_ENDINGS = [
    ['exafs_q', /-EXAFS-.+_Q_OUTPUT\.csv$/],
    ['exafs_r', /-EXAFS-.+_R_OUTPUT\.csv$/],
    ['xpdf', /_FT_XFQ[0-9]+\.csv$/],
    ['pdf_partials', /PDFpartials\.csv$/],
    // _PDF<n>, _Xray_PDF<n> (or no number); calculated only: _PDF<n>_Dummy, _Xray_PDF_Dummy<n>.
    ['npdf', /PDF(?:[0-9]*|[0-9]+_Dummy|_Dummy[0-9]*)\.csv$/],
    ['xray_sq', /_FQ[0-9]+\.csv$/],
    ['neutron_sq', /_SQ[0-9]+\.csv$/],
    ['bragg', /_bragg\.csv$/],
    ['r_value', /-[0-9]{2,}\.log$/],
    [null, /_(?:XFQ[0-9]+|X?[FS]Q[0-9]*partials|X?[FS]Q[0-9]+_Dummy|FT_XFQ_dummy[0-9]*)\.csv$/],
    [null, /_(?:FT_SQ[0-9]+_[0-9]+|SQ_CONV[0-9]*|Magnetic_SQ[0-9]+_normalized)\.csv$/],
    [null, /(?:_anglehist_[0-9]+|\.singlecrystal_[0-9]+|_[QR]_OUTPUT)\.csv$/],
    [null, /_(?:metadata|fit|source_reflections|(?:nuclear|magnetic)_structure_factors)\.csv$/],
    // A Bragg bank has a free name, so every ending above comes first.
    ['bragg', /_bragg_(?!.*PDF).+\.csv$/],
];

// The plot kind of an output file, from its name; null: not plotted. The ending
// RMCProfile writes decides, whatever the run's own name holds (box_PDF_FQ1.csv
// is an F(Q)). Only a .csv with none of those endings (box_PDF1_old.csv) is taken
// by the word PDF in it. Mirrors detect_plot_kind() in plots.py; both are tested
// on fixtures/plot_kinds.json.
export const detectPlotKind = (name) => {
    const known = OUTPUT_ENDINGS.find(([, ending]) => ending.test(name));
    if (known) return known[0];
    if (name.includes('PDF') && name.endsWith('.csv')) {
        return name.includes('PDFpartials') ? 'pdf_partials' : 'npdf';
    }
    // Any RMCProfile STOG data file (r-space .gr, reciprocal .sq / .fq), not just the
    // default scale_ft.* names — runs often use descriptive data-file names.
    if (/\.(gr|sq|fq)$/i.test(name)) return 'stog';
    return null;
};

const isSupportedFile = (name) => (
    name.endsWith('.csv')
    || name.endsWith('.log')
    || name.endsWith('.rmc6f')
    || name.startsWith('Frac')
    || /\.(gr|sq|fq)$/i.test(name)
    || name.endsWith('.inp') // classic stog inputs feed the static Auto StoG page
    || SUPPORTED_NAMES.has(name)
);

const basename = (path) => path.split('/').pop() || path;
const dirname = (path) => path.includes('/') ? path.split('/').slice(0, -1).join('/') : '';

export const runStemFromOutputName = (name) => {
    const patterns = [
        [0, /^(.+)-\d{2,}\.log$/],
        [1, /^(.+)-EXAFS-.+_[QR]_OUTPUT\.csv$/],
        [1, /^(.+)_FT_XFQ\d+\.csv$/],
        [1, /^(.+)_[FS]Q\d+\.csv$/],
        [3, /^(.+)_Xray_PDF\d*\.csv$/],
        [1, /^(.+)_PDF(?:partials|\d+)?\.csv$/],
        [2, /^Frac_coord_(.+)\.txt$/]
    ];
    for (const [priority, pattern] of patterns) {
        const match = name.match(pattern);
        if (match) return { priority, stem: match[1] };
    }
    // A free bank name must yield to every known ending, even an unplotted one.
    const bank = /^(.+)_bragg(?:_.+)?\.csv$/.exec(name);
    return bank && detectPlotKind(name) === 'bragg' ? { priority: 1, stem: bank[1] } : null;
};

// Why a `.rmc6f` cannot be the run's configuration, or null when it can: a
// killed run can leave a 0-byte (or header-only) file beside valid ones, and
// picking it hid every usable model in the folder. Mirrors rmc6f_problem() in
// parsers.py: non-empty, with the Atoms marker in the first 64 KiB.
const RMC6F_HEAD_BYTES = 65536;

export const structureFileProblem = async (file) => {
    if (!file.size) return 'empty (0 bytes)';
    let head;
    try {
        head = await file.sourceFile.slice(0, RMC6F_HEAD_BYTES).text();
    } catch (error) {
        return `unreadable (${error.message || error})`;
    }
    return head.split(LINE_BREAK).some(isAtomsMarker) ? null : 'no Atoms section in its first 64 KiB';
};

// Code-point order, as Python's sorted() on str: localeCompare (and a picked
// folder's enumeration order) can rank '-'/'_' and upper/lower case
// differently from the backend and the CLI.
const byCodePoint = (a, b) => (a < b ? -1 : a > b ? 1 : 0);

const depth = (path) => path.split('/').length - 1;

// The run's configuration among `candidates` (the usable .rmc6f files of
// `files`), by the rule of parsers.find_run_configuration(): the one whose stem
// matches an output beside it, else the first by path. In both cases prefer
// the shallowest folder, then use the usual order within that depth.
export const pickStructureFile = (files, candidates) => {
    const rmc6fFiles = [...candidates].sort((a, b) => depth(a.path) - depth(b.path) || byCodePoint(a.path, b.path));
    const rmc6fByLocationAndStem = new Map(
        rmc6fFiles.map((file) => [`${dirname(file.path)}/${file.name.replace(/\.rmc6f$/, '')}`, file])
    );
    const outputStems = files
        .flatMap((file) => {
            const stemMatch = runStemFromOutputName(file.name);
            if (!stemMatch) return [];
            const output = {
                ...stemMatch,
                depth: depth(file.path),
                directory: dirname(file.path),
                sortName: file.name.toLowerCase()
            };
            // box_Xray_PDF1.csv can also be the neutron PDF of box_Xray.
            if (output.priority !== 3) return [output];
            return [output, { ...output, priority: 4, stem: output.stem + '_Xray' }];
        })
        .sort((a, b) => a.depth - b.depth || a.priority - b.priority
            || byCodePoint(a.sortName, b.sortName)
            || byCodePoint(a.stem, b.stem)
            || byCodePoint(a.directory, b.directory));

    for (const output of outputStems) {
        const match = rmc6fByLocationAndStem.get(`${output.directory}/${output.stem}`);
        if (match) return match;
    }
    return rmc6fFiles[0];
};

const chooseStructureFile = async (files) => {
    const allRmc6f = files
        .filter((file) => file.name.endsWith('.rmc6f'))
        .sort((a, b) => byCodePoint(a.path, b.path));
    const problems = await Promise.all(allRmc6f.map(structureFileProblem));
    const skipped = allRmc6f
        .map((file, index) => (problems[index] ? `${file.name} (${problems[index]})` : null))
        .filter(Boolean);
    return { file: pickStructureFile(files, allRmc6f.filter((_, index) => !problems[index])) ?? null, skipped };
};

// The RMCProfile run-control file: <structure stem>.dat, `KEY :: value` lines
// with `>`-prefixed sub-lines under FLAGS and *_DATA blocks. Several other .dat
// files live in a run folder (chi2.dat, optimization.dat, …) — the stem match
// is what disambiguates. Extracts the settings the AI assistant reasons about;
// returns null when the text has no `KEY :: value` structure (wrong file).
export const parseRunSettings = (text) => {
    const settings = {};
    const leadingNumbers = (value) => {
        const numbers = [];
        for (const token of value.trim().split(/\s+/)) {
            const parsed = Number(token);
            if (!Number.isFinite(parsed)) break;
            numbers.push(parsed);
        }
        return numbers;
    };
    let block = null;   // { type: 'flags' } | { type: 'dataset', entry }
    let matchedAnything = false;
    for (const rawLine of text.split(LINE_BREAK)) {
        const line = rawLine.trim();
        if (!line) continue;
        if (line.startsWith('>')) {
            if (!block) continue;
            const sub = line.slice(1).trim();
            const subMatch = /^([A-Z_]+)\s*::\s*(.*)$/.exec(sub);
            if (block.type === 'flags') {
                if (sub) block.list.push(subMatch ? subMatch[1] : sub.split(/\s+/)[0]);
            } else if (subMatch) {
                const [, subKey, subValue] = subMatch;
                if (subKey === 'FILENAME') block.entry.file = subValue.trim();
                if (subKey === 'FIT_TYPE' || (subKey === 'DATA_TYPE' && !block.entry.fit_type)) {
                    block.entry.fit_type = subValue.trim();
                }
                // A reciprocal-space dataset can also be fitted in real space
                // (RMCProfile Fourier-transforms it): one measurement, two fits.
                if (subKey === 'REAL_SPACE_FIT') block.entry.real_space_fit = true;
                if (subKey === 'RECIPROCAL_SPACE_FIT') block.entry.reciprocal_space_fit = true;
            }
            continue;
        }
        const match = /^([A-Z_\d]+)\s*::\s*(.*)$/.exec(line);
        if (!match) { block = null; continue; }
        matchedAnything = true;
        const [, key, value] = match;
        block = null;
        if (key === 'END') break;
        if (key === 'FLAGS') {
            settings.flags = settings.flags || [];
            block = { type: 'flags', list: settings.flags };
        } else if (key.endsWith('_DATA')) {
            settings.datasets = settings.datasets || [];
            if (settings.datasets.length < 8) {
                const entry = { block: key };
                settings.datasets.push(entry);
                block = { type: 'dataset', entry };
            }
        } else if (key === 'TITLE') settings.title = value.trim();
        else if (key === 'MATERIAL') settings.material = value.trim();
        else if (key === 'PHASE') settings.phase = value.trim();
        else if (key === 'TEMPERATURE') settings.temperature = value.trim();
        else if (key === 'ATOMS') settings.atoms = value.trim().split(/\s+/).filter(Boolean);
        else if (key === 'MINIMUM_DISTANCES') settings.minimumDistancesA = leadingNumbers(value);
        else if (key === 'MAXIMUM_MOVES') settings.maximumMovesA = leadingNumbers(value);
        else if (key === 'TIME_LIMIT') settings.timeLimit = value.trim();
        else if (key === 'SAVE_PERIOD') settings.savePeriod = value.trim();
        else if (key === 'WEIGHT_OPTIMIZATION') settings.weightOptimization = true;
    }
    return matchedAnything && Object.keys(settings).length ? settings : null;
};

// basename -> fit-function label (D(r), F(Q), …) from a parsed run-control file's
// datasets, keyed lower-case so a plot file can be labeled by the function it
// actually represents rather than a guess from its extension.
export const fitTypeByFilename = (settings) => {
    const map = new Map();
    (settings?.datasets || []).forEach((dataset) => {
        if (dataset.file && dataset.fit_type) {
            map.set(basename(dataset.file).toLowerCase(), dataset.fit_type.trim());
        }
    });
    return map;
};

// The run-control .dat sits next to the structure with the same stem. Selected
// from the RAW entries (isSupportedFile would drop it) so auxiliary .dat files
// (chi2.dat, weights_update.dat, …) are never picked up.
const chooseSettingsEntry = (entries, structureFile) => {
    if (!structureFile) return null;
    const wanted = structureFile.path.replace(/\.rmc6f$/, '.dat');
    return entries.find(({ path }) => path === wanted) || null;
};

// .dat entries to try as the run-control file, stem-matched first, then any other
// .dat as a fallback (a run folder has several — chi2.dat, optimization.dat, …),
// capped so a large data-.dat scan never dominates the load.
const runControlCandidates = (entries, settingsEntry) => {
    const dats = entries.filter(({ path }) => /\.dat$/i.test(basename(path)));
    const ordered = [];
    if (settingsEntry) ordered.push(settingsEntry);
    dats.forEach((entry) => { if (entry !== settingsEntry) ordered.push(entry); });
    return ordered.slice(0, 6);
};

// Attach the fit-function label each plot file is declared with in the run-control
// .dat, so the dashboard can title/label it by what it represents (a .gr fit as
// D(r) shows "D(r)", not "G(r)"). Reads only the head of each candidate — the data
// sections sit near the top — so a big data .dat is never read in full.
const pairFitTypes = async (files, entries, settingsEntry) => {
    for (const entry of runControlCandidates(entries, settingsEntry)) {
        try {
            const head = await entry.file.slice(0, 131072).text();
            const map = fitTypeByFilename(parseRunSettings(head));
            if (map.size) {
                files.forEach((file) => {
                    const fit = map.get(file.name.toLowerCase());
                    if (fit) file.fitType = fit;
                });
                return;
            }
        } catch {
            // Not a readable run-control file; labels fall back to the extension.
        }
    }
};

const transpose = (rows) => rows[0].map((_, index) => rows.map((row) => row[index]));

// An RMCProfile fit/partials CSV: a header line, then numeric rows. Blank lines
// are ignored (the header is the first non-blank line) and empty fields dropped,
// so trailing-comma rows parse. Every cell must be a number (E/D exponents) or an
// explicit non-finite token (NaN, Inf, ****), kept as NaN — a masked region;
// anything else throws, naming the true file line. Mirrors read_rmc_csv().
export const readRmcCsv = (text, name) => {
    const lines = text.split(LINE_BREAK)
        .map((line, index) => ({ line, number: index + 1 }))
        .filter(({ line }) => line.trim());
    if (!lines.length) throw new Error(`${name} is empty`);
    const labels = lines[0].line.split(',').map((label) => label.trim());
    const rows = lines.slice(1).map(({ line, number }) => {
        const values = line.split(',').map((value) => value.trim()).filter(Boolean);
        if (!values.length) return null;
        if (values.length !== labels.length) {
            throw new Error(`${name} line ${number} has ${values.length} values; expected ${labels.length}`);
        }
        return values.map((value) => {
            const parsed = parseFortranNumber(value);
            if (parsed === null) throw new Error(`${name} line ${number}: '${value}' is not a number`);
            return parsed;
        });
    }).filter(Boolean);
    if (!rows.length) throw new Error(`${name} does not contain numeric rows`);
    return { labels, data: transpose(rows) };
};

const csvValues = (line) => line.split(',').map((value) => value.trim()).filter(Boolean);

// The row's numbers, or null unless EVERY cell is a number or an explicit
// non-finite token (NaN rows are data). Same rule as _numeric_csv_values().
const numericCsvValues = (line) => {
    const values = csvValues(line);
    if (!values.length) return null;
    const parsed = values.map(parseFortranNumber);
    return parsed.some((value) => value === null) ? null : parsed;
};

const readExafsCsv = (text, name) => {
    const lines = text.split(LINE_BREAK);
    const dataStart = lines.findIndex((line) => numericCsvValues(line));
    if (dataStart <= 0) {
        throw new Error(`${name} does not contain an EXAFS column header and numeric rows`);
    }

    const labels = csvValues(lines[dataStart - 1]);
    const rows = lines.slice(dataStart).map((line, index) => {
        const values = numericCsvValues(line);
        if (!values) return null;
        if (values.length !== labels.length) {
            throw new Error(`${name} line ${dataStart + index + 1} has ${values.length} values; expected ${labels.length}`);
        }
        return values;
    }).filter(Boolean);
    if (!rows.length) throw new Error(`${name} does not contain numeric rows`);
    return { labels, data: transpose(rows) };
};

// The chi^2 terms of a log row: the columns after the clock time and the two
// move counters (`Time moves_acc moves_gen`), one per fitted dataset or
// constraint (line 2's WEIGHT PARAMETERS gives one weight to each). Only a log
// whose line 1 names them, four columns or more, has terms. Mirrors
// CHI_TERMS_START in parsers.py.
export const CHI_TERMS_START = 3;

const chiValue = (token) => {
    const value = parseFortranNumber(token);
    return value === null ? NaN : value;
};

// The chi^2 history of one RMCProfile `-NN.log`: the LAST column of every
// complete data row. Line 1 names the columns (`Time moves_acc moves_gen F(Q)_1
// … X_ray_(R)1`) and fixes the token count a data row must have (when it names
// fewer than two, the first data row does); line 2 (WEIGHT PARAMETERS) is
// skipped; a final line without a newline is dropped — Live Data re-reads the
// log while RMCProfile appends, and a half-written row would otherwise become
// the "final" chi^2. Rows are never dropped for their VALUE: a non-finite chi^2
// (NaN, Inf, Fortran ****) stays as NaN so a blown-up run shows as one.
// Returns { values, column, skippedRows, terms }; column is the last header
// name; terms is { names, values } — every chi^2 term's header name and its
// value per accepted row (CHI_TERMS_START) — or null for a log whose line 1
// names fewer than four columns. Mirrors read_chi_log() in parsers.py.
export const readChi = (text) => {
    const lines = text.split(LINE_BREAK);
    // Every complete line ends with a break: the last element is '' for a
    // terminated file, or the line RMCProfile is still writing.
    const unterminated = lines.pop();
    let skippedRows = unterminated.trim() && lines.length >= 2 ? 1 : 0;
    const header = lines.length ? lines[0].trim().split(/\s+/).filter(Boolean) : [];
    let expected = header.length >= 2 ? header.length : null;
    const column = expected !== null ? header[header.length - 1] : null;
    const termNames = header.length > CHI_TERMS_START ? header.slice(CHI_TERMS_START) : null;
    const termValues = termNames ? termNames.map(() => []) : null;
    const values = [];
    lines.slice(2).forEach((line) => {
        const parts = line.trim().split(/\s+/).filter(Boolean);
        if (!parts.length) return;
        if (expected === null) expected = parts.length;
        if (parts.length !== expected || parts.length < 2) {
            skippedRows += 1;
            return;
        }
        values.push(chiValue(parts[parts.length - 1]));
        if (termValues) parts.slice(CHI_TERMS_START).forEach((token, k) => termValues[k].push(chiValue(token)));
    });
    return { values, column, skippedRows, terms: termNames ? { names: termNames, values: termValues } : null };
};

// ln(max(χ², 1e-12)) per row, a non-finite χ² staying NaN (a gap): the
// chart's transform (plots.chi_history_ln).
const chiHistoryLn = (values) => values.map((value) => (Number.isFinite(value) ? Math.log(Math.max(value, 1e-12)) : NaN));

/**
 * Every chi^2 term of a log and their total, in the chart's ln transform, for
 * the Copilot and the watchdog (the chart draws the last column only):
 * { names, series, total, segments } — the terms' header names, one ln χ²
 * series per term, the ln of each row's sum of terms (NaN where a term is
 * non-finite) and the rows per log ([n] for one log). Null without terms.
 * Mirrors chi_terms_payload() in plots.py.
 */
export const chiTermsPlotData = (terms) => {
    if (!terms?.names?.length) return null;
    const rows = terms.values[0].length;
    const total = Array.from({ length: rows }, (_, row) => terms.values.reduce((sum, series) => sum + series[row], 0));
    return {
        names: [...terms.names],
        series: terms.values.map(chiHistoryLn),
        total: chiHistoryLn(total),
        segments: [rows]
    };
};

// A classic stog output: lines 1-2 (title, count) skipped; a row is kept when it
// has >= 2 tokens, all finite numbers (E or Fortran D exponents), and only the
// modal column count survives (first seen wins a tie), so a stray scalar line or
// a torn final row cannot enter the plot. Mirrors parsers.read_stog().
const readStog = (text, name) => {
    const groups = new Map();
    text.split(LINE_BREAK).slice(2).forEach((line) => {
        const parts = line.trim().split(/\s+/).filter(Boolean);
        if (parts.length < 2) return;
        const values = parts.map(parseFortranNumber);
        if (!values.every((value) => value !== null && Number.isFinite(value))) return;
        if (!groups.has(values.length)) groups.set(values.length, []);
        groups.get(values.length).push(values);
    });
    let rows = [];
    groups.forEach((group) => { if (group.length > rows.length) rows = group; });
    if (!rows.length) throw new Error(`${name} does not contain STOG numeric rows`);
    return transpose(rows);
};

// Rwp normalizes the fit residual by the observed signal, so it exists only when
// the observed column carries finite, non-zero data. Two degenerate cases return
// null rather than a number: no finite (observed, fitted) pair at all — a column
// of NaN would otherwise make the denominator NaN, and a falsy guard reports that
// as a perfect 0.000 — and a zero denominator, which offers no scale to normalize
// against. Callers render null as a dash. Mirrors rwp() in rmc_toolkits/parsers.py.
const rwp = (x, observed, fitted) => {
    void x;
    let denom = 0;
    let residual = 0;
    let pairs = 0;
    observed.forEach((value, index) => {
        const fit = fitted[index];
        if (!Number.isFinite(value) || !Number.isFinite(fit)) return;
        denom += value * value;
        residual += (fit - value) ** 2;
        pairs += 1;
    });
    if (!pairs || denom === 0) return null;
    return Math.sqrt(residual / denom);
};

// Column roles of an RMCProfile fit CSV for the R-factor. RMCProfile writes
// (x, calculated, experimental) — `Q, F(Q)_RMC, F(Q)_Expt`, `r(A), X_ray-calc,
// X_ray_exp_renorm` — so that positional order is the default; a header that
// names both roles (exp/obs vs calc/rmc/fit) overrides it, so the residual is
// always normalized by the measurement. Returns [calculated, experimental]
// indices, or null below three columns. Mirrors rwp_columns() in parsers.py.
const EXPERIMENTAL_LABEL = /exp|obs/i;
const CALCULATED_LABEL = /calc|rmc|fit/i;

export const isExperimental = (label) => EXPERIMENTAL_LABEL.test(label);

export const rwpColumns = (labels, nColumns = labels.length) => {
    if (nColumns < 3) return null;
    const names = labels.slice(1, nColumns).map((label) => String(label ?? ''));
    const experimental = [];
    const calculated = [];
    names.forEach((name, offset) => {
        if (isExperimental(name)) experimental.push(offset + 1);
        else if (CALCULATED_LABEL.test(name)) calculated.push(offset + 1);
    });
    if (experimental.length && calculated.length) return [calculated[0], experimental[0]];
    return [1, 2];
};

// The dashboard R-factor of a parsed fit CSV (see rwpColumns): rwp() with the
// experiment as the observed series. Mirrors fit_rwp() in parsers.py.
const fitRwp = (csv) => {
    const roles = rwpColumns(csv.labels, csv.data.length);
    if (!roles) return null;
    const [calculated, experimental] = roles;
    return rwp(csv.data[0], csv.data[experimental], csv.data[calculated]);
};

const pdfIndex = (name) => {
    const match = name.match(/PDF(\d+)\.csv$/);
    return match ? Number(match[1]) : 0;
};

const cleanAxisLabel = (label) => {
    const normalized = label.trim();
    if (normalized === 'Q') return 'Q (Å^{-1})';
    if (normalized === 'r' || normalized === 'R') return 'r (Å)';
    return normalized
        .replace('(A^-1)', '(Å^{-1})')
        .replace('(A^{-1})', '(Å^{-1})')
        .replace('(A)', '(Å)');
};

// Bragg x-axis from the data's column header: time-of-flight CSVs label the first
// column "Flight time (us)", shown as ToF in microseconds (the conventional neutron
// unit, used as-is). Everything else (e.g. "Q or theta") stays a Q axis.
const braggAxis = (header) => (
    /tof|flight|time/.test((header || '').toLowerCase()) ? 'ToF (µs)' : 'Q (Å^{-1})'
);

// Title and series label of the chi^2 history of one log column. The series is
// the LAST column of the RMCProfile .log — the chi^2 of one fit term
// (`X_ray_(R)1`: the X-ray real-space fit), not a total or an R-factor — so it
// is named by its header, never "R-value". Mirrors chi_history_labels() in plots.py.
export const CHI_HISTORY_Y_LABEL = 'ln(χ²)';
export const chiHistoryLabels = (column) => {
    const name = column || 'last log column';
    return { title: `χ² history: ${name}`, label: name };
};

// The function a fit CSV holds, read from its own data-column headers:
// `Q, F(Q)_RMC, F(Q)_Expt` → `F(Q)`; null when no data column names one.
// Mirrors fit_function_label() in plots.py.
const FIT_FUNCTION_RE = /([A-Za-z])\(([QqRr])\)/;
const RECIPROCAL_DATASET_RE = /_([FS])Q(\d+)\.csv$/;

export const fitFunctionLabel = (labels) => {
    for (const label of labels.slice(1)) {
        const match = FIT_FUNCTION_RE.exec(String(label ?? ''));
        if (match) return `${match[1]}(${match[2]})`;
    }
    return null;
};

// [title, y label] of a dashboard fit/partials CSV from what the file holds:
// *_FQn / *_SQn hold F(Q) (→ −⟨b⟩² at low Q, 0 at high Q), not S(Q) (→ 1) — the
// function comes from the headers, else the file name (FQ → F(Q), SQ → S(Q)),
// with "#n" for dataset n > 1 and no radiation claimed; PDFpartials hold the
// partial g_ij(r) (0 below closest approach, → 1), not G(r) (→ 0). `labels` may
// be empty before the file is parsed. Mirrors series_titles() in plots.py.
export const seriesTitles = (kind, name, labels = []) => {
    if (kind === 'xray_sq' || kind === 'neutron_sq') {
        const match = RECIPROCAL_DATASET_RE.exec(name);
        const [letter, index] = match ? [match[1], Number(match[2])] : [kind === 'xray_sq' ? 'F' : 'S', 1];
        const func = fitFunctionLabel(labels) || `${letter}(Q)`;
        return [index === 1 ? func : `${func} #${index}`, func];
    }
    if (kind === 'pdf_partials') return ['Partial g(r)', 'g(r)'];
    if (kind === 'xpdf') return ['xPDF', fitFunctionLabel(labels) || 'G(r)'];
    if (kind === 'npdf') return [name.replace(/\.[^.]+$/, '').split('_').pop(), fitFunctionLabel(labels) || 'G(r)'];
    if (kind === 'exafs_q') return ['EXAFS Q-space', 'χ(k) k²'];
    if (kind === 'exafs_r') return ['EXAFS R-space', 'FT[χ(k) k²]'];
    if (kind === 'bragg') return ['BRAGG', 'Intensity'];
    return [name, 'data'];
};

// Extension default for a STOG file: .gr G(r), .fq F(Q) (Keen's F(Q), → 0),
// else S(Q). Mirrors stog_function_label() in plots.py; the run-control
// FIT_TYPE wins when known.
// Port of plots.stog_function_label (keep in sync): classic stog scale.gr and
// the filtered *_ft.gr hold g(r) (-> 1 at large r); *_rmc.gr is Keen's G_K(r)
// and any other .gr keeps the generic G(r).
const stogFunctionLabel = (name) => {
    const lower = name.toLowerCase();
    if (lower.endsWith('.gr')) return lower === 'scale.gr' || lower.endsWith('_ft.gr') ? 'g(r)' : 'G(r)';
    if (lower.endsWith('.fq')) return 'F(Q)';
    return 'S(Q)';
};

export const plotMetadataFromFile = (file) => {
    const kind = file.plotKind;
    if (['xpdf', 'exafs_q', 'exafs_r', 'npdf', 'pdf_partials', 'xray_sq', 'neutron_sq', 'bragg'].includes(kind)) {
        // After parsing, the title reflects the file's own headers (plotData.title).
        const title = file.plotData?.title || seriesTitles(kind, file.name)[0];
        return { kind, title, metrics: file.plotData?.metrics || {} };
    }
    if (kind === 'r_value') return { kind, title: file.plotData?.title || chiHistoryLabels(null).title, metrics: file.plotData?.metrics || {} };
    if (kind === 'stog') {
        // Heading is the fit-function form from the run-control .dat (e.g. "D(r)")
        // when known, else the extension-based default; the file name shows beneath.
        const funcLabel = file.fitType || stogFunctionLabel(file.name);
        return { kind, title: funcLabel, metrics: file.plotData?.metrics || {} };
    }
    return null;
};

export const plotDataFromText = (file) => {
    const kind = file.plotKind;
    if (!kind) return null;

    if (kind === 'r_value') {
        const { values: yValues, column, terms } = readChi(file.text);
        if (!yValues.length) throw new Error(`${file.name} ${NO_CHI_VALUES}`);
        const { title, label } = chiHistoryLabels(column);
        return {
            kind,
            title,
            chiColumn: column,
            // Every χ² term and their total, for the Copilot and the watchdog
            // (the chart draws `series` only); null for a log without terms.
            chiTerms: chiTermsPlotData(terms),
            metrics: { final_chi_r: yValues[yValues.length - 1] },
            xLabel: 'Time steps',
            yLabel: CHI_HISTORY_Y_LABEL,
            series: [{
                label,
                x: yValues.map((_, index) => index),
                // Same clamp as plots.chi_history_ln; a non-finite chi^2 stays NaN (a gap).
                y: chiHistoryLn(yValues)
            }]
        };
    }

    if (kind === 'stog') {
        const data = readStog(file.text, file.name);
        const isRealSpace = file.name.toLowerCase().endsWith('.gr');
        // The run-control .dat declares the actual fit-function form (e.g. a .gr
        // file fit as D(r)); prefer it over the extension-based default.
        const funcLabel = file.fitType || stogFunctionLabel(file.name);
        return {
            kind,
            title: file.name,
            metrics: {},
            xLabel: isRealSpace ? 'r (Å)' : 'Q (Å^{-1})',
            yLabel: funcLabel,
            series: [{ label: file.name, x: data[0], y: data[1] }]
        };
    }

    const csv = ['exafs_q', 'exafs_r'].includes(kind)
        ? readExafsCsv(file.text, file.name)
        : readRmcCsv(file.text, file.name);
    const metrics = {};
    if (['xpdf', 'npdf', 'xray_sq', 'neutron_sq', 'bragg'].includes(kind) && csv.data.length >= 3) {
        metrics.rwp = fitRwp(csv);
    }
    if (kind === 'npdf') metrics.pdf_index = pdfIndex(file.name);

    // An xPDF file's own σ column (a header naming an uncertainty) is the
    // experimental series' error bar, not a curve (xpdfSigma ⟷ app._xpdf_sigma).
    const fileSigma = kind === 'xpdf' ? xpdfSigma(csv) : null;

    // One label source with Flask and the PNGs (seriesTitles ⟷ plots.series_titles).
    const [title, yLabel] = seriesTitles(kind, file.name, csv.labels);
    let xLabel = csv.labels[0] || 'x';
    if (kind === 'exafs_q') {
        xLabel = 'k (Å^{-1})';
    } else if (['exafs_r', 'xpdf', 'npdf', 'pdf_partials'].includes(kind)) {
        xLabel = 'r (Å)';
    } else if (['xray_sq', 'neutron_sq'].includes(kind)) {
        xLabel = 'Q (Å^{-1})';
    } else if (kind === 'bragg') {
        xLabel = braggAxis(csv.labels[0]);
    } else xLabel = cleanAxisLabel(xLabel);

    return {
        kind,
        title,
        metrics,
        xLabel,
        yLabel,
        series: csv.labels.slice(1).map((label, index) => {
            const column = index + 1;
            if (fileSigma && column === fileSigma.column) return null;
            const entry = { label: label.trim() || `Series ${index + 1}`, x: csv.data[0], y: csv.data[column] };
            return fileSigma && column === fileSigma.series ? { ...entry, sigma: fileSigma.values } : entry;
        }).filter((series) => series && series.y)
    };
};

// The σ column of an xPDF CSV, for its experimental series: { column, series,
// values }, or null without one. Only a clean column counts (usable_sigma's
// rule: σ finite and > 0 wherever r and G are), and never a column the fit's
// roles read as the model or the data. Mirrors _xpdf_sigma() in app.py.
const xpdfSigma = (csv) => {
    const column = fileSigmaColumn(csv.labels);
    const roles = rwpColumns(csv.labels, csv.data.length);
    if (column === null || !roles || roles.includes(column) || !csv.data[column]) return null;
    const [, experimental] = roles;
    const x = csv.data[0];
    const y = csv.data[experimental];
    const values = csv.data[column];
    for (let i = 0; i < values.length; i += 1) {
        if (Number.isFinite(x[i]) && Number.isFinite(y[i]) && !(Number.isFinite(values[i]) && values[i] > 0)) return null;
    }
    return { column, series: experimental, values };
};

// Run-history counters from the .rmc6f header (everything before "Atoms:"):
// how many moves were generated / tried / accepted and the accumulated running
// time. With the atom count these gauge sampling sufficiency (accepted moves
// per atom), so they feed the AI assistant's run context.
const readMovesMetadata = (text) => {
    // Same case-insensitive Atoms-marker rule as the atom parser (rmc6f.js).
    const marker = text.search(/^[ \t]*atoms\b/im);
    const header = text.slice(0, marker > 0 ? marker : 4000);
    const grab = (pattern) => {
        const match = pattern.exec(header);
        return match ? Number(match[1]) : null;
    };
    const moves = {
        generated: grab(/Number of moves generated:\s*([\d.]+)/),
        tried: grab(/Number of moves tried:\s*([\d.]+)/),
        accepted: grab(/Number of moves accepted:\s*([\d.]+)/),
        accumulatedTimeS: grab(/Accumulated time \(s\)[^:]*:\s*([\d.]+)/)
    };
    return Object.values(moves).some(Number.isFinite) ? moves : null;
};

// Circular mean of an angle-like quantity in [0,1): averages the box copies of a
// site's within-cell fraction so a boundary-wrapping site (≈0 ≡ 1) lands on the
// true position, and thermal displacement in a single snapshot averages out.
const TWO_PI = 2 * Math.PI;

/**
 * One average site (a basis row) for each of `centres` ({ referenceNumber, frac }, frac the
 * site's centre in fractions of the unit cell latticeVectors / supercell), from the atoms that
 * `siteOf(atom, at)` gives it (`at`: the atom in that cell, [0,1)³; no index, no site). Each
 * copy's offset from the centre (wrapped to the image nearest along each axis, or by the whole
 * cells in `atom.image` where siteOf sets them) goes to Cartesian Å through the
 * unit-cell vectors a_i = L_i / N_i, so the full metric enters:
 *   dr = Σ_i d_i a_i,   dispA = √(⟨|dr|²⟩ − |⟨dr⟩|²)  = √(trace of the Cartesian covariance)
 * (= √(3·U_iso) of the PCA page; the local-distortion signal the AI assistant's run context
 * aggregates per Wyckoff orbit), and gives the first two moments in unit-cell fractions:
 *   mean    = centre + ⟨d⟩          the arithmetic mean of the copies, unwrapped about the centre
 *   covFrac = ⟨d dᵀ⟩ − ⟨d⟩⟨d⟩ᵀ      population covariance, fractions² (÷ n, so a
 *                                    one-copy site has a zero covariance, not NaN)
 * `el` is the main element of `elementCounts`, `count` every atom of the site, whatever its
 * element. A centre no atom came to keeps count 0 and has no moments.
 */
export const averageSites = (centres, atoms, supercell, latticeVectors, siteOf) => {
    const unitVectors = latticeVectors.map((row, i) => row.map((value) => value / Math.max(supercell[i], 1)));
    const spread = centres.map(() => ({ n: 0, elements: {}, sum: [0, 0, 0], sumSq: 0, sumD: [0, 0, 0], sumDD: [0, 0, 0, 0, 0, 0] }));
    atoms.forEach((atom) => {
        const at = atom.coords.map((value, i) => ((value * supercell[i]) % 1 + 1) % 1);
        const index = siteOf(atom, at);
        if (index === undefined) return;
        const mean = centres[index].frac;
        const dr = [0, 0, 0];
        const df = [0, 0, 0];
        for (let i = 0; i < 3; i++) {
            let d = at[i] - mean[i];
            d -= atom.image ? atom.image[i] : Math.round(d);
            df[i] = d;
            for (let k = 0; k < 3; k++) dr[k] += d * unitVectors[i][k];
        }
        const acc = spread[index];
        acc.n += 1;
        acc.elements[atom.element] = (acc.elements[atom.element] || 0) + 1;
        for (let k = 0; k < 3; k++) acc.sum[k] += dr[k];
        acc.sumSq += dr[0] * dr[0] + dr[1] * dr[1] + dr[2] * dr[2];
        for (let k = 0; k < 3; k++) acc.sumD[k] += df[k];
        // Upper triangle: 00 11 22 01 02 12.
        acc.sumDD[0] += df[0] * df[0]; acc.sumDD[1] += df[1] * df[1]; acc.sumDD[2] += df[2] * df[2];
        acc.sumDD[3] += df[0] * df[1]; acc.sumDD[4] += df[0] * df[2]; acc.sumDD[5] += df[1] * df[2];
    });
    return centres.map(({ referenceNumber, frac }, index) => {
        const { n, elements, sum, sumSq, sumD, sumDD } = spread[index];
        if (!n) return { referenceNumber, frac, count: 0 };
        const meanSq = (sum[0] ** 2 + sum[1] ** 2 + sum[2] ** 2) / (n * n);
        const m = sumD.map((value) => value / n);
        const c = (k, i, j) => sumDD[k] / n - m[i] * m[j];
        const c01 = c(3, 0, 1), c02 = c(4, 0, 2), c12 = c(5, 1, 2);
        return {
            el: siteSpecies(elements, { ignoreVa: true }),
            referenceNumber,
            frac,
            dispA: Math.sqrt(Math.max(sumSq / n - meanSq, 0)),
            count: n,
            elementCounts: elements,
            mean: frac.map((value, i) => value + m[i]),
            covFrac: [
                [Math.max(c(0, 0, 0), 0), c01, c02],
                [c01, Math.max(c(1, 1, 1), 0), c12],
                [c02, c12, Math.max(c(2, 2, 2), 0)]
            ]
        };
    });
};

export const structureFromRmc6f = (file, maxPoints = 100) => {
    const name = file.path || file.name || 'structure file';
    const { latticeVectors, supercell } = readRmc6fCellVectors(file.text, name);
    // Shared line grammar with the Python parser (rmc6f.js ⟷ parsers.py): every
    // accepted line is validated, and what was skipped is reported rather than
    // silently yielding a short (or zero) atom count.
    const { atoms: parsedAtoms, report } = parseRmc6fAtoms(file.text);
    const parseWarning = rmc6fParseWarning(report);
    if (!report.hasAtomsSection) throw new Error(`${name} does not contain an Atoms section`);
    if (!parsedAtoms.length) {
        throw new Error(`${name}: no atoms could be parsed — ${parseWarning || 'the Atoms section is empty'}`);
    }
    const counts = {};
    const atomIndices = {};
    const atoms = [];
    const rnAcc = new Map();   // referenceNumber -> { sc:[3], ss:[3] } for the circular-mean centres
    parsedAtoms.forEach((atom) => {
        const { referenceNumber, element, coords, cellIndices } = atom;
        counts[element] = (counts[element] || 0) + 1;
        atoms.push({ element, referenceNumber, coords, cellIndices });
        // Old coords-only files carry no reference-site column, so there are no
        // per-site accumulators to build; the density view needs only the folded
        // positions below. Skip the average-structure basis for those.
        if (referenceNumber === null) return;
        if (!atomIndices[element]) atomIndices[element] = new Set();
        atomIndices[element].add(referenceNumber);
        // Accumulate this atom's within-cell fraction into its reference-number site.
        let acc = rnAcc.get(referenceNumber);
        if (!acc) { acc = { sc: [0, 0, 0], ss: [0, 0, 0] }; rnAcc.set(referenceNumber, acc); }
        for (let i = 0; i < 3; i++) {
            const wf = ((coords[i] * supercell[i]) % 1 + 1) % 1;   // within-unit-cell fraction
            acc.sc[i] += Math.cos(TWO_PI * wf); acc.ss[i] += Math.sin(TWO_PI * wf);
        }
    });

    // One representative site per reference number, centred on its circular-mean fraction (a
    // skewed or split site's circular mean leans to its mode) — the (element, fractional) basis
    // the symmetry finder consumes, with the moments the symmetry-averaged CIF export
    // (averageStructure.js) starts from and the counts that feed symmetry and CIF occupancies.
    const centres = [...rnAcc.entries()]
        .sort(([a], [b]) => a - b)
        .map(([referenceNumber, acc]) => ({
            referenceNumber,
            frac: [0, 1, 2].map((i) => {
                const a = Math.atan2(acc.ss[i], acc.sc[i]) / TWO_PI;
                return a - Math.floor(a);
            })
        }));
    const siteIndex = new Map(centres.map((site, index) => [site.referenceNumber, index]));
    const basis = averageSites(centres, atoms, supercell, latticeVectors, ({ referenceNumber }) => siteIndex.get(referenceNumber));

    const stride = Math.max(1, Math.ceil(atoms.length / maxPoints));
    const points = atoms.filter((_, index) => index % stride === 0).slice(0, maxPoints).map((atom) => {
        // Fold the box coordinate straight into one unit cell. Subtracting the cell
        // index first is equivalent (it only removes an integer before the mod), so
        // this also works for old files that carry no per-atom cell index.
        const unitCell = atom.coords.map((value, index) => ((value * supercell[index]) % 1 + 1) % 1);
        return {
            element: atom.element,
            referenceNumber: atom.referenceNumber,
            boxX: atom.coords[0],
            boxY: atom.coords[1],
            boxZ: atom.coords[2],
            x: unitCell[0],
            y: unitCell[1],
            z: unitCell[2]
        };
    });

    return {
        source: file.path,
        totalAtoms: atoms.length,
        sampledAtoms: points.length,
        sampleStride: stride,
        elements: Object.keys(counts).sort(),
        elementCounts: counts,
        atomIndices: Object.fromEntries(Object.entries(atomIndices).map(([key, value]) => [key, [...value].sort((a, b) => a - b)])),
        supercell,
        latticeVectors,
        basis,
        points,
        moves: readMovesMetadata(file.text),
        parseReport: {
            declaredAtoms: report.declaredAtoms,
            atomLines: report.atomLines,
            parsedAtoms: report.parsedAtoms,
            coordsOnlyAtoms: report.coordsOnlyAtoms,
            nonFiniteLines: report.nonFiniteLines,
            invalidLines: report.invalidLines,
            firstInvalidLine: report.firstInvalidLine,
            firstNonFiniteLine: report.firstNonFiniteLine
        },
        parseWarning,
        labelWarnings: labelWarnings(atoms, latticeVectors, supercell)
    };
};

export const readAndParseLocalPlotFile = async (file) => {
    if (!file.sourceFile) {
        throw new Error(`${file.name} is not backed by a browser file`);
    }
    const text = await file.sourceFile.text();
    return plotDataFromText({ ...file, text });
};

// --- the Dashboard's plot files: one source for the screen and the Copilot ----
//
// Which files the Dashboard charts and in what order, its χ² history and the
// structure's point cap. The Dashboard and the Copilot's run (copilotRun.js)
// both read them from here, so what the model is told the run holds is what
// the screen shows.

/** The structure's sampled points, as the Dashboard asks for them (worker and Flask /api/structure). */
export const DASHBOARD_MAX_POINTS = 100;

export const DASHBOARD_PLOT_ORDER = Object.freeze(['r_value', 'bragg', 'xray_sq', 'neutron_sq', 'exafs_q', 'exafs_r', 'xpdf', 'npdf', 'pdf_partials']);

/** A file the Dashboard charts: a known plot kind other than a STOG data file. */
export const isDashboardPlotFile = (file) => Boolean(file.plotKind) && file.plotKind !== 'stog';

const dashboardLogParts = (name) => {
    const match = name.match(/^(.+)-(\d{2,})\.log$/);
    return match ? { stem: match[1].toLowerCase(), sequence: Number(match[2]) } : null;
};

/** The Dashboard's order: by kind, then a run's logs by stem and sequence, then by name. */
export const compareDashboardPlotFiles = (a, b) => {
    const kindOrder = DASHBOARD_PLOT_ORDER.indexOf(a.plotKind) - DASHBOARD_PLOT_ORDER.indexOf(b.plotKind);
    if (kindOrder !== 0) return kindOrder;

    const aLog = dashboardLogParts(a.name);
    const bLog = dashboardLogParts(b.name);
    if (aLog && bLog) {
        const stemOrder = aLog.stem.localeCompare(bLog.stem);
        if (stemOrder !== 0) return stemOrder;
        if (aLog.sequence !== bLog.sequence) return aLog.sequence - bLog.sequence;
    }

    return a.name.localeCompare(b.name, undefined, { numeric: true, sensitivity: 'base' });
};

/** Every plot file the Dashboard lists (hidden ones included), in its order: a new array. */
export const dashboardPlotFiles = (files) => files.filter(isDashboardPlotFile).sort(compareDashboardPlotFiles);

const fileVersion = (file) => `${file?.modified ?? ''}:${file?.size ?? ''}`;

/**
 * The version a plot file's data is asked for (InteractivePlot's refreshKey,
 * plotDataCache's key): its own "modified:size", and for an xPDF transform
 * (<stem>_FT_XFQ<n>.csv) also the files beside it its error ribbon reads that
 * a folder listing shows — <stem>.dat, <stem>_XFQ<n>.csv, <stem>_FQ<n>.csv and
 * <stem>_PDFpartials.csv — so a Live Data round that rewrites one of them asks
 * for the ribbon again. (RMCProfile reads its input data file once, at the
 * start of a run, so that file never changes under a running job.)
 */
export const plotDataVersion = (file, files = []) => {
    const own = fileVersion(file);
    const match = file?.plotKind === 'xpdf' ? FT_FILE_RE.exec(file.name || '') : null;
    if (!match) return own;
    const [, stem, number] = match;
    const dir = dirname(file.path || '');
    const byPath = new Map((files || []).map((entry) => [entry.path, entry]));
    const companions = [`${stem}.dat`, `${stem}_XFQ${number}.csv`, `${stem}_FQ${number}.csv`, `${stem}_PDFpartials.csv`]
        .map((name) => byPath.get(dir ? `${dir}/${name}` : name))
        .map((entry) => (entry ? fileVersion(entry) : '-'));
    return [own, ...companions].join('|');
};

/** One plot file as the Dashboard holds it once read: with its plotData, or its parseError. */
export const parseDashboardPlotFile = async (file) => {
    try {
        return { ...file, plotData: await readAndParseLocalPlotFile(file) };
    } catch (plotError) {
        return { ...file, parseError: plotError.message || 'Could not parse plot file' };
    }
};

// --- R-value (chi^2 history) logs: which ones belong to one run ---------------
//
// RMCProfile writes <stem>-00.log, <stem>-01.log, … for one run (restarts append
// a sequence number). Python's related_r_value_logs() concatenates ONLY the logs
// that share the clicked log's stem in the same folder; the static-mode dashboard
// must do the same, or a folder holding two runs (a restart under a new stem, or
// a parent folder walked recursively) splices them into one curve.
const R_VALUE_LOG_RE = /^(.+)-(\d{2,})\.log$/;
const splitPath = (path) => String(path || '').split(/[\\/]/);

/** `<folder>/<stem>` of an RMCProfile run log (exact stem, as in Python). */
export const rValueGroupKey = (path) => {
    const parts = splitPath(path);
    const name = parts.pop() || '';
    const match = name.match(R_VALUE_LOG_RE);
    return `${parts.join('/')}/${match ? match[1] : name}`;
};

/**
 * The logs of the run to chart, and the other runs' groups. `rValueFiles` is in
 * display order (stem, then numeric sequence); the chosen group is the one whose
 * folder and stem match the structure file — the run the Model card describes —
 * else the first group.
 */
export const chooseRValueGroup = (rValueFiles, structurePath = null) => {
    const groups = new Map();
    rValueFiles.forEach((file) => {
        const key = rValueGroupKey(file.path || file.name);
        if (!groups.has(key)) groups.set(key, []);
        groups.get(key).push(file);
    });
    const all = [...groups.values()];
    if (!all.length) return { group: [], others: [] };
    let structureKey = null;
    if (structurePath) {
        const parts = splitPath(structurePath);
        const name = (parts.pop() || '').replace(/\.rmc6f$/i, '');
        structureKey = `${parts.join('/')}/${name}`;
    }
    const group = all.find((files) => rValueGroupKey(files[0].path || files[0].name) === structureKey) || all[0];
    return { group, others: all.filter((files) => files !== group) };
};

// --- more than one run folder in a picked folder -------------------------------
//
// A picked folder is read with its subfolders, so it can hold several runs. The
// app opens one model (chooseStructureFile); what is read beside that model has
// to come from its own folder.
const folderOf = (path) => splitPath(path).slice(0, -1).join('/');

/** Whether a listing holds a model (.rmc6f), readable or not. */
export const hasModelFile = (files) => (files || []).some((file) => file.type !== 'directory' && /\.rmc6f$/i.test(file.name || ''));

// A file name (lower case) that is `stem`, or `stem` followed by "_", "-" or ".".
const isOfStem = (name, stem) => name.startsWith(stem) && (name.length === stem.length || '_-.'.includes(name[stem.length]));

/**
 * The partial g(r) file of the open model, as a list of one, or [] when none is
 * its own: another run's partials are never shown as this model's. From the
 * whole list of the run's `files`, in the folder of `structurePath`, stems
 * compared without regard to case:
 *   - `<stem>_PDFpartials.csv`, even an empty one; none when two runs there
 *     differ in the case of that stem alone;
 *   - else the one partials file whose stem no other file there has, as a
 *     renamed model leaves it. (A file that also has the model's stem, the
 *     longer of the two, is the model's.)
 * With no model, the only partials file there is.
 */
export const modelPartials = (files, structurePath = null) => {
    const only = (list) => (list.length === 1 ? list : []);
    if (!structurePath) return only((files || []).filter((file) => file.plotKind === 'pdf_partials'));
    const folder = folderOf(structurePath);
    const beside = (files || []).filter((file) => file.path && file.type !== 'directory' && folderOf(file.path) === folder);
    const model = splitPath(structurePath).pop().replace(/\.rmc6f$/i, '').toLowerCase();
    const stemOf = (file) => /^(.+)_PDFpartials\.csv$/i.exec(file.name)?.[1].toLowerCase();
    const partials = beside.filter(stemOf);
    const own = partials.filter((file) => stemOf(file) === model);
    if (own.length) {
        // The spellings of the stem among the models, and among the run's outputs
        // (not Frac_coord_<stem>.txt, which is made from the model).
        const spellings = (stems) => new Set(stems.filter((stem) => stem?.toLowerCase() === model)).size;
        const models = beside.map((file) => /^(.+)\.rmc6f$/i.exec(file.name)?.[1]);
        const outputs = beside.map((file) => runStemFromOutputName(file.name)).map((output) => (output?.priority < 2 ? output.stem : null));
        return spellings(models) > 1 || spellings(outputs) > 1 ? [] : own;
    }
    const others = beside.filter((file) => !stemOf(file)).map((file) => file.name.toLowerCase().replace(/^frac_coord_/, ''));
    return only(partials.filter((file) => {
        const stem = stemOf(file);
        return !others.some((name) => isOfStem(name, stem) && !(model.length > stem.length && isOfStem(name, model)));
    }));
};

/**
 * The Dashboard's warning when the charts and the model of a browser-loaded run
 * (makeRunFromEntries) come from more than one folder, as a Problems row's
 * { source, message }; null for one folder. χ² logs do not count: only the
 * model's are charted, and that card names the other runs (chooseRValueGroup).
 */
export const runFoldersNotice = (run) => {
    const model = run?.structureFile ? folderOf(run.structureFile.path) : null;
    const charted = (run?.files || []).filter((file) => isDashboardPlotFile(file) && file.plotKind !== 'r_value');
    const folders = new Set(charted.map((file) => folderOf(file.path)));
    if (model !== null) folders.add(model);
    if (folders.size < 2) return null;
    // Named inside the picked folder; the picked folder itself by its own name.
    const root = `${run.name}/`;
    const name = model?.startsWith(root) ? model.slice(root.length) : model;
    return {
        source: `${folders.size} run folders`,
        message: name ? `Model from “${name}”, charts mixed.` : 'Charts mixed.'
    };
};

// The chi^2 history of ONE run: only the logs sharing the chosen stem and
// folder are concatenated (chooseRValueGroup — the stem of the structure file
// the Model card describes, else the first), exactly as Flask's
// related_r_value_logs() does server-side. Logs of other runs in the folder are
// named (otherRuns), never spliced in.
// plotDataFromText's error for a log with no chi rows. A header-only restart log
// (RMCProfile has just started it) is skipped silently when another log of the
// run parsed, as parsers.read_chi_log does.
const NO_CHI_VALUES = 'does not contain chi values';

/**
 * The chi^2 terms of one run's logs end to end (chiTermsPlotData each): the
 * total and the segments always; the names and the per-term series only when
 * every log names the same terms in the same order (a restart that changed
 * the fitted data or the constraints makes them different series: null, as
 * chiColumn). Null when a log has no terms. Mirrors read_chi_log's
 * concatenation in parsers.py.
 */
export const combineChiTerms = (parts) => {
    if (!parts.length || parts.some((part) => !part)) return null;
    const names = parts[0].names;
    const same = parts.every((part) => Array.isArray(part.names) && Array.isArray(names)
        && part.names.length === names.length && part.names.every((name, k) => name === names[k]));
    return {
        names: same ? [...names] : null,
        series: same ? names.map((_, k) => parts.flatMap((part) => part.series[k])) : null,
        total: parts.flatMap((part) => part.total),
        segments: parts.flatMap((part) => part.segments)
    };
};

export const combineRValueFiles = (rValueFiles, structurePath = null) => {
    const { group, others } = chooseRValueGroup(rValueFiles, structurePath);
    if (!group.length) return null;
    const otherRuns = others.map((files) => files[0].name.replace(/-\d{2,}\.log$/, ''));
    const withOthers = (file) => (otherRuns.length ? { ...file, otherRuns } : file);
    if (
        group.length === 1
        || !group.some((file) => file.sourceFile || file.plotData || file.parseError)
        || group.some((file) => file.sourceFile && !file.plotData && !file.parseError)
    ) {
        return withOthers(group[0]);
    }

    // parseErrors: the same failures as the parseError string, one
    // { name, message } per log, so the dashboard can show a one-line count
    // with the per-log list behind it (parseError itself is unchanged).
    const parsedFiles = group.filter((file) => file.plotData?.series?.[0]?.y?.length);
    if (!parsedFiles.length) {
        const failed = group.filter((file) => file.parseError);
        return withOthers({
            ...group[0],
            parseError: failed.map((file) => file.parseError).join('; ') || 'Could not parse the chi² logs',
            parseErrors: failed.map((file) => ({ name: file.name, message: file.parseError }))
        });
    }

    const yValues = parsedFiles.flatMap((file) => file.plotData.series[0].y);
    const chiTerms = combineChiTerms(parsedFiles.map((file) => file.plotData.chiTerms));
    const lastParsed = parsedFiles[parsedFiles.length - 1];
    const failedLogs = group
        .filter((file) => file.parseError && !file.parseError.endsWith(NO_CHI_VALUES));
    const parseErrors = failedLogs.map((file) => `${file.name}: ${file.parseError}`);
    // Label by the logs' own last-column header; say so if restarts disagree.
    const columns = [...new Set(parsedFiles.map((file) => file.plotData.chiColumn ?? null))];
    const { title, label } = chiHistoryLabels(columns.filter(Boolean).join(' / ') || null);

    return withOthers({
        ...parsedFiles[0],
        name: title,
        path: `r-value:${parsedFiles.map((file) => file.path).join('|')}`,
        sourceNames: parsedFiles.map((file) => file.name),
        sourceFile: undefined,
        parseError: parseErrors.join('; '),
        parseErrors: failedLogs.map((file) => ({ name: file.name, message: file.parseError })),
        plotData: {
            kind: 'r_value',
            title,
            chiColumn: columns.length === 1 ? columns[0] : null,
            chiTerms,
            metrics: { final_chi_r: lastParsed.plotData.metrics?.final_chi_r },
            xLabel: 'Time steps',
            yLabel: CHI_HISTORY_Y_LABEL,
            series: [{
                label,
                x: yValues.map((_, index) => index),
                y: yValues
            }]
        }
    });
};

/**
 * The χ² history the Dashboard charts: the r_value logs of `plotFiles` (in the
 * Dashboard's order) that are not hidden, combined for the run the structure
 * file names. `hiddenPaths` is any iterable of file paths.
 */
export const chartedRValueFile = (plotFiles, hiddenPaths = [], structurePath = null) => {
    const hidden = hiddenPaths instanceof Set ? hiddenPaths : new Set(hiddenPaths);
    return combineRValueFiles(
        plotFiles.filter((file) => file.plotKind === 'r_value' && !hidden.has(file.path)),
        structurePath
    );
};

// Build a run object from { path, file } pairs. Shared by the <input webkitdirectory>
// path (buildLocalRun), the File System Access path (buildLocalRunFromHandle), the
// Demo, and the Copilot's in-process run (openRunFolder.js).
export const makeRunFromEntries = async (entries) => {
    const files = entries
        .filter(({ path }) => isSupportedFile(basename(path)))
        .map(({ path, file }) => ({
            name: basename(path),
            path,
            type: 'file',
            plotKind: detectPlotKind(basename(path)),
            sourceFile: file,
            size: file.size,
            modified: file.lastModified
        }));
    if (!files.length) {
        throw new Error(`No supported RMCProfile files found in ${entries.length} selected files`);
    }

    const { file: rmc6f, skipped: skippedStructures } = await chooseStructureFile(files);
    const settingsEntry = chooseSettingsEntry(entries, rmc6f);
    await pairFitTypes(files, entries, settingsEntry);
    const directoryRoot = files
        .map((file) => file.path)
        .find((path) => path.includes('/'))
        ?.split('/')[0];

    return {
        name: directoryRoot || 'Local files',
        files,
        // Every picked file, supported or not: the G(r) error ribbon reads the
        // run's .dat and the input data file it names, whatever its extension
        // (ftUncertaintyRun.js).
        allFiles: entries.map(({ path, file }) => ({
            name: basename(path),
            path,
            type: 'file',
            sourceFile: file,
            size: file.size,
            modified: file.lastModified
        })),
        structure: null,
        structureFile: rmc6f || null,
        settingsFile: settingsEntry
            ? {
                name: basename(settingsEntry.path),
                path: settingsEntry.path,
                sourceFile: settingsEntry.file,
                size: settingsEntry.file.size,
                modified: settingsEntry.file.lastModified
            }
            : null,
        // Why there is no structureFile; null when there is one (each page
        // parses it on demand and shows its own loading cue).
        structureError: rmc6f
            ? null
            : skippedStructures.length
                ? `No usable .rmc6f file: ${skippedStructures.join(', ')}`
                : 'No model structure detected',
        diagnostics: {
            selectedFileCount: entries.length,
            supportedFileCount: files.length,
            plotFileCount: files.filter((file) => file.plotKind).length,
            hasStructureFile: Boolean(rmc6f)
        }
    };
};

export const buildLocalRun = async (fileList) => {
    const entries = [...fileList].map((file) => ({
        path: file.webkitRelativePath || file.name,
        file
    }));
    return makeRunFromEntries(entries);
};

// A GaTa4Se8 250 K run bundled as static assets under <base>/demo/ so the header's
// "Demo" button works in every mode (static, Flask, dev): each file is fetched and
// wrapped as a File, then fed through the same local-run path as folder selection.
const DEMO_FOLDER = 'Demo';
const DEMO_FILES = [
    'GTS_250K.rmc6f',
    'GTS_250K.dat',
    'GTS_250K-00.log',
    'GTS_250K-01.log',
    'GTS_250K-02.log',
    'GTS_250K_FQ1.csv',
    'GTS_250K_FQ1partials.csv',
    'GTS_250K_FT_XFQ1.csv',
    'GTS_250K_PDFpartials.csv',
    'GTS_250K_XFQ1.csv'
];

// One Demo file: { name, blob }, or { name, problem } when it did not come. Some
// network filters answer with a page of their own and status 200: none of the
// Demo's files begins with "<", as every HTML page does (after a byte order
// mark, which text() drops, and blank space).
const fetchDemoFile = async (name) => {
    try {
        const response = await fetch(`${import.meta.env.BASE_URL || '/'}demo/${name}`);
        if (!response.ok) return { name, problem: String(response.status) };
        const blob = await response.blob();
        const start = (await blob.slice(0, 1024).text()).trimStart();
        if (!start) return { name, problem: 'empty' };
        return start.startsWith('<') ? { name, problem: 'a web page came instead' } : { name, blob };
    } catch {
        return { name, problem: 'no connection' };
    }
};

const listed = (items) => (items.length > 1 ? `${items.slice(0, -1).join(', ')} and ${items.at(-1)}` : items[0]);

// The line for a Demo opened without the files `missing` ({ name, problem }):
// which, why, and what the app then lacks.
const demoNotice = (missing) => {
    const gone = (ending) => missing.some(({ name }) => name.endsWith(ending));
    const problems = [...new Set(missing.map(({ problem }) => problem))];
    const files = problems.map((problem) => (
        `${listed(missing.filter((file) => file.problem === problem).map(({ name }) => name))} (${problem})`
    ));
    const logs = missing.filter(({ name }) => name.endsWith('.log')).length;
    const noHistory = logs === DEMO_FILES.filter((name) => name.endsWith('.log')).length;
    const lost = [
        gone('.dat') && 'the run settings',
        noHistory && 'the χ² history',
        gone('_FQ1.csv') && 'the F(Q) plot',
        gone('_FT_XFQ1.csv') && 'the xPDF plot',
        // Read from either F(Q) file (ftUncertaintyRun.js, ripplesRun.js).
        gone('250K_XFQ1.csv') && gone('_FQ1.csv') && !gone('_FT_XFQ1.csv') && 'the check of the xPDF transform',
        gone('_PDFpartials.csv') && 'the partial g(r)'
    ].filter(Boolean);
    const costs = [
        lost.length && `${listed(lost)} ${lost.length > 1 || gone('.dat') ? 'are' : 'is'} missing`,
        logs && !noHistory && 'the χ² history is incomplete'
    ].filter(Boolean);
    return `The Demo opened without ${listed(files)}: ${
        costs.join(', and ') || `no plot or analysis needs ${missing.length > 1 ? 'them' : 'it'}`}.`;
};

/**
 * The Demo as a run (makeRunFromEntries). A file that cannot be loaded is left
 * out, as from a picked folder that lacks it, and `demoNotice` says so; without
 * the model it is an error.
 */
export const loadDemoRun = async () => {
    const answers = await Promise.all(DEMO_FILES.map(fetchDemoFile));
    const missing = answers.filter(({ problem }) => problem);
    const model = missing.find(({ name }) => name.endsWith('.rmc6f'));
    if (model) throw new Error(`Could not load demo file ${model.name} (${model.problem})`);
    const run = await makeRunFromEntries(answers.filter(({ blob }) => blob).map(({ name, blob }) => (
        // Preserve the folder prefix so the run name resolves to "Demo".
        { path: `${DEMO_FOLDER}/${name}`, file: new File([blob], name, { lastModified: Date.now() }) }
    )));
    return missing.length ? { ...run, demoNotice: demoNotice(missing) } : run;
};

// Recursively walk a FileSystemDirectoryHandle into { path, file } pairs. getFile()
// returns a fresh File each call, so re-walking the same handle reflects on-disk changes.
export const collectHandleEntries = async (dirHandle, prefix = '') => {
    const entries = [];
    for await (const [name, entry] of dirHandle.entries()) {
        const path = prefix ? `${prefix}/${name}` : name;
        if (entry.kind === 'file') {
            entries.push({ path, file: await entry.getFile() });
        } else if (entry.kind === 'directory') {
            entries.push(...await collectHandleEntries(entry, path));
        }
    }
    return entries;
};

export const buildLocalRunFromHandle = async (dirHandle) => {
    // Prefix with the folder name so paths match the webkitdirectory layout
    // (root folder as the first segment) and directoryRoot resolves to the folder.
    const entries = await collectHandleEntries(dirHandle, dirHandle.name);
    return makeRunFromEntries(entries);
};
