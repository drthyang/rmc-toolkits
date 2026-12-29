// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// The termination-ripple assessment of a browser-loaded run (a picked folder,
// the Demo, the Copilot's in-process run): the files beside the run's fit
// files read as rmc_toolkits.ripples.ripples_for_run reads them on the
// server, and assessed by the port of its engine (ripples.js). Flask mode gets
// the same result from /api/ripples. ripplesParity.test.js holds this module
// to the Python golden.
//
// Per fit file (<stem>_FT_XFQ<n>.csv, _Xray_PDF<n>.csv, _PDF<n>.csv,
// _FQ<n>.csv, _SQ<n>.csv): <stem>.dat (ripple_settings), for the transform of
// an X-ray F(Q) <stem>_XFQ<n>.csv else <stem>_FQ<n>.csv, for a real-space
// block the input file it names and the Auto StoG provenance
// (*_provenance.json, in the folder or its autoscale/) or classic stog input
// (*.inp, stog_input.dat) that made it. One result is kept per set of file
// versions and arguments.

import { readRmcCsv, rwpColumns } from './browserData';
import { assessDataset, autoStogTitle, BLOCKS, datasetFile, provenanceTransform, rippleSettings, stogTransform } from './ripples';
import { readStogInp, readStogXy } from './workers/autoScale';

const dirname = (path) => (path.includes('/') ? path.slice(0, path.lastIndexOf('/')) : '');
const joinPath = (dir, name) => (dir ? `${dir}/${name}` : name);
const versionOf = (file) => (file ? `${file.path}:${file.modified ?? ''}:${file.size ?? ''}` : 'absent');
const byCodePoint = (a, b) => (a < b ? -1 : a > b ? 1 : 0);

// `name` (a .dat FILENAME) against the fit file's folder, `.`/`..` resolved;
// null for an absolute path (never inside a picked folder).
const resolveRelative = (dir, name) => {
    const clean = String(name).replace(/\\/g, '/');
    if (clean.startsWith('/') || /^[A-Za-z]:\//.test(clean)) return null;
    const parts = dir ? dir.split('/') : [];
    for (const part of clean.split('/')) {
        if (!part || part === '.') continue;
        if (part === '..') {
            if (!parts.length) return null;
            parts.pop();
        } else parts.push(part);
    }
    return parts.join('/');
};

/** A fit CSV's x, model and experiment columns (rwpColumns' roles). */
const readColumns = async (file) => {
    const series = readRmcCsv(await file.sourceFile.text(), file.name);
    const roles = rwpColumns(series.labels, series.data.length);
    if (!roles) throw new Error(`${file.name} needs an experimental column beside the calculated one`);
    return [series.data[0], series.data[roles[0]], series.data[roles[1]]];
};

/** The data file's own transform and processing, from the files beside it (data_processing). */
const dataProcessing = async (runFiles, dir, dataName, inputText) => {
    const lines = (text) => text.replace(/\r\n?/g, '\n');
    // False for an autoscale/ whose file of this name is another run's.
    const ofThisData = async (directory) => {
        const beside = directory === dir || inputText === null ? null : (runFiles || []).find((file) =>
            (file.path || file.name).toLowerCase() === joinPath(directory, dataName).toLowerCase());
        return !beside || lines(await beside.sourceFile.text()) === lines(inputText);
    };
    // A provenance first, wherever it is: the stog.inp beside the run holds only the Q range asked for.
    const inside = [dir, joinPath(dir, 'autoscale')].flatMap((directory) => (runFiles || [])
        .filter((file) => dirname(file.path || file.name) === directory)
        .sort((a, b) => byCodePoint(a.path || a.name, b.path || b.name)));
    const sources = [
        ...inside.filter((file) => /_provenance\.json$/.test(file.name))
            .map((file) => [file, (text) => provenanceTransform(JSON.parse(text), dataName)]),
        ...inside.filter((file) => /\.inp$/.test(file.name) || file.name === 'stog_input.dat')
            .map((file) => [file, (text) => stogTransform(readStogInp(text), dataName)])
    ];
    let transform = null;
    for (const [file, read] of sources) {
        try {
            const found = await ofThisData(dirname(file.path || file.name)) ? read(await file.sourceFile.text()) : null;
            if (found !== null) { transform = { ...found, file: file.name }; break; }
        } catch {
            // Not a file of this kind: the next one.
        }
    }
    const auto = Boolean(inputText) && autoStogTitle(inputText);
    let processing = null;
    if (transform !== null || auto) {
        processing = {
            autoStog: Boolean(auto || (transform !== null && transform.source === 'provenance')),
            filterCutoff: transform ? transform.filterCutoff ?? null : null,
            enforceCutoff: transform ? transform.enforceCutoff ?? null : null,
            source: transform ? transform.file ?? null : null
        };
    }
    return [transform, processing];
};

const failed = (file, info, error) => ({
    status: 'failed', reason: `could not read the run's files: ${error?.message || error}`, file: file.name, kind: info.kind,
    number: info.number, block: null, fit: null, transform: null, resolution: null, processing: null
});

// Results by the versions of the files they were computed from and the arguments.
const MAX_CACHED = 8;
const cache = new Map();
const remember = (key, value) => {
    cache.delete(key);
    cache.set(key, value);
    while (cache.size > MAX_CACHED) cache.delete(cache.keys().next().value);
    return value;
};

/** Forget every kept result (tests). */
export const clearRipplesCache = () => {
    cache.clear();
};

/**
 * assessDataset for a run's fit files (`fitFiles`, each { name, path,
 * sourceFile, modified, size }) from `runFiles`, every file of the run; `args`
 * the caller's { qmax, qmin, window }. A file that cannot be read gives a
 * failed dataset. Returns { datasets } (ripples_for_run).
 */
export const ripplesForRun = async (fitFiles, runFiles, args = {}) => {
    const { qmax = null, qmin = null, window = null } = args;
    const byPath = new Map((runFiles || []).map((file) => [file.path || file.name, file]));
    const override = qmax !== null && qmax !== undefined ? { qMax: qmax, qMin: qmin, window } : null;
    const relevant = (fitFiles || []).filter((file) => datasetFile(file.name));
    const companions = new Set();
    for (const file of relevant) {
        const info = datasetFile(file.name);
        const dir = dirname(file.path || file.name);
        for (const name of [`${info.stem}.dat`, `${info.stem}_XFQ${info.number}.csv`, `${info.stem}_FQ${info.number}.csv`]) {
            companions.add(joinPath(dir, name));
        }
    }
    const versions = [...relevant.map(versionOf), ...[...companions].sort().map((path) => versionOf(byPath.get(path))),
        ...(runFiles || []).filter((file) => /_provenance\.json$|\.inp$|^stog_input\.dat$|\.(gr|sq|fq|dat)$/i.test(file.name))
            .map(versionOf).sort()];
    const key = JSON.stringify([versions, qmax, qmin, window]);
    if (cache.has(key)) return cache.get(key);

    const memo = new Map();
    const once = (id, make) => {
        if (!memo.has(id)) memo.set(id, make());
        return memo.get(id);
    };
    const payloads = [];
    for (const file of relevant) {
        const info = datasetFile(file.name);
        const dir = dirname(file.path || file.name);
        const find = (name) => byPath.get(joinPath(dir, name)) || null;
        try {
            const settings = await once(`dat:${dir}:${info.stem}`, async () => {
                const dat = find(`${info.stem}.dat`);
                return dat ? rippleSettings(await dat.sourceFile.text()) : null;
            });
            const [x, , data] = await readColumns(file);
            let fq = null;
            let inputColumns = null;
            let dataTransform = null;
            let processing = null;
            if (info.kind === 'xpdf') {
                const fqFile = find(`${info.stem}_XFQ${info.number}.csv`) || find(`${info.stem}_FQ${info.number}.csv`);
                if (fqFile) fq = await readColumns(fqFile);
            } else if (info.kind === 'npdf' || info.kind === 'xray-real') {
                const blocks = (settings?.datasets || []).filter((entry) => entry.block === BLOCKS[info.kind]);
                const dataset = info.number > 0 && info.number <= blocks.length ? blocks[info.number - 1] : null;
                if (dataset?.file) {
                    const relative = dataset.file.replace(/\\/g, '/');
                    const inputPath = resolveRelative(dir, relative);
                    const inputFile = inputPath === null ? null : byPath.get(inputPath) || null;
                    let text = null;
                    if (inputFile) {
                        text = await inputFile.sourceFile.text();
                        inputColumns = readStogXy(text);
                    }
                    [dataTransform, processing] = await dataProcessing(runFiles, dir, relative.split('/').pop(), text);
                }
            }
            payloads.push(assessDataset({
                name: file.name, kind: info.kind, number: info.number, settings, x, data, fq, inputColumns, dataTransform,
                override, processing
            }));
        } catch (error) {
            payloads.push(failed(file, info, error));
        }
    }
    return remember(key, { datasets: payloads });
};

/**
 * The run's ripple source over its files (copilotRun.js LoadedRun `ripples`):
 * (paths, args) → ripplesForRun of the fit files at those paths.
 */
export const ripplesSource = (runFiles) => {
    const byPath = new Map((runFiles || []).map((file) => [file.path || file.name, file]));
    return (paths, args = {}) => ripplesForRun((paths || []).map((path) => byPath.get(path)).filter(Boolean), runFiles, args);
};
