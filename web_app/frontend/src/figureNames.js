// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// The file names of saved figures: the run's name first, then the figure's.

// Turn a filename-ish string into something safe across file systems.
export const sanitizeFilename = (name) => {
    const cleaned = (name || 'figure')
        .replace(/\^\{([^}]+)\}/g, '$1')
        .replace(/[^\w.-]+/g, '_')
        .replace(/^_+|_+$/g, '');
    return cleaned || 'figure';
};

// The run a plot file belongs to: the patterns of browserData.js
// runStemFromOutputName, tried in its order (figureNames.test.js holds the two
// together), then a PDF output of any other ending, which the Dashboard draws
// although it does not pick the run's model. Null for any other name.
const RUN_FILE_PATTERNS = [
    /^(.+)-\d{2,}\.log$/,
    /^(.+)-EXAFS-.+_[QR]_OUTPUT\.csv$/,
    /^(.+)_FT_XFQ\d+\.csv$/,
    /^(.+)_[FS]Q\d+\.csv$/,
    /^(.+)_bragg(?:_.+)?\.csv$/,
    /^(.+)_PDF(?:partials|\d+)?\.csv$/,
    /^(.+)_PDF.*\.csv$/,
];
export const figureRun = (file) => {
    const name = file?.sourceNames?.[0] ?? file?.name ?? '';
    return RUN_FILE_PATTERNS.map((pattern) => pattern.exec(name)?.[1]).find(Boolean) ?? null;
};

// Each part of a file name is cut here: file systems stop at 255 characters.
const MAX_NAME_PART = 90;

// `<run>_<name>`, safe on macOS, Windows and Linux: ASCII, never a hidden file
// (leading dot) nor a Windows device name (`con`, also before an extension).
export const runFilename = (run, name) => {
    const parts = [run, name]
        .filter((part) => /[A-Za-z0-9]/.test(part || ''))
        .map((part) => sanitizeFilename(part).slice(0, MAX_NAME_PART));
    const joined = parts.join('_').replace(/^[._]+/, '') || 'figure';
    return /^(con|prn|aux|nul|com\d|lpt\d)(\.|$)/i.test(joined) ? `_${joined}` : joined;
};

// One name per figure, in order. The first figure of a name keeps it; a repeat
// gets the first number no other figure has. Compared without case, as macOS
// and Windows do.
export const distinctNames = (names) => {
    const taken = new Set(names.map((name) => name.toLowerCase()));
    const seen = new Set();
    return names.map((name) => {
        let unique = name;
        if (seen.has(name.toLowerCase())) {
            for (let n = 2; taken.has(unique.toLowerCase()); n += 1) unique = `${name}_${n}`;
            taken.add(unique.toLowerCase());
        }
        seen.add(name.toLowerCase());
        return unique;
    });
};

// A bank belongs to the file even when it is the only bank in the folder.
// For a shared chart title, keep the whole output ending after the run name.
export const chartFilename = (file, title, shared = false) => {
    const run = figureRun(file);
    if ((shared || !title || title === 'BRAGG') && file.name?.endsWith('.csv')) {
        const ending = file.name.slice(run?.length ?? 0, -4).replace(/^[-_]/, '');
        return runFilename(run, ending.replace(/^bragg(?=_|$)/, 'BRAGG'));
    }
    return runFilename(run, title);
};

// Both save buttons use this list, including files whose cards are hidden.
export const dashboardFigureNames = (files, metadata) => {
    const charts = files.filter((file) => file.plotKind !== 'r_value');
    const seen = new Set();
    const shared = new Set();
    const rows = charts.map((file) => {
        const title = metadata[file.path]?.title;
        const name = chartFilename(file, title);
        const key = name.toLowerCase();
        // If F(Q) repeats, identify its numbered siblings by source too.
        const group = title && / #\d+$/.test(title) ? key.replace(/_\d+$/, '') : key;
        if (seen.has(key)) shared.add(group);
        seen.add(key);
        return { file, title, name, group };
    });
    const names = distinctNames(rows.map(({ file, title, name, group }) =>
        shared.has(group) ? chartFilename(file, title, true) : name));
    return new Map(charts.map((file, index) => [file.path, names[index]]));
};
