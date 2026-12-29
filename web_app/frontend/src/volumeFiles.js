// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// Volume Fit, what is known from names and from the control file alone (pure):
// which files of a run belong together, and whether the run compared natural
// logarithms. Format notes: docs/algorithms/volume-fit.md.

const DATA_NAME = /\.(?:h5|hdf5|nx)$/i;
const TEXT_RESULT = /_calc\.dat$/;

/** A refusal in plain words. `code`: not-hdf5, unfinished, layout, no-fit, grid, mismatch, unreadable. */
export class VolumeFitError extends Error {
    constructor(code, message) {
        super(message);
        this.name = 'VolumeFitError';
        this.code = code;
    }
}

/** Whether a name is that of a volume RMCProfile reads as HDF5; every other one is a text file to it. */
export const isVolumeName = (name) => DATA_NAME.test(name);

/** The calculated file RMCProfile writes beside a data file. */
export const resultName = (name) => name.replace(DATA_NAME, '_calc.h5');

/**
 * The volumes of a run folder: `pairs` of a data file (.h5, .hdf5 or .nx) and
 * the calculated file RMCProfile writes beside it, `<name>_calc.h5`; `textOnly`
 * names the data files whose result exists only as text (`<name>_calc.dat`),
 * which the reader does not take. Names are matched whole, so a save still
 * being written (`x_calc.h5.tmp.…`) pairs with nothing. Two data files that
 * differ only in their extension share one result: the reader tells them apart.
 */
export const pairVolumeFiles = (names) => {
    const known = new Set(names);
    const pairs = [];
    const textOnly = [];
    names.forEach((name) => {
        if (DATA_NAME.test(name)) {
            const calc = resultName(name);
            if (known.has(calc)) pairs.push({ data: name, calc });
        } else if (/\.(?:dat|txt)$/i.test(name) && !TEXT_RESULT.test(name)
            && known.has(`${name.slice(0, -4)}_calc.dat`)) {
            textOnly.push(name);
        }
    });
    return { pairs, textOnly };
};

/**
 * The text of a control file (a File or Blob) with its byte-order mark, if it
 * has one. File.text() drops the mark; RMCProfile takes it for a part of the
 * first word.
 */
export const readControlText = async (blob) => (
    new TextDecoder('utf-8', { ignoreBOM: true }).decode(await blob.arrayBuffer())
);

// The lines of a control file that RMCProfile reads, as [keyword, value],
// without comments (%%): the keyword is all that stands before the line's first
// `::`, in capitals; neither has the blanks around it.
const BLANKS = /^[ \t\v\f\r]+|[ \t\v\f\r]+$/g;
const controlLines = (control) => {
    const lines = control.split('\n')
        .map((line) => /^(.*?)::(.*)$/s.exec(line.split('%%')[0]))
        .filter(Boolean)
        .map(([, keyword, value]) => [keyword.replace(BLANKS, '').toUpperCase(), value.replace(BLANKS, '')]);
    const end = lines.findIndex(([keyword]) => keyword === 'END');
    return end < 0 ? lines : lines.slice(0, end);
};

/**
 * The data files of a control file's DIFFUSE_SCATTERING3D blocks, in its order,
 * as it writes them, but with / for a Windows \; [] without a control file.
 */
export const controlVolumes = (control) => {
    const names = [];
    let inBlock = false;
    controlLines(control ?? '').forEach(([keyword, value]) => {
        if (!keyword.startsWith('>')) inBlock = keyword === 'DIFFUSE_SCATTERING3D';
        else if (inBlock && value && keyword.slice(1).replace(BLANKS, '') === 'FILENAME') names.push(value.replace(/\\/g, '/'));
    });
    return names;
};

/**
 * Whether the run compared natural logarithms, from the text of its control
 * file; null without it, because no field of the volume files says so. The
 * rules are what RMCProfile 6.9.0-rc.0 does: the keyword is all that stands
 * before the line's first `::`, in either case (so a comment, %%, before it makes
 * it another word; only a space, tab, vertical tab, form feed or carriage return
 * around it does not count), `END ::` ends the file, LOG is another name for
 * LOGARITHMIC, LINEAR wins when both are there, and neither means linear.
 */
export const isLogarithmicRun = (control) => {
    if (typeof control !== 'string') return null;
    const read = new Set(controlLines(control).map(([keyword]) => keyword));
    return (read.has('LOGARITHMIC') || read.has('LOG')) && !read.has('LINEAR');
};
