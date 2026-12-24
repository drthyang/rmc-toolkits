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
            const calc = name.replace(DATA_NAME, '_calc.h5');
            if (known.has(calc)) pairs.push({ data: name, calc });
        } else if (/\.(?:dat|txt)$/i.test(name) && !TEXT_RESULT.test(name)
            && known.has(`${name.slice(0, -4)}_calc.dat`)) {
            textOnly.push(name);
        }
    });
    return { pairs, textOnly };
};

/**
 * Whether the run compared natural logarithms, from the text of its control
 * file; null without it, because no field of the volume files says so. The
 * rule is what RMCProfile 6.9.0-rc.0 does: the line needs its `::`, in either
 * case; LINEAR wins when both are there; neither means linear.
 */
export const isLogarithmicRun = (control) => {
    if (typeof control !== 'string') return null;
    return /^[ \t]*LOGARITHMIC[ \t]*::/im.test(control) && !/^[ \t]*LINEAR[ \t]*::/im.test(control);
};
