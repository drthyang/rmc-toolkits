// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// Invented runs of one invented box, for a picked folder that holds more than
// one run folder: a cubic 5 Å cell, 2 × 2 × 2, with Kr at the corner and Ne at
// (d/5, 0, 0), so `d` (Å) is the one bond and the first peak of its partial
// g(r). Every file is text a run folder would hold.

const CELL_A = 5;
const CELLS = 2;

const rmc6f = (d) => {
    const box = CELL_A * CELLS;
    const rows = [];
    [['Kr', 0], ['Ne', d / CELL_A]].forEach(([element, x], site) => {
        for (let i = 0; i < CELLS; i += 1) {
            for (let j = 0; j < CELLS; j += 1) {
                for (let k = 0; k < CELLS; k += 1) {
                    const at = [(i + x) / CELLS, j / CELLS, k / CELLS].map((value) => value.toFixed(12)).join('  ');
                    rows.push(`${rows.length + 1}   ${element} [1]  ${at}  ${site + 1}  ${i}  ${j}  ${k}`);
                }
            }
        }
    });
    return [
        '(Version 6f format configuration file)',
        `Number of atoms:                     ${rows.length}`,
        `Supercell dimensions:                ${CELLS}  ${CELLS}  ${CELLS}`,
        `Cell (Ang/deg):   ${box}.0 ${box}.0 ${box}.0 90.0 90.0 90.0`,
        'Lattice vectors (Ang):',
        `  ${box}.0 0.0 0.0`,
        `  0.0 ${box}.0 0.0`,
        `  0.0 0.0 ${box}.0`,
        'Atoms:',
        ...rows
    ].join('\n');
};

const partials = (d) => {
    const rows = [];
    for (let step = 1; step <= 245; step += 1) {
        const r = step * 0.02;
        const peak = (at) => 20 * Math.exp(-(((r - at) / 0.08) ** 2));
        rows.push([r, peak(CELL_A), peak(d) + peak(CELL_A - d), peak(CELL_A)].map((value) => value.toFixed(6)).join(' , '));
    }
    return `r (Ang), Kr-Kr, Kr-Ne, Ne-Ne\n${rows.join('\n')}\n`;
};

const fit = (scale) => {
    const rows = [];
    for (let step = 1; step <= 60; step += 1) {
        const q = 0.5 + step * 0.2;
        rows.push([q, scale * Math.sin(2 * q), scale * Math.sin(2 * q) + 0.05].map((value) => value.toFixed(6)).join(' , '));
    }
    return `Q, F(Q)_RMC, F(Q)_Expt\n${rows.join('\n')}\n`;
};

const LOG = 'Time       moves_acc moves_gen     F(Q)_1\nh/m/s/.th    WEIGHT PARAMETERS   0.100E+01\n'
    + '1.0 1 2 0.110E+01\n2.0 2 4 0.100E+01\n';

/**
 * The files of one run as `[{ path, file }]`: the model, an F(Q) fit, and
 * (by default) the partials and one χ² log. `folder` is its whole path.
 */
export const inventedRun = (folder, stem, d, { withModel = true, withPartials = true, withLog = true } = {}) => [
    withModel && [`${stem}.rmc6f`, rmc6f(d)],
    [`${stem}_FQ1.csv`, fit(d)],
    withPartials && [`${stem}_PDFpartials.csv`, partials(d)],
    withLog && [`${stem}-00.log`, LOG]
].filter(Boolean).map(([name, text]) => ({
    path: `${folder}/${name}`, file: new File([text], name, { lastModified: 1 })
}));

/**
 * Two runs side by side, the older one first and without a log: the model is
 * the newer one's (its log names it), bond 1.77 Å; the older one's is 1.97 Å.
 */
export const twoRunFolders = (options = {}) => [
    ...inventedRun('picked/older', 'box', 1.97, { withLog: false }),
    ...inventedRun('picked/newer', 'box', 1.77, options)
];

/** r (Å) at the maximum of a parsed series below 2.5 Å. */
export const firstPeakAt = (series) => series.x[series.x.reduce(
    (best, r, index) => (r < 2.5 && series.y[index] > series.y[best] ? index : best), 0
)];
