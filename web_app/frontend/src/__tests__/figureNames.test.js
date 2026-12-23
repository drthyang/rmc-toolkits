// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// figureRun reads a run's name from an output file as browserData.js does when
// it picks the run's model: the .rmc6f of exactly that name wins over one of
// every other length of the same file name.

import { describe, expect, it } from 'vitest';
import { makeRunFromEntries } from '../browserData';
import { figureRun } from '../figureNames';

const OUTPUTS = [
    'box_a-00.log', 'box_a-01-123.log', 'box_a_FQ1.csv', 'box_a_SQ12.csv', 'box_a_FT_XFQ1.csv',
    'box_a_PDF1.csv', 'box_a_PDFpartials.csv', 'box_a_bragg.csv', 'box_a_bragg_b1.csv',
    'box_a-EXAFS-Xx_Q_OUTPUT.csv', 'box_a-EXAFS-Xx_R_OUTPUT.csv',
    // Names that fit two patterns, or one pattern twice.
    'a_bragg_PDF1.csv', 'a_bragg_FQ1.csv', 'a_bragg_x_bragg.csv', 'a_PDF_FQ1.csv', 'a_PDF_b_PDF1.csv',
    'a_FQ1_PDF1.csv', 'a-EXAFS-Xx_PDF1_Q_OUTPUT.csv',
];

describe('figureRun', () => {
    it.each(OUTPUTS)("reads the run of %s as the run's model is chosen", async (name) => {
        const stems = Array.from({ length: name.length - 1 }, (_, index) => name.slice(0, index + 1));
        const entries = [name, '!first.rmc6f', ...stems.map((stem) => `${stem}.rmc6f`)]
            .map((file) => ({ path: `run/${file}`, file: new File(['Atoms:\n'], file) }));
        const { structureFile } = await makeRunFromEntries(entries);
        expect(structureFile.name).not.toBe('!first.rmc6f');
        expect(`${figureRun({ name })}.rmc6f`).toBe(structureFile.name);
    });

    it('keeps the run of a chart whose name does not pick a model', () => {
        expect(figureRun({ name: 'box_a_PDF_x.csv' })).toBe('box_a');
        expect(figureRun({ name: 'partial-gr' })).toBeNull();
    });
});
