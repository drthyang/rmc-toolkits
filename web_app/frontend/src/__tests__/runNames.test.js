// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { expect, it } from 'vitest';
import { detectPlotKind, fileSignature, makeRunFromEntries, pickStructureFile, runStemFromOutputName } from '../browserData';
import { figureRun } from '../figureNames';
import { listedModel, withReadModel } from '../modelFile';
import table from './fixtures/run_names.json';

// Offer every prefix and a fallback that sorts first.
const chosen = (name) => {
    const file = (name) => ({ name, path: name });
    const stems = Array.from(name, (_, i) => name.slice(0, i + 1));
    const models = ['!', ...stems].map((stem) => file(stem + '.rmc6f'));
    const model = pickStructureFile([file(name)], models);
    return model === models[0] ? null : model.name.slice(0, -6);
};

const runs = [...table.ordinary, ...table.embedded];

it.each([
    ['box_bragg_b_PDF1.csv', 'box_bragg_b'],
    ['box_a_Xray_PDF1.csv', 'box_a']
])('uses the full ending of %s for the model and figure', (name, run) => {
    expect.soft(chosen(name)).toBe(run);
    expect.soft(figureRun({ name })).toBe(run);
});

for (const group of ['ordinary', 'embedded']) {
    it(`chooses the model for every ${group} run and ending`, () => {
        for (const run of table[group]) {
            for (const ending of [...table.logs, ...table.fits]) {
                expect(chosen(run + ending), run + ending).toBe(run);
                expect(figureRun({ name: run + ending }), run + ending).toBe(run);
            }
            for (const ending of [...table.ignored, ...table.figuresOnly]) {
                expect(chosen(run + ending), run + ending).toBeNull();
            }
            const name = `Frac_coord_${run}.txt`;
            expect(listedModel(['!.rmc6f', run + '.rmc6f', name].map((path) => (
                { path, name: path, type: 'file', size: 1 }
            )))).toBe(run + '.rmc6f');
            expect(figureRun({ name })).toBeNull();
        }
    });
}

it('gives unplotted outputs no figure prefix even with PDF in the run name', () => {
    for (const run of table.embedded) {
        for (const ending of table.ignored) {
            const name = run + ending;
            if (detectPlotKind(name) === null) expect(figureRun({ name }), name).toBeNull();
        }
    }
});

it('takes the whole X-ray ending off the model name', () => {
    for (const run of runs) {
        for (const ending of table.xray) {
            expect(runStemFromOutputName(run + ending)).toEqual({ priority: 3, stem: run });
            expect(chosen(run + ending), run + ending).toBe(run);
        }
    }
});

it('keeps the run on saved figures, including plots that do not choose a model', () => {
    for (const run of runs) {
        for (const ending of [...table.xray, ...table.figuresOnly, ...table.fits]) {
            expect(figureRun({ name: run + ending }), run + ending).toBe(run);
        }
    }
});

it.each(Object.entries(table.names))('chooses the model for %s', (name, run) => {
    expect(chosen(name)).toBe(run);
});

const check = (paths) => makeRunFromEntries(paths.map((path) => ({
    path: 'run/' + path, file: new File(['Atoms:\n'], path.split('/').at(-1), { lastModified: 1 })
})));

it.each(table.folders)('opens the same model as Python for %j', async (files, model) => {
    const run = await check(files);
    expect(run.structureFile.name).toBe(model);
    expect(listedModel(run.files)).toBe('run/' + model);
});

it.each([
    ['box.rmc6f', ['box_Xray_PDF1.csv', 'backup/box.rmc6f', 'backup/box-01.log']],
    ['box_Xray.rmc6f', ['box_Xray_PDF1.csv', 'backup/box_Xray.rmc6f', 'backup/box_Xray-01.log']],
    ['box.rmc6f', ['box-01.log', 'backup/box.rmc6f', 'backup/box-00.log']],
    ['box.rmc6f', ['box_PDF1.csv', 'backup/box.rmc6f', 'backup/box-00.log']],
    ['box.rmc6f', ['backup/a.rmc6f', 'other-00.log']],
    ['backup/box.rmc6f', ['box.rmc6f', 'backup/box-00.log']],
    ['z/box.rmc6f', ['z/box-00.log', 'a/box.rmc6f', 'a/box-01.log']],
    ['a/box.rmc6f', ['a/box-00.log', 'z/box.rmc6f', 'z/box-00.log']]
])('keeps %s on the next Live Data check with %j', async (model, others) => {
    const paths = [model, ...others];
    const first = await check(paths);
    const next = await check(paths.reverse());
    expect(first.structureFile.path).toBe('run/' + model);
    expect(fileSignature(next.files)).toBe(fileSignature(first.files));
    expect(withReadModel(next, first).structureFile).toBe(first.structureFile);
});
