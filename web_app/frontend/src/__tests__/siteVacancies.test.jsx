// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { expect, it } from 'vitest';
import { renderToStaticMarkup } from 'react-dom/server';
import { bcc, fillingBox, fillingBoxText } from './fixtures/fillingBox.js';
import { structureFromRmc6f } from '../browserData.js';
import { describeSymmetry, toleranceLadder } from '../symmetryModel.js';
import { fillingsEqual, sharesElement } from '../siteFillings.js';
import { fillingNotes } from '../siteFillingText.js';
import { siteSpecies } from '../workers/distortion.js';
import { brickCif } from '../symmetryCif.js';
import { buildCopilotTools } from '../copilotTools.js';
import { buildRunContext } from '../llm/context/runContext.js';
import ModelSummary from '../components/ModelSummary.jsx';

const full = { Cu: 125 }, partial = { Cu: 50, Va: 75 }, vacant = { Va: 125 };
const primitive = { spaceGroup: 'Pm-3m', spaceGroupNumber: 221, nSpace: 48 };
const body = { spaceGroup: 'Im-3m', spaceGroupNumber: 229, nSpace: 96 };

it.each([
    ['Fe and Ge', [{ Fe: 50, Va: 75 }, { Ge: 50, Va: 75 }], ['Fe', 'Ge'], primitive, false],
    ['unequal Cu', [full, partial], ['Cu', 'Cu'], primitive, true],
    ['equal Cu', [partial, partial], ['Cu', 'Cu'], body, true],
    ['Cu and only Va', [full, vacant], ['Cu', 'Va'], primitive, false],
])('%s keeps Va atom rows but reports vacancies in the filling', async (_, counts, labels, group, compatible) => {
    const structure = fillingBox(bcc, counts);
    const { basis } = structure;
    const summary = describeSymmetry(structure);
    expect.soft(sharesElement(...basis)).toBe(compatible);
    expect.soft(basis.map(s => s.el)).toEqual(labels);
    expect.soft(summary).toMatchObject(group);
    expect.soft(summary.orbits.map(o => o.members)).toEqual(group === body ? [[0, 1]] : [[0], [1]]);
    expect.soft(Boolean(summary.positionOnlyGroup)).toBe(compatible && group === primitive);
    expect(structure.totalAtoms).toBe(250);
    expect(basis.map(s => s.count)).toEqual([125, 125]);
    expect(basis.map(s => s.elementCounts)).toEqual(counts);
    const va = counts.reduce((n, row) => n + (row.Va || 0), 0);
    expect(structure.elementCounts.Va).toBe(va);
    expect(siteSpecies(basis[1].elementCounts)).toBe('Va');

    const notes = fillingNotes(summary);
    const card = renderToStaticMarkup(<ModelSummary structure={structure} />);
    expect(card).toContain('Va');
    // A site of nothing but Va is neither mixed nor partly empty.
    expect(notes).toHaveLength(counts[1] === vacant ? 0 : summary.positionOnlyGroup ? 2 : 1);
    expect.soft(notes.join(' ')).not.toContain('Va');
    for (const note of notes) expect(card).toContain(note);
    const cif = brickCif(structure, toleranceLadder(structure).at(-1)).text;
    for (const note of fillingNotes(summary, { ascii: true })) expect(cif).toContain('# ' + note);
    const rows = cif.split('_atom_site_adp_type\n')[1].split('\n\n')[0].trim().split('\n').map(row => row.split(/\s+/));
    const vaRows = rows.filter(row => row[1] === 'Va');
    expect(vaRows.map(row => [Number(row[2]), Number(row[7])])).toEqual(group === body ? [[2, 0.6]] :
        counts.filter(row => row.Va).map(row => [1, row.Va / 125]));

    const tool = buildCopilotTools({ structure }).find(t => t.name === 'detect_symmetry');
    const result = await tool.run({ tolerance_A: 0.2 });
    for (const note of notes) expect(result.checks).toContainEqual({ level: 'note', text: note });
    const context = buildRunContext({ structure, symmetry: summary }).symmetry;
    for (const sites of [result.data.orbits, context.sites]) {
        expect.soft(sites.map(s => s.filling)).toEqual((group === body ? [counts[0]] : counts).map(row => {
            if (row === vacant) return { empty: 1 };
            if (!row.Va) return undefined;
            return { [Object.keys(row)[0]]: 0.4, empty: 0.6 };
        }));
    }
});

it('only-Va sites can pair with each other, without spending a test', () => {
    const structure = fillingBox(bcc, [vacant, { Va: 50 }]);
    expect(sharesElement(...structure.basis)).toBe(true);
    expect(fillingsEqual(structure.basis, 125, 0)).toMatchObject({ equal: true, dof: 0, x2: 0 });
    expect(describeSymmetry(structure)).toMatchObject(body);
});

it.each([
    ['Fe and Ge', [{ Fe: 50, Va: 75 }, { Ge: 50, Va: 75 }]],
    ['unequal Cu', [full, partial]],
    ['equal Cu', [partial, partial]],
    ['explicit and missing vacancies together', [partial, { Cu: 50, Va: 30 }]],
])('%s agrees after removing Va lines that sit on the site', (_, counts) => {
    const text = fillingBoxText(bcc, counts);
    const lines = text.split('\n').filter(line => !/^\d+ Va /.test(line));
    const without = lines.join('\n').replace(/Number of atoms: \d+/, 'Number of atoms: ' + (lines.length - 7));
    const a = structureFromRmc6f({ text });
    const b = structureFromRmc6f({ text: without });
    expect.soft(fillingsEqual(a.basis, 125, 1)).toEqual(fillingsEqual(b.basis, 125, 1));
    expect.soft(toleranceLadder(a)).toEqual(toleranceLadder(b));
    expect.soft(describeSymmetry(a)).toEqual(describeSymmetry(b));
    expect.soft(fillingNotes(describeSymmetry(a))).toEqual(fillingNotes(describeSymmetry(b)));
});
