// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { expect, it } from 'vitest';
import { bcc, fillingBox } from './fixtures/fillingBox.js';
import { detectMethod, fillingNotes, fillingHelp, fillingPercent, detectDescription } from '../siteFillingText.js';
import { describeSymmetry } from '../symmetryModel.js';
import { buildCopilotTools } from '../copilotTools.js';
import { buildRunContext } from '../llm/context/runContext.js';
import { writeCif } from '../cifWriter.js';
import { symmetryAveragedStructure } from '../averageStructure.js';

const box = (...counts) => fillingBox(bcc, counts);
const vacancies = box({ Cu: 125 }, { Cu: 50 });
const mixed = box({ Ni: 100, Cu: 25 }, { Ni: 100, Cu: 25 });

it('pins the wording and precision in one test', () => {
    expect(fillingNotes(describeSymmetry(vacancies))[0]).toBe('Positions alone fit Im-3m. The fillings differ by more than chance (Cu 100 % and 40 %), so these sites are not equal.');
    expect(fillingNotes(describeSymmetry(mixed))).toEqual(['Mixed or partly empty sites: Ni 0.80 / Cu 0.20. Differences smaller than chance in this box (3σ) are not seen.']);
    expect(fillingHelp).toBe('Sites count as equal only if their fillings also agree within chance (3σ).');
    expect(detectDescription).toBe('Run the space-group finder on the average structure (the folded reference sites) at a position tolerance in Å, as the Detected SG card does: group, number (only when it is certain), operations, and the Wyckoff orbits; sites are equal only if their fillings agree within chance. Does not change the card.');
    expect(detectMethod[0].text).toBe(' Compare tolerances to see which symmetry the local distortion breaks.');
    expect(fillingNotes(describeSymmetry(mixed), { ascii: true })[0]).toBe('Mixed or partly empty sites: Ni 0.80 / Cu 0.20. Differences smaller than chance in this box (3 sigma) are not seen.');
    expect(fillingNotes({ mixedFillings: Array(5).fill({ Cu: 0.4, empty: 0.6 }) })).toEqual([
        'Mixed or partly empty sites: Cu 0.40 / empty 0.60. Differences smaller than chance in this box (3σ) are not seen.'
    ]);
    // Entries that read the same are named once, and only other entries are counted.
    expect(fillingNotes({ mixedFillings: [0.1, 0.2, 0.2, 0.3, 0.3, 0.4, 0.5].map(v => ({ Cu: v, empty: 1 - v })) })).toEqual([
        'Mixed or partly empty sites: Cu 0.10 / empty 0.90, Cu 0.20 / empty 0.80, Cu 0.30 / empty 0.70 and 2 more. Differences smaller than chance in this box (3σ) are not seen.'
    ]);
    expect(fillingNotes({ positionOnlyGroup: 'Im-3m', fillingDifference: { element: 'Cu', high: 196 / 8000, low: 124 / 8000 } })).toEqual([
        'Positions alone fit Im-3m. The fillings differ by more than chance (Cu 2.5 % and 1.6 %), so these sites are not equal.'
    ]);
    expect([0, 0.008, 0.99356, 0.4, 1].map(fillingPercent)).toEqual(['0 %', '0.80 %', '99.36 %', '40 %', '100 %']);
});

it('uses the same notes and pooled fillings in the tools, context and CIF, omitting absent fields', async () => {
    for (const structure of [vacancies, mixed, box({ Cu: 125 }, { Cu: 124 }), box({ Cu: 125 }, { Cu: 125 })]) {
        const symmetry = describeSymmetry(structure);
        const notes = fillingNotes(symmetry);
        const context = buildRunContext({ structure, symmetry }).symmetry;
        const tool = name => buildCopilotTools({ structure }).find(t => t.name === name);
        const detect = tool('detect_symmetry');
        expect(detect.description).toBe(detectDescription);
        const { data, checks } = await detect.run({ tolerance_A: 0.2 });
        const lowering = await tool('measure_symmetry_lowering').run({});
        const text = writeCif(symmetryAveragedStructure(structure, 0.2));
        for (const note of notes) {
            expect(checks).toContainEqual({ level: 'note', text: note });
        }
        for (const note of fillingNotes(symmetry, { ascii: true })) expect(text).toContain('# ' + note);
        for (const block of [data, context]) {
            const sites = block.sites ?? block.orbits;
            if (structure === vacancies) {
                expect(block.position_only_group).toBe('Im-3m');
                expect(sites[0]).not.toHaveProperty('filling');
                expect(sites[1].filling).toEqual({ Cu: 0.4, empty: 0.6 });
                expect(lowering.checks).toContainEqual({ level: 'note', text: notes[0] });
            } else {
                expect(block).not.toHaveProperty('position_only_group');
                if (structure === mixed) expect(sites[0].filling).toEqual({ Ni: 0.8, Cu: 0.2 });
                else if (structure.basis[1].count === 124) expect(sites[0].filling).toEqual({ Cu: 0.996, empty: 0.004 });
                else {
                    expect(sites[0]).not.toHaveProperty('filling');
                    expect(notes).toEqual([]);
                }
            }
        }
    }
});

it('names a real element, never the empty share', () => {
    // Cu and empty differ equally, and empty has the larger share.
    expect(fillingNotes(describeSymmetry(box({ Cu: 50 }, { Cu: 13 })))[0]).toContain('(Cu 40 % and 10 %)');
});

it('gives the Copilot fillings with 4 decimals', async () => {
    const structure = fillingBox(bcc, [{ Cu: 144 }, { Cu: 144 }], { n: 6 });
    const { data } = await buildCopilotTools({ structure }).find(t => t.name === 'detect_symmetry').run({ tolerance_A: 0.2 });
    const context = buildRunContext({ structure, symmetry: describeSymmetry(structure) }).symmetry;
    for (const block of [data, context]) {
        expect((block.sites ?? block.orbits)[0].filling).toEqual({ Cu: 0.6667, empty: 0.3333 });
    }
});
