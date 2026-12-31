// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { expect, it } from 'vitest';
import { structureFromRmc6f } from '../browserData';
import { buildCopilotTools } from '../copilotTools';
import { buildClarifier, resolveClarification } from '../llm/copilot/clarify';
import { describeSymmetry } from '../symmetryModel';
import { inProcessEngine } from '../workers/pcaKdeWorker';
import { STRUCTURES } from './fixtures/symmetryStructures';

// Doubled SrTiO3, ten copies per reference. Opposite offsets leave the
// average positions ideal and give every atom a nonzero displacement.
function runWithMinorities(minorities) {
    const rows = [];
    const { basis } = STRUCTURES.perovskite();
    for (let copy = 0; copy < 10; copy++) {
        for (const half of [0, 1]) {
            basis.forEach(({ el, frac: [x, y, z] }, i) => {
                const ref = half * 5 + i + 1;
                const atom = copy === 0 ? minorities[ref] ?? el : el;
                const dx = copy % 2 ? -0.005 : 0.005;
                rows.push([rows.length + 1, atom, (copy + x + dx) / 10, y, (z + half) / 2, ref, copy, 0, 0].join(' '));
            });
        }
    }
    const text = ['Number of atoms: 100', 'Supercell dimensions: 10 1 1',
        'Lattice vectors (Ang):', '40 0 0', '0 4 0', '0 0 8', 'Atoms:', ...rows].join('\n');
    const structure = structureFromRmc6f({ text, path: 'mixed.rmc6f' });
    const symmetry = describeSymmetry(structure);
    const tool = buildCopilotTools({ structure, request: inProcessEngine(text) })
        .find(t => t.name === 'analyze_displacement_directions');
    const ask = element => buildClarifier({ structure, symmetry }).beforeTurn(`Displacement directions of ${element} atoms?`);
    return { structure, symmetry, tool, ask };
}

async function checkSite(question, tool, refs, index = 0) {
    const { note } = resolveClarification(question, { index });
    const ref = Number(note.match(/site_ref (\d+)/)?.[1]);
    expect(refs).toContain(ref);
    expect(note).not.toMatch(/equivalent by symmetry/i);
    const { data, checks } = await tool.run({ site_ref: ref });
    expect(data).toMatchObject({ site: ref, used_points: 10 });
    expect(checks.some(c => c.text.startsWith('Pooled over'))).toBe(false);
}

async function checkPool(tool, element, sites, atoms) {
    const { data, checks } = await tool.run({ element });
    expect(data).toMatchObject({ site: null, element, used_points: atoms });
    expect(checks.find(c => c.text.startsWith('Pooled over'))?.text).toContain(`Pooled over ${sites} sites.`);
}

it('counts the Sr/O reference for oxygen, and counts it once for all atoms', async () => {
    const { structure, symmetry, tool, ask } = runWithMinorities({ 1: 'O' });
    expect(structure.basis[0].elementCounts).toEqual({ Sr: 9, O: 1 });
    expect(symmetry.pooled).toHaveLength(5);
    const question = ask('O');
    expect(question.request.options.at(-1).label).toBe('All 7 O sites pooled');
    await checkSite(question, tool, [3, 4, 5, 8, 9, 10]);
    await checkPool(tool, 'O', 7, 61);
    await checkPool(tool, 'all', 10, 100);
});

it.each([[3, 8], [8, 9]])('offers real references when F is a minority only at sites %i and %i', async (a, b) => {
    const refs = [a, b];
    const { symmetry, tool, ask } = runWithMinorities({ [a]: 'F', [b]: 'F' });
    expect(symmetry.pooled).toHaveLength(5);
    expect(symmetry.orbits.some(o => o.element === 'F')).toBe(false);
    // In the second case the references retained by the pooled basis have no F at all.
    expect(symmetry.pooled.some(site => refs.includes(site.referenceNumber))).toBe(a === 3);
    const question = ask('F');
    expect(question?.request.options.at(-1).label).toBe('All 2 F sites pooled');
    const offered = question.request.options.slice(0, -1);
    expect(offered.map(o => o.label)).toEqual(refs.map(ref => `File site ${ref}`));
    for (const [i, option] of offered.entries()) {
        expect(option.description).toMatch(/all species/i);
        expect(option.description).not.toMatch(/orbit|equivalent/i);
        await checkSite(question, tool, [refs[i]], i);
    }
    await checkPool(tool, 'F', 2, 2);
});

it('does not ask about a minority present only on cubic sites', () => {
    const { ask } = runWithMinorities({ 1: 'F', 6: 'F' });
    expect(ask('F')).toBeNull();
});

it('falls back to ordinary site labels, ignoring zero counts', async () => {
    const { structure, tool, ask } = runWithMinorities({});
    for (const site of structure.basis) delete site.elementCounts;
    structure.basis[0].elementCounts = { Sr: 10, O: 0 };
    expect(ask('O').request.options.at(-1).label).toBe('All 6 O sites pooled');
    await checkPool(tool, 'O', 6, 60);
});
