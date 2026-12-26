// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// Few swapped or missing atoms on many sites: the search, its budget and the note.

import { expect, it } from 'vitest';
import { analyseSymmetry, describeSymmetry, toleranceLadder } from '../symmetryModel.js';
import { loweringNote } from '../siteFillingText.js';

// Seeded, so a box is the same on every run.
const random = seed => () => (seed = seed * 16807 % 2147483647) / 2147483647;
const normal = next => Math.sqrt(-2 * Math.log(next())) * Math.cos(2 * Math.PI * next());
const total = counts => Object.values(counts).reduce((a, b) => a + b, 0);
const major = counts => Object.entries(counts).sort(([a, x], [b, y]) => y - x || (a < b ? -1 : 1))[0][0];

// `noise` (Å) moves the average positions, the same way for the same seed.
function box(sites, { a, n, noise = 0, seed = 1 }) {
    const next = random(seed);
    const L = a * n;
    return {
        latticeVectors: [[L, 0, 0], [0, L, 0], [0, 0, L]], supercell: [n, n, n],
        basis: sites.map(([frac, counts], i) => ({
            referenceNumber: i + 1, el: major(counts), elementCounts: { ...counts }, count: total(counts),
            frac: frac.map(v => (v + noise * normal(next) / a + 2) % 1)
        }))
    };
}

const fcc = [[0, 0, 0], [0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]];
const at = (o, counts) => fcc.map(p => [p.map((v, d) => v + o[d]), counts]);
const swapped = (el, others, k, N = 216) => ({ [el]: N - k * others.length, ...Object.fromEntries(others.map(o => [o, k])) });
const heusler = k => [
    ...at([0, 0, 0], swapped('Mn', ['Ni', 'Ga'], k)), ...at([0.5, 0.5, 0.5], swapped('Ga', ['Ni', 'Mn'], k)),
    ...at([0.25, 0.25, 0.25], swapped('Ni', ['Mn', 'Ga'], k)), ...at([0.75, 0.75, 0.75], swapped('Ni', ['Mn', 'Ga'], k))
];
const orbitsOf = d => d.orbits.map(o => [...o.members].sort((a, b) => a - b).join()).sort();

it.each([1, 5, 10])('still analyses a Heusler box with %i swapped atoms per kind and site', (k) => {
    const structure = box(heusler(k), { a: 5.8, n: 6 });
    const found = describeSymmetry(structure);
    expect(found).toMatchObject({ spaceGroup: 'Fm-3m', nSpace: 192 });
    expect(orbitsOf(found)).toEqual(['0,1,2,3', '4,5,6,7', '8,9,10,11,12,13,14,15']);
    // The position-only group was never searched, so nothing is said about it.
    expect(found).not.toHaveProperty('positionOnlyGroup');
    expect(toleranceLadder(structure).at(-1)).toMatchObject({ spaceGroup: 'Fm-3m', nSpace: 192 });
});

it('pairs by site name when even similar fillings are over the budget', () => {
    const sites = [
        ...at([0, 0, 0], { Mn: 76, Ga: 70, Ni: 70 }), ...at([0.5, 0.5, 0.5], { Ga: 76, Mn: 70, Ni: 70 }),
        ...at([0.25, 0.25, 0.25], { Ni: 76, Ga: 70, Mn: 70 }), ...at([0.75, 0.75, 0.75], { Ni: 76, Mn: 70, Ga: 70 })
    ];
    const found = describeSymmetry(box(sites, { a: 5.8, n: 6 }));
    expect(found).toMatchObject({ spaceGroup: 'Fm-3m', nSpace: 192 });
    expect(orbitsOf(found)).toEqual(['0,1,2,3', '4,5,6,7', '8,9,10,11,12,13,14,15']);
});

it('finds R-3m in rock salt with Li-rich and Ni-rich [111] layers', () => {
    // Hexagonal cell, doubled along a and b: 576 candidate operations by positions, 288 by site.
    const sites = [];
    for (let l = 0; l < 6; l++) for (let i = 0; i < 2; i++) for (let j = 0; j < 2; j++) for (const up of [0, 1.5]) {
        sites.push([[(l / 3 + i) / 2, (2 * l / 3 + j) / 2, (l + up) / 6], up ? { O: 64 } : l % 2 ? { Li: 6, Ni: 58 } : { Li: 58, Ni: 6 }]);
    }
    const structure = box(sites, { a: 1, n: 4 });
    const a = 4 * 4.15 * Math.SQRT2;
    structure.latticeVectors = [[a, 0, 0], [-a / 2, a * Math.sqrt(3) / 2, 0], [0, 0, 4 * 4.15 * 2 * Math.sqrt(3)]];
    const found = describeSymmetry(structure);
    expect(found).toMatchObject({ spaceGroup: 'R-3m', spaceGroupNumber: 166, nSpace: 144 });
    expect(orbitsOf(found).map(o => o.split(',').length)).toEqual([12, 24, 12]);
    expect(toleranceLadder(structure).at(-1).spaceGroup).toBe('R-3m');
});

it('gives rock salt with 4 swapped atoms the ladder of the unswapped one', () => {
    const salt = (na, cl) => [...at([0, 0, 0], na), ...at([0.5, 0.5, 0.5], cl)];
    const brick = ({ spaceGroup, nSpace, from }) => [spaceGroup, nSpace, from.toFixed(9)];
    for (let seed = 1; seed <= 8; seed++) {
        const options = { a: 5.6, n: 6, noise: 0.03, seed };
        const same = box(salt({ Na: 216 }, { Cl: 216 }), options);
        const pure = toleranceLadder(same);
        const mixed = box(salt({ Na: 212, Cl: 4 }, { Cl: 212, Na: 4 }), options);
        const ladder = toleranceLadder(mixed);
        for (const { from, to } of pure) {
            const [a, b] = [same, mixed].map(s => analyseSymmetry(s, (from + to) / 2).sg.nSpace);
            expect(b, `seed ${seed} at ${from} Å`).toBeGreaterThanOrEqual(a);
        }
        expect(brick(ladder.at(-1))).toEqual(brick(pure.at(-1)));
        // The card and the ladder take the same path.
        for (const { from, to, spaceGroup } of ladder) {
            expect(analyseSymmetry(mixed, (from + to) / 2).sg.spaceGroup).toBe(spaceGroup);
        }
    }
}, 30000);

it('keeps 48 equal sites together when 2 of 1296 atoms are missing or replaced', () => {
    const [x, y, z] = [0.11, 0.23, 0.37];
    const sites = [];
    for (const p of [[x, y, z], [x, z, y], [y, x, z], [y, z, x], [z, x, y], [z, y, x]]) {
        for (let s = 0; s < 8; s++) sites.push(p.map((v, d) => (s >> d & 1 ? 1 - v : v)));
    }
    for (const lost of [{ Cu: 25 }, { Cu: 25, Ni: 2 }]) {
        const structure = box(sites.map((p, i) => [p, i ? { Cu: 27 } : lost]), { a: 12, n: 3 });
        const found = describeSymmetry(structure);
        expect(found).toMatchObject({ spaceGroup: 'Pm-3m', nSpace: 48 });
        expect(found.orbits).toHaveLength(1);
    }
});

it('names an orbit after its most abundant element, whichever site comes first', () => {
    const sites = [[[0, 0, 0], { Cu: 110, Ni: 106 }], [[0.5, 0.5, 0.5], { Cu: 100, Ni: 116 }]];
    for (const order of [sites, [...sites].reverse()]) {
        const { orbits } = describeSymmetry(box(order, { a: 3, n: 6 }));
        expect(orbits.map(o => o.element)).toEqual(['Ni']);
    }
});

it('says nothing about sites that never had one name', () => {
    const cesium = describeSymmetry(box([[[0, 0, 0], { Cs: 210, Cl: 6 }], [[0.5, 0.5, 0.5], { Cl: 210, Cs: 6 }]], { a: 4.1, n: 6 }));
    expect(cesium).toMatchObject({ spaceGroup: 'Pm-3m', nSpace: 48 });
    expect(loweringNote(cesium)).toBeNull();
});

it('says nothing when the position group is only a lower bound', () => {
    // Positions repeat after a/2 along x and y only: a tetragonal cell of a cubic one.
    const sites = [];
    for (const i of [0, 0.5]) for (const j of [0, 0.5]) sites.push([[i, j, 0], { Cu: i + j ? 216 : 100 }]);
    const structure = box(sites, { a: 6, n: 6 });
    structure.latticeVectors[2] = [0, 0, 18];
    const pure = describeSymmetry({ ...structure, basis: structure.basis.map(b => ({ ...b, count: 216, elementCounts: { Cu: 216 } })) });
    expect(pure.spaceGroup).toMatch(/^≥/);
    expect(loweringNote(describeSymmetry(structure))).toBeNull();
});

// The first version named two sites that its group held equal.
it.each([3, 166])('names two sites that the reported group separates (box %i)', (seed) => {
    const cube = [0, 0.5].flatMap(x => [0, 0.5].flatMap(y => [0, 0.5].map(z => [x, y, z])));
    const next = random(seed * 7919);
    const cu = cube.map((_, i) => Array.from({ length: 216 }, next).filter(v => v < (i % 2 ? 0.7 : 0.8)).length);
    const structure = box(cube.map((p, i) => [p, { Cu: cu[i], Ni: 216 - cu[i] }]), { a: 6, n: 6, noise: 0.04, seed });
    const { fillingDifference, orbits } = describeSymmetry(structure);
    const { element, high, low } = fillingDifference;
    const share = i => (element === 'Cu' ? cu[i] : 216 - cu[i]) / 216;
    const holding = v => orbits.flatMap((o, k) => (o.members.some(i => share(i) === v) ? [k] : []));
    expect(holding(high).some(a => holding(low).some(b => a !== b))).toBe(true);
});

it('keeps two close sites with unequal fillings in two orbits', () => {
    // 0.1 Å apart, so each is also its own image under the mirror between them.
    const sites = [[[0.05 / 6, 0, 0], { Cu: 200, Ni: 16 }], [[-0.05 / 6, 0, 0], { Cu: 130, Ni: 86 }]];
    const found = describeSymmetry(box(sites, { a: 6, n: 6 }));
    expect(found.nSpace).toBeGreaterThan(1);
    expect(orbitsOf(found)).toEqual(['0', '1']);
});

it('keeps the larger group of the two searches', () => {
    // Eight sites on half cells, 85 % and 70 % Cu alternating along z: four translations times 4/mmm.
    const cube = [0, 0.5].flatMap(x => [0, 0.5].flatMap(y => [0, 0.5].map(z => [x, y, z])));
    const next = random(7919);
    const cu = cube.map((_, i) => Array.from({ length: 216 }, next).filter(v => v < (i % 2 ? 0.7 : 0.85)).length);
    const structure = box(cube.map((p, i) => [p, { Cu: cu[i], Ni: 216 - cu[i] }]), { a: 6, n: 6, noise: 0.04, seed: 1 });
    expect(toleranceLadder(structure).at(-1)).toMatchObject({ spaceGroup: 'P4/mmm', nSpace: 64 });
});

it('gives the card and the ladder one group when positions alone are over the budget', () => {
    const structure = box(heusler(3), { a: 6, n: 6, noise: 0.04, seed: 1 });
    const ladder = toleranceLadder(structure);
    expect(ladder.length).toBeGreaterThan(2);
    for (const { from, to, spaceGroup } of ladder) {
        expect(describeSymmetry(structure, (from + to) / 2).spaceGroup).toBe(spaceGroup);
    }
}, 30000);
