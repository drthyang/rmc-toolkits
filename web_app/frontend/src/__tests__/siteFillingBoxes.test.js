// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { expect, it } from 'vitest';
import { analyseSymmetry, conventionalCell, toleranceLadder } from '../symmetryModel.js';
import { siteOrbits } from '../symmetry.js';
import { brickCif } from '../symmetryCif.js';
import { bcc, fillingBox } from './fixtures/fillingBox.js';

// Every product of two operations is one of them, modulo lattice translations (the test's own check).
const isClosedSet = (ops, eps) => {
    const keys = ops.map(o => String(o.R));
    return ops.every(a => ops.every((b) => {
        const key = String(a.R.map(row => [0, 1, 2].map(j => row[0] * b.R[0][j] + row[1] * b.R[1][j] + row[2] * b.R[2][j])));
        const t = a.R.map((row, i) => row[0] * b.t[0] + row[1] * b.t[1] + row[2] * b.t[2] + a.t[i]);
        return ops.some((c, k) => keys[k] === key && c.t.every((v, i) => Math.abs(v - t[i] - Math.round(v - t[i])) <= eps));
    }));
};

const fcc = [bcc[0], [0.5, 0.5, 0], [0, 0.5, 0.5], [0.5, 0, 0.5]];
const salt = [...fcc, ...fcc.map(p => p.map(v => 0.5 - v))];
const ni = n => ({ Ni: n, Cu: 125 - n });
const sr = n => [{ Sr: 125 }, { Ti: 125 }, { O: 125 - n, F: n }, { O: 125 }, { O: 125 }];
const primitive = ['Pm-3m', 221, 48], body = ['Im-3m', 229, 96], face = ['Fm-3m', 225, 192];
const two = [[0], [1]], four = [[0, 1, 2, 3], [4, 5, 6, 7]];
const boxes = [
    ['Cu vacancies', bcc, [{ Cu: 125 }, { Cu: 50 }], primitive, two],
    ['unequal Ni/Cu', bcc, [ni(100), ni(75)], primitive, two],
    ['equal Ni/Cu', bcc, [ni(100), ni(100)], body, [[0, 1]]],
    ['fcc faces', fcc, [ni(125), ni(25), ni(25), ni(25)], primitive, [[0], [1, 2, 3]]],
    ['fcc layers', fcc, [ni(125), ni(125), ni(25), ni(25)], ['P4/mmm', 123, 32], [[0, 1], [2, 3]]],
    ['ordered cube', salt, [...Array(4).fill(ni(100)), ...Array(4).fill(ni(50))], face, four],
    ['4 F', [...bcc, ...fcc.slice(1)], sr(4), primitive, [...two, [2, 3, 4]]],
    ['63 F', [...bcc, ...fcc.slice(1)], sr(63), ['P4/mmm', 123, 16], [...two, [2], [3, 4]]],
    ['CsCl swap', bcc, [{ Cs: 124, Cl: 1 }, { Cl: 124, Cs: 1 }], primitive, two],
    ['NaCl swap', salt, [{ Na: 124, Cl: 1 }, ...Array(3).fill({ Na: 125 }),
        { Cl: 124, Na: 1 }, ...Array(3).fill({ Cl: 125 })], face, four],
    ['one vacancy', bcc, [{ Cu: 125 }, { Cu: 124 }], body, [[0, 1]]],
    ['one CsCl cell', bcc, [{ Cs: 1 }, { Cl: 1 }], primitive, two, 1],
    ['one NaCl cell', salt, [...Array(4).fill({ Na: 1 }), ...Array(4).fill({ Cl: 1 })], face, four, 1],
];

const cif = (structure, brick) => brickCif(structure, brick, { date: '2026-01-01' }).text;
const permutations = a => a.length ? a.flatMap(x => permutations(a.filter(y => y !== x)).map(p => [x, ...p])) : [[]];
const indices = (found, undo = i => i) => found.map(o => o.index.map(undo).sort()).sort();

for (const noise of [false, true]) for (const spec of boxes) {
    const [name, positions, counts, [spaceGroup, spaceGroupNumber, nSpace], groups, n = 5] = spec;
    const label = name + (noise ? ' displaced' : ' ideal');
    it(label, () => {
        const s = fillingBox(positions, counts, { n, noise, order: name === '4 F' ? ['F', 'O', 'Sr', 'Ti'] : [] });
        const start = performance.now();
        const { sg, found } = analyseSymmetry(s);
        const ladder = toleranceLadder(s);
        if (name === 'NaCl swap') expect(performance.now() - start).toBeLessThan(5000);
        expect(sg).toMatchObject({ spaceGroup, spaceGroupNumber, nSpace });
        expect(indices(found)).toEqual([...groups].sort());
        const text = cif(s, ladder.at(-1));
        expect(text).toMatch(new RegExp('_space_group_IT_number\\s+' + spaceGroupNumber + '\\b'));
        const rows = text.split('_atom_site_adp_type\n')[1].split('\n\n')[0].trim().split('\n');
        const actual = rows.map(line => {
            const fields = line.trim().split(/\s+/);
            return [fields[1], Number(fields[7])];
        });
        const expected = groups.flatMap(group => [...new Set(group.flatMap(i => Object.keys(counts[i])))].map(el =>
            [el, group.reduce((sum, i) => sum + (counts[i][el] || 0), 0) / (group.length * n ** 3)]).filter(([, v]) => v));
        expect(actual.map(([el, v]) => [el, v.toFixed(4)]).sort())
            .toEqual(expected.map(([el, v]) => [el, v.toFixed(4)]).sort());

        let size = 0;
        for (const brick of ladder) {
            const { sg: group } = analyseSymmetry(s, (brick.from + brick.to) / 2);
            expect(group.spaceGroup).toBe(brick.spaceGroup);
            expect(group.ops.length).toBe(brick.nSpace);
            expect(group.ops.length).toBeGreaterThanOrEqual(size);
            expect(isClosedSet(group.ops, 1e-7)).toBe(true);
            size = group.ops.length;
        }
    }, 15000);

    if (['unequal Ni/Cu', 'fcc layers', '4 F', '63 F'].includes(name)) it(label + ' in every element order', () => {
        const read = (s, reverse) => {
            const ladder = toleranceLadder(s);
            const { sg, found } = analyseSymmetry(s);
            expect(sg.spaceGroup).toBe(spaceGroup);
            return { ladder, orbits: indices(found, i => reverse ? positions.length - 1 - i : i), text: cif(s, ladder.at(-1)) };
        };
        const reference = read(fillingBox(positions, counts, { noise }));
        // The order of the sums moves a threshold by rounding alone. Everything else is exact.
        const same = ({ ladder, ...rest }) => {
            const strip = bricks => bricks.map(({ from, to, ...brick }) => brick);
            expect(rest).toEqual({ orbits: reference.orbits, text: reference.text });
            expect(strip(ladder)).toEqual(strip(reference.ladder));
            ladder.forEach((brick, i) => {
                expect(Math.abs(brick.from - reference.ladder[i].from)).toBeLessThan(1e-9);
                expect(Math.abs(brick.to - reference.ladder[i].to)).toBeLessThan(1e-9);
            });
        };
        for (const order of permutations([...new Set(counts.flatMap(Object.keys))])) {
            same(read(fillingBox(positions, counts, { noise, order })));
        }
        same(read(fillingBox(positions, counts, { noise, shuffle: true })));
        same(read(fillingBox(positions, counts, { noise, reverse: true }), true));
    }, 15000);
}

it('shares the chance limit only with a second testable orbit', () => {
    const pair = [ni(80), ni(56)];
    const second = [[0.25, 0.25, 0.25], [0.75, 0.75, 0.75]];
    for (const [extra, merged] of [[[], false], [[{ Co: 100, Fe: 25 }, { Co: 100, Fe: 25 }], true],
        [[{ Co: 125 }, { Co: 125 }], false]]) {
        const s = fillingBox([...bcc, ...second.slice(0, extra.length)], [...pair, ...extra]);
        expect(analyseSymmetry(s).found.find(o => o.index.includes(0)).index.includes(1)).toBe(merged);
    }
});

it('keeps all operations in order when nearly equal fillings have opposite majorities', () => {
    const { sg, found } = analyseSymmetry(fillingBox(bcc, [ni(63), ni(62)]));
    const pure = analyseSymmetry(fillingBox(bcc, [ni(125), ni(125)]));
    expect(sg.ops).toEqual(pure.sg.ops);
    expect(sg).not.toHaveProperty('positionOnlyGroup');
    expect(found).toHaveLength(1);
    expect(found[0].filling).toEqual({ Ni: 0.5, Cu: 0.5 });
});

it('uses the nearest site with a common element even if that element is in the minority there', () => {
    const s = fillingBox([0, 0.25, 0.252, 0.258].map(x => [x, 0, 0]), [ni(125), ni(0), ni(1), ni(125)]);
    const shift = { R: [[1, 0, 0], [0, 1, 0], [0, 0, 1]], t: [0.25, 0, 0] };
    expect(indices(siteOrbits(conventionalCell(s), s.basis, [shift], 0.09))).toEqual([[0, 2], [1], [3]]);
});

it('grows the group from the operations whose sites fit best', () => {
    // Taken in another order, the operations stop at pairs such as {0, 3} and {1, 2}.
    const { sg, found } = analyseSymmetry(fillingBox(fcc, [90, 111, 111, 108].map(ni)));
    expect(sg).toMatchObject({ spaceGroup: 'Pm-3m', positionOnlyGroup: 'Fm-3m' });
    expect(indices(found)).toEqual([[0], [1, 2, 3]]);
});

it('never loses operations as the tolerance grows', () => {
    // Without the rule the ladder reads P4_2/mnm (16), Pmc2_1 (8), P4/mmm (64).
    const positions = [[0.0054, 0.9909, 0.9968], [0.4901, 0.9969, 0.0001], [0.0027, 0.4978, 0.0072], [0.5044, 0.4954, 0.0094],
        [0.9934, 0.9969, 0.5061], [0.4904, 0.0054, 0.4906], [0.9981, 0.5076, 0.5028], [0.4977, 0.5013, 0.5036]];
    const ladder = toleranceLadder(fillingBox(positions, [97, 102, 102, 103, 88, 90, 79, 84].map(ni)));
    expect(ladder.map(brick => brick.nSpace)).toEqual([1, 2, 4, 8, 16, 64]);
});
