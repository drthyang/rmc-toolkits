// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { expect, it } from 'vitest';
import { fillingsEqual, fillingSubgroup, sharesElement } from '../siteFillings.js';

const site = elementCounts => ({ elementCounts, count: Object.values(elementCounts).reduce((a, b) => a + b, 0) });
const cu = n => site({ Cu: n });
const ni = n => site({ Ni: n, Cu: 125 - n });
const oxygen = n => site({ O: 125 - n, F: n });

it.each([
    [[cu(125), cu(50)], 1, 4.14209171873e-25, false],
    [[ni(100), ni(75)], 1, 0.000559906248006, false],
    [[cu(125), cu(124)], 1, 0.316340685321, true],
    [[cu(125), cu(117)], 1, 0.0040428621988, true],
    [[cu(125), cu(116)], 1, 0.00224683232206, false],
    [[oxygen(4), oxygen(0), oxygen(0)], 2, 0.0175425365972, true],
    [[oxygen(63), oxygen(0), oxygen(0)], 2, 1.30232902945e-33, false],
    [[site({ Ni: 60, Cu: 40 }), site({ Ni: 50, Cu: 60 })], 2, 0.0246114018264, true],
])('Pearson tail for %j', (sites, dof, p, equal) => {
    const result = fillingsEqual(sites, 125, 1);
    expect(result.dof).toBe(dof);
    expect(Math.abs(result.p / p - 1)).toBeLessThan(1e-9);
    expect(result.equal).toBe(equal);
});

it('counts an absent tally or count as a full site and never pairs through empty space', () => {
    const a = { el: 'Cu', count: 2 }, b = { el: 'Cu', elementCounts: { Ni: 10 } };
    expect(fillingsEqual([a, b, cu(125)], 125, 0)).toMatchObject({ dof: 0, equal: true });
    expect(sharesElement(a, b)).toBe(true);
    expect(sharesElement(b, ni(125))).toBe(false);
    expect(sharesElement(ni(124), ni(1))).toBe(true);
    expect(sharesElement(cu(10), site({ Ni: 20 }))).toBe(false);
});

it('limits false splits over four orbits in 2000 equal boxes', () => {
    let seed = 177, splits = 0;
    for (let trial = 0; trial < 2000; trial++) {
        let split = false;
        for (let orbit = 0; orbit < 4; orbit++) {
            const sites = Array.from({ length: 8 }, () => {
                let n = 0;
                for (let i = 0; i < 125; i++) if ((seed = seed * 16807 % 2147483647) < 0.7 * 2147483647) n++;
                return ni(n);
            });
            if (!fillingsEqual(sites, 125, 4).equal) split = true;
        }
        if (split) splits++;
    }
    expect(splits).toBeLessThanOrEqual(14);
});

it('takes an operation only if every product, in both orders, stays in the group', () => {
    // Sites 0, 1 and sites 2, 3 have equal fillings. Operations 1 and 2 respect that, 3 does not.
    // The position walk's table is approximate: -1 marks a product that is no operation of the group.
    const images = [[0, 1, 2, 3], [1, 0, 2, 3], [0, 1, 3, 2], [2, 3, 0, 1]];
    const table = [[0, 1, 2, 3], [1, 0, 0, 3], [2, 0, 0, 3], [3, 3, 3, 0]];
    const grow = (i, j) => fillingSubgroup([0, 1, 2, 3], {
        basis: [ni(125), ni(125), ni(25), ni(25)], N: 125, images: k => images[k], keys: ['0', '1', '2', '3'],
        identity: 0, product: (a, b) => (a === i && b === j ? -1 : table[a][b])
    }).members;
    expect(grow()).toEqual([0, 1, 2]);
    expect(grow(1, 1)).toEqual([0, 2]);
    expect(grow(1, 2)).toEqual([0, 1]);
    expect(grow(2, 1)).toEqual([0, 1]);
});
