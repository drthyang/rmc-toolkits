// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { expect, it } from 'vitest';
import { fillingsEqual, fillingSubgroup, forbidsPairs, namedDifference, pairRules, sharesElement } from '../siteFillings.js';

const site = elementCounts => ({ elementCounts, count: Object.values(elementCounts).reduce((a, b) => a + b, 0) });
const cu = n => site({ Cu: n });
const ni = n => site({ Ni: n, Cu: 125 - n });
const oxygen = n => site({ O: 125 - n, F: n });

it.each([
    // Exact sums (at most 100 atoms of the rarer kind), computed apart with whole numbers.
    [[cu(125), cu(50)], 1, 4.306104229887685e-30, false],
    [[ni(100), ni(75)], 1, 0.00086104422779367, false],
    [[cu(125), cu(124)], 1, 1, true],
    [[cu(125), cu(117)], 1, 0.006960443936418008, true],
    [[cu(125), cu(116)], 1, 0.003365173308102921, true],
    [[cu(125), cu(115)], 1, 0.0016197514678005763, false],
    [[oxygen(4), oxygen(0), oxygen(0)], 2, 0.03585611675818268, true],
    // The chi-square tail.
    [[ni(75), ni(50)], 1, 0.00156540225800, false],
    [[site({ Ni: 60, Cu: 40 }), site({ Ni: 50, Cu: 60 })], 2, 0.0246114018264, true],
])('chance of the difference in %j', (sites, dof, p, equal) => {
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

it('gives few atoms on many sites their exact chance', () => {
    const boxes = (m, N, ...rows) => Array.from({ length: m }, (_, i) => site(rows[i] ?? { Cu: N }));
    const p = (sites, N, groups) => fillingsEqual(sites, N, groups);
    // Two missing atoms on one of 32 sites: the second one meets the first in 999 of 31999 places.
    const two = p(boxes(32, 1000, { Cu: 998 }), 1000);
    expect(two.p).toBeCloseTo(999 / 31999, 10);
    expect(two.equal).toBe(true);
    // Three on one of 96 sites.
    const three = p(boxes(96, 1000, { Cu: 997 }), 1000);
    expect(three.p / (999 * 998 / 95999 / 95998)).toBeCloseTo(1, 6);
    expect(three.equal).toBe(false);
    // Two atoms each of two rare kinds, both pairs on one site.
    const both = p(boxes(32, 1000, { Cu: 998, Ni: 2 }, { Cu: 998, Zn: 2 }), 1000);
    expect(both.p / (999 / 31999) ** 2).toBeCloseTo(1, 2);
    // So small that only its size matters.
    expect(p([oxygen(63), oxygen(0), oxygen(0)], 125).p).toBeLessThan(1e-9);
});

it.each([
    // Computed apart, adding only positive terms. The chi-square tail gives 0.0024 and splits these sites.
    ['101 atoms on 192 sites', 1000, 192, [[6, 1], [2, 27], [1, 41]], 0.00488260744824],
    // The most atoms and the fewest sites for them (chi-square: 0.0034).
    ['300 atoms on 180 sites', 1000, 180, [[6, 11], [3, 30], [2, 40], [1, 64]], 0.0043633657712322],
    // Few cells: single terms of the power series are wrong by 1e-3 here, of both signs.
    ['300 atoms on 180 sites of 4 cells', 4, 180, [[3, 50], [2, 58], [1, 34]], 0.00710776195224772],
    ['300 atoms on 180 sites of 5 cells', 5, 180, [[4, 17], [3, 31], [2, 30], [1, 79]], 0.00592446444348993],
    // The power series would fail with so few sites.
    ['100 atoms on 12 sites', 125, 12, [[18, 1], [13, 2], [8, 4], [6, 2], [4, 3]], 0.00607296963062842],
])('sums %s exactly', (_, N, m, atoms, p) => {
    const missing = atoms.flatMap(([n, sites]) => Array(sites).fill(n));
    const found = fillingsEqual(Array.from({ length: m }, (__, i) => site({ Cu: N - (missing[i] ?? 0) })), N);
    expect(found.p / p).toBeCloseTo(1, 7);
    expect(found.equal).toBe(true);
});

// The true chances come from 1.8 million random placements of the same atoms.
it('leaves a kind to the chi-square tail from 5 atoms per site or 10 % of the copies on', () => {
    const rows = (N, kinds, counts) => counts.map(c => site({ ...Object.fromEntries(kinds.map((k, i) => [k, c[i]])), Cu: N - c.reduce((a, b) => a + b, 0) }));
    // 9 atoms per site. Summed one kind at a time they would pass (p = 0.0095).
    const many = fillingsEqual(rows(125, ['Ni', 'Zn', 'Ga'], [[20, 15, 15], [7, 8, 8], [7, 8, 8], [7, 8, 8]]), 125);
    expect(many.equal).toBe(false);
    expect(Math.abs(many.p / 0.00212 - 1)).toBeLessThan(0.15);
    // 3 atoms per site of 12 copies: one site full of Ni leaves no room for the others (else p = 0.094).
    const crowded = [[12, 0, 0], [4, 5, 1], [3, 2, 3], [3, 2, 3], [3, 2, 3], [3, 2, 2], [4, 3, 2], [2, 3, 3], [2, 6, 4], [1, 5, 3], [3, 2, 6], [0, 4, 2]];
    expect(fillingsEqual(rows(12, ['Ni', 'Zn', 'Ga'], crowded), 12).equal).toBe(false);
});

it('keeps a fine grid when the list of sums is too long', () => {
    // Five rare kinds, 40 atoms of three and 31 of two, on 24 sites. The chance was summed apart, without a grid.
    const spread = (atoms, first) => Array.from({ length: 24 }, (_, i) => (i ? Math.floor((atoms - first) / 23) + (i <= (atoms - first) % 23 ? 1 : 0) : first));
    const kinds = { Ni: spread(40, 10), Zn: spread(40, 10), Ga: spread(40, 10), Mn: spread(31, 5), Fe: spread(31, 5) };
    const sites = Array.from({ length: 24 }, (_, i) => {
        const rare = Object.fromEntries(Object.entries(kinds).map(([k, n]) => [k, n[i]]));
        return site({ ...rare, Cu: 1000 - Object.values(rare).reduce((a, b) => a + b, 0) });
    });
    expect(Math.abs(fillingsEqual(sites, 1000).p / 0.00167257866077 - 1)).toBeLessThan(1e-4);
});

it('divides the limit by the orbits that can fail, not by single sites', () => {
    // p = 0.0021 for the pair: below 3σ, above 3σ/2.
    const basis = [ni(100), ni(77), ni(60)];
    const split = fillingSubgroup([0, 1], {
        basis, N: 125, images: k => (k ? [1, 0, 2] : [0, 1, 2]), keys: ['0', '1'], identity: 0, product: (a, b) => a ^ b
    });
    const { p } = fillingsEqual(basis.slice(0, 2), 125);
    expect(p).toBeGreaterThan(0.00135);
    expect(p).toBeLessThan(0.0027);
    expect(split.members).toEqual([0]);
});

it('does not count two rare kinds on one site as rarer than on two', () => {
    const boxes = (...rows) => Array.from({ length: 32 }, (_, i) => site(rows[i] ?? { Cu: 1000 }));
    const together = fillingsEqual(boxes({ Cu: 996, Ni: 2, Zn: 2 }), 1000).p;
    const apart = fillingsEqual(boxes({ Cu: 998, Ni: 2 }, { Cu: 998, Zn: 2 }), 1000).p;
    expect(together / apart).toBeCloseTo(1, 9);
});

it('keeps the chi-square tail for 300 atoms on fewer than 180 sites', () => {
    // 0.6 sites per atom is as far as the power series holds. The tail was integrated apart (exact: 0.0046).
    const missing = [[6, 7], [5, 6], [4, 12], [3, 30], [2, 22], [1, 46]].flatMap(([n, sites]) => Array(sites).fill(n));
    const sites = Array.from({ length: 150 }, (_, i) => site({ Cu: 1000 - (missing[i] ?? 0) }));
    expect(fillingsEqual(sites, 1000).p).toBeCloseTo(0.003672724939, 9);
});

it('uses the chi-square tail where the power series gives a chance outside 0 to 1', () => {
    // 300 atoms spread nearly evenly on 180 sites of 4 cells (exact p: 0.99995).
    const sites = [[3, 39], [2, 42], [1, 99]].flatMap(([n, m]) => Array(m).fill(site({ Cu: 4 - n, Ni: n })));
    const found = fillingsEqual(sites, 4);
    expect(found.equal).toBe(true);
    expect(found.p).toBeCloseTo(0.9996822562, 9);
});

it('keeps the chi-square tail for a site with more atoms than cells', () => {
    expect(fillingsEqual([site({ Cu: 120, Ni: 10 }), cu(125)], 125).p).toBeCloseTo(0.0014810521899676836, 10);
});

it('leaves out only pairs that differ by more than chance among all pairs', () => {
    const named = (n, counts = ni(n)) => ({ ...counts, el: 'Ni' });
    // 100 and 77 of 125 differ at 3σ (p = 0.0021), but not as one pair of 120.
    const basis = [named(100), named(77), named(0, cu(125)), ...Array.from({ length: 13 }, () => named(90))];
    const [all, close, sameName] = pairRules(basis, 125);
    expect(all).toBeNull();
    expect(close(basis[0], basis[1])).toBe(true);
    expect(close(basis[0], basis[2])).toBe(false);
    expect(sameName(basis[0], { el: 'Cu' })).toBe(false);
});

it('names a pair only if it differs by more than chance among the pairs of that name', () => {
    // 100 and 77 of 125 differ at 3σ as one pair (p = 0.0021), but not as one of six.
    const named = (...counts) => counts.map(n => ({ ...cu(n), el: 'Cu' }));
    const name = basis => namedDifference([basis.map((_, i) => i)], basis.map((_, i) => [i]), basis, 125);
    expect(name(named(100, 77))).toEqual({ element: 'Cu', high: 0.8, low: 0.616 });
    expect(name(named(100, 100, 77, 77))).toEqual({});
});

it('knows when a rule leaves out no pair, so that a second search would repeat the first', () => {
    const forbids = (...sites) => {
        const basis = sites.map(s => ({ ...s, el: Object.keys(s.elementCounts)[0] }));
        return forbidsPairs(basis, pairRules(basis, 125)[1]);
    };
    expect(forbids(cu(125), cu(122), cu(125), cu(122))).toBe(false);
    expect(forbids(cu(125), cu(122), cu(60))).toBe(true);
    // Na and Cl share no element, so they are no pair to leave out.
    expect(forbids(site({ Na: 125 }), site({ Cl: 125 }), site({ Cl: 124 }))).toBe(false);
});

it('shares the limit for one kind among the sets of sites tested', () => {
    // Ni alone (54 and 30 of 125) has p = 0.0020: enough as the only set, not as one of two.
    const two = [{ Cu: 68, Ni: 54, Zn: 3 }, { Cu: 80, Ni: 30, Zn: 15 }], equal = { Cu: 100, Ni: 25 };
    const basis = [...two, equal, equal].map(c => ({ ...site(c), el: 'Cu' }));
    expect(namedDifference([[0, 1]], [[0], [1]], basis.slice(0, 2), 125)).toEqual({ element: 'Ni', high: 0.432, low: 0.24 });
    expect(namedDifference([[0, 1], [2, 3]], [[0], [1], [2, 3]], basis, 125)).toEqual({});
});

// The first version named two sites that its group held equal.
it('names two sites that the reported group separates', () => {
    const basis = [120, 40, 100].map(n => ({ ...cu(n), el: 'Cu' }));
    expect(namedDifference([[0, 1, 2]], [[0, 1], [2]], basis, 125)).toEqual({ element: 'Cu', high: 0.8, low: 0.32 });
    // Each count in both orbits: 120 of one differs from 40 of the other.
    const shared = [120, 40, 120, 40].map(n => ({ ...cu(n), el: 'Cu' }));
    expect(namedDifference([[0, 1, 2, 3]], [[0, 1], [2, 3]], shared, 125)).toEqual({ element: 'Cu', high: 0.96, low: 0.32 });
    // The two Cu sites were kept together, so no site of one name was separated.
    const other = [basis[0], basis[1], { ...ni(120), el: 'Ni' }];
    expect(namedDifference([[0, 1, 2]], [[0, 1], [2]], other, 125)).toBeUndefined();
});

it('names no pair of equal sites when a site of another name made the group fail', () => {
    const basis = [['Cu', cu(100)], ['Cu', cu(97)], ['Ni', ni(110)]].map(([el, s]) => ({ ...s, el }));
    expect(namedDifference([[0, 1, 2]], [[0], [1], [2]], basis, 125)).toBeUndefined();
    const unequal = [basis[0], { ...cu(40), el: 'Cu' }, basis[2]];
    expect(namedDifference([[0, 1, 2]], [[0], [1], [2]], unequal, 125)).toEqual({ element: 'Cu', high: 0.8, low: 0.32 });
});

// 48 sites of 1000 copies. Each kind: [atoms, atoms on the crowded sites, number of those]; the rest spread out.
const rareKinds = (...kinds) => Array.from({ length: 48 }, (_, i) => {
    const row = {};
    for (const [name, atoms, crowded, on] of kinds) {
        const others = 48 - on, rest = atoms - crowded;
        const from = i - on;
        row[name] = i < on ? Math.floor(crowded / on) + (i < crowded % on) : Math.floor(rest / others) + (from < rest % others);
    }
    return site({ Cu: 1000 - Object.values(row).reduce((a, b) => a + b, 0), ...row });
});

it.each([
    [[34, 7], [29, 7], [25, 2], 0.006081919930202573],
    [[34, 6], [29, 6], [25, 2], 0.2395384859196349],
    [[36, 8], [31, 6], [23, 5], 0.0001664532596195034],
    [[32, 7], [31, 7], [30, 7], 0.000002911038329278526],
])('sums three rare kinds exactly, ties included: %j %j %j', (a, b, c, p) => {
    // p from the plain sum over all three kinds, with whole-number counts of the ways.
    const sites = rareKinds(['Ni', ...a, 1], ['Zn', ...b, 1], ['Ga', ...c, 1]);
    expect(Math.abs(fillingsEqual(sites, 1000).p / p - 1)).toBeLessThan(1e-6);
});

it('spends little work on differences far beyond chance', () => {
    // Four rare kinds on 3 of 48 sites took seconds, nearly all in filling long lists of sums.
    const sites = rareKinds(['Ni', 95, 95, 3], ['Zn', 94, 94, 3], ['Ga', 93, 93, 3], ['Mn', 92, 92, 3]);
    const { set } = Map.prototype;
    let work = 0;
    Map.prototype.set = function count(...entry) {
        if (++work > 20000) throw new Error('too much work');
        return set.apply(this, entry);
    };
    try {
        expect(fillingsEqual(sites, 1000).p).toBeLessThan(1e-9);
    } finally {
        Map.prototype.set = set;
    }
});
