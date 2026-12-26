// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { homogeneity } from './siteFillingChance.js';
import { siteSpecies } from './siteLabel.js';

const ALPHA = 0.0026997960632602; // erfc(3 / sqrt(2))

// Older bases carry a label only. Neither vacancies nor zero-count keys are
// elements that could seed a translation.
const hasCounts = s => s.elementCounts != null && s.count != null;
const hasVacancyRows = s => hasCounts(s) ? s.elementCounts.Va > 0 : s.el === 'Va';
export const siteElements = s => hasCounts(s)
  ? Object.keys(s.elementCounts).filter(el => el !== 'Va' && s.elementCounts[el] > 0).sort()
  : s.el === 'Va' ? [] : [s.el];

export function sharesElement(a, b) {
  const elements = siteElements(a);
  // A vacancy-only reference site still needs an identity image.
  if (!elements.length) return hasVacancyRows(a) && hasVacancyRows(b) && !siteElements(b).length;
  return elements.some(el => hasCounts(b) ? b.elementCounts[el] > 0 : el === b.el);
}

export function withSiteCounts(site, N) {
  return hasCounts(site) ? site : { ...site, elementCounts: { [site.el]: N }, count: N };
}

function siteCounts(site, N) {
  site = withSiteCounts(site, N);
  const { Va = 0, ...counts } = site.elementCounts;
  const empty = Va + Math.max(0, N - site.count);
  if (empty) counts.empty = empty;
  return counts;
}

function totals(rows) {
  const sum = {};
  for (const row of rows) for (const [kind, n] of Object.entries(row)) {
    if (n > 0) sum[kind] = (sum[kind] || 0) + n;
  }
  return sum;
}

// A connected set of compatible full, pure sites can only have one kind.
export const hasVariableFilling = (s, N) => hasCounts(s) && Object.values(siteCounts(s, N)).filter(n => n > 0).length > 1;

// The orbit's pooled shares, including the fraction of vacant copies.
export function orbitFilling(sites, N) {
  const sum = totals(sites.map(s => siteCounts(s, N)));
  const kinds = Object.keys(sum).sort();
  if (kinds.length < 2 && !sum.empty) return undefined;
  return Object.fromEntries(kinds.map(k => [k, sum[k] / (N * sites.length)]));
}

// The most abundant real element of an orbit. Its first site can have another one.
export const orbitElement = sites => sites.every(hasCounts)
  ? siteSpecies(totals(sites.map(s => s.elementCounts)), { ignoreVa: true })
  : sites[0].el;

/** Homogeneity test (siteFillingChance.js). Only nontrivial orbits with two or more kinds
 * share the structure's chance limit. The same statistic ranks moved pairs. */
export function fillingsEqual(sites, N, nGroups = 1) {
  const { p, dof, x2 } = homogeneity(sites.map(s => siteCounts(s, N)), N);
  return { equal: !dof || p >= ALPHA / nGroups, p, dof, x2 };
}

/**
 * Which sites one search may pair, besides sharing a real element. In order:
 * no further condition (positions alone), no pair whose fillings differ by more than
 * chance (3σ shared among all pairs), and one site name.
 */
export function pairRules(basis, N) {
  if (!basis.some(s => hasVariableFilling(s, N))) return [null];
  const n = basis.length;
  const at = new Map(basis.map((s, i) => [s.elementCounts, i]));
  const known = new Map();
  const close = (a, b) => {
    const i = at.get(a.elementCounts), j = at.get(b.elementCounts);
    if (i === j) return true;
    const key = Math.min(i, j) * n + Math.max(i, j);
    if (!known.has(key)) known.set(key, fillingsEqual([a, b], N, n * (n - 1) / 2).equal);
    return known.get(key);
  };
  return [null, close, (a, b) => a.el === b.el];
}

// Orbits that share the chance limit, and those of them that fail.
function testOrbits(orbits, basis, N) {
  const tested = orbits.filter(o => o.length > 1 && o.some(i => hasVariableFilling(basis[i], N)));
  return { tested, failed: tested.filter(o => !fillingsEqual(o.map(i => basis[i]), N, tested.length).equal) };
}

/**
 * The largest difference to name when fillings lowered the group: two sites with one name,
 * joined by the position group and separated by the reported one, out of sites of that name
 * that differ by more than chance. Undefined if there is none (Na and Cl were never one site).
 * Ties favour the more abundant element, then the code-point first symbol.
 */
export function namedDifference(joined, separated, basis, N) {
  const orbitOf = [];
  separated.forEach((orbit, k) => { for (const i of orbit) orbitOf[i] = k; });
  const { tested, failed } = testOrbits(joined, basis, N);
  let best;
  for (const orbit of failed) for (const name of new Set(orbit.map(i => basis[i].el))) {
    const same = orbit.filter(i => basis[i].el === name);
    if (same.length < 2 || fillingsEqual(same.map(i => basis[i]), N, tested.length).equal) continue;
    const rows = same.map(i => siteCounts(basis[i], N));
    for (const element of Object.keys(totals(rows))) {
      if (element === 'empty') continue;
      rows.forEach((row, a) => rows.forEach((other, b) => {
        const high = row[element] || 0, low = other[element] || 0;
        if (high <= low || orbitOf[same[a]] === orbitOf[same[b]]) return;
        const range = high - low;
        if (!best || range > best.range || (range === best.range &&
            (high > best.high || (high === best.high && element < best.element)))) best = { element, high, low, range };
      }));
    }
  }
  return best && { element: best.element, high: best.high / N, low: best.low / N };
}

// Connected components of the nearest-image pairs, in basis order.
export function orbitIndices(n, group, images) {
  const parent = Array.from({ length: n }, (_, i) => i);
  const root = i => {
    while (i !== parent[i]) { parent[i] = parent[parent[i]]; i = parent[i]; }
    return i;
  };
  for (const k of group) {
    const image = images(k);
    for (let i = 0; i < image.length; i++) {
      if (image[i] !== i) parent[root(i)] = root(image[i]);
    }
  }
  const sets = new Map();
  for (let i = 0; i < n; i++) {
    const r = root(i);
    if (!sets.has(r)) sets.set(r, []);
    sets.get(r).push(i);
  }
  return [...sets.values()];
}

/**
 * Restrict one position group, expressed as indices in the walk's product
 * table. images(k) maps each basis index to its nearest compatible image.
 * A passing group keeps its original array, including its operation order.
 */
export function fillingSubgroup(members, { basis, N, images, product, keys, identity }) {
  const failures = group => testOrbits(orbitIndices(basis.length, group, images), basis, N).failed;
  if (!failures(members).length) return { members };

  const pairs = new Map();
  const score = k => {
    const costs = [];
    images(k).forEach((j, i) => {
      if (i === j) return;
      const id = Math.min(i, j) * basis.length + Math.max(i, j);
      if (!pairs.has(id)) pairs.set(id, fillingsEqual([basis[i], basis[j]], N).x2);
      costs.push(pairs.get(id));
    });
    // Sum in the same order even if the reference numbers have changed.
    return costs.length ? costs.sort((a, b) => a - b).reduce((a, b) => a + b) / costs.length : -1;
  };
  const ranked = members.map(k => ({ k, score: score(k) }))
    .sort((a, b) => a.score - b.score || (keys[a.k] < keys[b.k] ? -1 : keys[a.k] > keys[b.k] ? 1 : 0));

  // Extend a closed group by one candidate. Check *both* orders of every
  // new product, including products of newly added members. The position
  // table can be approximate, so do not assume associativity here.
  const allowed = new Set(members);
  const blocked = new Set();
  let accepted = [identity];
  for (const { k } of ranked) {
    if (accepted.includes(k) || blocked.has(k)) continue;
    const trial = [...accepted, k];
    const seen = new Set(trial);
    const add = p => {
      if (!allowed.has(p)) return false;
      if (!seen.has(p)) { trial.push(p); seen.add(p); }
      return true;
    };
    let closed = true;
    for (let i = accepted.length; closed && trial.length < members.length && i < trial.length; i++) {
      for (let j = 0; closed && j <= i; j++) {
        closed = add(product(trial[i], trial[j])) && add(product(trial[j], trial[i]));
      }
    }
    if (!closed) continue;
    if (trial.length < members.length && !failures(trial).length) {
      accepted = trial;
      blocked.clear();
    } else {
      // If y is in the rejected closure and y·h = k for an accepted h,
      // adding y generates exactly that closure too. Skip these offers
      // until the accepted group changes (especially centring cosets).
      for (const y of trial) {
        if (accepted.some(h => product(y, h) === k)) blocked.add(y);
      }
    }
  }
  return { members: accepted, rejected: true };
}
