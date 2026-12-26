// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { logGamma, regularizedGamma } from './gamma.js';

// The chi-square tail is wrong when a kind has only a few atoms. Such a kind is
// summed exactly up to this many atoms.
export const EXACT_ATOMS = 100;
const EXPECTED = 5;            // Pearson's usual bound on the expected count
const DILUTE = 0.1;            // two rare kinds hardly compete for the same copies
const NEGLIGIBLE = 1e-10;      // far below any limit used here
const TIE = 1e-9;

const remember = (map, size, key, make) => {
  if (!map.has(key)) {
    if (map.size >= size) map.clear();
    map.set(key, make());
  }
  return map.get(key);
};

const logs = [0];
const logFactorial = n => {
  if (logs[n] === undefined) logs[n] = logGamma(n + 1);
  return logs[n];
};
const logChoose = (n, k) => logFactorial(n) - logFactorial(k) - logFactorial(n - k);

/**
 * Put M atoms at random on the m·N copies of m sites. Returns P(Σn² = q) for q < limit,
 * n = atoms on a site: an exact sum, site by site, over (atoms placed, Σn²).
 */
function squareSums(m, N, M, limit) {
  const share = M / (m * N);
  const weight = [];
  for (let k = 0; k <= Math.min(N, M) && k * k < limit; k++) {
    weight.push(Math.exp(logChoose(N, k) + k * Math.log(share) + (N - k) * Math.log1p(-share)));
  }
  const most = weight.length - 1;
  let now = new Float64Array((M + 1) * limit), next = new Float64Array(now.length);
  now[0] = 1;
  let placed = 0, top = 0;
  for (let site = 0; site < m; site++) {
    next.fill(0);
    for (let b = 0; b <= placed; b++) for (let q = b; q <= Math.min(top, b * b); q++) {
      const p = now[b * limit + q];
      if (p < 1e-40) continue;
      for (let k = 0; k <= most && b + k <= M && q + k * k < limit; k++) {
        next[(b + k) * limit + q + k * k] += p * weight[k];
      }
    }
    [now, next] = [next, now];
    placed = Math.min(M, placed + most);
    top = Math.min(limit - 1, top + most * most);
  }
  const all = Math.exp(logChoose(m * N, M) + M * Math.log(share) + (m * N - M) * Math.log1p(-share));
  return now.slice(M * limit, (M + 1) * limit).map(p => p / all);
}

const sums = new Map();
function squareSumsUpTo(m, N, M, limit) {
  const key = `${m},${N},${M}`;
  if (!(sums.get(key)?.length >= limit)) {
    sums.delete(key);
    remember(sums, 200, key, () => squareSums(m, N, M, limit));
  }
  return sums.get(key).subarray(0, limit);
}

// Two sites and two kinds: add the tail itself, so that it stays exact however small it is.
function pairTail(N, M, square) {
  let p = 0;
  for (let n = Math.max(0, M - N); n <= Math.min(M, N); n++) {
    if (n * n + (M - n) ** 2 >= square) p += Math.exp(logChoose(N, n) + logChoose(N, M - n) - logChoose(2 * N, M));
  }
  return Math.min(1, p);
}

// P(Σ scale·Σn² + χ²(dof) ≥ value) for independent rare kinds.
function rareTail(m, N, rare, dof, value) {
  const least = rare.map(({ M, scale }) => scale * Math.max(M, M * M / m));
  const floor = least.reduce((a, b) => a + b, 0);
  const spread = Math.sqrt(rare.reduce((s, { M, scale }) => s + scale ** 2 * 2 * M * M / m, 2 * dof));
  const at = target => {
    let list = [[0, 1]];
    rare.forEach(({ M, scale }, i) => {
      const limit = Math.min(M * M, Math.ceil((target - floor + least[i]) / scale)) + 1;
      if (limit <= 0) { list = []; return; }
      const p = squareSumsUpTo(m, N, M, limit);
      const sum = new Map();
      // Only long lists are put on a grid, where a step no longer matters.
      const step = list.length * M > 20000 ? target / 20000 : 0;
      for (const [u, a] of list) for (let q = 0; q < limit; q++) {
        if (!p[q]) continue;
        const v = u + scale * q, key = step ? Math.round(v / step) * step : v;
        sum.set(key, (sum.get(key) || 0) + a * p[q]);
      }
      list = [...sum];
    });
    let below = 0;
    for (const [u, p] of list) {
      if (u < target * (1 - TIE)) below += dof ? p * regularizedGamma(dof / 2, (target - u) / 2).lower : p;
    }
    return Math.max(0, 1 - below);
  };
  // The tail only falls. Far out, a nearer value already answers the question, at less cost.
  const near = floor + dof + 12 * spread;
  if (value > near) {
    const p = at(near);
    if (p < NEGLIGIBLE) return p;
  }
  return at(value);
}

// Pearson's statistic for the given kinds. `size(i)` = the copies of site i that they share.
function pearson(rows, kinds, size) {
  const sizes = rows.map((_, i) => size(i));
  const all = sizes.reduce((a, b) => a + b, 0);
  let x2 = 0;
  for (const kind of kinds) {
    const sum = rows.reduce((s, row) => s + (row[kind] || 0), 0);
    rows.forEach((row, i) => {
      const e = sum * sizes[i] / all;
      if (e) x2 += ((row[kind] || 0) - e) ** 2 / e;
    });
  }
  return x2;
}

const tails = new Map();

/**
 * Homogeneity of `rows` (one { kind: atoms } per site, N copies each):
 *   { p, dof, x2 }, x2 = Pearson's statistic over all sites and kinds.
 * p is the chi-square tail unless a kind is rare. Two kinds: exact for the fixed totals if the
 * rarer one has at most EXACT_ATOMS atoms. More kinds: each kind below 5 expected atoms per
 * site is summed exactly on its own, and the others keep the chi-square tail.
 */
export function homogeneity(rows, N) {
  const m = rows.length;
  const sum = {};
  for (const row of rows) for (const [kind, n] of Object.entries(row)) if (n > 0) sum[kind] = (sum[kind] || 0) + n;
  const kinds = Object.keys(sum).sort((a, b) => sum[a] - sum[b] || (a < b ? -1 : 1));
  const dof = (m - 1) * (kinds.length - 1);
  if (dof <= 0) return { p: 1, dof: 0, x2: 0 };
  const x2 = pearson(rows, kinds, () => N);
  const main = kinds.at(-1);
  // A site with more atoms than cells has no fixed number of copies to place them on.
  const full = rows.every(row => kinds.reduce((s, k) => s + (row[k] || 0), 0) === N);
  const rareKinds = kinds.filter(k => full && k !== main && sum[k] <= EXACT_ATOMS
    && (kinds.length === 2 || (sum[k] / m < EXPECTED && sum[k] / m <= DILUTE * N)));
  const p = () => {
    if (!rareKinds.length) return regularizedGamma(dof / 2, x2 / 2).upper;
    const squares = rareKinds.map(k => rows.reduce((s, row) => s + (row[k] || 0) ** 2, 0));
    if (m === 2 && kinds.length === 2) return pairTail(N, sum[rareKinds[0]], squares[0]);
    const rare = rareKinds.map(k => ({ M: sum[k], scale: m / sum[k] + m / sum[main] }));
    const rest = kinds.filter(k => !rareKinds.includes(k));
    const restDof = (m - 1) * (rest.length - 1);
    const value = rare.reduce((s, { scale }, i) => s + scale * squares[i], restDof ? pearson(rows, rest, i => rest.reduce((s, k) => s + (rows[i][k] || 0), 0)) : 0);
    const key = [m, N, sum[main], restDof, ...rare.map(r => r.M), value.toPrecision(12)].join();
    return remember(tails, 5000, key, () => rareTail(m, N, rare, restDof, value));
  };
  return { p: p(), dof, x2 };
}
