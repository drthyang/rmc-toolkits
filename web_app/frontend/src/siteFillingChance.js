// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { logGamma, regularizedGamma } from './gamma.js';

// The chi-square tail is wrong when a kind has only a few atoms. Such a kind is
// summed exactly up to this many atoms, or up to SPARSE_ATOMS on many sites, where the
// power series below is quick: m sites >= SERIES * M atoms.
export const EXACT_ATOMS = 100;
export const SPARSE_ATOMS = 300;
const SERIES = 0.6;
const ERROR = 1e-6;           // a chance this far outside 0..1 is not used
const EXPECTED = 5;            // Pearson's usual bound on the expected count
const DILUTE = 0.1;            // two rare kinds hardly compete for the same copies
const NEGLIGIBLE = 1e-10;      // far below any limit used here
const TIE = 1e-9;
const LOST = 1e-17;           // too small to change a sum
const LONG = 100000;          // most sums kept one by one
const GRID = 20000;           // steps up to the observed value for longer lists
const BINS = 4096;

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

// Chance of k atoms on a site, k = 0..most, if every copy holds one with chance M/(m·N).
function siteWeights(m, N, M, most) {
  const share = M / (m * N);
  return Array.from({ length: most + 1 }, (_, k) =>
    Math.exp(logChoose(N, k) + k * Math.log(share) + (N - k) * Math.log1p(-share)));
}

// The coefficient of x^M in (Σ series[k]·x^k)^m, by repeated squaring.
function powerTerm(series, m, M) {
  const times = (a, b) => {
    const c = new Float64Array(M + 1);
    for (let i = 0; i < a.length; i++) if (a[i]) for (let j = 0; j < b.length && i + j <= M; j++) c[i + j] += a[i] * b[j];
    return c;
  };
  let result = [1], square = series;
  for (let left = m; left; left >>= 1) {
    if (left & 1) result = times(result, square);
    if (left > 1) square = times(square, square);
  }
  return result[M];
}

// Chance that m independent sites hold M atoms together. Taken from the same weights as the
// sums it divides, so that their rounding cancels.
const chanceOfTotal = (m, N, M) => powerTerm(siteWeights(m, N, M, Math.min(N, M)), m, M);

/**
 * Put M atoms at random on the m·N copies of m sites. Returns P(Σn² = q) for q < limit,
 * n = atoms on a site: an exact sum over (atoms placed, Σn²).
 */
function squareSums(m, N, M, limit) {
  const most = Math.min(N, M, Math.ceil(Math.sqrt(limit)) - 1);
  const weight = siteWeights(m, N, M, most);
  let now = new Float64Array((M + 1) * limit);
  if (m >= SERIES * M) {
    // The m-th power of one site's series F, from F·G' = m·F'·G for G = F^m. m does not enter
    // the cost. With fewer sites than atoms some terms are negative and cancel, so that an entry
    // can be wrong by 1e-3, and negative (300 atoms, 180 sites of 4 cells). These errors have
    // both signs and lie at small Σn²: a chance below 0.05 is right to 1e-9.
    now[0] = weight[0] ** m;
    for (let b = 1; b <= M; b++) for (let k = 1; k <= Math.min(b, most); k++) {
      const f = ((m + 1) * k - b) * weight[k] / (b * weight[0]);
      const from = (b - k) * limit - k * k;
      for (let q = b * limit + k * k; q < (b + 1) * limit; q++) now[q] += f * now[from + q - b * limit];
    }
  } else {
    let next = new Float64Array(now.length);
    now[0] = 1;
    let placed = 0, top = 0;
    for (let site = 0; site < m; site++) {
      next.fill(0);
      for (let b = 0; b <= placed; b++) for (let q = b; q <= Math.min(top, b * b); q++) {
        const p = now[b * limit + q];
        if (p < LOST) continue;
        for (let k = 0; k <= most && b + k <= M && q + k * k < limit; k++) {
          const both = p * weight[k];
          if (both < LOST && k > M / m) break;     // the weights only fall from here on
          next[(b + k) * limit + q + k * k] += both;
        }
      }
      [now, next] = [next, now];
      placed = Math.min(M, placed + most);
      top = Math.min(limit - 1, top + most * most);
    }
  }
  const all = chanceOfTotal(m, N, M);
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

/**
 * An upper bound of rareTail (Chernoff): E[exp(t·X)]·exp(−t·value) for any t > 0. A good t is
 * found with independent sites, then the totals are held fixed. If a kind that is not rare
 * takes part (dof > 0), it is a bound with that kind's chi-square, not with its real counts,
 * whose far tail is longer. No limit in use comes near NEGLIGIBLE, so no decision depends on it.
 */
function tailBound(m, N, rare, dof, value) {
  const weights = rare.map(({ M }) => siteWeights(m, N, M, Math.min(N, M)));
  const raised = (t, i) => weights[i].map((w, n) => w * Math.exp(t * rare[i].scale * n * n));
  const outer = t => -t * value - dof / 2 * Math.log(1 - 2 * t);
  let least = Infinity, best = 0;
  for (let t = 0.45; t > 1e-4; t *= 0.8) {
    const log = rare.reduce((s, _, i) => s + m * Math.log(raised(t, i).reduce((a, b) => a + b)), outer(t));
    if (log < least) { least = log; best = t; }
  }
  if (!best) return 1;
  const log = rare.reduce((s, { M }, i) => s + Math.log(powerTerm(raised(best, i), m, M) / chanceOfTotal(m, N, M)), outer(best));
  return log < 0 ? Math.exp(log) : 1;        // NaN or Infinity: no bound
}

// Every sum of one entry of each list, as { at, p }, up to `target`. A result longer than
// `long` is put on a fine grid.
function sumLists(lists, target, long = LONG) {
  let all = { at: new Float64Array(1), p: new Float64Array([1]) };
  for (const list of lists) {
    const grid = all.p.length * list.p.length > long;
    const step = target / GRID, size = grid ? GRID + 2 : all.p.length * list.p.length;
    const at = grid ? Float64Array.from({ length: size }, (_, i) => i * step) : new Float64Array(size);
    const p = new Float64Array(size);
    let n = grid ? size : 0;
    for (let i = 0; i < all.p.length; i++) for (let j = 0; j < list.p.length; j++) {
      const u = all.at[i] + list.at[j], chance = all.p[i] * list.p[j];
      if (u > target) break;                   // a list rises
      if (grid) p[Math.round(u / step)] += chance;
      else if (Math.abs(chance) > LOST) { at[n] = u; p[n++] = chance; }
    }
    all = { at: at.subarray(0, n), p: p.subarray(0, n) };
  }
  return all;
}

// P(a + b < target) for one entry of each list. The entries of b are sorted into bins with
// running totals, and compared one by one only in the bin that holds the limit.
function chanceBelow(a, b, target) {
  const width = target / BINS, count = b.p.length;
  const bin = v => Math.min(BINS - 1, Math.floor(v / width));
  const start = new Int32Array(BINS + 1), total = new Float64Array(BINS + 1);
  for (let i = 0; i < count; i++) { start[bin(b.at[i]) + 1]++; total[bin(b.at[i]) + 1] += b.p[i]; }
  for (let k = 0; k < BINS; k++) { start[k + 1] += start[k]; total[k + 1] += total[k]; }
  const place = start.slice(), order = new Int32Array(count);
  for (let i = 0; i < count; i++) order[place[bin(b.at[i])]++] = i;
  let below = 0;
  for (let i = 0; i < a.p.length; i++) {
    const u = a.at[i];
    if (u >= target) continue;
    const k = bin(target - u);
    let sum = total[k];
    for (let j = start[k]; j < start[k + 1]; j++) if (u + b.at[order[j]] < target) sum += b.p[order[j]];
    below += a.p[i] * sum;
  }
  return below;
}

// P(Σ scale·Σn² + χ²(dof) ≥ value) for independent rare kinds, or NaN if the sum lies outside
// 0..1 (seen for nearly even fillings of 3 to 6 cells, where the chance is close to 1).
// Entries can be slightly negative (squareSums) and must stay in the sum.
function rareTail(m, N, rare, dof, value) {
  // Far out, the bound already answers the question.
  const bound = tailBound(m, N, rare, dof, value);
  if (bound < NEGLIGIBLE) return bound;
  const least = rare.map(({ M, scale }) => scale * Math.max(M, M * M / m));
  const floor = least.reduce((a, b) => a + b, 0);
  const lists = rare.map(({ M, scale }, i) => {
    const limit = Math.min(M * M, Math.ceil((value - floor + least[i]) / scale)) + 1;
    const p = limit > 0 ? squareSumsUpTo(m, N, M, limit) : new Float64Array(0);
    const kept = Array.from(p.keys()).filter(q => Math.abs(p[q]) > LOST);
    return { at: Float64Array.from(kept, q => scale * q), p: Float64Array.from(kept, q => p[q]) };
  });
  const target = value * (1 - TIE);
  let below = 0;
  if (dof) {
    // The chi-square part is smooth, so a grid is as good here, and each entry costs more.
    const { at, p } = sumLists(lists, value, GRID);
    for (let i = 0; i < p.length; i++) {
      if (p[i] && at[i] < target) below += p[i] * regularizedGamma(dof / 2, (value - at[i]) / 2).lower;
    }
  } else {
    const half = lists.length >> 1;
    below = chanceBelow(sumLists(lists.slice(0, half), value), sumLists(lists.slice(half), value), target);
  }
  return below > -ERROR && below < 1 + ERROR ? Math.min(1, Math.max(0, 1 - below)) : NaN;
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
 * rarer one has few atoms (above). More kinds: each kind below 5 expected atoms per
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
  const few = M => M <= EXACT_ATOMS || (M <= SPARSE_ATOMS && m >= SERIES * M);
  const rareKinds = kinds.filter(k => full && k !== main && few(sum[k])
    && (kinds.length === 2 || (sum[k] / m < EXPECTED && sum[k] / m <= DILUTE * N)));
  const p = () => {
    const smooth = () => regularizedGamma(dof / 2, x2 / 2).upper;
    if (!rareKinds.length) return smooth();
    const squares = rareKinds.map(k => rows.reduce((s, row) => s + (row[k] || 0) ** 2, 0));
    if (m === 2 && kinds.length === 2) return pairTail(N, sum[rareKinds[0]], squares[0]);
    const rare = rareKinds.map(k => ({ M: sum[k], scale: m / sum[k] + m / sum[main] }));
    const rest = kinds.filter(k => !rareKinds.includes(k));
    const restDof = (m - 1) * (rest.length - 1);
    const value = rare.reduce((s, { scale }, i) => s + scale * squares[i], restDof ? pearson(rows, rest, i => rest.reduce((s, k) => s + (rows[i][k] || 0), 0)) : 0);
    const key = [m, N, sum[main], restDof, ...rare.map(r => r.M), value.toPrecision(12)].join();
    const exact = remember(tails, 5000, key, () => rareTail(m, N, rare, restDof, value));
    return Number.isNaN(exact) ? smooth() : exact;
  };
  return { p: p(), dof, x2 };
}
