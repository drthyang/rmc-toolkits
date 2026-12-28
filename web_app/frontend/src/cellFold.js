// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// The average structure folded on into the true cell, for a box that was set up with a
// supercell (2 × 2 × 2, say) as its "unit cell": what the Detected SG card and the Copilot's
// symmetry block read when the card's cell repeats are not 1 × 1 × 1.

import { wrapTidy } from './averageStructure.js';
import { orbitElement, totals, withSiteCounts } from './siteFillings.js';
import { inv3, metricTensor, reduceBasis } from './symmetry.js';
import { MAX_SYMMETRY_SITES, conventionalCell } from './symmetryModel.js';

/** The cell as the file gives it, and the range of a repeat along one axis. */
export const NO_FOLD = Object.freeze([1, 1, 1]);
export const FOLD_RANGE = Object.freeze([1, 8]);

/** Three whole numbers within FOLD_RANGE. */
export const isFold = (cells) => Array.isArray(cells) && cells.length === 3
  && cells.every((n) => Number.isInteger(n) && n >= FOLD_RANGE[0] && n <= FOLD_RANGE[1]);

/** Sites closer than this (Å) are paired before the rest is compared: it saves time, and changes no result. */
const CLOSE_A = 1;

const rowTimes = (x, M) => [0, 1, 2].map((q) => x[0] * M[0][q] + x[1] * M[1][q] + x[2] * M[2][q]);

/**
 * `structure` with its cell divided by `cells` = [n₁, n₂, n₃], the average sites of the
 * n₁n₂n₃ parts laid together. A place of the small cell takes at most one site from each
 * part: the closest pairs first (nearest image; at one distance the same main element
 * first), whatever the distance and the order of the sites. A site whose part its place
 * already holds stays a place of its own, and a part a place lacks counts as empty.
 * Returns { source, totalAtoms, latticeVectors, supercell, basis, fold: { cells,
 * maxDistanceA } }: basis rows as structureFromRmc6f's, from the pooled atoms (`frac` is
 * their mean, `referenceNumber` the lowest one laid on the place), maxDistanceA the
 * largest distance (Å) of a site from its place. 1 × 1 × 1 gives `structure` itself; one
 * without its sites, or with more than the finder reads, comes back with fold.refused.
 */
export function foldStructure(structure, cells = NO_FOLD) {
  const parts = cells[0] * cells[1] * cells[2];
  if (parts === 1 || !structure) return structure;
  const rows = structure.basis?.length ?? 0;
  if (!rows || rows > MAX_SYMMETRY_SITES) {
    return { ...structure, fold: { cells, refused: `The cell is not divided: that takes its average sites, at most ${MAX_SYMMETRY_SITES} of them.` } };
  }
  const { source, totalAtoms, latticeVectors } = structure;
  const folded = { source, totalAtoms, latticeVectors, supercell: structure.supercell.map((n, i) => n * cells[i]) };
  const A = conventionalCell(folded);
  const N = structure.supercell.reduce((n, v) => n * v, 1);
  // Positions in the small cell, in an order the file's does not decide.
  const sites = structure.basis.map((row) => {
    const site = withSiteCounts(row, N);
    return { site, x: (site.mean ?? site.frac).map((v, i) => v * cells[i]) };
  }).sort((p, q) => p.x[0] - q.x[0] || p.x[1] - q.x[1] || p.x[2] - q.x[2] || (p.site.el > q.site.el) - (p.site.el < q.site.el));

  // The nearest image of a difference d, as { e, length }: the rounded one where it is shorter than
  // `near`, half the smallest spacing of the cell's planes; else, if `far`, the shortest of those
  // one cell either way in a reduced basis (rows M·A), which holds it for an oblique cell too.
  const Ai = inv3(A);
  const near = 0.5 / Math.max(...[0, 1, 2].map((q) => Math.hypot(Ai[0][q], Ai[1][q], Ai[2][q])));
  const M = reduceBasis(A);
  const Mi = inv3(M);
  const Ar = M.map((row) => rowTimes(row, A));
  const nearest = (d, far) => {
    const e = d.map((v) => v - Math.round(v));
    let best = { e, length: Math.hypot(...rowTimes(e, A)) };
    if (best.length < near || !far) return best;
    const f = rowTimes(d, Mi).map((v) => v - Math.round(v));
    for (let a = -1; a <= 1; a++) for (let b = -1; b <= 1; b++) for (let c = -1; c <= 1; c++) {
      const image = [f[0] + a, f[1] + b, f[2] + c];
      const length = Math.hypot(...rowTimes(image, Ar));
      if (length < best.length) best = { e: rowTimes(image, M), length };
    }
    return best;
  };

  // A place lists its sites; cell[k] is the small cell that site k lies in, counted from its place.
  const place = sites.map((_, k) => [k]);
  const cell = sites.map(() => [0, 0, 0]);
  const part = (k) => k.map((v, q) => ((v % cells[q]) + cells[q]) % cells[q]).join();
  // The close pairs first, then every pair of the sites whose place still lacks a part: a full
  // place takes no site, so this is the order of all pairs by distance, without listing them all.
  let open = sites.map((_, k) => k);
  for (const reach of [Math.min(CLOSE_A, near), Infinity]) {
    const pairs = [];
    for (const i of open) for (const j of open) {
      if (j >= i) continue;
      const d = sites[i].x.map((v, q) => v - sites[j].x[q]);
      const { e, length } = nearest(d, reach === Infinity);
      if (length >= reach) continue;
      // Site i lies `shift` small cells from the image of j nearest to it: the parts between them.
      pairs.push({ i, j, shift: d.map((v, q) => Math.round(v - e[q])), length: Math.round(length * 1e6), other: sites[i].site.el !== sites[j].site.el });
    }
    pairs.sort((p, q) => p.length - q.length || p.other - q.other || p.i - q.i || p.j - q.j);
    for (const { i, j, shift } of pairs) {
      const [g, h] = [place[i], place[j]];
      if (g === h || g.length + h.length > parts) continue;
      const moved = h.map((k) => cell[k].map((v, q) => v + cell[i][q] - shift[q] - cell[j][q]));
      const held = new Set(g.map((k) => part(cell[k])));
      if (moved.some((k) => held.has(part(k)))) continue;
      h.forEach((k, m) => { cell[k] = moved[m]; place[k] = g; });
      g.push(...h);
    }
    open = open.filter((k) => place[k].length < parts);
  }

  const G = metricTensor(A);
  let maxDistanceA = 0;
  const basis = [...new Set(place)].map((members) => {
    const laid = members.map((k) => ({ ...sites[k].site, at: sites[k].x.map((v, q) => v - cell[k][q]) }));
    const count = laid.reduce((n, s) => n + s.count, 0);
    const mean = [0, 1, 2].map((q) => laid.reduce((sum, s) => sum + s.count * s.at[q], 0) / count);
    // Each site's own covariance (in the small cell's fractions) and its offset from the pooled mean.
    const covFrac = [0, 1, 2].map((p) => [0, 1, 2].map((q) => laid.reduce((sum, s) => sum + s.count
      * ((s.covFrac?.[p][q] ?? 0) * cells[p] * cells[q] + (s.at[p] - mean[p]) * (s.at[q] - mean[q])), 0) / count));
    for (const s of laid) maxDistanceA = Math.max(maxDistanceA, Math.hypot(...rowTimes(s.at.map((v, q) => v - mean[q]), A)));
    const frac = mean.map(wrapTidy);
    return {
      el: orbitElement(laid),
      referenceNumber: Math.min(...laid.map((s) => s.referenceNumber)),
      frac,
      mean: frac,
      covFrac,
      // √ of the Cartesian covariance's trace, as the file's rows have it.
      dispA: Math.sqrt(covFrac.reduce((sum, row, p) => sum + row.reduce((s, v, q) => s + v * G[p][q], 0), 0)),
      count,
      elementCounts: totals(laid.map((s) => s.elementCounts)),
    };
  }).sort((p, q) => p.referenceNumber - q.referenceNumber);
  return { ...folded, basis, fold: { cells, maxDistanceA } };
}
