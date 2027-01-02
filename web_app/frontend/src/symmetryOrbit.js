// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { inv3f as inv3, matMul as mul, matVec as mulV } from './spaceGroupSymbol.js';

export const ZERO3 = () => [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
export const transpose = (M) => [0, 1, 2].map((i) => [0, 1, 2].map((j) => M[j][i]));
export const add = (u, v) => [u[0] + v[0], u[1] + v[1], u[2] + v[2]];
export const sub = (u, v) => [u[0] - v[0], u[1] - v[1], u[2] - v[2]];
export const cyc = (x) => x - Math.round(x);
const intInverse = (R) => inv3(R).map((row) => row.map((v) => Math.round(v)));

/** x mod 1 in [0, 1), with values within 1e-9 of an integer set to 0. */
export const wrapTidy = (x) => {
  const y = x - Math.floor(x);
  return y < 1e-9 || y > 1 - 1e-9 ? 0 : y;
};

/** Cartesian length (Å) of a fractional vector d in the cell with rows A. */
export const cartLength = (A, d) => Math.hypot(
  d[0] * A[0][0] + d[1] * A[1][0] + d[2] * A[2][0],
  d[0] * A[0][1] + d[1] * A[1][1] + d[2] * A[2][1],
  d[0] * A[0][2] + d[1] * A[1][2] + d[2] * A[2][2],
);
const cycDist = (A, u, v) => cartLength(A, [cyc(u[0] - v[0]), cyc(u[1] - v[1]), cyc(u[2] - v[2])]);

/** Lattice rows of the cell with basis Q (columns, in the fractional basis of A). */
export const cellRows = (A, Q) => [0, 1, 2].map((i) => [0, 1, 2].map((k) => Q[0][i] * A[0][k] + Q[1][i] * A[1][k] + Q[2][i] * A[2][k]));

/**
 * One orbit's symmetry average, in the given cell. `ops` are exact operations; `sites` the
 * orbit members [{ pos, cov, weight }] — pos the mean position (fractional, any lift), cov
 * its fractional covariance, weight its atom count; member 0 is the representative. `tol`
 * (Å) is the tolerance the group was picked at: an operation that maps the averaged
 * position within it of itself belongs to its site symmetry.
 *
 * @returns {{ x:number[], V:number[][], maxShift:number, rmsShift:number, matched:number }}
 *   x, V — the representative's averaged position (near member 0) and pooled covariance;
 *   maxShift / rmsShift — how far the members' means lie from their symmetrized positions
 *   (Å); matched — members some operation reached (the rest do not contribute).
 */
export function averageOrbit(ops, sites, A, tol) {
  const xr = sites[0].pos;
  const terms = ops.map((g) => {
    const p = add(mulV(g.R, xr), g.t);
    let member = 0;
    let bestLength = Infinity;
    let bestPoint = null;
    sites.forEach((site, s) => {
      const d = [cyc(site.pos[0] - p[0]), cyc(site.pos[1] - p[1]), cyc(site.pos[2] - p[2])];
      const length = cartLength(A, d);
      if (length < bestLength) { bestLength = length; member = s; bestPoint = add(p, d); }
    });
    const Ri = intInverse(g.R);
    return { member, Ri, back: mulV(Ri, sub(bestPoint, g.t)) };
  });

  let weight = 0;
  const sum = [0, 0, 0];
  for (const { member, back } of terms) {
    const w = sites[member].weight;
    weight += w;
    for (let q = 0; q < 3; q++) sum[q] += w * back[q];
  }
  let x = sum.map((v) => v / weight);

  let V = ZERO3();
  let maxShift = 0;
  let sumSq = 0;
  for (const { member, Ri, back } of terms) {
    const w = sites[member].weight;
    const C = mul(mul(Ri, sites[member].cov), transpose(Ri));
    const d = sub(back, x);
    for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) V[i][j] += w * (C[i][j] + d[i] * d[j]);
    const shift = cartLength(A, d);
    maxShift = Math.max(maxShift, shift);
    sumSq += w * shift * shift;
  }
  V = V.map((row) => row.map((v) => v / weight));

  // The stabilizer projection: exact invariance whatever the round-off.
  const stabilizer = ops.filter((h) => cycDist(A, add(mulV(h.R, x), h.t), x) <= tol);
  if (stabilizer.length > 1) {
    const px = [0, 0, 0];
    let pV = ZERO3();
    for (const h of stabilizer) {
      const p = add(mulV(h.R, x), h.t);
      for (let q = 0; q < 3; q++) px[q] += p[q] + Math.round(x[q] - p[q]);
      const C = mul(mul(h.R, V), transpose(h.R));
      pV = pV.map((row, i) => row.map((v, j) => v + C[i][j]));
    }
    x = px.map((v) => v / stabilizer.length);
    V = pV.map((row) => row.map((v) => v / stabilizer.length));
  }
  return {
    x,
    V,
    maxShift,
    rmsShift: Math.sqrt(sumSq / weight),
    matched: new Set(terms.map((t) => t.member)).size,
  };
}
