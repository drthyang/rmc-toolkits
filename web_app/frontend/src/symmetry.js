// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// web_app/frontend/src/symmetry.js
//
// Pure, fully-offline crystal symmetry finder (a lightweight FINDSYM-like tool),
// ported from the RMC-phonon-dynamics app (web/src/math/symmetry.js). Given the
// conventional cell A_conv (rows = lattice vectors, Å) + a basis and a tolerance,
// it returns the space-group operations {R|t} that map the basis onto itself,
// plus the residual of that fit, so the symmetry can be traced as a function of
// tolerance on a disordered RMC average structure — no external dependency, no
// WASM, runs client-side in the static dashboard.
//
// Method (spglib-lite, bounded):
//   1. Point operations = integer matrices R (|det R| = 1; entries in {-1,0,1} in a reduced
//      basis of the lattice, which finds all of them on any cell) whose Cartesian lattice
//      strain is within the tolerance (latticeStrain).
//   2. For each R, candidate translations are seeded from atom images, t = x_b − R·x_a0,
//      refined by least squares over every site, and kept when {R|t} maps every atom
//      onto a compatible site within `tol` (cartesian Å); the residual is the worst site.
//   3. Along the tolerance ladder only exact groups are reported (fillingWalk): sets closed
//      within the operations' residuals (groupsByThreshold) whose translations can be made
//      to close exactly (exactGroup, the test of the CIF export, averageStructure.js).
//   4. A group is named by spaceGroupSymbol.js in a standard setting it searches for
//      (axis orders, cells built from the symmetry elements, supercell reduction), reading
//      the screw/glide part of each t, and checked against the 230-group table of
//      spaceGroupTable.js. What cannot be named reliably is reported as its crystal class.
//
//   5. For a lower bound, the card retries in the primitive cell of the verified
//      translations. It keeps the bound if the new point group loses the old one.
// What this still does NOT do: shift the origin for the card or retry a complete
// group in a smaller cell. The CIF export separately chooses an origin and averages sites.
//
// Fractional coords are COLUMN vectors here: x' = R·x + t. Lattice rows: A = [a1,a2,a3].

import { fillingKey, fillingSubgroup, forbidsPairs, namedDifference, orbitElement, orbitIndices, pairRules, sharesElement, siteElements } from './siteFillings.js';
import { isPointSubgroup, pointGroupOrder } from './pointGroups.js';
import { det3i as det3, inv3f as inv3, matVec as applyR, matMul as mul3 } from './spaceGroupSymbol.js';
import { hmSymbolInStandardSetting, centeringOfOps, latticeFullyTested, reduceBasis } from './spaceGroupSymbol.js';
import { spaceGroupNumber, canonicalSymbol, pointGroupOfSymbol } from './spaceGroupTable.js';

export { det3, inv3 };

const wrap01 = (x) => x - Math.floor(x);
const nearestInt = (x) => x - Math.round(x);
/** Metric tensor G = A·Aᵀ (A rows = lattice vectors, cartesian). */
export function metricTensor(A) {
  const G = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
  for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++)
    G[i][j] = A[i][0] * A[j][0] + A[i][1] * A[j][1] + A[i][2] * A[j][2];
  return G;
}

// Rᵀ · G · R for a 3×3 integer R and symmetric G.
function conjugate(R, G) {
  // M = Rᵀ G R.  (Rᵀ)_{ij} = R_{ji}
  const GR = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
  for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++)
    GR[i][j] = G[i][0] * R[0][j] + G[i][1] * R[1][j] + G[i][2] * R[2][j];
  const M = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
  for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++)
    M[i][j] = R[0][i] * GR[0][j] + R[1][i] * GR[1][j] + R[2][i] * GR[2][j];
  return M;
}

/**
 * Cartesian lattice strain of the point operation R (Å): how far the cell-edge vectors
 * are displaced when R is used as if it were an isometry of the lattice.
 *
 * With x' = R·x acting on fractional columns, the Cartesian map is M = Aᵀ·R·A⁻ᵀ and its
 * Green strain is E = ½(MᵀM − I) = ½·A⁻¹·D·A⁻ᵀ with D = RᵀGR − G. Edge a_i = Aᵀe_i is
 * displaced by |E·a_i| = ½·|A⁻¹·D·e_i|; the strain is the largest of the three. It is 0
 * for an exact lattice symmetry and is on the same Å scale as an atomic-position residual,
 * so a strained cell is tested against the same tolerance as the atoms.
 */
export function latticeStrain(A, R, G = metricTensor(A), Ainv = inv3(A)) {
  const M = conjugate(R, G);
  let worst = 0;
  for (let i = 0; i < 3; i++) {
    const d0 = M[0][i] - G[0][i], d1 = M[1][i] - G[1][i], d2 = M[2][i] - G[2][i];
    const v = 0.5 * Math.hypot(
      Ainv[0][0] * d0 + Ainv[0][1] * d1 + Ainv[0][2] * d2,
      Ainv[1][0] * d0 + Ainv[1][1] * d1 + Ainv[1][2] * d2,
      Ainv[2][0] * d0 + Ainv[2][1] * d1 + Ainv[2][2] * d2,
    );
    if (!(v <= worst)) worst = v;          // NaN propagates, so a broken lattice rejects all
  }
  return worst;
}

// reduceBasis() lives in spaceGroupSymbol.js (the naming step needs it too); re-exported here.
export { reduceBasis };

// Every lattice rotation R (|det R| = 1) whose lattice strain is ≤ tol (Å), with that
// strain, as integer matrices in the GIVEN basis. They are enumerated as {-1,0,1}
// matrices in a reduced basis of the lattice (reduceBasis), where that range is
// complete, and carried back, so an oblique cell loses none of them. The strain is a
// floor on the operation's residual, so a strained cell shows up in the ladder at the
// tolerance that absorbs the strain.
function latticeCandidates(A, tol) {
  const M = reduceBasis(A);
  const Ar = [0, 1, 2].map((i) => [0, 1, 2].map((k) => M[i][0] * A[0][k] + M[i][1] * A[1][k] + M[i][2] * A[2][k]));
  const Mt = [[M[0][0], M[1][0], M[2][0]], [M[0][1], M[1][1], M[2][1]], [M[0][2], M[1][2], M[2][2]]];
  const Mi = inv3(M).map((row) => row.map((x) => Math.round(x)));
  const MiT = [[Mi[0][0], Mi[1][0], Mi[2][0]], [Mi[0][1], Mi[1][1], Mi[2][1]], [Mi[0][2], Mi[1][2], Mi[2][2]]];
  const G = metricTensor(Ar);
  const Ainv = inv3(Ar);
  const out = [];
  const v = [-1, 0, 1];
  const R = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
  // Iterate all 3^9 sign/zero patterns; keep unimodular ones that preserve the metric.
  for (let code = 0; code < 19683; code++) {
    let c = code;
    for (let a = 0; a < 3; a++) for (let b = 0; b < 3; b++) { R[a][b] = v[c % 3]; c = (c / 3) | 0; }
    const d = det3(R);
    if (d !== 1 && d !== -1) continue;
    const strain = latticeStrain(Ar, R, G, Ainv);
    // x_reduced = M⁻ᵀ·x, so R in the given basis is Mᵀ·R·M⁻ᵀ.
    if (strain <= tol) out.push({ R: mul3(mul3(Mt, R), MiT).map((row) => row.map((x) => Math.round(x))), strain });
  }
  return out;
}

/**
 * Lattice point operations: integer R (|det| = 1; entries in {-1,0,1} in a reduced
 * basis) that preserve the metric to within a Cartesian lattice strain of `tol` Å (see
 * latticeStrain), in the basis of A.
 */
export function latticePointOps(A, tol = 0.01) {
  return latticeCandidates(A, tol).map(c => c.R);
}

// Cartesian distance between two fractional points (minimal image), rows A.
function cartDist(fa, fb, A) {
  return offset(fb, fa, A).dist;
}

// Minimum-image fractional offset (component-wise nearest integer) and its Cartesian length.
function offset(from, to, A) {
  const d = [nearestInt(to[0] - from[0]), nearestInt(to[1] - from[1]), nearestInt(to[2] - from[2])];
  const c0 = d[0] * A[0][0] + d[1] * A[1][0] + d[2] * A[2][0];
  const c1 = d[0] * A[0][1] + d[1] * A[1][1] + d[2] * A[2][1];
  const c2 = d[0] * A[0][2] + d[1] * A[1][2] + d[2] * A[2][2];
  return { d, dist: Math.hypot(c0, c1, c2) };
}

/**
 * Compatible sites binned on a fractional grid, so the partner search only visits the
 * bins an image within `radius` Å can reach. A component-wise minimum-image distance
 * d ≤ radius bounds every fractional component by radius·|b_i| (b_i = column i of A⁻¹,
 * the reciprocal vector), so with bins at least that wide the bin of the image and its
 * ±1 neighbours (cyclically) hold every candidate. Fewer than 3 bins along an axis → one.
 * `near(site, p)` returns the candidate sites for an image p. `allow(a, b)` narrows the pairs
 * further (pairRules); it is asked here, once per two different fillings, and never while matching.
 * `partners` = sites that share an element, `allowed` = those of them the rule allows.
 */
function partnerIndex(basis, A, radius, allow = null) {
  // One partner list and spatial grid per distinct set of elements.
  // Overlap is not transitive: A/B can pair with A and B, but A cannot pair with B.
  const buckets = new Map(), partners = new Map();
  for (const site of basis) {
    const key = siteElements(site).join(',');
    if (!buckets.has(key)) buckets.set(key, basis.filter(other => sharesElement(site, other)));
    partners.set(site, buckets.get(key));
  }
  const lists = new Map(), allowed = allow ? new Map() : partners;
  if (allow) for (const site of basis) {
    const key = fillingKey(site);
    if (!lists.has(key)) lists.set(key, partners.get(site).filter(other => allow(site, other)));
    allowed.set(site, lists.get(key));
  }
  const Ainv = inv3(A);
  const n = [0, 1, 2].map((i) => {
    const k = Math.floor(1 / (radius * Math.hypot(Ainv[0][i], Ainv[1][i], Ainv[2][i])));
    return k >= 3 ? Math.min(k, 48) : 1;
  });
  const bins = new Map();
  const cellOf = (p, i) => Math.min(n[i] - 1, Math.floor(wrap01(p[i]) * n[i]));
  for (const sites of (allow ? lists : buckets).values()) {
    // Only occupied bins hold a list, especially at exact residuals where
    // every distinct combination of elements would cost 48³ empty ones.
    const cells = [];
    for (const s of sites) {
      const id = cellOf(s.frac, 0) + n[0] * (cellOf(s.frac, 1) + n[1] * cellOf(s.frac, 2));
      (cells[id] ??= []).push(s);
    }
    bins.set(sites, cells);
  }
  const cellsOf = new Map(basis.map(site => [site, bins.get(allowed.get(site))]));
  const oneCell = n.every(k => k === 1);
  const span = n.map((k) => (k === 1 ? [0] : [-1, 0, 1]));
  const out = [];
  return {
    partners,
    allowed,
    work: 0,   // site pairs compared so far (matchImages)
    near(site, p) {
      const cells = cellsOf.get(site);
      if (oneCell) return cells[0];
      out.length = 0;
      const c0 = cellOf(p, 0), c1 = cellOf(p, 1), c2 = cellOf(p, 2);
      for (const d2 of span[2]) for (const d1 of span[1]) for (const d0 of span[0]) {
        const i0 = (c0 + d0 + n[0]) % n[0], i1 = (c1 + d1 + n[1]) % n[1], i2 = (c2 + d2 + n[2]) % n[2];
        const bin = cells[i0 + n[0] * (i1 + n[1] * i2)];
        if (bin) for (const s of bin) out.push(s);
      }
      return out;
    },
  };
}

// Map every site through {R|t} and pair its image with the nearest compatible site
// (candidates from `index.near`, see partnerIndex). Returns null as soon as one image has
// no partner within `radius` Å; otherwise the mean fractional offset (partner − image)
// over all sites and the worst Cartesian distance.
function matchImages(R, t, basis, index, A, radius) {
  const mean = [0, 0, 0];
  let worst = 0;
  for (const s of basis) {
    const img = applyR(R, s.frac);
    img[0] += t[0]; img[1] += t[1]; img[2] += t[2];
    let best = Infinity;
    let bestD = null;
    const near = index.near(s, img);
    index.work += near.length;
    for (const o of near) {
      const { d, dist } = offset(img, o.frac, A);
      if (dist < best) { best = dist; bestD = d; }
    }
    if (!(best <= radius)) return null;
    mean[0] += bestD[0]; mean[1] += bestD[1]; mean[2] += bestD[2];
    if (best > worst) worst = best;
  }
  const n = basis.length;
  return { shift: [mean[0] / n, mean[1] / n, mean[2] / n], worst };
}

// Least-squares translation of {R|t0} and its residual. The seed t0 comes from ONE atom
// pair and carries both atoms' displacement; the translation that minimises the summed
// squared Cartesian mismatch over all matched pairs is t0 + mean(partner − image) (the
// metric is common to every pair). Re-pair and re-centre until the shift vanishes (at
// most four passes); the residual is the worst site's distance at the final translation. The seed is paired within 2·tol, since it can be off by the noise of the
// two atoms that defined it, but the refined operation must fit within tol. `!(x <= tol)`
// also rejects NaN (an unparseable lattice).
function refineOperation(R, t0, basis, index, A, tol) {
  let t = t0.slice();
  let m = matchImages(R, t, basis, index, A, 2 * tol);
  for (let pass = 0; pass < 4 && m; pass++) {
    const moved = Math.abs(m.shift[0]) + Math.abs(m.shift[1]) + Math.abs(m.shift[2]);
    t = [wrap01(t[0] + m.shift[0]), wrap01(t[1] + m.shift[1]), wrap01(t[2] + m.shift[2])];
    m = matchImages(R, t, basis, index, A, 2 * tol);
    if (moved < 1e-12) break;
  }
  if (!m || !(m.worst <= tol)) return null;
  return { t, residual: m.worst };
}

/**
 * Space-group operations of (A, basis) within a cartesian tolerance `tol` (Å).
 * basis: [{ el, frac:[x,y,z] }]. Returns operations + summary counts + residual.
 *
 * `latticeTol` (Å, default `tol`) bounds the Cartesian lattice strain of a point operation
 * (latticeStrain); an operation's residual is the larger of its lattice strain and its
 * worst atomic mismatch, so a strained cell is judged on the same scale as the atoms.
 *
 * @returns {{ ops:{R,t,residual}[], nSpace, nPoint, order, maxResidual }}
 *   nPoint : distinct rotation parts present in the space group (its point group).
 *   nSpace : total {R|t} (= point-group order × #centering-type cosets for the cell).
 */
export function findSpaceGroupOps(A, basis, tol = 0.1, latticeTol = tol) {
  if (!basis || basis.length === 0) return { ...UNDETERMINED, ops: [], order: 0, maxResidual: Number.NaN };
  const { ops, maxResidual } = detectOperations(A, basis, tol, latticeTol);
  // The raw set need not be closed (Step 11): classify the largest closed set in it. It is
  // not put to the exact test of the ladder's rungs (fillingWalk).
  const walk = groupsByThreshold(ops, A, Infinity);
  if (!walk.length) return { ...UNDETERMINED, ops, order: ops.length, maxResidual: Number.NaN };
  const group = walk[walk.length - 1].members.map(k => ops[k]);
  return { ops, order: ops.length, maxResidual, ...classifyOperations(group, A) };
}

/**
 * The result when nothing can be analysed: no basis, or no operation — not even the
 * identity — survives (a lattice with a non-finite entry, or a singular one, rejects every
 * candidate in Step 7). Never "P1 No. 1": that would name a structure never seen.
 */
export const UNDETERMINED = Object.freeze({
  centering: null, pointGroup: '—', spaceGroup: 'undetermined', spaceGroupNumber: null,
  nSpace: 0, nPoint: 0, nTrans: 0, setting: null,
});

// Every candidate operation of (A, basis) within `tol`, with its residual (Steps 7–9). `tol`
// is also the pass's pairing (2·tol) and near-duplicate (tol) radius; a caller that wants
// the operations of a looser pass below some threshold runs the looser pass and filters.
// `pointOps` restricts the rotations tried (operationEstimate passes the identity alone);
// the search stops once `maxOps` operations are found or more than `maxWork` site pairs compared; `allow` is partnerIndex's.
function detectOperations(A, basis, tol, latticeTol, { slack = 0, pointOps = latticeCandidates(A, Math.min(latticeTol, tol) + slack),
  maxOps = Infinity, allow = null, maxWork = Infinity } = {}) {
  const ops = [];
  let maxResidual = 0;
  // Keep the walk's inclusive edge even at the pass limit. The radius for
  // merging near-duplicate translations stays exactly tol.
  const index = partnerIndex(basis, A, 2 * (tol + slack), allow);
  // The fewest possible seeds, independent of basis order. For pure sites
  // this is the lexicographically first site of the rarest element.
  const lexFrac = (p, q) => wrap01(p.frac[0]) - wrap01(q.frac[0]) || wrap01(p.frac[1]) - wrap01(q.frac[1]) || wrap01(p.frac[2]) - wrap01(q.frac[2]);
  const refAtom = basis.reduce((best, s) => {
    const byCount = index.partners.get(s).length - index.partners.get(best).length;
    const byLabel = s.el < best.el ? -1 : s.el > best.el ? 1 : 0;
    return (byCount || byLabel || lexFrac(s, best)) < 0 ? s : best;
  });

  for (const { R, strain } of pointOps) {
    const Ra0 = applyR(R, refAtom.frac);
    // Refine every seed, then keep, among translations closer than `tol` to each other
    // (one operation at this resolution), the one that fits best. Keeping the first one
    // found instead made the result depend on the seed order, and at the ladder's loose
    // tolerance a poor near-duplicate (residual 0.8 Å) could shadow the true operation
    // (0.2 Å) for good.
    const refined = [];
    for (const cand of index.allowed.get(refAtom)) {
      if (index.work > maxWork) return { ops, maxResidual, work: index.work };
      const seed = [wrap01(cand.frac[0] - Ra0[0]), wrap01(cand.frac[1] - Ra0[1]), wrap01(cand.frac[2] - Ra0[2])];
      const op = refineOperation(R, seed, basis, index, A, tol + slack);
      if (op) refined.push({ ...op, key: translationKey(op.t) });
    }
    refined.sort((a, b) => a.residual - b.residual || (a.key < b.key ? -1 : a.key > b.key ? 1 : 0));
    const kept = [];
    for (const op of refined) {
      if (kept.some(u => cartDist(u, op.t, A) < tol)) continue;   // a better fit covers it
      kept.push(op.t);
      const residual = Math.max(op.residual, strain);
      ops.push({ R, t: op.t, residual });
      if (residual > maxResidual) maxResidual = residual;
      if (ops.length >= maxOps) return { ops, maxResidual, work: index.work };
    }
  }
  return { ops, maxResidual, work: index.work };
}

// Order-independent tie-break for operations of equal residual.
const translationKey = (t) => t.map(v => Math.round(wrap01(v) * 1e6) % 1e6).join(',');

/**
 * How many operations a pass at `tol` would have to examine, estimated cheaply before
 * it runs: the lattice rotations admitted at `tol` (Step 7) times the pure translations
 * {I|t} of the structure at `tol` (Steps 8–9 for the identity alone). Every rotation that
 * holds does so with each pure translation, so this estimates the candidate set, and the
 * closure walk and naming scale with it. A correctly declared cell has at most 48 × 4 =
 * 192 (F centring); far more means the cell is a supercell of the structure's repeat
 * unit. Counting stops once rotations × translations exceeds `limit` (then `exceeds` is
 * true and `translations` is a lower bound), so declining a large box stays cheap.
 * `maxWork` bounds the site pairs the whole pass would compare: rotations × those of the
 * identity's own search. With countFirst, still count translations up to the
 * operation cap before judging work, so a work cutoff cannot hide an over-budget rule.
 *
 * @returns {{ translations:number, rotations:number, operations:number, exceeds:boolean }}
 */
export function operationEstimate(A, basis, tol, limit = Infinity, allow = null, maxWork = Infinity, { countFirst = false } = {}) {
  if (!basis || !basis.length) return { translations: 0, rotations: 0, operations: 0, exceeds: false };
  const rotations = latticeCandidates(A, tol + 1e-9).length;
  if (!rotations) return { translations: 0, rotations: 0, operations: 0, exceeds: false };
  const identity = [{ R: [[1, 0, 0], [0, 1, 0], [0, 0, 1]], strain: 0 }];
  const cap = Number.isFinite(limit) ? Math.floor(limit / rotations) + 1 : Infinity;
  const { ops: { length: translations }, work } = detectOperations(A, basis, tol, tol,
    { slack: 1e-9, pointOps: identity, maxOps: cap, allow, maxWork: countFirst ? Infinity : maxWork / rotations });
  const operations = translations * rotations;
  return { translations, rotations, operations, exceeds: operations > limit || work * rotations > maxWork };
}

/* ── group closure ───────────────────────────────────────────────────────────
 * The operations kept at a residual threshold are only a CANDIDATE set: with noise
 * every operation of the true group has its own residual, so a threshold keeps an
 * arbitrary subset of it, and a subset of the right size is not a group. Only a set
 * closed under composition (modulo lattice translations) is ever classified. Products are
 * matched within the residuals (productTable), which a loose set in a small cell can pass
 * without being a group, so a closed set becomes a rung only if it is one (exactGroup). */

const rotKey = (R) => R.flat().join(',');

// Indices of the operations by rotation part.
function byRotation(ops) {
  const byR = new Map();
  ops.forEach((o, k) => { const key = rotKey(o.R); if (!byR.has(key)) byR.set(key, []); byR.get(key).push(k); });
  return byR;
}

// Of the operations `same` (indices, one rotation), the one whose translation is nearest t, and
// its distance (Å); ties go to the first.
function nearestOperation(ops, A, same, t) {
  let best = -1, d = Infinity;
  for (const k of same) { const dk = cartDist(t, ops[k].t, A); if (dk < d) { d = dk; best = k; } }
  return { best, d };
}

/** {Ra|ta}·{Rb|tb} = {Ra·Rb | Ra·tb + ta}, translation reduced mod 1. */
function composeOps(a, b) {
  const t = applyR(a.R, b.t);
  return { R: mul3(a.R, b.R), t: [wrap01(t[0] + a.t[0]), wrap01(t[1] + a.t[1]), wrap01(t[2] + a.t[2])] };
}

// Slack (Å) on the product match, for round-off in exact structures.
const PRODUCT_SLACK = 1e-5;
// Above this many candidate operations the elimination pass (quadratic per threshold)
// is skipped and the groups come from growth alone.
const ELIMINATION_MAX_OPS = 256;
/**
 * Most candidate operations (lattice rotations × pure translations, operationEstimate) the
 * page analyses (symmetryModel.js). A correctly declared cell has at most 48 × 4 = 192; this allows twice that (a 2×2×2 supercell of a primitive cubic cell).
 * A crystalline box declared as a 1×1×1 supercell has one pure translation per repeat unit,
 * and the candidates then grow with the square of the box: a 4×4×4 rocksalt box (12 288)
 * took seconds, a noisy 3×3×3 one (5184) minutes, on the main thread.
 */
export const MAX_SYMMETRY_OPS = 384;

// Canonical sort key of an operation, so ties in residual are broken the same way
// whatever order the operations were found in.
const opKey = (o) => `${rotKey(o.R)}|${o.t.map(v => Math.round(wrap01(v) * 1e4) % 1e4).join(',')}`;

/**
 * Lazily evaluated multiplication table of the detected operations: product(i, j) is the
 * index of the operation equal to ops[i]·ops[j], or −1. Each operation maps every site to
 * within its residual ρ of a compatible site, so the product maps every site to within
 * ρ_i + ρ_j and differs from a same-rotation operation k by at most ρ_i + ρ_j + ρ_k when
 * both send a site to the same partner. Detected translations of one rotation are at
 * least the pass tolerance apart (Step 8 dedup), so the nearest same-rotation operation
 * is the only candidate.
 */
function productTable(ops, A) {
  const n = ops.length;
  const byR = byRotation(ops);
  const memo = new Map();
  const product = (i, j) => {
    const code = i * n + j;
    const hit = memo.get(code);
    if (hit !== undefined) return hit;
    const p = composeOps(ops[i], ops[j]);
    const { best, d: bestD } = nearestOperation(ops, A, byR.get(rotKey(p.R)) || [], p.t);
    const out = best >= 0 && bestD <= ops[i].residual + ops[j].residual + ops[best].residual + PRODUCT_SLACK ? best : -1;
    memo.set(code, out);
    return out;
  };
  return { n, product };
}

/**
 * A closed set of operations grown by generators. `extend(x, alive)` replaces the set by
 * the group generated by it and x, if every element of that group is alive; otherwise it
 * leaves the set unchanged and returns the operation that blocked it (−1 when a product
 * does not exist among the detected operations at all, so x can never join).
 *
 * Closure by generators: starting from the current set (closed under the old generators),
 * add H·x, then right-multiply every new element by every generator. A finite set that
 * holds the identity and is closed under right multiplication by the generators is the
 * group they generate, so no all-pairs check is needed.
 */
function growingGroup(product, n, identity) {
  const inH = new Uint8Array(n);
  const members = [identity];
  const gens = [];
  inH[identity] = 1;
  const mark = new Uint8Array(n);
  return {
    members, gens, inH,
    extend(x, alive) {
      if (inH[x]) return { ok: true };
      const added = [x];
      mark[x] = 1;
      const all = [...gens, x];
      let blocker = null;
      const push = (p) => {
        if (p < 0 || !alive[p]) { blocker = p; return false; }
        if (!inH[p] && !mark[p]) { mark[p] = 1; added.push(p); }
        return true;
      };
      let ok = true;
      for (let i = 0; ok && i < members.length; i++) ok = push(product(members[i], x));
      for (let i = 0; ok && i < added.length; i++) {
        for (let g = 0; ok && g < all.length; g++) ok = push(product(added[i], all[g]));
      }
      for (const k of added) mark[k] = 0;
      if (!ok) return { ok: false, blocker };
      for (const k of added) { inH[k] = 1; members.push(k); }
      gens.push(x);
      return { ok: true };
    },
  };
}

/**
 * Largest closed subset of the operations flagged in `alive`, by elimination: while some
 * product of two kept operations is missing from the kept set, drop the operation with
 * the WORST residual among those taking part in such a product. The identity never takes
 * part in one (e·x = x). Quadratic in the candidate count, so used only for small sets
 * (ELIMINATION_MAX_OPS); it finds groups that growth from a smaller group cannot reach
 * because they do not contain it.
 */
function closeUnder(product, n, ops, alive, keys) {
  const live = Uint8Array.from(alive);
  const idx = [];
  for (let k = 0; k < n; k++) if (live[k]) idx.push(k);
  const bad = new Int32Array(n);
  const into = new Map();                 // target k → pairs [i, j] whose product it is
  const defective = (i, j) => { const k = product(i, j); return k < 0 || !live[k]; };
  for (const i of idx) {
    for (const j of idx) {
      const k = product(i, j);
      if (k < 0 || !live[k]) { bad[i]++; bad[j]++; } else {
        if (!into.has(k)) into.set(k, []);
        into.get(k).push(i, j);
      }
    }
  }
  for (;;) {
    let worst = -1;
    for (const k of idx) {
      if (!live[k] || bad[k] <= 0) continue;
      if (worst < 0 || ops[k].residual > ops[worst].residual
        || (ops[k].residual === ops[worst].residual && keys[k] > keys[worst])) worst = k;
    }
    if (worst < 0) break;
    // Pairs involving `worst` disappear with it; pairs whose product it was become defective.
    for (const j of idx) {
      if (!live[j] || j === worst) continue;
      if (defective(worst, j)) bad[j]--;
      if (defective(j, worst)) bad[j]--;
    }
    live[worst] = 0;
    bad[worst] = 0;
    const pairs = into.get(worst) || [];
    for (let p = 0; p < pairs.length; p += 2) {
      const i = pairs[p], j = pairs[p + 1];
      if (live[i] && live[j]) { bad[i]++; bad[j]++; }
    }
  }
  return live;
}

/**
 * Walk the distinct residual thresholds ≤ `limit`, tight → loose, and return the closed
 * set holding at each: a group as far as the residuals tell, and a rung only if it is one
 * exactly (fillingWalk). The set only ever grows: at each threshold the newly admitted
 * operations (and any that were waiting on them) are offered, in order of residual, to
 * the current group, and kept when the group they generate with it is entirely admitted.
 * For small candidate sets the largest closed subset found by elimination (closeUnder)
 * replaces the grown group when it is larger. A group closed at a tighter threshold is
 * still closed at a looser one, so the operation count never falls.
 *
 * @returns {{ r:number, members:number[] }[]}  members = indices into `ops`, same array
 *   object for consecutive thresholds holding the same group.
 */
function groupsByThreshold(ops, A, limit, table = productTable(ops, A)) {
  const n = ops.length;
  const order = ops.map((_, k) => k).filter(k => ops[k].residual <= limit + 1e-9);
  if (!order.length) return [];
  const keys = ops.map(opKey);
  order.sort((a, b) => ops[a].residual - ops[b].residual || (keys[a] < keys[b] ? -1 : keys[a] > keys[b] ? 1 : 0));
  // The identity: R = I with the translation nearest 0.
  let identity = -1;
  for (const k of order) if (isIdentityR(ops[k].R) && (identity < 0 || cartDist(ops[k].t, [0, 0, 0], A) < cartDist(ops[identity].t, [0, 0, 0], A))) identity = k;
  if (identity < 0) return [];
  const { product } = table;
  const alive = new Uint8Array(n);
  const rank = new Int32Array(n);
  order.forEach((k, i) => { rank[k] = i; });

  let group = growingGroup(product, n, identity);
  let pending = [];                        // alive, not in the group, not blocked
  const waiting = new Map();               // blocker → ops waiting for it to be admitted
  const out = [];
  let members = group.members.slice();

  // Offer the pending operations to the group, best residual first. One that fails
  // waits for the operation that blocked it; the block stays valid while the group only
  // grows (the failing product involves elements that stay in it), and a product that
  // does not exist at all blocks for good.
  const offer = () => {
    pending.sort((a, b) => rank[a] - rank[b]);
    for (const x of pending) {
      if (group.inH[x]) continue;
      const res = group.extend(x, alive);
      if (!res.ok && res.blocker >= 0) {
        if (!waiting.has(res.blocker)) waiting.set(res.blocker, []);
        waiting.get(res.blocker).push(x);
      }
    }
    pending = [];
  };

  let i = 0;
  while (i < order.length) {
    const r = ops[order[i]].residual;
    while (i < order.length && ops[order[i]].residual <= r + 1e-9) {
      const k = order[i++];
      alive[k] = 1;
      if (!group.inH[k]) pending.push(k);
      const released = waiting.get(k);
      if (released) { pending.push(...released); waiting.delete(k); }
    }
    offer();
    if (n <= ELIMINATION_MAX_OPS) {
      const live = closeUnder(product, n, ops, alive, keys);
      let size = 0;
      for (let k = 0; k < n; k++) size += live[k];
      if (size > group.members.length) {
        // Switch to the larger group: rebuild its generators, and re-offer everything else.
        group = growingGroup(product, n, identity);
        for (const k of order) if (live[k] && !group.inH[k]) group.extend(k, live);
        waiting.clear();
        pending = order.filter(k => alive[k] && !group.inH[k]);
        offer();
      }
    }
    if (group.members.length !== members.length) members = group.members.slice();
    out.push({ r, members });
  }
  return out;
}

/**
 * The exact space group nearest a detected one. `ops` is the detected set {R, t} in the
 * fractional basis of A (rows, Å), t the refined translations (any lift). The one test of
 * "is this set a group": a set is a rung of the ladder only if it passes (fillingWalk), and
 * the CIF is written from the exact operations (averageStructure.js).
 *
 * @returns {{ ops:{R,t}[], origin:number[], lifts:number[][], defect:number }|null}
 *   ops    — exact operations, same order (t unwrapped: s + (R − I)·origin, s the exact
 *            translations at the cocycle's own origin, with denominators that divide |G|)
 *   origin — o, the data's origin relative to s's
 *   lifts  — the detected translations the cocycle was computed from
 *   defect — the largest |t_g + R_g·t_h − t_gh − n(g,h)|, cell fractions: how far the
 *            detected set is from closing exactly
 * null when the set is not a group: a product's rotation is missing, the products miss by a
 * quarter of a cell or more, or the exact operations do not close or are not all distinct.
 */
export function exactGroup(ops, A) {
  const n = ops.length;
  if (!n) return null;
  const byR = byRotation(ops);
  const s = ops.map(() => [0, 0, 0]);
  const classes = [];                      // [left, right, the rotation of their products]
  let defect = 0;
  for (const left of byR.values()) {
    for (const right of byR.values()) {
      const key = rotKey(mul3(ops[left[0]].R, ops[right[0]].R));
      const same = byR.get(key);
      if (!same) return null;
      classes.push([left, right, key]);
      for (const i of left) for (const j of right) {
        const c = applyR(ops[i].R, ops[j].t).map((v, q) => v + ops[i].t[q]);
        const k = nearestOperation(ops, A, same, c).best;
        for (let q = 0; q < 3; q++) {
          const v = c[q] - ops[k].t[q];
          const r = Math.round(v);
          defect = Math.max(defect, Math.abs(v - r));
          s[i][q] += r;
        }
      }
    }
  }
  if (!(defect < 0.25)) return null;
  // Here s holds n·s, integers, and the exact translations of one rotation differ by s alone. So
  // "all distinct" and "every product is a member" are tests on integers mod n, with no tolerance.
  const code = (v) => v.reduce((c, x) => c * n + ((x % n) + n) % n, 0);
  const codes = new Map([...byR].map(([key, same]) => [key, new Set(same.map((g) => code(s[g])))]));
  if ([...byR].some(([key, same]) => codes.get(key).size < same.length)) return null;
  for (const [left, right, key] of classes) for (const i of left) for (const j of right) {
    if (!codes.get(key).has(code(applyR(ops[i].R, s[j]).map((v, q) => v + s[i][q])))) return null;
  }
  for (const v of s) for (let q = 0; q < 3; q++) v[q] /= n;
  const sum = [0, 0, 0];
  ops.forEach((o, g) => { for (let q = 0; q < 3; q++) sum[q] += o.t[q] - s[g][q]; });
  const origin = sum.map((v) => -v / n);
  return {
    ops: ops.map((o, g) => ({ R: o.R, t: applyR(o.R, origin).map((v, q) => s[g][q] + (v - origin[q])) })),
    origin,
    lifts: ops.map((o) => o.t.slice()),
    defect,
  };
}

export const isIdentityR = (R) => R[0][0] === 1 && R[1][1] === 1 && R[2][2] === 1
  && R[0][1] === 0 && R[0][2] === 0 && R[1][0] === 0 && R[1][2] === 0 && R[2][0] === 0 && R[2][1] === 0;

/**
 * Classify a set of operations {R,t} into point group + centering → H–M symbol.
 * The set must be a group (fillingWalk's rungs are): closure is not tested here.
 * `A` (the cell's lattice rows, Å) lets the naming search cells other than the given one
 * (spaceGroupSymbol.js → derivedBases).
 *
 * `centering` is the centering of the GIVEN cell read from all its pure translations,
 * or null when they are not exactly a Bravais centering (a supercell of the true cell).
 * `setting` is the standard cell the symbol belongs to (null when there is none, or when
 * Wyckoff positions cannot be placed — see spaceGroupHM).
 */
export function classifyOperations(ops, A = null, primitive = false) {
  const rotMap = new Map();
  const transSeen = new Set();          // distinct pure (identity-rotation) translations
  for (const { R, t } of ops) {
    const key = R.flat().join(',');
    if (!rotMap.has(key)) rotMap.set(key, R);
    // Folded mod 1 before keying: 0.9997 and 0 are the same translation.
    if (isIdentityR(R)) transSeen.add(t.map(x => Math.round(wrap01(x) * 1000) % 1000).join(','));
  }
  const centering = centeringOfOps(ops);
  const pointGroup = pointGroupOf([...rotMap.values()]);
  const base = { centering, pointGroup, nSpace: ops.length, nPoint: rotMap.size, nTrans: transSeen.size };
  // Naming reads every operation's screw/glide part, so it is the expensive step and
  // meaningless for a set that is not a group.
  // Lattice symmetries that hold at least as well as the group's own operations.
  const groupResidual = ops.reduce((m, o) => (o.residual > m ? o.residual : m), 0);
  const sg = isValidGroup(base) ? spaceGroupHM(centering, pointGroup, ops, A, Math.max(groupResidual, 1e-3)) : { symbol: 'not a group', number: null, setting: null };
  // The primitive search has one operation per rotation. Count every centring copy in the named cell.
  if (primitive && sg.setting) base.nSpace *= sg.setting.translations.length;
  return { ...base, spaceGroup: sg.symbol, spaceGroupNumber: sg.number, setting: sg.setting ?? null };
}

// Cheap pre-filter for a group (closure itself is tested in fillingWalk): the op
// count equals point-group order × the actual number of pure translations, as it must for
// any closed set (a tiled supercell has extra translations, so they are counted rather
// than assumed). There is no centering allow-list: a subgroup keeps its parent cell's
// centering (R3m or I2/a in an F-cubic cell), which is only a matter of which cell names
// it (spaceGroupHM).
function isValidGroup(cls) {
  const pg = pointGroupOrder(cls.pointGroup) || 0;
  return pg !== 0 && cls.nSpace === pg * (cls.nTrans || 1);
}

// One search with one pairing rule: its operations, its walk up to `limit`, and per set the
// orbits, the subgroup that passes the filling rule and whether it is exactly a group. Every
// rung shares one product table.
function search(A, basis, limit, pass, latticeTol, N, allow, primitive) {
  const { ops: candidates } = detectOperations(A, basis, pass, latticeTol, { slack: 1e-9, allow });
  // A second translation would need a new test on the original sites.
  const ops = primitive
    ? candidates.filter(g => !isIdentityR(g.R) || cartDist(g.t, [0, 0, 0], A) < 1e-9)
    : candidates;
  const table = productTable(ops, A);
  const walk = groupsByThreshold(ops, A, limit, table);
  if (!walk.length) return null;
  // Every operation already has a partner for each site. Include the
  // residual boundary even when the orbit radius is normally strict.
  const find = imageFinder(A, basis, Math.max(...ops.map(o => o.residual)) + 1e-8, allow);
  const cache = [];
  const once = (f, seen = new Map()) => members => { if (!seen.has(members)) seen.set(members, f(members)); return seen.get(members); };
  const images = k => cache[k] ??= find(ops[k]);
  const options = { basis, N, product: table.product, keys: ops.map(opKey), identity: walk[0].members[0], images };
  return {
    ops, walk, allow,
    orbits: members => orbitIndices(basis.length, members, images),
    judge: once(members => fillingSubgroup(members, options)),
    exact: once(members => !!exactGroup(members.map(k => ops[k]), A)),
  };
}

/**
 * The rungs of the ladder and the headline: { r, members, from, positions? }, members =
 * indices into from.ops. The first search pairs by `allow` (null: positions alone). From the
 * first rung whose group fails the filling rule on, a second search leaves out the pairs with
 * clearly different fillings, so the walk cannot turn into a branch that only positions
 * allow, and the larger of the two groups holds. A set that is not exactly a group
 * (exactGroup, the CIF export's test) is no rung: the one before it stays. A rung depends on
 * nothing looser than itself, so a headline limited to its tolerance finds the ladder's group.
 * `positions` is the failed position set and its search; it is unknown when the first search
 * already had a rule.
 */
function fillingWalk(A, basis, limit, pass, latticeTol, N, allow = null, primitive = false) {
  const first = search(A, basis, limit, pass, latticeTol, N, allow, primitive);
  if (!first) return [];
  const rules = pairRules(basis, N);
  const rungs = first.walk.map(({ r, members }) => {
    if (rules.length === 1) return { r, members, from: first };
    const { members: kept, rejected } = first.judge(members);
    return { r, members: kept, from: first, rejected, ...(rejected && !allow && { positions: { members, from: first } }) };
  });
  const start = rungs.findIndex(rung => rung.rejected);
  let out = rungs;
  // If the rule leaves out no pair, the second search would repeat the first.
  const second = start >= 0 && !allow && forbidsPairs(basis, rules[1])
    ? search(A, basis, limit, pass, latticeTol, N, rules[1], primitive) : null;
  if (second) {
    const at = (list, r) => list.findLast(rung => rung.r <= r + 1e-9);
    const from = rungs[start].r;
    const levels = [...rungs.slice(start), ...second.walk.filter(rung => rung.r > from)].map(rung => rung.r).sort((a, b) => a - b);
    out = rungs.slice(0, start);
    for (const r of levels.filter((r, i) => !i || r > levels[i - 1] + 1e-9)) {
      const mine = at(rungs, r);
      const { members, rejected } = second.judge(at(second.walk, r).members);
      const better = members.length - mine.members.length || (mine.rejected ? 1 : 0) - (rejected ? 1 : 0);
      out.push(better > 0 ? { ...mine, r, members, from: second } : { ...mine, r });
    }
  }
  // Looser never means fewer operations, and only an exact group is a rung: else the rung
  // before stays. The first rung's operations fit to round-off: a group as it is, not tested.
  for (let i = 1; i < out.length; i++) {
    if (out[i].members.length < out[i - 1].members.length || !out[i].from.exact(out[i].members)) {
      out[i] = { ...out[i], members: out[i - 1].members, from: out[i - 1].from };
    }
  }
  return out;
}

// A new name is useful only with a number and all the old kinds of point symmetry.
export const extendsBound = (bound, group) => group.spaceGroupNumber && isPointSubgroup(bound.pointGroup, group.pointGroup);

// A previously verified primitive rung still fits at a looser tolerance. Keep
// the last numbered one compatible with THIS bound, using only this retry's
// translations, sites and filling rule. Never union operations from two cells.
// If neither point group includes the other, report the independent fit too.
export function primitiveRetries(cell, bound, limit, pass, latticeTol = pass) {
  const { A, basis, N, allow, P } = cell;
  const walk = fillingWalk(A, basis, limit, pass, latticeTol, N, allow, true);
  const steps = [];
  for (const [i, rung] of walk.entries()) {
    if (i && rung.members === walk[i - 1].members) continue;
    const group = rungGroup(rung, A, basis, N, true);
    // One rung can batch residuals up to 1e-9 Å above its first. Clip
    // against the last required operation so the input edge's allowance
    // cannot admit the whole batch before the headline can verify it.
    const r = Math.max(rung.r, group.maxResidual);
    if (extendsBound(bound, group)) {
      steps.push({ r, group: { ...group, primitive: P } });
    } else if (!steps.at(-1)?.group.primitive) {
      const separate = group.spaceGroupNumber && isPointSubgroup(group.pointGroup, bound.pointGroup) === false;
      steps.push({ r, group: separate ? { ...bound, pooledFit: group.spaceGroup } : bound });
    }
  }
  return steps;
}

/** Walk the exact groups at the pass limit. A primitive retry is valid only
 * inside its input bound's interval. Merge after clipping, including across
 * successive input bounds, retaining changes of basis, count or independent fit. */
export function symmetryLadder(A, basis, tolMax = 1.5, latticeTol = tolMax, N = 1, allow = null, { primitiveCell, primitive = false } = {}) {
  if (!basis || !basis.length) return [];
  const walk = fillingWalk(A, basis, tolMax, tolMax, latticeTol, N, allow, primitive)
    .filter((step, i, all) => !i || step.members !== all[i - 1].members);
  const bricks = [];
  let lastBasis;
  const append = (start, group) => {
    const { spaceGroup, spaceGroupNumber, pointGroup, nSpace, pooledFit } = group;
    const key = group.primitive?.flat().join(',');
    const last = bricks.at(-1);
    if (last && lastBasis === key && last.spaceGroup === spaceGroup && last.nSpace === nSpace
        && last.pooledFit === pooledFit) return;
    const from = Math.min(start, tolMax);
    if (last) last.to = from;
    bricks.push({ from, to: tolMax, spaceGroup, spaceGroupNumber, pointGroup, nSpace,
      ...(group.primitive && { primitive: true }), ...(pooledFit && { pooledFit }) });
    lastBasis = key;
  };
  for (const [i, { r, members, from }] of walk.entries()) {
    const ops = members.map(k => from.ops[k]);
    const cls = classifyOperations(ops, A, primitive);
    const cell = cls.spaceGroup.startsWith('≥') && primitiveCell?.(A, basis, N, ops, from.allow, tolMax);
    const steps = cell ? primitiveRetries(cell, cls, tolMax, tolMax, latticeTol) : [];
    append(r, steps.findLast(step => step.r <= r + 1e-9)?.group ?? cls);
    for (const step of steps) {
      if (step.r <= r + 1e-9) continue;
      if (walk[i + 1] && step.r >= walk[i + 1].r - 1e-9) break;
      append(step.r, step.group);
    }
  }
  return bricks;
}

/**
 * The space group holding at cartesian tolerance `tol` (Å), with its operations: the
 * largest exact group found among the operations of one detection pass at `passTol` ≥ `tol`
 * whose residual is ≤ `tol` (fillingWalk). `maxResidual` is the worst residual of
 * the operations returned.
 *
 * A pass pairs each seed within 2·passTol while refining it and merges translations of one
 * rotation closer than passTol (detectOperations), so which operations it keeps depends on
 * passTol. With passTol = the ladder's tolMax (what describeSymmetry passes: the card's
 * limit) the pass IS the ladder's, and the result is exactly the ladder's group at `tol`.
 * The default, a pass at `tol` alone, is cheaper but can differ from the ladder where a
 * seed refines to another least-squares optimum or near-duplicates are merged differently.
 *
 * @returns {{ centering, pointGroup, spaceGroup, spaceGroupNumber, nSpace, nPoint,
 *             maxResidual, ops:{R,t,residual}[], allow?, positionOnlyGroup?, fillingDifference? }}
 */
export function spaceGroupAtTolerance(A, basis, tol = 0.2, passTol = tol, N = 1, allow = null, primitive = false) {
  const empty = { ...UNDETERMINED, maxResidual: Number.NaN, ops: [] };
  if (!basis || !basis.length) return empty;
  const pass = Math.max(passTol, tol, 1e-3);
  const walk = fillingWalk(A, basis, tol, pass, pass, N, allow, primitive);
  if (!walk.length) return empty;
  return rungGroup(walk.at(-1), A, basis, N, primitive);
}

function rungGroup({ members, from, positions }, A, basis, N, primitive) {
  const ops = members.map(k => from.ops[k]);
  const maxResidual = ops.reduce((m, o) => Math.max(m, o.residual), 0);
  const result = { ...classifyOperations(ops, A, primitive), maxResidual, ops };
  if (from.allow) result.allow = from.allow;
  if (positions) {
    const { from: first, members: joined } = positions;
    const difference = namedDifference(first.orbits(joined), from.orbits(members), basis, N);
    const group = difference && first.exact(joined) && classifyOperations(joined.map(k => first.ops[k]), A);
    // A set that is not a group, a lower bound or a bare crystal class is no group that positions "fit".
    if (group?.spaceGroupNumber) {
      result.positionOnlyGroup = group.spaceGroup;
      if (difference.element) result.fillingDifference = difference;
    }
  }
  return result;
}

/* ── Space-group identification ──────────────────────────────────────────────
 * Classify the detected operations into a point group + centering → Hermann–
 * Mauguin symbol. Rotation TYPE is basis-independent (det & trace are similarity
 * invariants): proper (det +1) trace 3,2,1,0,−1 → 1,6,4,3,2-fold; improper
 * (det −1) trace −3,1,−1,0,−2 → inversion, mirror m, −4, −3, −6. The point group
 * is then fixed by (crystal system, order, has-inversion, which proper folds).
 * The full H–M symbol comes from spaceGroupSymbol.js, which reads each operation's
 * screw/glide component so non-symmorphic groups are named as themselves (Pnma,
 * I4/mcm, Fd-3m) rather than as their symmorphic parent. */

export function classifyRotation(R) {
  const d = det3(R), t = R[0][0] + R[1][1] + R[2][2];
  if (d === 1) return t === 3 ? '1' : t === 2 ? '6' : t === 1 ? '4' : t === 0 ? '3' : '2';
  return t === -3 ? '-1' : t === 1 ? 'm' : t === -1 ? '-4' : t === 0 ? '-3' : '-6';
}

// The distinct rotation parts of a space group → its point-group H–M symbol.
// The crystal CLASS is derived from the rotation content itself (not the lattice
// metric), so a structure whose symmetry is a proper subgroup of its lattice — the
// generic case along the tolerance ladder — is classified correctly.
export function pointGroupOf(rotations) {
  const h = { '1': 0, '2': 0, '3': 0, '4': 0, '6': 0, '-1': 0, 'm': 0, '-3': 0, '-4': 0, '-6': 0 };
  for (const R of rotations) h[classifyRotation(R)]++;
  const order = rotations.length, inv = h['-1'] > 0, nm = h.m;
  if (h['3'] >= 8) {                                     // cubic: 4 three-fold axes
    if (order === 12) return '23';
    if (order === 48) return 'm-3m';
    return inv ? 'm-3' : (h['4'] > 0 ? '432' : '-43m');
  }
  if (h['6'] > 0 || h['-6'] > 0) {                       // hexagonal
    if (order === 24) return '6/mmm';
    if (order === 12) return inv ? '6/m' : (h['6'] > 0 ? (nm > 0 ? '6mm' : '622') : '-6m2');
    return h['6'] > 0 ? '6' : '-6';
  }
  if (h['4'] > 0 || h['-4'] > 0) {                       // tetragonal
    if (order === 16) return '4/mmm';
    if (order === 8) return inv ? '4/m' : (h['4'] > 0 ? (nm > 0 ? '4mm' : '422') : '-42m');
    return h['4'] > 0 ? '4' : '-4';
  }
  if (h['3'] > 0 || h['-3'] > 0) {                       // trigonal
    if (order === 12) return '-3m';
    if (order === 6) return inv ? '-3' : (nm > 0 ? '3m' : '32');
    return '3';
  }
  if (h['2'] > 0 || nm > 0) {                            // ortho / mono
    if (order === 8) return 'mmm';
    if (order === 4) return inv ? '2/m' : (h['2'] >= 3 ? '222' : 'mm2');
    return h['2'] > 0 ? '2' : 'm';
  }
  return inv ? '-1' : '1';                               // triclinic
}

/** Label shown when a group cannot be named reliably: its crystal class, no number. */
export const classLabel = (pointGroup) => `${pointGroup} class`;
/** Label for a verified group that may be a subgroup of the true one (see spaceGroupHM). */
export const lowerBoundLabel = (symbol) => `≥ ${symbol}`;

/**
 * Hermann–Mauguin symbol + ITA number for a detected group.
 *
 * With the operations in hand this reads their screw and glide components and names the
 * actual space group (Pnma, I4/mcm, Fd-3m), accepting only a tabulated symbol of the
 * detected crystal class and centering (hmSymbolInStandardSetting). Triclinic groups
 * are P1 or P-1 whatever cell describes them. Anything that cannot be named that way is
 * reported as its crystal class with no number — never as the symmorphic `centering +
 * point group` string, which spells a real but different group for most classes.
 *
 * Whatever the branch, when the operations' full translation lattice has rotations that
 * are not integer matrices of the given cell (a supercell of the true cell: the cubic
 * 3-folds of a 2×2×1 cell), those were never tested, and the result — symbol, P1/P-1 or
 * crystal class — is only a lower bound: '≥ …', no number, no setting. `latticeTol` (Å)
 * is the strain up to which a rotation of that lattice counts (the group's worst residual).
 *
 * @returns {{ symbol:string, number:number|null, standard:boolean, setting:object|null }}
 */
export function spaceGroupHM(centering, pointGroup, ops, A = null, latticeTol = 1e-3) {
  const holohedry = (As, tol) => latticeCandidates(As, tol).map(c => c.R);
  if (pointGroup === '1' || pointGroup === '-1') {
    // P1 / P-1 whatever cell describes them; Wyckoff positions only in a primitive cell.
    const symbol = pointGroup === '1' ? 'P1' : 'P-1';
    if (A && ops?.length && !latticeFullyTested(ops, A, holohedry, latticeTol)) {
      return { symbol: lowerBoundLabel(symbol), number: null, standard: false, setting: null };
    }
    const primitive = centering === 'P';
    const I = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    return { symbol, number: spaceGroupNumber(symbol), standard: true, setting: primitive ? { Q: I, Qinv: I, translations: [[0, 0, 0]], ratio: 1 } : null };
  }
  if (!ops || !ops.length) return { symbol: classLabel(pointGroup), number: null, standard: false, setting: null };
  const found = hmSymbolInStandardSetting(ops, centering, pointGroup, pointGroupOfSymbol, { A, holohedry, latticeTol });
  if (!found.symbol) {
    const untested = A && !latticeFullyTested(ops, A, holohedry, latticeTol);
    return { symbol: untested ? lowerBoundLabel(classLabel(pointGroup)) : classLabel(pointGroup), number: null, standard: false, setting: null };
  }
  const symbol = canonicalSymbol(found.symbol) ?? found.symbol;
  // A group named in a cell whose lattice symmetries the given cell could not all test is
  // only a lower bound: shown as such, with no number and no Wyckoff letters.
  if (found.complete === false) return { symbol: lowerBoundLabel(symbol), number: null, standard: false, setting: null };
  return { symbol, number: spaceGroupNumber(found.symbol), standard: true, setting: found.setting };
}

// Reuse the very same closest compatible partner for ranking, testing and
// reporting. An unmatched site contributes no union (strict orbit radius).
export function imageFinder(A, basis, tol, allow = null) {
  const sites = basis.map((s, i) => ({ ...s, i }));
  const index = partnerIndex(sites, A, tol, allow);
  return ({ R, t }) => sites.map((s, i) => {
    const img = applyR(R, s.frac).map((v, d) => wrap01(v + t[d]));
    let best = i, bestD = tol;
    for (const other of index.near(s, img)) {
      const d = cartDist(img, other.frac, A);
      if (d < bestD) { bestD = d; best = other.i; }
    }
    return best;
  });
}

/**
 * Partition the basis into symmetry orbits under the operations `ops`: two sites
 * are in the same orbit if some {R|t} maps one onto the other (compatible under sharesElement,
 * within `tol` Å). Orbits = the Wyckoff structure of the (average) crystal — the
 * sets of sites the detected symmetry says are equivalent.
 *
 * Each orbit also carries its multiplicity (size), site-symmetry point group (the
 * stabilizer of a representative — robust, no tables), and a representative frac.
 *
 * @returns {{ index:number[], element:string, size:number, site:string, rep:number[] }[]}
 *   orbits, largest first.
 */
export function siteOrbits(A, basis, ops, tol = 0.1, allow = null) {
  const images = imageFinder(A, basis, tol, allow);
  return orbitIndices(basis.length, ops, images)
    .map(index => {
      const rep = basis[index[0]];
      // Site symmetry = rotation parts of the ops that FIX the representative point.
      const stab = []; const seen = new Set();
      for (const { R, t } of ops) {
        const img = applyR(R, rep.frac);
        img[0] = wrap01(img[0] + t[0]); img[1] = wrap01(img[1] + t[1]); img[2] = wrap01(img[2] + t[2]);
        if (cartDist(img, rep.frac, A) < tol) { const k = R.flat().join(','); if (!seen.has(k)) { seen.add(k); stab.push(R); } }
      }
      return { index, element: orbitElement(index.map(i => basis[i])), size: index.length, site: pointGroupOf(stab), rep: rep.frac };
    })
    .sort((a, b) => b.size - a.size);
}

// Wyckoff letters live in wyckoff.js, which matches an orbit's multiplicity and site
// symmetry against the tabulated positions of the detected group.
