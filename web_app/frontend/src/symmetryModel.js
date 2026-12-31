// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// web_app/frontend/src/symmetryModel.js
//
// Glue between the parsed RMC structure (browserData.structureFromRmc6f) and the
// pure symmetry finder (symmetry.js): builds the conventional cell + basis and
// returns a space-group description + tolerance ladder for the UI.

import {
  exactGroup, primitiveRetries, imageFinder, isIdentityR, inv3, spaceGroupAtTolerance,
  symmetryLadder, siteOrbits, operationEstimate, MAX_SYMMETRY_OPS,
} from './symmetry.js';
import { orbitElement, orbitIndices, testOrbits, totals, orbitFilling, pairRules, withSiteCounts } from './siteFillings.js';
import { primitiveBasis, matMul as mul, matVec as mulV } from './spaceGroupSymbol.js';
import { averageOrbit, cellRows, transpose, wrapTidy, ZERO3 } from './symmetryOrbit.js';
import { assignWyckoffLetters } from './wyckoff.js';

/**
 * Largest average-structure basis the finder analyses. It runs synchronously on the main
 * thread (ModelSummary's useMemo), and a box with one reference site per atom — a glass,
 * or an imported configuration declared as a 1×1×1 supercell — is not a unit-cell
 * configuration anyway; above this the card says so instead of freezing the page.
 * Flask's /api/structure sends no basis above it either (rmc_toolkits.structure_basis
 * MAX_BASIS_SITES, the same value: structureBasisParity.test.js), only
 * `basisOmitted: { sites, cap }`, which gives the same 'not analysed' description.
 */
export const MAX_SYMMETRY_SITES = 2000;

// The number of average sites: the basis's, or, for a server folder above the cap, the
// count /api/structure sends in place of the rows (`basisOmitted.sites`).
const siteCount = (structure) => structure?.basis?.length || structure?.basisOmitted?.sites || 0;

const cellCount = structure => structure.supercell.reduce((n, v) => n * v, 1);

const tooLarge = (structure) => siteCount(structure) > MAX_SYMMETRY_SITES;

/**
 * The loosest tolerance (Å) the card's ladder explores, unless the user sets another one
 * within LADDER_TOL_RANGE (above 1.5 Å real centring translations merge with
 * the identity). The operation budget is judged there for the headline too, so the
 * card either analyses a structure at every tolerance or explains why it does not.
 */
export const LADDER_TOL_MAX = 1.0;
export const LADDER_TOL_RANGE = Object.freeze([0.05, 1.5]);

/** A 'not analysed' description, rendered as-is by the card (headline + subtitle). */
const notAnalysed = (subtitle, reason) => ({
  skipped: true,
  reason,
  spaceGroup: 'not analysed',
  spaceGroupNumber: null,
  pointGroup: subtitle,
  centering: null,
  nSpace: '—',
  nPoint: 0,
  maxResidual: Number.NaN,   // nothing was fitted — never 0, which would read as an exact fit
  orbits: [],
});

/** Most site pairs one search at a limit other than LADDER_TOL_MAX may compare (mostly a few seconds). */
const MAX_SYMMETRY_WORK = 1e7;

/**
 * How the finder pairs sites, by the operation budget at the loosest tolerance `tol`: the first of pairRules within it. A few swapped atoms let every site
 * share an element, which can multiply the candidates; the next rule leaves out pairs with
 * clearly different fillings, and the last pairs sites of one name only. Above LADDER_TOL_MAX
 * the rule stays the one of LADDER_TOL_MAX, so a box is declined rather than searched by a looser rule.
 */
function chooseRule(A, basis, tol, N) {
  const estimate = (at, allow, maxWork, options) =>
    operationEstimate(A, basis, Math.max(at, 1e-3), MAX_SYMMETRY_OPS, allow, maxWork, options);
  let budget;
  for (const allow of pairRules(basis, N)) {
    // Only the operation cap can change the pairing rule. Below the default
    // the same identity search supplies the work estimate for that rule.
    budget = estimate(Math.min(tol, LADDER_TOL_MAX), allow,
      tol < LADDER_TOL_MAX ? MAX_SYMMETRY_WORK : Infinity, { countFirst: true });
    if (budget.operations > MAX_SYMMETRY_OPS) continue;
    if (tol > LADDER_TOL_MAX) budget = estimate(tol, allow, MAX_SYMMETRY_WORK);
    return budget.exceeds ? { budget } : { allow };
  }
  return { budget };
}

// An ordinary finder input. N is the cell count, without assuming axial repeats.
function primitiveCell(A, basis, N, ops, allow, limit) {
  const translations = ops.filter(g => isIdentityR(g.R));
  const group = exactGroup(translations, A)?.ops;
  if (!group || group.length < 2) return null;
  const P = primitiveBasis(group.map(g => g.t.map(wrapTidy)), A);
  if (!P) return null;
  // Each translation must permute the original sites. Each site needs a different
  // image for every translation, including itself for the identity.
  const radius = Math.max(...translations.map(g => g.residual)) + 1e-9;
  const images = group.map(imageFinder(A, basis, radius, allow));
  if (images.some(row => new Set(row).size !== basis.length)) return null;
  if (basis.some((_, i) => new Set(images.map(row => row[i])).size !== group.length)) return null;
  const orbits = orbitIndices(basis.length, images, row => row);
  if (testOrbits(orbits, basis, N).failed.length) return null;

  const K = inv3(P);
  const rows = [];
  for (const orbit of orbits) {
    if (orbit.length !== group.length) return null;
    const sites = orbit.map(i => basis[i]);
    const parts = sites.map(s => ({ pos: s.mean ?? s.frac, cov: s.covFrac ?? ZERO3(), weight: s.count }));
    const { x, V, matched } = averageOrbit(group, parts, A, 0);
    if (matched !== group.length) return null;
    const mean = mulV(K, x);
    const covFrac = mul(mul(K, V), transpose(K));
    const elementCounts = totals(sites.map(s => s.elementCounts));
    const count = sites.reduce((n, s) => n + s.count, 0);
    const cart = mul(mul(transpose(A), V), A);
    const dispA = Math.sqrt(Math.max(0, cart[0][0] + cart[1][1] + cart[2][2]));
    const el = orbitElement(sites);
    // Keep a real file site for the Copilot's displacement direction question.
    const { referenceNumber } = sites.reduce((a, b) => (b.elementCounts[el] || 0) > (a.elementCounts[el] || 0) ? b : a);
    rows.push({ el, referenceNumber, dispA, frac: mean.map(wrapTidy), mean, covFrac, elementCounts, count });
  }
  const cell = cellRows(A, P);
  const copies = N * group.length;
  const rule = chooseRule(cell, rows, limit, copies);
  return rule.budget ? null : { A: cell, basis: rows, N: copies, allow: rule.allow, P };
}

/** Conventional unit cell A_conv (rows, Å) = supercell lattice / supercell dims. */
export function conventionalCell(structure) {
  const { latticeVectors, supercell } = structure;
  return latticeVectors.map((row, i) => row.map((v) => v / Math.max(supercell[i], 1)));
}

/** Mean cell edge (Å), for converting a cartesian tolerance into cell fractions. */
const meanEdge = (A) => A.reduce((sum, row) => sum + Math.hypot(row[0], row[1], row[2]), 0) / 3;

const wrap01 = (x) => { const y = x - Math.floor(x); return y > 1 - 1e-9 ? 0 : y; };

/**
 * Wyckoff positions of the orbits, read in the standard cell the group was named in
 * (`setting`: Q = new basis vectors as columns in the given cell's fractional basis,
 * Qinv, the new cell's pure translations, and ratio = new/old cell volume). The tables
 * describe the standard cell, so each orbit's members are carried into it (x' = Q⁻¹x,
 * plus every translation of that cell, so any tabulated representative can be matched)
 * and its multiplicity scaled to that cell. Returns one { letter, multiplicity } per
 * orbit — both of the standard cell, since a label pairs them — or nulls where no letter
 * is assigned. With no setting — an unnamed group, a lower bound, a triclinic group in a
 * centred cell — every letter is withheld.
 */
function lettersInSetting(sg, found, basis, A, tol) {
  const { setting } = sg;
  const none = { letter: null, multiplicity: null };
  if (!sg.spaceGroupNumber || !setting) return found.map(() => none);
  const { Q, Qinv, translations, ratio } = setting;
  const As = cellRows(A, Q);
  const moved = [];
  const orbits = found.map((o) => {
    const size = o.size * ratio;
    const index = [];
    for (const i of o.index) {
      const x = basis[i].frac;
      const p = [0, 1, 2].map((r) => Qinv[r][0] * x[0] + Qinv[r][1] * x[1] + Qinv[r][2] * x[2]);
      for (const tau of translations) {
        index.push(moved.length);
        moved.push({ frac: p.map((v, r) => wrap01(v + tau[r])) });
      }
    }
    // A fractional multiplicity means the orbit does not fit the cell: no letter.
    return { size: Math.abs(size - Math.round(size)) < 1e-6 ? Math.round(size) : -1, site: o.site, index };
  });
  const letters = assignWyckoffLetters(sg.spaceGroupNumber, orbits, moved, tol / meanEdge(As));
  return letters.map((letter, i) => (letter ? { letter, multiplicity: orbits[i].size } : none));
}

/**
 * The finder's full result at a cartesian tolerance `tol` (Å) on a ladder up to `tolMax`, for callers that need more
 * than the card's summary (the symmetry-averaged CIF export, averageStructure.js):
 *   { A, sg, basis, N, found, positions, fillings }
 * With inputCellOnly, keep the original sites and the operations verified
 * on them for measuring individual shifts, even if the group is a bound.
 * N = unit cells in the box, basis includes full counts for legacy rows.
 * fillings holds the pooled mixed-site shares and any position-only group.
 * A = the search cell (rows, Å); sg = spaceGroupAtTolerance's group (an exact one:
 * symmetry.js exactGroup) with its operations
 * {R, t, residual} in A's fractional basis and the standard `setting` it was named in
 * (null when there is none); found = siteOrbits (index lists into
 * the returned basis); positions = one { letter, multiplicity } per orbit in that setting.
 * Returns null without a basis, and the card's 'not analysed' description (skipped: true)
 * when the structure is too large (its basis, or a server folder's `basisOmitted` count,
 * holds more than MAX_SYMMETRY_SITES sites) or over the operation budget.
 */
export function analyseSymmetry(structure, tol = 0.2, tolMax = LADDER_TOL_MAX, { inputCellOnly = false } = {}) {
  const loosest = Math.max(tol, tolMax);
  // The cell repeats ask for a cell that could not be made (cellFold.js): no group of the file's cell under them.
  if (structure?.fold?.refused) return notAnalysed('cell not divided', `The cell is not divided: ${structure.fold.refused}.`);
  if (!siteCount(structure) || !structure?.latticeVectors) return null;
  if (tooLarge(structure)) {
    const n = siteCount(structure);
    return notAnalysed(`${n} sites > ${MAX_SYMMETRY_SITES} limit`,
      `The average structure has ${n} reference sites; symmetry detection runs in the browser `
      + `and is limited to ${MAX_SYMMETRY_SITES} sites (a box with one reference site per atom is not `
      + 'a unit-cell configuration).');
  }
  if (!structure.basis?.length) return null;   // a count at or below the cap comes with its rows
  let A = conventionalCell(structure);
  let N = cellCount(structure);
  let basis = structure.basis.map(s => withSiteCounts(s, N));
  const { allow, budget } = chooseRule(A, basis, loosest, N);
  if (budget) {
    const t = budget.translations;
    if (budget.operations <= MAX_SYMMETRY_OPS) {
      return notAnalysed(`max. tolerance ${loosest} Å too loose`,
        `Within ${loosest} Å each site has so many possible partners that the search would block the page. `
        + 'Set a smaller Max. tolerance.');
    }
    return notAnalysed(`≥ ${t} translations per cell`,
      `At least ${t} pure translations map the average structure onto itself within `
      + `${loosest} Å: the cell is a supercell of the structure's repeat unit (check the .rmc6f `
      + `"Supercell dimensions"), or ${loosest} Å is too loose for atoms this close. ` + 'With its lattice rotations that is more than '
      + `${MAX_SYMMETRY_OPS} candidate operations, too many to analyse on the page.`);
  }
  // Detected in the ladder's own pass (pairing and near-duplicate radii of `tolMax`),
  // then walked to tol: the headline is then exactly the ladder's group at tol.
  let sg = spaceGroupAtTolerance(A, basis, tol, loosest, N, allow);
  const cell = !inputCellOnly && sg.spaceGroup.startsWith('≥') && primitiveCell(A, basis, N, sg.ops, sg.allow, loosest);
  if (cell) {
    sg = primitiveRetries(cell, sg, tol, loosest).at(-1)?.group ?? sg;
    if (sg.primitive) ({ A, basis, N } = cell);
  }
  // No operation at all (a broken lattice): no orbits either — not one orbit per site.
  // The nearest-image test is strict. Include each admitted operation even
  // at the exact onset of a rung or a zero-width endpoint at the limit.
  const radius = Math.max(tol, sg.maxResidual + 1e-9);
  const found = sg.ops.length ? siteOrbits(A, basis, sg.ops, radius, sg.allow) : [];
  const positions = lettersInSetting(sg, found, basis, A, tol);
  const fillings = {};
  if (sg.pooledFit) fillings.pooledFit = sg.pooledFit;
  const mixed = [];
  for (const orbit of found) {
    const filling = orbitFilling(orbit.index.map(i => basis[i]), N);
    if (filling) {
      orbit.filling = filling;
      // A site of nothing but Va is neither mixed nor partly empty.
      if (Object.keys(filling).length > 1) mixed.push(filling);
    }
  }
  if (mixed.length) fillings.mixedFillings = mixed;
  if (sg.positionOnlyGroup) {
    fillings.positionOnlyGroup = sg.positionOnlyGroup;
    if (sg.fillingDifference) fillings.fillingDifference = sg.fillingDifference;
  }
  return { A, sg, basis, N, found, positions, fillings };
}

/**
 * Space group of a parsed structure at a cartesian tolerance `tol` (Å):
 *   { spaceGroup, spaceGroupNumber, pointGroup, centering, nSpace, nPoint,
 *     maxResidual, positionOnlyGroup?, fillingDifference?, mixedFillings?,
 *     orbits:[{ element, size, site, rep, wyckoff, wyckoffMultiplicity, members, filling? }] }
 * Returns null when the structure has no basis (not yet loaded / no reference sites).
 * `size` is the orbit's multiplicity in the search cell; `wyckoff` is the letter in the
 * standard cell the group is named in and `wyckoffMultiplicity` the multiplicity there
 * (they can differ from `size`: label a position with the pair, as orbitLabel does).
 */
export function describeSymmetry(structure, tol = 0.2, tolMax = LADDER_TOL_MAX) {
  const analysis = analyseSymmetry(structure, tol, tolMax);
  if (!analysis || analysis.skipped) return analysis;
  const { sg, found, positions } = analysis;
  const orbits = found.map((o, i) => ({
    element: o.element,
    size: o.size,
    site: o.site,
    rep: o.rep,
    wyckoff: positions[i].letter,
    // The multiplicity that goes with the letter: the orbit's size in the standard cell the
    // letter is read in, which differs from `size` when that is not the given cell (4 Ga
    // in an F-cubic cell are R3m's 3a). null when there is no letter.
    wyckoffMultiplicity: positions[i].multiplicity,
    // Indices into the pooled basis when present, otherwise structure.basis, so callers can aggregate per-site data
    // (e.g. rms displacements) over each orbit's member sites.
    members: o.index,
    ...(o.filling && { filling: o.filling }),
  }));
  return {
    ...analysis.fillings,
    ...(sg.primitive && { primitive: sg.primitive, pooled: analysis.basis }),
    spaceGroup: sg.spaceGroup,
    spaceGroupNumber: sg.spaceGroupNumber,
    pointGroup: sg.pointGroup,
    centering: sg.centering,
    nSpace: sg.nSpace,
    nPoint: sg.nPoint,
    maxResidual: sg.maxResidual,
    orbits,
  };
}

/** Symmetry-vs-tolerance ladder (bricks tight→loose) for the structure. */
export function toleranceLadder(structure, tolMax = LADDER_TOL_MAX) {
  if (!structure?.basis?.length || !structure?.latticeVectors || tooLarge(structure)) return [];
  const A = conventionalCell(structure);
  const N = cellCount(structure);
  const basis = structure.basis.map(s => withSiteCounts(s, N));
  const { allow, budget } = chooseRule(A, basis, tolMax, N);
  return budget ? [] : symmetryLadder(A, basis, tolMax, tolMax, N, allow, { primitiveCell });
}

/**
 * Wyckoff label for an orbit: the standard cell's multiplicity + letter ('3a'), or, with no
 * letter, the given cell's multiplicity + site symmetry ('4 (3m)').
 */
export function orbitLabel(orbit) {
  if (orbit.wyckoff) return `${orbit.wyckoffMultiplicity ?? orbit.size}${orbit.wyckoff}`;
  return `${orbit.size} (${orbit.site})`;
}
