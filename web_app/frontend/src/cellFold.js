// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// The structure folded on into the true cell, atom by atom, for a box that was set up with a
// supercell (2 × 2 × 2, say) as its "unit cell": what the Detected SG card and the Copilot's
// symmetry block read when the card's cell repeats are not 1 × 1 × 1.

import { averageSites } from './browserData.js';
import { MAX_SYMMETRY_SITES, conventionalCell } from './symmetryModel.js';

/** The cell as the file gives it, the range of a repeat along one axis, and whether any is set. */
export const NO_FOLD = Object.freeze([1, 1, 1]);
export const FOLD_RANGE = Object.freeze([1, 8]);
export const isFolded = (cells) => cells.some((n) => n > 1);

/** Why a cell is not divided while its atoms are on their way (no fault, unlike every other reason). */
export const READING = 'reading every atom…';
/** Sites that lie within this (Å) of one another in the small cell are one place. */
const SAME_PLACE_A = 1;
/** How often every atom is laid on its nearest place and the places are averaged again. */
const PASSES = 5;
/** From this share of atoms beyond halfway to the next place on, the card says so. */
const FAR_SHARE = 0.01;

/** What the card says of a fold whose places take each other's atoms, or null. */
export const farNote = (fold) => (fold?.farShare >= FAR_SHARE
  ? `${(100 * fold.farShare).toFixed(1)} % of the atoms lie more than halfway to the next place of their element: `
    + 'a place then takes some of its neighbour\'s atoms, so counts and U are uncertain by about that much.'
  : null);

const wrap = (x) => x - Math.floor(x);

/**
 * `model` (a structure with every atom in `points`) with its cell divided by `cells` =
 * [n₁, n₂, n₃]. The places of the small cell start from the file's average sites, joined
 * closest first by three rules in turn, a place taking at most n₁n₂n₃ sites, one from each
 * part: sites within SAME_PLACE_A that share an element; a place with fewer than half its
 * sites and the nearest place of its element, however far; places within SAME_PLACE_A that
 * share no element. Then each atom goes to the nearest place where its element occurs,
 * however far, the places are averaged again (PASSES times), and a place no atom came to is
 * dropped. Returns the small cell's supercell and basis (rows as structureFromRmc6f's) with
 * fold: { cells, farShare }, the share of atoms farther from their place than halfway to the
 * next place that shares an element. 1 × 1 × 1, and more sites than the finder reads or none,
 * give `model` itself; no model yet (READING), a failed read ({ failed }) or a sample of the
 * atoms give fold: { cells, refused }, which the finder reads as "not analysed".
 */
export function foldStructure(model, cells = NO_FOLD) {
  if (!isFolded(cells)) return model;
  const sites = model?.basis?.length > 0 && model.basis.length <= MAX_SYMMETRY_SITES;
  const refused = !model ? READING : model.failed
    ?? (sites && model.points?.length !== model.totalAtoms && `only ${model.points?.length ?? 0} of its ${model.totalAtoms} atoms were read`);
  if (refused) return { fold: { cells, refused } };
  if (!sites) return model;
  const { source, totalAtoms, latticeVectors } = model;
  const supercell = model.supercell.map((n, i) => n * cells[i]);
  const A = conventionalCell({ latticeVectors, supercell });
  const distance = (x, y) => {
    const [u, v, w] = [x[0] - y[0], x[1] - y[1], x[2] - y[2]];
    const [a, b, c] = [u - Math.round(u), v - Math.round(v), w - Math.round(w)];
    return Math.hypot(a * A[0][0] + b * A[1][0] + c * A[2][0], a * A[0][1] + b * A[1][1] + c * A[2][1], a * A[0][2] + b * A[1][2] + c * A[2][2]);
  };

  // The first places: the sites laid into the small cell, in an order the file's does not decide.
  let places = model.basis.map((site) => ({
    frac: site.frac.map((v, i) => wrap(v * cells[i])), sites: [site], elements: new Set(Object.keys(site.elementCounts)),
  })).sort((p, q) => p.frac[0] - q.frac[0] || p.frac[1] - q.frac[1] || p.frac[2] - q.frac[2]);
  const parts = cells[0] * cells[1] * cells[2];
  const shares = (p, q) => [...q.elements].some((el) => p.elements.has(el));
  for (const [reach, joins] of [
    [SAME_PLACE_A, shares],
    [Infinity, (p, q) => shares(p, q) && q.sites.length < parts / 2],
    [SAME_PLACE_A, (p, q) => !shares(p, q)],
  ]) {
    const pairs = [];
    places.forEach((p, i) => places.slice(0, i).forEach((q) => {
      const length = distance(p.frac, q.frac);
      if (length < reach) pairs.push({ p, q, length });
    }));
    // A joined place leads to the place that took it.
    const taken = new Map();
    const now = (p) => (taken.has(p) ? now(taken.get(p)) : p);
    for (const pair of pairs.sort((x, y) => x.length - y.length)) {
      const [p, q] = [now(pair.p), now(pair.q)].sort((x, y) => y.sites.length - x.sites.length);
      if (p === q || p.sites.length + q.sites.length > parts || !joins(p, q)) continue;
      p.sites.push(...q.sites);
      q.elements.forEach((el) => p.elements.add(el));
      taken.set(q, p);
    }
    places = places.filter((p) => !taken.has(p));
  }

  const atoms = model.points.map((p) => ({ element: p.element, coords: [p.boxX, p.boxY, p.boxZ] }));
  let basis;
  let far;
  for (let pass = 0; pass < PASSES; pass++) {
    const halfway = places.map((p) => Math.min(...places.filter((q) => q !== p && shares(p, q)).map((q) => distance(p.frac, q.frac) / 2)));
    far = 0;
    const rows = averageSites(places, atoms, supercell, latticeVectors, ({ element }, at) => {
      let nearest;
      let length = Infinity;
      places.forEach((place, k) => {
        const d = place.elements.has(element) ? distance(at, place.frac) : Infinity;
        if (d < length) { nearest = k; length = d; }
      });
      if (length > halfway[nearest]) far += 1;
      return nearest;
    });
    basis = rows.filter((row) => row.count);
    places = places.filter((_, k) => rows[k].count).map((place, k) => ({ ...place, frac: basis[k].mean.map(wrap) }));
  }
  // A place is numbered by a site of its own main element: a mixed place by none of the other element's.
  basis = basis.map((row, k) => {
    const own = places[k].sites.filter((site) => site.el === row.el);
    return { ...row, referenceNumber: Math.min(...(own.length ? own : places[k].sites).map((site) => site.referenceNumber)) };
  });
  return { source, totalAtoms, latticeVectors, supercell, basis, fold: { cells, farShare: far / atoms.length } };
}
