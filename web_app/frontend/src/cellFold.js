// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// The structure folded on into the true cell, atom by atom, for a box that was set up with a
// supercell (2 × 2 × 2, say) as its "unit cell": what the Detected SG card and the Copilot's
// symmetry block read when the card's cell repeats are not 1 × 1 × 1.

import { averageSites } from './browserData.js';
import { conventionalCell } from './symmetryModel.js';

/** The cell as the file gives it, and the range of a repeat along one axis. */
export const NO_FOLD = Object.freeze([1, 1, 1]);
export const FOLD_RANGE = Object.freeze([1, 8]);

/** Three whole numbers within FOLD_RANGE. */
export const isFold = (cells) => Array.isArray(cells) && cells.length === 3
  && cells.every((n) => Number.isInteger(n) && n >= FOLD_RANGE[0] && n <= FOLD_RANGE[1]);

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
 * `structure` with its cell divided by `cells` = [n₁, n₂, n₃]; `everyAtom` is the same model
 * read with every atom in `points`, where `structure` holds a sample. The places of the small
 * cell start from the file's average sites, joined closest first by three rules in turn:
 * sites within SAME_PLACE_A that share an element; a place less than half full with the
 * nearest place of its element that has room for it (one atom per small cell), however far;
 * places within SAME_PLACE_A that share no element, if there is room. Then each atom goes
 * to the nearest place where its element occurs, however far, the places are averaged again
 * (PASSES times), and a place no atom came to is dropped. Returns the model's source,
 * totalAtoms and latticeVectors with the small cell's supercell, basis (rows as
 * structureFromRmc6f's, `referenceNumber` the lowest site number of the place) and fold:
 * { cells, farShare }, the share of atoms farther from their place than halfway to the next
 * place that shares an element. 1 × 1 × 1 gives `structure` itself; a model that cannot be
 * folded comes back with fold: { cells, refused }, the reason in a few words.
 */
export function foldStructure(structure, cells = NO_FOLD, everyAtom = null) {
  if (cells.every((n) => n === 1) || !structure) return structure;
  const model = everyAtom?.source === structure.source ? everyAtom : structure;
  const refused = !model.basis?.length ? 'the model has no average sites'
    : model.points?.length !== model.totalAtoms && 'waiting for every atom (the page reads up to 1,000,000)';
  if (refused) return { ...structure, fold: { cells, refused } };
  const { source, totalAtoms, latticeVectors } = model;
  const supercell = model.supercell.map((n, i) => n * cells[i]);
  const A = conventionalCell({ latticeVectors, supercell });
  const distance = (x, y) => {
    const d = x.map((v, i) => v - y[i] - Math.round(v - y[i]));
    return Math.hypot(...[0, 1, 2].map((k) => d[0] * A[0][k] + d[1] * A[1][k] + d[2] * A[2][k]));
  };

  // The first places: the sites laid into the small cell, in an order the file's does not decide.
  let places = model.basis.map(({ referenceNumber, frac, count, elementCounts }) => ({
    referenceNumber, frac: frac.map((v, i) => wrap(v * cells[i])), count, elements: new Set(Object.keys(elementCounts)),
  })).sort((p, q) => p.frac[0] - q.frac[0] || p.frac[1] - q.frac[1] || p.frac[2] - q.frac[2]);
  const room = supercell[0] * supercell[1] * supercell[2];
  const shares = (p, q) => [...q.elements].some((el) => p.elements.has(el));
  const hasRoom = (p, q) => p.count + q.count <= room;
  for (const [reach, joins] of [
    [SAME_PLACE_A, shares],
    [Infinity, (p, q) => shares(p, q) && hasRoom(p, q) && Math.min(p.count, q.count) < room / 2],
    [SAME_PLACE_A, (p, q) => !shares(p, q) && hasRoom(p, q)],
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
      const [p, q] = [now(pair.p), now(pair.q)].sort((x, y) => y.count - x.count);
      if (p === q || !joins(p, q)) continue;
      p.count += q.count;
      p.referenceNumber = Math.min(p.referenceNumber, q.referenceNumber);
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
  return { source, totalAtoms, latticeVectors, supercell, basis, fold: { cells, farShare: far / atoms.length } };
}
