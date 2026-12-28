// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// The structure folded on into the true cell, atom by atom, for a box that was set up with a
// supercell (2 × 2 × 2, say) as its "unit cell": what the Detected SG card and the Copilot's
// symmetry block read when the card's cell repeats are not 1 × 1 × 1.

import { averageSites } from './browserData.js';
import { MAX_SYMMETRY_SITES, conventionalCell } from './symmetryModel.js';
import { perpendicularWidths } from './workers/triplets.js';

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
/** Most distances one fold measures (a few seconds on the page's thread); with more to measure the cell is not divided. */
const MAX_FOLD_WORK = 3e7;

/** What the card says of a fold whose places take each other's atoms, or null. */
export const farNote = (fold) => (fold?.farShare >= FAR_SHARE
  ? `${(100 * fold.farShare).toFixed(1)} % of the atoms lie more than halfway to the next place of their element: `
    + 'some places then hold atoms of their neighbours, and their counts and U are not reliable.'
  : null);

const wrap = (x) => x - Math.floor(x);
/** Why a cell is not divided (fold.refused). */
class Refusal extends Error {}

function fold(model, cells) {
  if (model.points?.length !== model.totalAtoms) throw new Refusal(`only ${model.points?.length ?? 0} of its ${model.totalAtoms} atoms were read`);
  const { source, totalAtoms, latticeVectors } = model;
  const supercell = model.supercell.map((n, i) => n * cells[i]);
  const A = conventionalCell({ latticeVectors, supercell });
  const widths = perpendicularWidths(A);
  const lengthOf = (u, v, w) => Math.hypot(u * A[0][0] + v * A[1][0] + w * A[2][0], u * A[0][1] + v * A[1][1] + w * A[2][1], u * A[0][2] + v * A[1][2] + w * A[2][2]);
  let work = 0;
  // From y to the nearest image of x (fractions of the small cell), whatever the cell's shape: its length (Å) and the whole
  // cells taken off x − y. An image nearer than the one nearest along each axis lies within length / width cells of it;
  // only an answer shorter than `within` has to be right.
  const way = (x, y, within = Infinity) => {
    if ((work += 1) > MAX_FOLD_WORK) throw new Refusal('too many of its atoms lie far from the places of that cell to lay them all in a few seconds');
    const [u, v, w] = [x[0] - y[0], x[1] - y[1], x[2] - y[2]];
    const near = [Math.round(u), Math.round(v), Math.round(w)];
    let best = { length: lengthOf(u - near[0], v - near[1], w - near[2]), image: near };
    const [ra, rb, rc] = widths.map((width) => Math.floor(Math.min(best.length, within) / width + 0.5));
    for (let a = near[0] - ra; a <= near[0] + ra; a++) for (let b = near[1] - rb; b <= near[1] + rb; b++) for (let c = near[2] - rc; c <= near[2] + rc; c++) {
      const length = lengthOf(u - a, v - b, w - c);
      if (length < best.length) best = { length, image: [a, b, c] };
    }
    return best;
  };

  // The first places: the sites laid into the small cell, in an order the file's does not decide.
  let places = model.basis.map((site) => ({
    frac: site.frac.map((v, i) => wrap(v * cells[i])), sites: [site], elements: new Set(Object.keys(site.elementCounts)),
  })).sort((p, q) => p.frac[0] - q.frac[0] || p.frac[1] - q.frac[1] || p.frac[2] - q.frac[2]);
  const parts = cells[0] * cells[1] * cells[2];
  const shares = (p, q) => [...q.elements].some((el) => p.elements.has(el));
  // Images of one another in different parts: the whole small cells between any two of their sites are no multiple of `cells`.
  const images = (p, q) => p.sites.every((s) => q.sites.every((t) => cells.some((n, i) => Math.round((s.frac[i] - t.frac[i]) * n) % n !== 0)));
  const few = (p) => p.sites.length < parts / 2;
  for (const [reach, joins] of [
    [SAME_PLACE_A, (p, q) => images(p, q) && shares(p, q)],
    [SAME_PLACE_A, (p, q) => images(p, q) && !shares(p, q)],
    [Infinity, (p, q) => few(p) !== few(q) && shares(p, q)],
  ]) {
    const pairs = [];
    places.forEach((p, i) => places.slice(0, i).forEach((q) => {
      const length = joins(p, q) ? way(p.frac, q.frac, reach).length : Infinity;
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

  // Each atom starts at the place of its own site.
  const own = new Map(places.flatMap((place) => place.sites.map((site) => [site.referenceNumber, place])));
  const atoms = model.points.map((p) => ({ element: p.element, coords: [p.boxX, p.boxY, p.boxZ], place: own.get(p.referenceNumber) }));
  let basis;
  let far;
  for (let pass = 0; pass < PASSES; pass++) {
    // Half the way from each place to the next place that shares an element with it.
    places.forEach((p, i) => Object.assign(p, { index: i, halfway: Infinity }));
    places.forEach((p, i) => places.slice(0, i).forEach((q) => {
      if (!shares(p, q)) return;
      const half = way(p.frac, q.frac, 2 * Math.max(p.halfway, q.halfway)).length / 2;
      [p.halfway, q.halfway] = [Math.min(p.halfway, half), Math.min(q.halfway, half)];
    }));
    far = 0;
    const rows = averageSites(places, atoms, supercell, latticeVectors, (atom, at) => {
      // No farther from the place it had than halfway to the next, an atom has no nearer place of its element; else all are tried.
      let { place } = atom;
      let best = place ? way(at, place.frac) : { length: Infinity };
      if (!(best.length <= place?.halfway)) {
        for (const other of places) {
          const found = other.elements.has(atom.element) ? way(at, other.frac, best.length) : best;
          if (found.length < best.length) [place, best] = [other, found];
        }
        if (best.length > place?.halfway) far += 1;
      }
      Object.assign(atom, { place, image: best.image });
      return place?.index;
    });
    basis = rows.filter((row) => row.count);
    places = places.filter((place) => rows[place.index].count);
    places.forEach((place, k) => { place.frac = basis[k].mean.map(wrap); });
  }
  // A place is numbered by a site of its own main element: a mixed place by none of the other element's.
  basis = basis.map((row, k) => {
    const sites = places[k].sites.filter((site) => site.el === row.el);
    return { ...row, referenceNumber: Math.min(...(sites.length ? sites : places[k].sites).map((site) => site.referenceNumber)) };
  });
  return { source, totalAtoms, latticeVectors, supercell, basis, fold: { cells, farShare: far / atoms.length } };
}

/** The folds made of each model, by its cells: the card and the Copilot fold the structure they share once. */
const folds = new WeakMap();

/**
 * `model` (a structure with every atom in `points`) with its cell divided by `cells` =
 * [n₁, n₂, n₃]. The places of the small cell start from the file's average sites, joined
 * closest first by three rules in turn, a place taking at most n₁n₂n₃ sites: sites within
 * SAME_PLACE_A that are images of one another in different parts and share an element; such
 * sites that share none; a place with fewer than half its sites and the nearest place of its
 * element that has at least half, however far. Then each atom goes to the nearest place where
 * its element occurs, however far, the places are averaged again (PASSES times), and a place
 * no atom came to is dropped. Returns the small cell's supercell and basis (rows as
 * structureFromRmc6f's) with fold: { cells, farShare }, the share of atoms farther from their
 * place than halfway to the next place that shares an element. 1 × 1 × 1, and more sites than
 * the finder reads or none, give `model` itself; no model yet (READING), a failed read ({ failed }),
 * a sample of the atoms, or more work than MAX_FOLD_WORK, give fold: { cells, refused }, which the
 * finder reads as "not analysed".
 */
export function foldStructure(model, cells = NO_FOLD) {
  if (!isFolded(cells)) return model;
  if (!model || model.failed) return { fold: { cells, refused: model?.failed ?? READING } };
  if (!model.basis?.length || model.basis.length > MAX_SYMMETRY_SITES) return model;
  if (!folds.has(model)) folds.set(model, {});
  try {
    return (folds.get(model)[cells] ??= fold(model, cells));
  } catch (error) {
    if (!(error instanceof Refusal)) throw error;
    return { fold: { cells, refused: error.message } };
  }
}
