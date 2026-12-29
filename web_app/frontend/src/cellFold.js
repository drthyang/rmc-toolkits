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

/** Sites that lie within this (Å) of one another in the small cell are one place. */
const SAME_PLACE_A = 1;
/** How often every atom is laid on its nearest place and the places are averaged again. */
const PASSES = 5;
/** From this share of atoms beyond halfway to the next place on, the card says so. */
const FAR_SHARE = 0.01;
/** Most places that atoms far from their own are compared with, and images of the cell tried, in one fold (about 2 s); beyond it the cell is not divided. */
const MAX_FOLD_WORK = 2e7;

/** What the card says of a fold whose places may take each other's atoms, or null. */
export const farNote = (fold) => (fold?.farShare >= FAR_SHARE
  ? `${(100 * fold.farShare).toFixed(1)} % of the atoms lie more than halfway to the next place of their element and may be counted there: counts and U of such places are less certain.`
  : null);

const wrap = (x) => x - Math.floor(x);

function fold(model, cells) {
  const { source, totalAtoms, latticeVectors } = model;
  if (model.points?.length !== totalAtoms) return { fold: { cells, refused: `only ${model.points?.length ?? 0} of its ${totalAtoms} atoms are read` } };
  const supercell = model.supercell.map((n, i) => n * cells[i]);
  let work = 0;
  // In the cell A (rows, Å), from y to the nearest image of x (fractions of A), whatever the cell's shape: its length (Å) and
  // the whole cells taken off x − y. An image nearer than the one nearest along each axis lies within length / width cells
  // of it; only an answer shorter than `within` has to be right, and none is once the work is over its limit.
  const wayIn = (A) => {
    const widths = perpendicularWidths(A);
    const lengthOf = (u, v, w) => Math.hypot(u * A[0][0] + v * A[1][0] + w * A[2][0], u * A[0][1] + v * A[1][1] + w * A[2][1], u * A[0][2] + v * A[1][2] + w * A[2][2]);
    return (x, y, within = Infinity) => {
      const [u, v, w] = [x[0] - y[0], x[1] - y[1], x[2] - y[2]];
      const near = [Math.round(u), Math.round(v), Math.round(w)];
      let best = { length: lengthOf(u - near[0], v - near[1], w - near[2]), image: near };
      const [ra, rb, rc] = widths.map((width) => Math.floor(Math.min(best.length, within) / width + 0.5));
      if ((work += (2 * ra + 1) * (2 * rb + 1) * (2 * rc + 1) - 1) > MAX_FOLD_WORK) return best;
      for (let a = near[0] - ra; a <= near[0] + ra; a++) for (let b = near[1] - rb; b <= near[1] + rb; b++) for (let c = near[2] - rc; c <= near[2] + rc; c++) {
        const length = lengthOf(u - a, v - b, w - c);
        if (length < best.length) best = { length, image: [a, b, c] };
      }
      return best;
    };
  };
  const [way, apart] = [{ latticeVectors, supercell }, model].map((cell) => wayIn(conventionalCell(cell)));

  // The first places: the sites laid into the small cell, in an order the file's does not decide.
  const laid = (site) => site.frac.map((v, i) => v * cells[i]);
  let places = model.basis.map((site) => ({ frac: laid(site).map(wrap), sites: [site], elements: new Set(Object.keys(site.elementCounts)) }))
    .sort((p, q) => p.frac[0] - q.frac[0] || p.frac[1] - q.frac[1] || p.frac[2] - q.frac[2]);
  const parts = cells[0] * cells[1] * cells[2];
  const shares = (p, q) => [...q.elements].some((el) => p.elements.has(el));
  // Images of one another in different parts: any two of their sites lie nearer in the small cell than in the file's own, by
  // more than half of SAME_PLACE_A (two positions about half a small cell apart, a tie between the images, are not).
  const images = (p, q) => p.sites.every((s) => q.sites.every((t) => way(laid(s), laid(t)).length < apart(s.frac, t.frac).length - SAME_PLACE_A / 2));
  const few = (p) => p.sites.length < parts / 2;
  // Images are joined closest first by three rules in turn, a place taking at most one site for each part: within SAME_PLACE_A those
  // that share an element, then those that share none; last, however far, a place with few sites and one of its element with at least half.
  for (const [reach, fits] of [
    [SAME_PLACE_A, shares],
    [SAME_PLACE_A, (p, q) => !shares(p, q)],
    [Infinity, (p, q) => few(p) !== few(q) && shares(p, q)],
  ]) {
    const pairs = [];
    places.forEach((p, i) => places.slice(0, i).forEach((q) => {
      const length = fits(p, q) ? way(p.frac, q.frac, reach).length : Infinity;
      if (length < reach && images(p, q)) pairs.push({ p, q, length });
    }));
    // A joined place leads to the place that took it.
    const taken = new Map();
    const now = (p) => (taken.has(p) ? now(taken.get(p)) : p);
    for (const pair of pairs.sort((x, y) => x.length - y.length)) {
      const [p, q] = [now(pair.p), now(pair.q)].sort((x, y) => y.sites.length - x.sites.length);
      if (p === q || p.sites.length + q.sites.length > parts || !fits(p, q) || !images(p, q)) continue;
      p.sites.push(...q.sites);
      q.elements.forEach((el) => p.elements.add(el));
      taken.set(q, p);
    }
    places = places.filter((p) => !taken.has(p));
  }

  // Each atom starts at the place of its own site.
  const own = new Map(places.flatMap((place) => place.sites.map((site) => [site.referenceNumber, place])));
  const atoms = model.points.map((p) => ({ element: p.element, coords: [p.boxX, p.boxY, p.boxZ], site: p.referenceNumber, place: own.get(p.referenceNumber) }));
  let basis;
  for (let pass = 0; pass < PASSES; pass++) {
    // Half the way from each place to the next place that shares an element with it.
    places.forEach((p, i) => Object.assign(p, { index: i, halfway: Infinity }));
    places.forEach((p, i) => places.slice(0, i).forEach((q) => {
      const half = shares(p, q) ? way(p.frac, q.frac, 2 * Math.max(p.halfway, q.halfway)).length / 2 : Infinity;
      [p.halfway, q.halfway] = [Math.min(p.halfway, half), Math.min(q.halfway, half)];
    }));
    const rows = averageSites(places, atoms, supercell, latticeVectors, (atom, at) => {
      // No farther from the place it had than halfway to the next, an atom has no nearer place of its element; else all are tried.
      let best = atom.place ? { ...way(at, atom.place.frac), place: atom.place } : { length: Infinity };
      if (!(best.length <= best.place?.halfway) && (work += places.length) <= MAX_FOLD_WORK) {
        for (const place of places) {
          const found = place.elements.has(atom.element) ? way(at, place.frac, best.length) : best;
          if (found.length < best.length) best = { ...found, place };
        }
      }
      Object.assign(atom, best);
      return best.place?.index;
    });
    if (work > MAX_FOLD_WORK) return { fold: { cells, refused: 'its atoms cannot be laid on the places of that cell in a few seconds (too many lie far from them, or the cell is very oblique)' } };
    basis = rows.filter((row) => row.count);
    places = places.filter((place) => rows[place.index].count);
    places.forEach((place, k) => Object.assign(place, { frac: basis[k].mean.map(wrap), row: basis[k], from: new Map() }));
  }
  // A place is numbered by the site of the file that most atoms of its main element come `from` (the lowest number among equals).
  for (const { place, element, site } of atoms) if (place?.row.el === element) place.from.set(site, (place.from.get(site) ?? 0) + 1);
  basis.forEach((row, k) => { row.referenceNumber = [...places[k].from].sort((x, y) => y[1] - x[1] || x[0] - y[0])[0][0]; });
  const far = atoms.filter((atom) => atom.length > atom.place?.halfway);
  return { source, totalAtoms, latticeVectors, supercell, basis, fold: { cells, farShare: far.length / atoms.length } };
}

/** The folds made of each model, by its cells: the card and the Copilot fold the structure they share once. */
const folds = new WeakMap();

/**
 * `model` (a structure with every atom in `points`) with its cell divided by `cells` =
 * [n₁, n₂, n₃]: the small cell's supercell and basis (rows as structureFromRmc6f's) with
 * fold: { cells, farShare }, the share of atoms farther from their place than halfway to the
 * next place that shares an element (how the places are made and the atoms laid on them:
 * docs/algorithms/run-dashboard.md, Step 6b). 1 × 1 × 1, and more sites than the finder reads
 * or none, give `model` itself; a sample of the atoms, or more work than MAX_FOLD_WORK, give
 * fold: { cells, refused }, which the finder reads as "not analysed".
 */
export function foldStructure(model, cells = NO_FOLD) {
  if (!isFolded(cells) || !model?.basis?.length || model.basis.length > MAX_SYMMETRY_SITES) return model;
  if (!folds.has(model)) folds.set(model, {});
  return (folds.get(model)[cells] ??= fold(model, cells));
}
