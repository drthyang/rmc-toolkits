// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// The structure folded on into the true cell, atom by atom, for a box that was set up with a
// supercell (2 × 2 × 2, say) as its "unit cell": what the Detected SG card and the Copilot's
// symmetry block read when the card's cell repeats are not 1 × 1 × 1.

import { averageSites } from './browserData.js';
import { MAX_SYMMETRY_SITES, conventionalCell } from './symmetryModel.js';

const sharedSite = site => Object.keys(site.elementCounts ?? {}).length > 1;
export function sharedKinds(model) {
  const kinds = model.basis.filter(sharedSite).flatMap(site => Object.keys(site.elementCounts));
  return [...new Set(kinds)].sort((a, b) => (a === 'Va') - (b === 'Va'));
}

function siteAtoms(points, places) {
  const own = new Map(places.flatMap(place => place.sites.map(site => [site.referenceNumber, place])));
  return points.map(p => ({
    element: p.element, coords: [p.boxX, p.boxY, p.boxZ], site: p.referenceNumber, place: own.get(p.referenceNumber)
  }));
}

// Keep the fold's final place and image. Two places can have the same file number.
export function onlyKind(model, kind) {
  const { basis, supercell, latticeVectors } = model;
  const selectedAtoms = (model.atoms ?? model.points).filter(atom => atom.element === kind);
  const atoms = model.atoms ? selectedAtoms : siteAtoms(selectedAtoms, basis.map((site, index) => ({ sites: [site], index })));
  const rows = averageSites(basis, atoms, supercell, latticeVectors, atom => atom.place?.index);
  const selected = rows.map((row, i) => {
    if (!row.count || !sharedSite(basis[i])) return basis[i];
    // Count explicit vacancies as a species so their shares can differ.
    const el = kind === 'Va' ? 'explicit Va' : kind;
    return { ...row, frac: row.mean.map(wrap), el, elementCounts: { [el]: row.count } };
  });
  return { ...model, basis: selected };
}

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

/** What the card says of a fold: what folding does, of atoms that may be counted at the next place, and of sites laid together from afar. */
export const foldNotes = (fold) => [
  fold && !fold.refused && "Folding averages the repeated cells together, so the symmetry can read higher than in the file's cell.",
  fold?.farShare >= FAR_SHARE && `${(100 * fold.farShare).toFixed(1)} % of the atoms lie more than halfway to the next place of their element and may be counted there: places, counts and U are less certain.`,
  fold?.joinedA > SAME_PLACE_A && `Average positions up to ${fold.joinedA.toFixed(1)} Å apart were laid together as one place.`,
].filter(Boolean);

const wrap = (x) => x - Math.floor(x);

/**
 * `model` (a structure with every atom in `points`) with its cell divided by `cells` =
 * [n₁, n₂, n₃]: the small cell's supercell and basis (rows as structureFromRmc6f's) with
 * fold: { cells, farShare, joinedA }, the share of atoms farther from their place than halfway
 * to the next place that shares an element and the greatest distance (Å) over which sites were
 * joined however far (how the places are made and the atoms laid on them:
 * docs/algorithms/run-dashboard.md, Step 6b). 1 × 1 × 1, and more sites than the finder reads
 * or none, give `model` itself; a sample of the atoms gives fold: { cells, refused }, which
 * the finder reads as "not analysed".
 */
export function foldStructure(model, cells = NO_FOLD) {
  if (!isFolded(cells) || !model?.basis?.length || model.basis.length > MAX_SYMMETRY_SITES) return model;
  const { source, totalAtoms, latticeVectors } = model;
  if (model.points?.length !== totalAtoms) return { fold: { cells, refused: `only ${model.points?.length ?? 0} of its ${totalAtoms} atoms are read` } };
  const supercell = model.supercell.map((n, i) => n * cells[i]);
  // In the cell A (rows, Å), from y to the nearest image of x (fractions of A): its length (Å) and the whole cells taken off
  // x − y, among the 27 images around the one nearest along each axis (right for a cell that is reduced or nearly so).
  const wayIn = (A) => (x, y) => {
    const [u, v, w] = [x[0] - y[0], x[1] - y[1], x[2] - y[2]];
    const [i, j, k] = [Math.round(u), Math.round(v), Math.round(w)];
    let best = { length: Infinity };
    for (let a = i - 1; a <= i + 1; a++) for (let b = j - 1; b <= j + 1; b++) for (let c = k - 1; c <= k + 1; c++) {
      const length = Math.hypot((u - a) * A[0][0] + (v - b) * A[1][0] + (w - c) * A[2][0], (u - a) * A[0][1] + (v - b) * A[1][1] + (w - c) * A[2][1], (u - a) * A[0][2] + (v - b) * A[1][2] + (w - c) * A[2][2]);
      if (length < best.length) best = { length, image: [a, b, c] };
    }
    return best;
  };
  const [way, apart] = [{ latticeVectors, supercell }, model].map((cell) => wayIn(conventionalCell(cell)));

  // The first places: the sites laid into the small cell.
  const laid = (site) => site.frac.map((v, i) => v * cells[i]);
  let places = model.basis.map((site) => ({ frac: laid(site).map(wrap), sites: [site], elements: new Set(Object.keys(site.elementCounts)), joined: 0 }));
  const parts = cells[0] * cells[1] * cells[2];
  const shares = (p, q) => [...q.elements].some((el) => p.elements.has(el));
  // Images of one another in different parts: any two of their sites lie nearer in the small cell than in the file's own, by
  // more than half of SAME_PLACE_A. So are two sites of one part near opposite faces of the cell; a tie about half a cell apart is not.
  const images = (p, q) => p.sites.every((s) => q.sites.every((t) => way(laid(s), laid(t)).length < apart(s.frac, t.frac).length - SAME_PLACE_A / 2));
  const few = (p) => p.sites.length < parts / 2;
  // Images are joined closest first by two rules in turn, a place taking at most one site for each part and lying at the mean of its
  // sites (else two sites that stray towards one another would join the places of all the others): those within
  // SAME_PLACE_A, whatever their elements; then, however far, a place with few sites and one of its element with at least half.
  for (const [reach, fits] of [
    [SAME_PLACE_A, () => true],
    [Infinity, (p, q) => few(p) !== few(q) && shares(p, q)],
  ]) {
    const pairs = [];
    places.forEach((p, i) => places.slice(0, i).forEach((q) => {
      const length = fits(p, q) ? way(p.frac, q.frac).length : Infinity;
      if (length < reach && images(p, q)) pairs.push({ p, q, length });
    }));
    // A joined place leads to the place that took it.
    const taken = new Map();
    const now = (p) => (taken.has(p) ? now(taken.get(p)) : p);
    for (const pair of pairs.sort((x, y) => x.length - y.length)) {
      const [p, q] = [now(pair.p), now(pair.q)].sort((x, y) => y.sites.length - x.sites.length);
      const between = way(q.frac, p.frac);
      if (p === q || p.sites.length + q.sites.length > parts || !fits(p, q) || between.length >= reach || !images(p, q)) continue;
      p.frac = p.frac.map((v, i) => v + (q.frac[i] - v - between.image[i]) * q.sites.length / (p.sites.length + q.sites.length));
      p.sites.push(...q.sites);
      q.elements.forEach((el) => p.elements.add(el));
      if (reach === Infinity) p.joined = Math.max(p.joined, between.length);
      taken.set(q, p);
    }
    places = places.filter((p) => !taken.has(p));
  }

  // Each atom starts at the place of its own site.
  const atoms = siteAtoms(model.points, places);
  let basis;
  for (let pass = 0; pass < PASSES; pass++) {
    // Half the way from each place to the next place that shares an element with it.
    places.forEach((p, i) => Object.assign(p, { index: i, halfway: Infinity }));
    places.forEach((p, i) => places.slice(0, i).forEach((q) => {
      const half = shares(p, q) ? way(p.frac, q.frac).length / 2 : Infinity;
      [p.halfway, q.halfway] = [Math.min(p.halfway, half), Math.min(q.halfway, half)];
    }));
    const rows = averageSites(places, atoms, supercell, latticeVectors, (atom, at) => {
      // No farther from the place it had than halfway to the next, an atom has no nearer place of its element; else all are tried.
      let best = atom.place ? { ...way(at, atom.place.frac), place: atom.place } : { length: Infinity };
      if (!(best.length <= best.place?.halfway)) {
        for (const place of places) {
          const found = place.elements.has(atom.element) ? way(at, place.frac) : best;
          if (found.length < best.length) best = { ...found, place };
        }
      }
      Object.assign(atom, best);
      return best.place?.index;
    });
    basis = rows.filter((row) => row.count);
    places = places.filter((place) => rows[place.index].count);
    places.forEach((place, k) => Object.assign(place, { index: k, frac: basis[k].mean.map(wrap), row: basis[k], from: new Map() }));
  }
  // A place is numbered by the site of the file that most atoms of its main element come `from` (the lowest number among equals).
  for (const { place, element, site } of atoms) if (place?.row.el === element) place.from.set(site, (place.from.get(site) ?? 0) + 1);
  basis.forEach((row, k) => { row.referenceNumber = [...places[k].from].sort((x, y) => y[1] - x[1] || x[0] - y[0])[0][0]; });
  const far = atoms.filter((atom) => atom.length > atom.place?.halfway);
  return { source, totalAtoms, latticeVectors, supercell, basis, atoms, fold: { cells, farShare: far.length / atoms.length, joinedA: Math.max(...places.map((place) => place.joined)) } };
}
