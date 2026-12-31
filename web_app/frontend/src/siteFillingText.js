// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { byAbundance } from './siteLabel.js';

export const fillingHelp = 'Sites count as equal only if their fillings also agree within chance (3σ).';

const orbitClause = 'and the Wyckoff orbits; sites are equal only if their fillings agree within chance.';
export const detectDescription = 'Run the space-group finder on the average structure (the folded reference sites) at a '
  + 'position tolerance in Å, as the Detected SG card does: group, number (only when it is certain), '
  + `operations, ${orbitClause} Does not change the card.`;
export const detectMethod = [{ after: orbitClause, text: ' Compare tolerances to see which symmetry the local distortion breaks.' }];

// Keep two significant digits of the smaller part near either endpoint.
function precision(share, scale, normal) {
  const small = Math.min(share, 1 - share);
  if (small <= 0 || small >= 0.01) return normal;
  return 1 - Math.floor(Math.log10(Number((scale * small).toPrecision(2))));
}

const percent = (share, digits) => (100 * share).toFixed(Math.max(digits, precision(share, 100, 0))) + ' %';
export const fillingPercent = share => percent(share, 0);

const composition = filling => Object.entries(filling)
  .sort((a, b) => (a[0] === 'empty') - (b[0] === 'empty') || byAbundance(a, b))
  .map(([el, share]) => `${el} ${share.toFixed(precision(share, 1, 2))}`).join(' / ');

export const positionsNote = group => `Positions alone fit ${group}.`;

export function loweringNote({ positionOnlyGroup, fillingDifference }) {
  if (!positionOnlyGroup) return null;
  let named = '';
  if (fillingDifference) {
    const { element, high, low } = fillingDifference;
    // Two numbers given as a difference must read differently.
    let digits = 0;
    while (digits < 6 && percent(high, digits) === percent(low, digits)) digits++;
    named = ` (${element} ${percent(high, digits)} and ${percent(low, digits)})`;
  }
  return `${positionsNote(positionOnlyGroup)} The fillings differ by more than chance${named}, so these sites are not equal.`;
}

// `filling` for the Copilot, 4 decimals like the coordinates beside it.
export const roundedFilling = filling => Object.fromEntries(
  Object.entries(filling).map(([kind, share]) => [kind, Number(share.toFixed(4))]));

export const pooledFitNote = group => `The pooled sites fit ${group}. No single group was verified for both fits. The input-cell bound does not establish a loss of symmetry.`;

// Report a boundary more closely than the walk's 1e-9 Å allowance when
// distinguishing separate fits or steps too narrow for ordinary rounding.
export const LADDER_EDGE_DECIMALS = 10;

export function fillingNotes(summary, { ascii = false } = {}) {
  const lowered = loweringNote(summary);
  const notes = lowered ? [lowered] : [];
  if (summary.pooledFit) notes.push(pooledFitNote(summary.pooledFit));
  const sites = summary.mixedFillings;
  if (sites?.length) {
    // Reference numbers are arbitrary. Keep the same examples in a renumbered CIF.
    // Sites that read the same are one entry.
    const entries = [...new Set(sites.map(composition))].sort();
    const list = entries.slice(0, 3).join(', ');
    const more = entries.length > 3 ? ` and ${entries.length - 3} more` : '';
    notes.push(`Mixed or partly empty sites: ${list}${more}. Differences smaller than chance in this box (3σ) are not seen.`);
  }
  return ascii ? notes.map(note => note.replace('3σ', '3 sigma')) : notes;
}
