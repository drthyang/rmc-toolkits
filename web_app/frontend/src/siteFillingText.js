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

export const fillingPercent = share => (100 * share).toFixed(precision(share, 100, 0)) + ' %';

const composition = filling => Object.entries(filling)
  .sort((a, b) => (a[0] === 'empty') - (b[0] === 'empty') || byAbundance(a, b))
  .map(([el, share]) => `${el} ${share.toFixed(precision(share, 1, 2))}`).join(' / ');

export function loweringNote({ positionOnlyGroup, fillingDifference }) {
  if (!positionOnlyGroup) return null;
  const { element, high, low } = fillingDifference;
  return `Positions alone fit ${positionOnlyGroup}. The fillings differ by more than chance (${element} `
    + `${fillingPercent(high)} and ${fillingPercent(low)}), so these sites are not equal.`;
}

export function fillingNotes(summary, { ascii = false } = {}) {
  const lowered = loweringNote(summary);
  const notes = lowered ? [lowered] : [];
  const sites = summary.mixedFillings;
  if (sites?.length) {
    // Reference numbers are arbitrary. Keep the same examples in a renumbered CIF.
    const list = sites.map(composition).sort().slice(0, 3).join(', ');
    const more = sites.length > 3 ? ` and ${sites.length - 3} more` : '';
    notes.push(`Mixed or partly empty sites: ${list}${more}. Differences smaller than chance in this box (3σ) are not seen.`);
  }
  return ascii ? notes.map(note => note.replace('3σ', '3 sigma')) : notes;
}
