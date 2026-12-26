// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// Most copies first, ties to the code-point first symbol.
export const byAbundance = ([a, x], [b, y]) => y - x || (a < b ? -1 : a > b ? 1 : 0);
// Only the symmetry basis ignores Va. PCA and distortion count every species.
export function siteSpecies(elementCounts, { ignoreVa = false } = {}) {
    const entries = Object.entries(elementCounts);
    const candidates = ignoreVa && entries.length > 1 ? entries.filter(([el]) => el !== 'Va') : entries;
    return candidates.sort(byAbundance)[0][0];
}

// The label of one PCA/orientation site. A mixed-occupancy site (one
// reference number, several species) reads as its composition, majority
// first and ties by name, e.g. Ga0.75In0.25; a pure site as its element.
// Shared by the PCA Ellipsoid and Displacement Directions pages, so the two
// name the same site the same way (headings, pickers, saved files).
export const siteLabel = (site) => {
    if (!site?.mixed || !site.elementCounts) return site?.element ?? '';
    const entries = Object.entries(site.elementCounts);
    const total = entries.reduce((sum, [, count]) => sum + count, 0) || 1;
    return entries
        .sort(byAbundance)
        .map(([name, count]) => `${name}${(count / total).toFixed(2)}`)
        .join('');
};
