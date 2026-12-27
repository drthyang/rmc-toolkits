// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// Do the site and cell labels of an .rmc6f fit the atoms' positions? The
// browser's copy of rmc_toolkits/site_labels.py, step for step and word for word
// (which says what is checked, against which average, and why): one golden,
// written by tests/generate_site_labels_fixture.py, holds the two together.

const TWO_PI = 2 * Math.PI;
// The largest distance (Å) from the site's average that is not reported.
const MAX_SITE_DISTANCE = 2;

const USED_BY = 'Site averages, U and the space group use these labels.';
const sameLabel = ({ count, site, cell }) => (
    `${count} atoms have the same site number and cell as another atom (first: site ${site}, cell ${cell.join(' ')}). `
    + 'Site averages, U and the space group may be wrong.'
);
const farAtoms = ({ count, element, site, distance }, limit) => (count === 1
    ? `1 atom lies more than ${limit} from the average position of its site (${element}, site ${site}, ${distance}). `
        + `Either this atom moved away or its label in the file is wrong. ${USED_BY}`
    : `${count} atoms lie more than ${limit} from the average position of their site `
        + `(farthest: ${element}, site ${site}, ${distance}). `
        + `Either these atoms moved away or their labels in the file are wrong. ${USED_BY}`);

// Two decimals below 10 Å, one from 10 Å up.
const angstrom = (value) => {
    const text = value.toFixed(2);
    return `${Number(text) >= 10 ? value.toFixed(1) : text} Å`;
};

// NumPy's round: a half goes to the even number.
export const roundHalfEven = (value) => {
    const rounded = Math.round(value);
    return Math.abs(value % 1) === 0.5 && rounded % 2 !== 0 ? rounded - 1 : rounded;
};

/**
 * The check on parsed atoms ({ element, coords, referenceNumber, cellIndices }), in
 * file order. Atoms without labels are left out; null when none has any. Returns
 * { limit, same: { count, site, cell } | null, far: { count, element, site, distance } | null }:
 * `same` names the first such atom of the file, `far` the farthest (the first of equals).
 */
export const labelReport = (atoms, latticeVectors, supercell) => {
    const labelled = atoms.filter((atom) => atom.referenceNumber !== null && atom.cellIndices !== null);
    const count = labelled.length;
    if (!count) return null;

    const siteRows = new Map();
    const site = Int32Array.from(labelled, ({ referenceNumber }) => {
        if (!siteRows.has(referenceNumber)) siteRows.set(referenceNumber, siteRows.size);
        return siteRows.get(referenceNumber);
    });

    // One number per (site, cell): the parser admits only cells inside the box.
    // Equal neighbours after sorting share it.
    const label = new Float64Array(count);
    const offset = new Float64Array(3 * count);
    const copies = new Float64Array(siteRows.size);
    labelled.forEach(({ coords, cellIndices }, row) => {
        copies[site[row]] += 1;
        let key = site[row];
        for (let axis = 0; axis < 3; axis += 1) {
            key = key * supercell[axis] + cellIndices[axis];
            offset[3 * row + axis] = coords[axis] - cellIndices[axis] / supercell[axis];
        }
        label[row] = key;
    });
    const sorted = label.slice().sort();
    const shared = new Set();
    for (let row = 1; row < count; row += 1) if (sorted[row] === sorted[row - 1]) shared.add(sorted[row]);
    let same = null;
    if (shared.size) {
        label.forEach((key, row) => {
            if (!shared.has(key)) return;
            same ??= { count: 0, site: labelled[row].referenceNumber, cell: [...labelled[row].cellIndices] };
            same.count += 1;
        });
    }

    const sine = new Float64Array(3 * siteRows.size);
    const cosine = new Float64Array(3 * siteRows.size);
    const mean = new Float64Array(3 * siteRows.size);
    for (let index = 0; index < 3 * count; index += 1) {
        const slot = 3 * site[Math.floor(index / 3)] + (index % 3);
        const angle = TWO_PI * offset[index];
        sine[slot] += Math.sin(angle);
        cosine[slot] += Math.cos(angle);
    }
    for (let index = 0; index < 3 * count; index += 1) {
        const slot = 3 * site[Math.floor(index / 3)] + (index % 3);
        offset[index] -= roundHalfEven(offset[index] - Math.atan2(sine[slot], cosine[slot]) / TWO_PI);
        mean[slot] += offset[index];
    }

    const edges = latticeVectors.map((row, axis) => {
        const [x, y, z] = row.map((value) => value / supercell[axis]);
        return Math.sqrt(x * x + y * y + z * z);
    });
    const limit = Math.min(MAX_SITE_DISTANCE, Math.min(...edges) / 2);
    let far = null;
    for (let row = 0; row < count; row += 1) {
        const vector = [0, 0, 0];
        for (let axis = 0; axis < 3; axis += 1) {
            const value = offset[3 * row + axis] - mean[3 * site[row] + axis] / copies[site[row]];
            for (let k = 0; k < 3; k += 1) vector[k] += value * latticeVectors[axis][k];
        }
        const distance = Math.sqrt(vector[0] * vector[0] + vector[1] * vector[1] + vector[2] * vector[2]);
        if (distance > limit) {
            far ??= { count: 0, distance: 0 };
            far.count += 1;
            if (distance > far.distance) {
                Object.assign(far, { element: labelled[row].element, site: labelled[row].referenceNumber, distance });
            }
        }
    }
    return { limit, same, far };
};

/** What the page and the Copilot say about a report: no, one or two sentences. */
export const reportSentences = (report) => {
    if (!report) return [];
    const { limit, same, far } = report;
    const text = limit === MAX_SITE_DISTANCE ? '2 Å' : `${angstrom(limit)} (half the shortest cell edge)`;
    return [
        ...(same ? [sameLabel(same)] : []),
        ...(far ? [farAtoms({ ...far, distance: angstrom(far.distance) }, text)] : [])
    ];
};

/** The sentences of all these payloads (a missing one says nothing), each once. */
export const labelWarningsOf = (...payloads) => (
    [...new Set(payloads.flatMap((payload) => payload?.labelWarnings ?? []))]
);

export const labelWarnings = (atoms, latticeVectors, supercell) => (
    reportSentences(labelReport(atoms, latticeVectors, supercell))
);
