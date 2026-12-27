// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

import { structureFromRmc6f } from '../../browserData.js';
import { shuffled } from './symmetryStructures.js';

// One copy per occupied cell. Move atoms before reordering the file so
// every variant carries exactly the same seeded displacements.
export const bcc = [[0, 0, 0], [0.5, 0.5, 0.5]];

export function fillingBoxText(positions, counts, { n = 5, noise = false, order = [], reverse = false, shuffle = false } = {}) {
    let seed = 1245;
    const shift = () => noise ? ((seed = seed * 16807 % 2147483647) / 2147483647 - 0.5) * 0.005 : 0;
    const atoms = [];
    positions.forEach((p, i) => {
        let k = 0;
        for (const [el, count] of Object.entries(counts[i])) for (let j = 0; j < count; j++, k++) {
            const cell = [k % n, Math.floor(k / n) % n, Math.floor(k / n ** 2)];
            const xyz = p.map((v, d) => (v + cell[d] + shift() + n) % n / n);
            atoms.push([el, ...xyz, reverse ? positions.length - i : i + 1, ...cell]);
        }
    });
    const rows = shuffle ? shuffled(atoms, 99) : atoms.sort(([a], [b]) => order.indexOf(a) - order.indexOf(b));
    const a = 6 * n;
    return [`Number of atoms: ${rows.length}`, `Supercell dimensions: ${n} ${n} ${n}`,
        'Lattice vectors (Ang):', `${a} 0 0`, `0 ${a} 0`, `0 0 ${a}`, 'Atoms:',
        ...rows.map((row, i) => [i + 1, ...row].join(' '))].join('\n');
}

export function fillingBox(...args) {
    return structureFromRmc6f({ text: fillingBoxText(...args), path: 'box.rmc6f' });
}
