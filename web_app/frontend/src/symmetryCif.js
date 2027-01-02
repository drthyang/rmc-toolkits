// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// web_app/frontend/src/symmetryCif.js
//
// A tolerance-ladder brick of the Detected SG card → its CIF file: the glue between the
// card (ModelSummary.jsx), the symmetry-averaged structure (averageStructure.js) and the
// CIF text (cifWriter.js).

import { symmetryAveragedStructure } from './averageStructure.js';
import { writeCif } from './cifWriter.js';
import { sanitizeFilename } from './figureExport.js';

/**
 * Stay near the lower edge to avoid merging split sites. Keep the offset because
 * the CIF records this tolerance, and cap it inside narrow primitive steps.
 */
export const brickTolerance = (brick) => brick.from
  + (brick.primitive ? Math.min(1e-6, (brick.to - brick.from) / 2) : 1e-6);

/**
 * The CIF of `structure` (browserData.structureFromRmc6f) in the group of `brick`
 * (symmetryModel.toleranceLadder, up to `tolMax`). Throws with a user-facing message when there is nothing
 * to export.
 * @returns {{ filename:string, text:string }}
 */
export function brickCif(structure, brick, { tol = brick.from, tolMax, date = new Date().toISOString().slice(0, 10) } = {}) {
  if (brick.parts) {
    const i = brick.parts.findLastIndex(part => part.from <= tol + 1e-9);
    brick = { ...brick, ...brick.parts[i], to: brick.parts[i + 1]?.from ?? brick.to };
  }
  const model = symmetryAveragedStructure(structure, brickTolerance(brick), tolMax);
  const stem = (structure.source?.split('/').pop() || 'structure').replace(/\.rmc6f$/i, '');
  const name = sanitizeFilename(`${stem}_${brick.spaceGroup}`);
  const text = writeCif(model, { dataName: name, date, tolRange: [brick.from, brick.to] });
  return { filename: `${name}.cif`, text };
}
