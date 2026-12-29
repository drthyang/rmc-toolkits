// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// Parity of the static-mode triplets engine against the Python reference
// (rmc_toolkits/triplets.py) via the golden fixture written by
// tests/generate_triplets_fixture.py, plus self-contained geometry checks.

import { describe, expect, it } from 'vitest';
import { APP_MAX_ANGLES, EDGE_SNAP_DEG, WINDOW_TOL, bondAngleSummary, coordinationSummaryOf } from '../triplets';
import fixture from '../../__tests__/fixtures/triplets_fixture.json';

const runSpec = (testCase, spec) =>
  bondAngleSummary(testCase.fractional, testCase.elements, testCase.lattice, {
    triplet: spec.triplet,
    bond12: spec.bond12,
    bond23: spec.bond23,
    binWidth: spec.binWidth,
    collectAngles: true
  });

describe('Python parity (triplets_fixture.json)', () => {
  for (const testCase of fixture.cases) {
    for (const [index, spec] of testCase.specs.entries()) {
      it(`${testCase.name} ${spec.triplet.join('-')} #${index}`, () => {
        const expected = testCase.expected[index];
        const result = runSpec(testCase, spec);

        // Histogram counts are integers: exact equality, no tolerance.
        expect(result.counts).toEqual(expected.counts);
        expect(result.angleCount).toBe(expected.angleCount);
        expect(result.apexCount).toBe(expected.apexCount);
        expect(result.lengths12.count).toBe(expected.bond12Count);
        const count23 = result.sharedEnds ? result.lengths12.count : result.lengths23.count;
        expect(count23).toBe(expected.bond23Count);

        // Single-pass float math: 1e-9 covers summation-order noise.
        for (const [key, values] of [['density', expected.density], ['sinCorrected', expected.sinCorrected]]) {
          values.forEach((value, bin) => expect(result[key][bin]).toBeCloseTo(value, 9));
        }
        expect(result.meanAngle).toBeCloseTo(expected.meanAngle, 7);
        expect(result.stdAngle).toBeCloseTo(expected.stdAngle, 7);
        expect(result.lengths12.meanLength).toBeCloseTo(expected.meanLength12, 7);

        // Sorted angles: full list for small cases, ends for large ones.
        // The fixture rounds to 1e-6 deg, so compare at 1e-5.
        const sorted = result.sortedAngles;
        const near = (actual, reference) =>
          reference.forEach((value, i) => expect(actual[i]).toBeCloseTo(value, 5));
        if (expected.sortedAngles) {
          expect(sorted.length).toBe(expected.sortedAngles.length);
          near(sorted, expected.sortedAngles);
        } else {
          near(sorted.slice(0, expected.sortedAnglesHead.length), expected.sortedAnglesHead);
          near(sorted.slice(-expected.sortedAnglesTail.length), expected.sortedAnglesTail);
        }

        // The full app payload: lengths + coordination parity.
        const summary = expected.summary;
        expect(result.coordination).toEqual(summary.coordination);
        expect(result.lengths12.counts).toEqual(summary.lengths12.counts);
        expect(result.lengths12.uniqueBonds).toBe(summary.lengths12.uniqueBonds);
        expect(result.lengths12.stdLength ?? -1).toBeCloseTo(summary.lengths12.stdLength ?? -1, 9);
        if (summary.lengths23) {
          expect(result.lengths23.counts).toEqual(summary.lengths23.counts);
          expect(result.lengths23.uniqueBonds).toBe(summary.lengths23.uniqueBonds);
        } else {
          expect(result.lengths23).toBeNull();
        }
        summary.binCenters.forEach((value, bin) =>
          expect(result.binCenters[bin]).toBeCloseTo(value, 9));
        expect(result.sharedEnds).toBe(summary.sharedEnds);
        // The coordination summary the window refusal and the page read.
        expect(result.coordinationSummary.modal).toBe(summary.coordinationSummary.modal);
        for (const key of ['mean', 'modalShare', 'unbondedShare']) {
          expect(result.coordinationSummary[key]).toBeCloseTo(summary.coordinationSummary[key], 12);
        }
      });
    }
  }
});

// The same histograms as tests/test_triplets.py's coordination_summary known
// answers: the two ports agree on a tie, on unbonded atoms and on no atoms.
describe('coordinationSummaryOf (triplets.py coordination_summary)', () => {
  it('reads the mean, the modal count (the lowest n on a tie) and the shares', () => {
    // 2 atoms with no bond, 3 with one, 3 with two, 1 with three: 12 bonds over 9 atoms.
    expect(coordinationSummaryOf([2, 3, 3, 1])).toEqual({ mean: 12 / 9, modal: 1, modalShare: 3 / 9, unbondedShare: 2 / 9 });
    // The Demo's Se–Ta–Se at 2.3–2.7 Å: 47 % share the modal count, 3.
    const demo = coordinationSummaryOf([0, 7, 231, 7596, 4930, 2457, 779]);
    expect(demo.modal).toBe(3);
    expect(Math.round(demo.modalShare * 100)).toBe(47);
    expect(demo.unbondedShare).toBe(0);
    expect(demo.mean).toBe(59936 / 16000);
    expect(coordinationSummaryOf([0, 0, 0, 0, 0, 0, 16])).toEqual({ mean: 6, modal: 6, modalShare: 1, unbondedShare: 0 });
  });

  it('is null throughout without central atoms', () => {
    const none = { mean: null, modal: null, modalShare: null, unbondedShare: null };
    expect(coordinationSummaryOf([])).toEqual(none);
    expect(coordinationSummaryOf([0])).toEqual(none);
    expect(coordinationSummaryOf(null)).toEqual(none);
  });
});

describe('bin edges (ideal geometries)', () => {
  it('the snap tolerance is the Python engine\'s EDGE_SNAP_DEG', () => {
    expect(EDGE_SNAP_DEG).toBe(fixture.edgeSnapDeg);
  });

  it('the window tolerance is the Python engine\'s WINDOW_TOL; a bound on a shell keeps it', () => {
    expect(WINDOW_TOL).toBe(fixture.windowTol);
    // Simple cubic, 10^3 atoms at spacing 3 Å, rmax typed as exactly 3.
    const grid = [];
    for (let i = 0; i < 10; i += 1) for (let j = 0; j < 10; j += 1) for (let k = 0; k < 10; k += 1) {
      grid.push([i / 10, j / 10, k / 10]);
    }
    const result = bondAngleSummary(grid, grid.map(() => 'Cu'), [[30, 0, 0], [0, 30, 0], [0, 0, 30]], {
      triplet: ['Cu', 'Cu', 'Cu'], bond12: [1.5, 3]
    });
    expect(result.lengths12.uniqueBonds).toBe(3000);
    expect(result.lengths12.counts.reduce((acc, value) => acc + value, 0)).toBe(6000);
  });

  const threeAtoms = (degrees) => {
    const theta = (degrees * Math.PI) / 180;
    return [[0.5, 0.5, 0.5], [0.6, 0.5, 0.5], [0.5 + 0.1 * Math.cos(theta), 0.5 + 0.1 * Math.sin(theta), 0.5]];
  };
  const cubic = [[10, 0, 0], [0, 10, 0], [0, 0, 10]];
  const binOf = (degrees) => bondAngleSummary(threeAtoms(degrees), ['Nb', 'Se', 'Se'], cubic, {
    triplet: ['Se', 'Nb', 'Se'], bond12: [0.5, 1.5]
  }).counts.findIndex((count) => count > 0);

  it('an angle a few ulp off an edge bins on the edge; a real offset does not', () => {
    expect(binOf(60)).toBe(60);
    expect(binOf(60 - 1e-12)).toBe(60);
    expect(binOf(60 + 1e-12)).toBe(60);
    expect(binOf(60 - 1e-7)).toBe(59);
    expect(binOf(180)).toBe(179);
  });
});

describe('work budget (maxAngles)', () => {
  const cubic = [[10, 0, 0], [0, 10, 0], [0, 0, 10]];
  const rng = (() => {
    let state = 7;
    return () => {
      state = (state * 1664525 + 1013904223) % 4294967296;
      return state / 4294967296;
    };
  })();
  const fractional = Array.from({ length: 200 }, () => [rng(), rng(), rng()]);
  const elements = fractional.map((_, index) => (index % 3 ? 'Se' : 'Nb'));
  const specs = [
    { triplet: ['Se', 'Nb', 'Se'], bond12: [1, 3] },
    { triplet: ['Se', 'Nb', 'Nb'], bond12: [1, 3], bond23: [1.5, 3.4] },
    { triplet: ['Se', 'Nb', 'Se'], bond12: [1, 3], bond23: [1.5, 3.4] },
    { triplet: ['Se', 'Se', 'Se'], bond12: [1, 2], bond23: [2.5, 3.4] }
  ];

  it('the app budget is the Python engine\'s APP_MAX_ANGLES', () => {
    expect(APP_MAX_ANGLES).toBe(fixture.appMaxAngles);
  });

  for (const spec of specs) {
    it(`counts exactly before pairing: ${spec.triplet.join('-')} ${spec.bond23 ? 'distinct' : 'shared'}`, () => {
      const exact = bondAngleSummary(fractional, elements, cubic, spec).angleCount;
      expect(exact).toBeGreaterThan(10);
      expect(bondAngleSummary(fractional, elements, cubic, { ...spec, maxAngles: exact }).angleCount)
        .toBe(exact);
      expect(() => bondAngleSummary(fractional, elements, cubic, { ...spec, maxAngles: exact - 1 }))
        .toThrow(new RegExp(`${exact.toLocaleString('en-US')} angles.*${(exact - 1).toLocaleString('en-US')}`));
    });
  }

  it('streams: no raw angle list unless collectAngles asks for it', () => {
    const spec = { triplet: ['Se', 'Nb', 'Se'], bond12: [1, 3] };
    const plain = bondAngleSummary(fractional, elements, cubic, spec);
    const collected = bondAngleSummary(fractional, elements, cubic, { ...spec, collectAngles: true });
    expect(plain.sortedAngles).toBeUndefined();
    expect(collected.sortedAngles).toHaveLength(plain.angleCount);
    expect(collected.counts).toEqual(plain.counts);
    const mean = collected.sortedAngles.reduce((acc, value) => acc + value, 0) / plain.angleCount;
    expect(plain.meanAngle).toBeCloseTo(mean, 9);
  });
});

describe('geometry invariants', () => {
  const cubic = [[10, 0, 0], [0, 10, 0], [0, 0, 10]];

  it('octahedron gives 12 right angles and 3 straight ones', () => {
    const fractional = [
      [0.5, 0.5, 0.5],
      [0.7, 0.5, 0.5], [0.3, 0.5, 0.5],
      [0.5, 0.7, 0.5], [0.5, 0.3, 0.5],
      [0.5, 0.5, 0.7], [0.5, 0.5, 0.3]
    ];
    const elements = ['Nb', 'O', 'O', 'O', 'O', 'O', 'O'];
    const result = bondAngleSummary(fractional, elements, cubic, {
      triplet: ['O', 'Nb', 'O'],
      bond12: [1, 3],
      collectAngles: true
    });
    expect(result.angleCount).toBe(15);
    expect(result.coordination).toEqual([0, 0, 0, 0, 0, 0, 1]);
    const sorted = result.sortedAngles;
    sorted.slice(0, 12).forEach((angle) => expect(angle).toBeCloseTo(90, 9));
    sorted.slice(12).forEach((angle) => expect(angle).toBeCloseTo(180, 9));
  });

  it('bonds cross the periodic wall and images of one atom both count', () => {
    const result = bondAngleSummary(
      [[0, 0, 0], [0.25, 0, 0]],
      ['Nb', 'Se'],
      [[4, 0, 0], [0, 4, 0], [0, 0, 4]],
      { triplet: ['Se', 'Nb', 'Se'], bond12: [0.5, 3.5], collectAngles: true }
    );
    expect(result.lengths12.count).toBe(2);
    expect(result.angleCount).toBe(1);
    expect(result.sortedAngles[0]).toBeCloseTo(180, 9);
  });

  it('same-element ends: a 1e-4 A window nudge does not double the count', () => {
    // triplets.physics.21: {x, B, y} is one physical triplet whichever window
    // each bond is assigned to, so distinct-but-touching windows must agree
    // with the shared-window count.
    const fractional = [
      [0.5, 0.5, 0.5],
      [0.7, 0.5, 0.5], [0.3, 0.5, 0.5],
      [0.5, 0.7, 0.5], [0.5, 0.3, 0.5],
      [0.5, 0.5, 0.7], [0.5, 0.5, 0.3]
    ];
    const elements = ['Nb', 'O', 'O', 'O', 'O', 'O', 'O'];
    const base = { triplet: ['O', 'Nb', 'O'], bond12: [1, 3], binWidth: 5 };
    const shared = bondAngleSummary(fractional, elements, cubic, base);
    const nudged = bondAngleSummary(fractional, elements, cubic, { ...base, bond23: [1, 3.0001] });
    expect(shared.angleCount).toBe(15);
    expect(nudged.sharedEnds).toBe(false);
    expect(nudged.angleCount).toBe(15);
    expect(nudged.counts).toEqual(shared.counts);
    expect(nudged.lengths23.count).toBe(6);
  });

  it('bonds between two central atoms are counted once (uniqueBonds)', () => {
    // One Nb4 tetrahedron: 12 Nb-centred bond vectors, six physical edges.
    const s = 3 / (2 * Math.SQRT2) / 10;
    const fractional = [[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]
      .map((corner) => corner.map((value) => 0.5 + value * s));
    const result = bondAngleSummary(fractional, ['Nb', 'Nb', 'Nb', 'Nb'], cubic, {
      triplet: ['Nb', 'Nb', 'Nb'], bond12: [2.5, 3.5]
    });
    expect(result.lengths12.count).toBe(12);
    expect(result.lengths12.uniqueBonds).toBe(6);
    // A single atom and its six face images: 3 periodic bonds, 6 vectors.
    const image = bondAngleSummary([[0.1, 0.2, 0.3]], ['Se'], [[3, 0, 0], [0, 3, 0], [0, 0, 3]], {
      triplet: ['Se', 'Se', 'Se'], bond12: [2.5, 3.5]
    });
    expect(image.lengths12.count).toBe(6);
    expect(image.lengths12.uniqueBonds).toBe(3);
  });

  it('rejects an unknown element with the available list', () => {
    expect(() =>
      bondAngleSummary([[0.5, 0.5, 0.5]], ['Nb'], cubic, {
        triplet: ['Se', 'Nb', 'Se'],
        bond12: [1, 2]
      })
    ).toThrow(/available: Nb/);
  });

  it('normalization: density integrates to 1, counts partition the angles', () => {
    const rng = (() => {
      let state = 42;
      return () => {
        state = (state * 1664525 + 1013904223) % 4294967296;
        return state / 4294967296;
      };
    })();
    const fractional = Array.from({ length: 30 }, () => [rng(), rng(), rng()]);
    const elements = fractional.map((_, index) => (index % 3 ? 'Se' : 'Nb'));
    const result = bondAngleSummary(fractional, elements, cubic, {
      triplet: ['Se', 'Nb', 'Se'],
      bond12: [1, 4],
      binWidth: 2
    });
    const total = result.counts.reduce((acc, value) => acc + value, 0);
    expect(total).toBe(result.angleCount);
    const integral = result.density.reduce((acc, value) => acc + value * result.binWidth, 0);
    expect(integral).toBeCloseTo(total ? 1 : 0, 9);
    const apexTotal = result.coordination.reduce((acc, value) => acc + value, 0);
    expect(apexTotal).toBe(result.apexCount);
  });
});
