Written by RMCProfile 6.9.0-rc.0 (macOS arm64, CPU) on 2026-12-23, except the data files, which
were invented for it. The crystal is invented too: a triclinic cell of 4.1, 5.3, 6.2 Å and 82, 97,
105°, two atoms at (0, 0, 0) and (0.45, 0.55, 0.4), 4 × 4 × 4 cells, neutron, a run of six seconds.
Its data follow no physics, so the fits are poor on purpose.

| Data | Result | Grid | Control file |
|---|---|---|---|
| `box.h5` | `box_calc.h5` | 7 × 5 × 4, 3 voxels left out | `LINEAR ::`, weight 0.1, 3 × 3 × 3 smoothing, fitted scale and offset |
| `logplane.h5` | `logplane_calc.h5` | 7 × 1 × 4 (plane HL), 2 voxels left out | `LOGARITHMIC ::`, weight 7.5, 3 × 1 × 3 smoothing, fitted scale and offset |
| `swapped.h5` | `swapped_calc.h5` | 7 × 1 × 4 (plane HL) stored as [l, h, 1], 1 voxel left out | `LOGARITHMIC ::`, weight 0.1, 3 × 3 × 1 smoothing, fitted scale and offset |
