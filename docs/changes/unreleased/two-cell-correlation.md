### Copilot: the correlation between neighbouring cells on an axis two cells long

- `analyze_modulations` gave half the correlation between neighbouring cells along an axis of the box
  that is only two cells long: such a cell has the same neighbour on both sides, and it was counted
  twice. In one synthetic 2 × 10 × 10 box whose neighbours along a move in antiphase, the tool
  reported motion in phase between other cells (+0.16); it now reports the antiphase order (−0.27).
- What can change on such a box: the correlation, which neighbour is the strongest, in phase or in
  antiphase, and whether the correlation passes its 0.1 bar. The significance (σ) is unchanged, and so
  is every number for a box with three or more cells along each axis.
