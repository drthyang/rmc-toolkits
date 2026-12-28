### Detected SG: a CIF with the wrong number of atoms is no longer written

- The CIF button now refuses a file whose atoms per cell differ from the box's. Two average sites of
  one element that lie close together could be put on one position, or spread over several, without a
  warning: a Pb site split over two half-filled positions 0.30 Å apart was written with half its Pb
  at the default 0.2 Å. The page's Problems section now says what would be wrong ("Pb 0.5 instead of
  1"), and suggests a tighter tolerance when that helps. Every site and element is compared by itself,
  so errors that cancel in the total are caught.
- Rare elements: an occupancy below 0.01 is printed to three significant digits instead of four
  decimals, and so is a count below 0.01 in the formula. One K among 21,952 sites was printed as
  0.0000 (and `K0` in the formula), so the file held no K. The count is made on the printed numbers.
  Every element of such a site gets the same number of decimals, so that rounding does not take the
  site's total above 1, which some CIF readers refuse.
- It also refuses operations that do not form a closed group. In small cells, at loose tolerances
  (seen from about 0.5 Å), the ladder could end in such a set; it no longer shows one (see "a group is
  named only when its operations close exactly").
- A box with atoms that have no reference number is refused: the file would lack them.
- Files that are still written, with every occupancy at 0.01 or above, are unchanged. The check counts
  atoms; it does not show that coordinates, sites or displacement parameters are right.
- Not solved here: when a group merges the two halves of a split site into one, its file is refused,
  not corrected. A tighter group exports if it keeps the halves apart; halves at exactly one position
  have none.
- The documentation said that every reported operation set is a closed group, which was not tested
  beyond the operations' residuals. It now says how each rung is tested.
