### Detected SG: a CIF with the wrong number of atoms is no longer written

- The CIF button now refuses a file whose atoms per cell differ from the box's. Two average sites of
  one element that lie close together could be put on one position, or spread over several, without a
  warning: Pb split over two half-filled positions 0.30 Å apart was written as `O3 Pb0.5 Ti` instead
  of `O3 Pb Ti` at the default 0.2 Å. The page's Problems section now says what would be wrong
  ("Pb 0.5 instead of 1") and suggests a tighter tolerance. Every site and element is compared by
  itself, so errors that cancel in the total are caught.
- It also refuses operations that do not form a closed group. In small cells, at loose tolerances
  (0.57 Å was the lowest seen), the ladder can end in such a set.
- A box with atoms that have no reference number is refused: the file would lack them.
- Files that are still written are unchanged. The check counts atoms; it does not show that
  coordinates, sites or displacement parameters are right. Split sites do not export from the groups
  that merge them; the tighter groups that keep them apart do.
- The documentation said that every reported operation set is a closed group. It now says that the
  sets are closed within their residuals, and what that means at loose tolerances.
