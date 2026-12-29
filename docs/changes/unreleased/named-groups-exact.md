### Detected SG: a group is named only when its operations close exactly

- At a loose tolerance in a small cell the card, its ladder and the AI Copilot's tolerance question
  could name a space group whose operations fit together only roughly. Its CIF was then refused
  ("do not form a closed group"): a cubic cell of 4 Å with three atoms read `P4_322` from 0.81 Å
  with a Max. tolerance of 1.25 Å. Every rung is now put to the test the CIF export uses. A set that
  fails is not shown, and the group before it stays up to the next one or the limit.
- In 800 random cells of one element (2 to 5 atoms, edges of 3.5 to 5.5 Å), 48 gave such a set a full space group name
  with the default limit of 1 Å (9 at 0.8 Å, 96 at 1.25 Å, 158 at 1.5 Å). None does now, and no rung
  reads `not a group`. The same holds for 400 such cells with mixed sites.
- Every group whose CIF was written keeps its name, the tolerance it starts at, its sites and its
  file. Where a refused rung followed it, it now reaches further up, and the file's comment line
  gives the new upper end. The Demo is unchanged at every limit tried (0.05 to 1.5 Å).
- "Positions alone fit …" is no longer said of a set that is not a group, on the card, to the Copilot
  or in the CIF's comment.
- The group that stays is not always the largest one that holds (a larger one was found in 13 of
  300 random cells in one count). In a box with mixed sites a group that the refused set used to
  hide can now appear above it (seen only within 0.02 Å of a 1.5 Å limit).
- Within one step of the bar, "Positions alone fit …" can stand for the lower part of the step only,
  where further up those positions no longer form a group (13 of 9,000 cells with mixed sites in one
  count). The note always belongs to the tolerance that is picked.
- The test adds to the search, by the number of operations: the Demo's bar (96) 35 to 37.5 ms; a
  face-centred cubic cell (192) 42 to 58 ms; at the page's limit of 384, a cubic cell 49 to 108 ms,
  and a triclinic cell tiled 4 × 6 × 8 becomes faster, 455 to 370 ms, because finding the product of
  two operations among many translations is now a lookup. The headline costs the same again. A
  larger set, which the page does not analyse, is not tested.
- Not changed: a group that merges atoms lying close together at a loose tolerance is still named, and
  its CIF still refused with that reason (about a third of the 800 cells at 1 Å, before and after).
