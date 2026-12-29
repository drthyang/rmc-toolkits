### Detected SG: fold a set-up supercell into the true cell

- The *Detected SG* card has three **Cell repeats** fields (a, b, c; whole numbers from 1 to 8). They
  are for a run that was set up with a supercell as its unit cell, a 2 × 2 × 2 block for example:
  enter how often the true cell repeats in it, and the card's space group, ladder and CIF describe
  the true cell. With 1 × 1 × 1, the default, nothing changes.
- The fold goes atom by atom: each atom is laid on the nearest place of its element in the smaller
  cell, however far. A real pattern between the parts of the set-up cell therefore turns into thermal
  motion, or into a mixed or partly empty site. Where more than 1 % of the atoms lie beyond halfway to
  the next place of their element, the card says so: they may be counted there, and places, counts
  and U are less certain (with a site number for each atom and strong motion a place can be split
  in two, and the group is then wrong as well). The nearest place is sought among the 27 images of
  the cell around the nearest one along each axis, which is right for the usual cells; in a very
  oblique cell (a monoclinic angle above about 115°, say) a far distance can come out too long.
- Vacancies written with the site number of another part are put right by this: in the tests' 120
  invented boxes always, and in a wider check in 985 of 1 000, the other 15 with the card's note.
  Site numbers of two sites exchanged in part of the boxes are not: they give two partly empty
  places on one spot, and the CIF is refused with its own sentence.
- A site that every part of the set-up cell has stays a site of its own, however few atoms it holds
  or however close it lies to another. Two sites that the same part has are not laid together,
  however close or far, unless they lie near opposite faces of the small cell and within 1 Å of one
  another through the face; nor are two positions about half a small cell apart in the same part
  or in parts next to one another.
- A site that sits off in fewer than half the parts is laid on its place in the others, and the
  offset is then in that place's U. From 1 Å on the card says so: "Average positions up to 1.5 Å
  apart were laid together as one place." Along an axis that repeats,
  next to a part that has the place, this ends at about half the small cell (up to 1.6 Å in a
  3.9 Å cell; from 1.8 Å on the site stays a place of its own beside it). Along an axis that does
  not repeat, or where the neighbouring parts leave the place empty, the site is laid on it at any
  distance, with the note. A site that sits off in another direction in every part (0.7 Å) can be
  split into two or three places instead; the card then says that atoms lie past halfway.
- A split site of which one position is in fewer than half the parts, never together with the
  other, therefore becomes one place with a large U: with the note when the positions lie more
  than 1 Å apart, without one when they are closer. A site of another element about 0.5 Å from a
  full place, in a file with a site number for each atom, can take an atom of that place, which is
  then split in two.
- A cell with more than 2000 average sites is not folded. No division is declined for the time it
  takes: repeats that do not fit a large box can hold the page for some seconds (up to 7 s for
  266 000 atoms on 200 sites).
- The Dashboard reads every atom of its model only while a repeat is set. Until they are there the
  card says how many atoms are read and shows no group; it always folds the file the page shows. If
  that read fails or comes back short the model on the page stays, marked as a previous read; a
  server folder is asked again by the next Load, a picked folder by the next save of the model. The repeats are kept across pages and Live Data saves and return to
  1 × 1 × 1 when another run opens.
- The AI Copilot's symmetry context follows the card and names the division. Model information,
  every other page, the rest of the context and every Copilot tool, `detect_symmetry` and
  `measure_symmetry_lowering` included, keep the file's cell.
