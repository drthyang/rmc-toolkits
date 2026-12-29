### Detected SG: fold a set-up supercell into the true cell

- The *Detected SG* card has three **Cell repeats** fields (a, b, c; whole numbers from 1 to 8). They
  are for a run that was set up with a supercell as its unit cell, a 2 × 2 × 2 block for example:
  enter how often the true cell repeats in it, and the card's space group, ladder and CIF describe
  the true cell. With 1 × 1 × 1, the default, nothing changes.
- The fold goes atom by atom: each atom is laid on the nearest place of its element in the smaller
  cell, however far. A real pattern between the parts of the set-up cell therefore turns into thermal
  motion, or into a mixed or partly empty site. Where more than 1 % of the atoms lie beyond halfway to
  the next place of their element, the card says so: they may be counted there, and counts and U of
  such places are less certain. The nearest place is the nearest over every image of the cell,
  whatever its shape.
- Vacancies written with the site number of another part are put right by this: in the tests' 120
  invented boxes always, and in a wider check in 996 of 1 000, the other four with the card's note.
  Site numbers of two sites exchanged in part of the boxes are not: they give two partly empty
  places on one spot, and the CIF is refused with its own sentence.
- A site that every part of the set-up cell has stays a site of its own, however few atoms it holds
  or however close it lies to another. Two sites that the same part has are never laid together,
  however close or far, nor are two positions about half a small cell apart. A site that sits off
  in a few parts is laid on its place in the others when it is off by less than about half the
  small cell (up to 1.7 Å in a 3.9 Å cell), and the offset is then in that place's U; off by more,
  it stays a place of its own beside it.
- Not told apart: a sparse second place that never shares a part with a fuller one of its element
  and lies within half a cell of it is laid on that place (a large U, no note); and an atom and a
  vacancy exchanged between two positions closer than 1 Å, in a file whose sites each hold only one
  of the two, give two full places on one spot instead of two half-filled ones.
- A cell with more than 2000 average sites is not folded. A division that leaves too many atoms far
  from every place, or a very oblique cell, is declined with that reason after about 2 to 3 s (more
  on a slow machine); this can also meet a right division of a large box with very strong motion.
- The Dashboard reads every atom of its model only while a repeat is set. Until they are there the
  card says how many atoms are read and shows no group; it always folds the file the page shows. If
  that read fails or comes back short the model on the page stays, marked as a previous read, and
  the next Load asks again. The repeats are kept across pages and Live Data saves and return to
  1 × 1 × 1 when another run opens.
- The AI Copilot's symmetry context follows the card and names the division. Model information,
  every other page, the rest of the context and every Copilot tool, `detect_symmetry` and
  `measure_symmetry_lowering` included, keep the file's cell.
