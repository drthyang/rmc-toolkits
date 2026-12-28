### Detected SG: fold a set-up supercell into the true cell

- The *Detected SG* card has three **Cell repeats** fields (a, b, c; whole numbers from 1 to 8). They
  are for a run that was set up with a supercell as its unit cell, a 2 × 2 × 2 block for example:
  enter how often the true cell repeats in it, and the card's space group, ladder and CIF describe
  the true cell. With 1 × 1 × 1, the default, nothing changes.
- The fold goes atom by atom: each atom is laid on the nearest place of its element in the smaller
  cell, however far. A real pattern between the parts of the set-up cell therefore turns into thermal
  motion, or into a mixed or partly empty site. Site numbers that point to the wrong part no longer
  matter. Where more than 1 % of the atoms lie beyond halfway to the next place of their element, the
  card says so: counts and U are then uncertain by about that share.
- Every atom is read for this, once more, only while a repeat is set; until they are there the card
  says that the cell is not divided. The repeats are kept across pages and Live Data saves and return
  to 1 × 1 × 1 when another run opens.
- The AI Copilot's symmetry context follows the card and names the division. Model information,
  every other page, the rest of the context and every Copilot tool, `detect_symmetry` and
  `measure_symmetry_lowering` included, keep the file's cell.
