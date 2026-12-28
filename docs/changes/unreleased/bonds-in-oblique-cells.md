### The Copilot finds the shortest bond in a very oblique cell

- For each pair of elements the Copilot is given the shortest distance in the average structure, and
  `find_gr_peaks` compares the average structure's bonds with the first shell. Both looked only one
  unit cell either way. In a very oblique cell the nearest partner can lie further: with a = 2.5,
  b = 3, c = 10 Å and β = 155°, a bond of 2.60 Å was given as 2.95 Å, and
  `find_gr_peaks` could then warn that the average structure and the configuration disagree when they do
  not.
- Both now look as far as the cell's shape asks for. Nothing changes in a cell where one cell either
  way was enough, which holds for the Demo.
- The list of the first shell's bonds can also gain a longer bond in a cell with one short edge, where
  the partner lies two short edges away.
- The bonds drawn in the 3D views still go one cell either way.
