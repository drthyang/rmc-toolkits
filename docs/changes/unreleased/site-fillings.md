### Detected SG accounts for mixed sites and vacancies

- The symmetry finder now compares how often each element occupies each site, including how
  often a site is empty. A fully occupied Cu corner and a 40 % occupied body centre now give
  Pm-3m with two sites. Previously they gave Im-3m with one site at 70 % occupancy.
- Mixed sites take their name from the most abundant real element. Changing the order of elements
  in the file no longer changes which sites the finder can pair.
- Listed `Va` atoms count as empty places for symmetry. The atom totals and CIF atom rows
  still include them as listed.
- A few swapped or missing atoms do not lower the symmetry. Their chance is counted exactly.
- The card, CIF and Copilot explain when fillings lower the symmetry. Small differences can
  fall below the 3σ threshold for the number of cells in the box.
