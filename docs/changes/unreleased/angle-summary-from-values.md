### The Copilot's bond angles no longer depend on the bin width

- The Copilot's bond-angle answer is now always read from 1° bins. A bin width asked for only sets the
  bins of the Bond Geometry figure. Before, wide bins gave wrong angles: on the Demo, Ta–Se–Ta with 10°
  bins gave one angle, 85°, with 5 % of the angles; now it gives 72.5, 87.5 and 103.5°, as 1° bins do.
- In a model whose atoms did not move, a right angle was given as 92.5°; it is now 90.5°. The angles are
  still read from 1° bins, so they are good to about half a degree. With the default bins the
  angles of the Demo's first shells do not change; in other windows a weak peak can move by a degree.
- The spread of the bond lengths is computed from the lengths, no longer from a histogram of 40 bins:
  equal bonds now have a spread of 0. For the Demo's first shells it does not
  change; elsewhere the last digit can (Ta–Se, 2.0–2.8 Å: 0.12 → 0.11 Å). `/api/triplets` returns it as
  `stdLength`.
- The Bond Geometry page's own numbers and figures do not change.
