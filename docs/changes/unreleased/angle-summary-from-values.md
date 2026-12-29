### The Copilot's bond angles no longer depend on the bin width

- The Copilot's bond-angle answer is now always read from 1° bins. A bin width asked for only sets the
  bins of the Bond Geometry figure. Before, wide bins gave wrong angles: on the Demo, Ta–Se–Ta with 10°
  bins gave one angle, 85°, with 5 % of the angles; now it gives 72.5, 87.5 and 103.5°, as 1° bins do.
- The angle of a peak is the mean of the five bins it is found in, no longer the centre of one bin. With
  the default bins, the Demo's peaks move by 0.2° or less; in a model whose atoms did not move, 92.5° becomes
  90.5°. The angles are still read from bins, so they are good to about half a degree.
- The spread of the bond lengths is computed from the lengths, no longer from a histogram of 40 bins:
  equal bonds now have a spread of 0. On the Demo it is unchanged. `/api/triplets` returns it as
  `stdLength`.
- The Bond Geometry page's own numbers and figures do not change.
