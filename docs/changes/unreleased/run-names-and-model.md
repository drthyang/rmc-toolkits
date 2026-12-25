### Opening the right model and naming its figures

- The app and command line read the full output ending. `box_bragg_b_PDF1.csv` belongs to
  `box_bragg_b` and `box_a_Xray_PDF1.csv` to `box_a`. Saved figures use the same names.
  `RMC_plot.py` no longer draws F(Q) or Bragg files as G(r) when the run name contains PDF.
- Among models named by an output in the same folder, the browser prefers the shallowest
  folder. A backup in a subfolder could win even when the live run had its own log.
- Browser analyses now see a change to a single coordinate, even when the file stays the same size.
