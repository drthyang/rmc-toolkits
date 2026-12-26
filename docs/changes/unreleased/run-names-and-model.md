### Opening the right model and naming its figures

- The app and command line read `box_bragg_b_PDF1.csv` as a PDF of `box_bragg_b`.
  For `box_Xray_PDF1.csv` they follow unambiguous outputs in the folder first, then try
  `box.rmc6f` followed by `box_Xray.rmc6f`.
- Saved X-ray PDF figures keep `Xray_` before the title, even without a neutron PDF beside them.
  `RMC_plot.py` no longer draws F(Q) or Bragg files as G(r) when the run name contains PDF.
- Among models named by an output in the same folder, the browser prefers the shallowest
  folder. A backup in a subfolder could win even when the live run had its own log.
- Browser analyses now see a change to a single coordinate, even when the file stays the same size.
