### A run named "…PDF…" or "…bragg_…" has its files drawn as what they are

- When a run's own name contained "PDF", nearly all its `.csv` files were drawn as PDFs against r: the
  F(Q) `box_PDF_FQ1.csv`, the Bragg profile `box_PDF_bragg.csv`, and outputs that are not plotted. In a
  run named like `box_bragg_b`, outputs that are not plotted were drawn as Bragg profiles.
- The ending RMCProfile writes now decides, whatever the run is called: F(Q) and S(Q) are drawn against
  Q, Bragg against its own axis, and unplotted outputs stay out. The Python package, the server and the
  browser agree. The endings are listed in `docs/algorithms/run-dashboard.md`, Step 2.
- A `.csv` with none of these endings, such as the renamed copy `box_PDF1_old.csv`, is drawn as before.
- One name reads differently: a Bragg bank whose own name is one of these endings. `box_bragg_XFQ1.csv`
  counts as the X-ray F(Q) of a run `box_bragg`, so it is no longer drawn as a Bragg profile.
