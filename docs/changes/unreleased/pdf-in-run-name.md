### A run named "…PDF…" has its files drawn as what they are

- When a run's own name contained "PDF", nearly all its `.csv` files were drawn as PDFs against r: the
  F(Q) `box_PDF_FQ1.csv`, the Bragg profile `box_PDF_bragg.csv`, and files that are not plotted at all.
  The kind now follows from the ending RMCProfile writes: F(Q) and S(Q) are drawn against Q, Bragg
  against its own axis. The Python package, the server and the browser agree.
- Likewise a run named like `box_bragg_b` no longer shows its `_XFQ1.csv` and `_FQ1partials.csv` as Bragg
  profiles.
- Every RMCProfile ending drawn before is still drawn: `_PDF1`, `_Xray_PDF1`, `_PDFpartials`, and `_PDF`
  without a number. A `.csv` with something else after "PDF", such as `box_PDF1_old.csv` or
  `box_PDFpartials_old.csv`, is no longer drawn; rename it to end in `_PDF1.csv` or `_PDFpartials.csv`.
