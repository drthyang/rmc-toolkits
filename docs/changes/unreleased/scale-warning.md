### rmc-autoscale: a warning when the fitted scale is probably off

- Noise in S(Q), and the ripples from the end of the data at Qmax, probably pull the fitted scale
  down while the tool says "converged". `rmc-autoscale` now estimates by how much and warns from 2 %.
  On invented data with a known scale it missed 10 to 25 % of the scales that were 2 % or more low and
  1 to 3 % of those 5 % or more low, and it warned on up to 7 % of the good ones, depending on the
  shape of S(Q).
- `--lorch` with the robust fit (on by default) can give a scale far too low, mostly for crystals with
  a short Q range. With both on, a second fit without the robust weights is compared, and a difference
  of 5 % or more gives a warning. This makes such a run about twice as long in the fit (0.8 s more).
- A low-r window set by hand gives a warning when some or all of the fitted points lie below
  `--r-cutoff`, where the Fourier filter hides the misfit.
- No number changes: scale, offset and every data file are as before. The report
  (`<stem>_provenance.json`) gains `scale_pull_estimate` and a `scale_warnings` list. The warnings
  cannot see a wrong density or structure missing below Qmin. The app's page is unchanged.
