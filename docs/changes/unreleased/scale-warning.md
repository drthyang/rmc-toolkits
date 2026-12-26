### rmc-autoscale: a warning when the fitted scale is probably off

- Noise in S(Q), and the ripples from the end of the data at Qmax, pull the fitted scale down while
  the tool says "converged". `rmc-autoscale` now estimates by how much and warns from 2 %. On
  invented data with a known scale it missed 11 % of the scales that were 2 % or more low and none
  that were 10 % or more low, and it warned on 7 % of the good ones.
- `--lorch` with the robust fit (on by default) can, rarely, give a scale far too low. With both on, a
  second fit without the robust weights is compared, and a difference of 5 % or more gives a warning.
  This makes such a run about twice as long in the fit (0.8 s more).
- No number changes: scale, offset and every data file are as before. The report
  (`<stem>_provenance.json`) gains `scale_pull_estimate` and a `warnings` list. The warning cannot see
  a wrong density or structure missing below Qmin. The app's page is unchanged.
