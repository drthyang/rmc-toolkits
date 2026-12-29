### The ripple check uses the real end of the data of an Auto StoG file

- When the data end below the Qmax asked for (asked 30, data to 28 Å⁻¹), `rmc-autoscale` wrote only the
  30 into its provenance file. The Copilot's ripple check then called the right `CONVOLVE :: 28` wrong
  and gave a ripple period and a resolution for 30. The provenance's `q_tail_window` now ends where the
  data end, and the check reads it there. The scaling and all its output data are unchanged.
- With a `stog.inp` beside the run, the Q range is still read from that file as it was asked for; the data
  may end earlier.
- A provenance file written by an earlier version still holds the Qmax asked for: run Auto StoG again.
