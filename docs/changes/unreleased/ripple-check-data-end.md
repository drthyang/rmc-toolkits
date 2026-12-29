### The ripple check uses the real end of the data of an Auto StoG file

- When the data end below the Qmax asked for (asked 30, data to 28 Å⁻¹), the Copilot's ripple check took
  the 30. It then called the right `CONVOLVE :: 28` wrong and gave a ripple period and a resolution for 30.
  The `q_tail_window` in the provenance file of `rmc-autoscale` now ends where the data end, and the check
  reads it there, before a `stog.inp` beside the run (as documented). The scaling and all its output data
  are unchanged.
- The check no longer takes the Q range of another file that only has the same name: a provenance in
  `autoscale/` is passed over when the file of that name there differs from the one the run uses.
- A provenance file written by an earlier version still holds the Qmax asked for: run Auto StoG again.
