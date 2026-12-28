### A plot that loads after all is there for the whole Dashboard

On the local server a plot that failed to load can come back without a new save, for example when the Copilot
opens and reads it again, or when its chart is hidden and shown again.

- **The error band of a transformed G(r) comes back with its chart.** Its band, caption and entry under
  Problems stayed away until the next load.
- **The Copilot gets the plot its chart shows.** It was still told that the file could not be loaded, and
  Problems still listed the failure.
- When a new save of a transformed G(r) is not a readable plot, the caption of the save before goes away with
  its chart.
- **The χ² chart no longer shows one run's curve under another run's name.** In a folder with two runs, hiding
  the log of the first gave the chart the second run's heading at once, but kept the first run's curve until
  the answer came, and for good when that request failed. A zoom into the first
  run's curve is reset too; its height could leave the second run's chart empty.
