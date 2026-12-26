### Dashboard convergence badge for server folders

- With the watchdog on, the χ² card now shows the verdict for a run opened through the local
  server. With a model connected, it asks for an AI note just as it does for a picked folder.
  It shares the chart's history and keeps the verdict during a save while enabled.
  After a save while disabled, it waits for the current history.
  Once nothing reads the log, a failed read no longer makes Live Data retry other plots.
- Switching runs or folders clears the previous verdict and note before drawing the next run.
  A rewrite that changes the final χ² total now updates the verdict even when the row count
  and the charted column stay the same.
