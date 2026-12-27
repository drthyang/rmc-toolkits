### Dashboard convergence badge for server folders

- With the watchdog on, the χ² card now shows the verdict for a run opened through the local
  server. With a model connected, it asks for an AI note just as it does for a picked folder.
  The badge, chart and Copilot share the history even when another reader retries a failed read.
  The badge keeps its verdict during a log save while enabled.
  After a save while disabled, it waits for the current history.
  Once nothing reads the log, a failed read no longer makes Live Data retry other plots.
- Switching runs or folders clears the previous verdict and note before drawing the next run.
  A failed model re-read hides the badge only when several runs can be charted.
  With one visible run, the badge and note stay in place.
  The badge judges each new history, even when only inner rows change.
  A late AI note appears only if its verdict still holds.
- A late answer for an older plot version no longer stops retries for the newer one.
