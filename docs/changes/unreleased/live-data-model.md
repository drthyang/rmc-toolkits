### After a folder changes, every page shows the run that is open now

- **A mistyped run folder** (local server) no longer keeps the previous run's plots on screen. Once the
  folder exists, **Load** or Live Data opens it.
- **Live Data shows large models.** While a job wrote its log every few seconds, a model that took
  longer to read never appeared, or the previous one stayed. The read now finishes. The Atomic Density,
  PCA Ellipsoid and Displacement Directions pages no longer read an unchanged model again at each new
  log line.
- **Live Data goes on** after a pick of a wrong folder, after a file that was being replaced just then,
  and after a failed answer of the local server. It stops, with a message, when the picked folder cannot
  be read three times in a row.
- **When a new log makes another `.rmc6f` the open model** (local server), the analysis pages follow, as
  the Dashboard did, and the Copilot marks its earlier answers as about the previous model.
- **Load** of the folder already shown brings its new plots too, not only its new model. Loading a folder
  while the Demo is open closes the Demo; it stayed on screen under the new folder's name.
- An answer for the folder opened before never replaces the one opened after it. A model kept on screen
  because its file cannot be read, or is gone, is marked *previous read*.
