### After a folder changes, every page shows the run that is open now

- **A mistyped run folder** (local server) no longer keeps the previous run's plots on screen. Once the
  folder exists, **Load** or Live Data opens it.
- **Live Data shows large models.** While a job wrote its log every few seconds, a model that took
  longer to read never appeared, or the previous one stayed. The read now finishes. The Atomic Density,
  PCA Ellipsoid and Displacement Directions pages no longer read an unchanged model again at each new
  log line. **Bond Geometry is not covered yet:** with a picked folder it still reads the model again at
  every change, so for a large one its model card can stay empty while a log grows.
- **Live Data goes on** after a pick of a wrong folder, after a file that was being replaced just then,
  and after a failed answer of the local server. It stops, with a message, when the picked folder cannot
  be read three times in a row.
- **When a new log makes another `.rmc6f` the open model** (local server), the analysis pages follow, as
  the Dashboard did, and the Copilot marks its earlier answers as about the previous model.
- **A plot, title or structure whose request failed** (local server) is asked for again by Live Data, less
  and less often while it keeps failing, or by **Load**. The old curve and the error stayed until the
  file changed.
- **Load** of the folder already shown brings its new plots too, not only its new model. Loading a folder
  while the Demo is open closes the Demo; it stayed on screen under the new folder's name. With the
  Demo's name still in the box, **Load** goes back to the folder before it. The run on screen stays
  until the new folder is listed.
- An answer for the folder opened before never replaces the one opened after it. A model kept on screen
  because its file cannot be read, or is gone, is marked *previous read*.
- **Select Folder** that fails while the Demo loads (local server) keeps its error on screen; it went when
  the Demo opened.
