### Analysis pages recover from a failed answer of the local server

- **What failed is asked for again.** A site table, structure, density slice, 3D volume, direction sphere or
  partial g(r) whose request failed left the Atomic Density, Bond Geometry, PCA Ellipsoid or Displacement
  Directions page without it until something else changed. Live Data now asks again, less and less often
  while it keeps failing, as the Dashboard does; with Live Data off, **Load** does, also one pressed while
  the request was still on its way. The message stays until the answer comes. A page that is not in view
  waits until it is opened.
- **Bond Geometry says when the model or the partial g(r) could not be loaded.** It showed no model card, and
  "No `PDFpartials.csv` in this run." though the folder had one.
- **A partial g(r) the server refused**, because RMCProfile was still writing its file, is asked for again
  when that file changes. It stayed away until the next save of the model.
- An answer that is cut off, or has not the fields the page draws, is listed as a problem, Bond Geometry's
  **Compute** included. It could blank the whole app.
- Bond Geometry no longer shows the previous folder's model card while the next folder's model is read.
- When the server does not answer, Atomic Density says so, no longer "No structure data available in this
  folder".
