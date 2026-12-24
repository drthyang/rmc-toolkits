### Analysis pages recover from a failed answer of the local server

- **What failed is asked for again.** A site table, structure, density slice, 3D volume, direction sphere or
  partial g(r) whose request failed left the Atomic Density, Bond Geometry, PCA Ellipsoid or Displacement
  Directions page without it until something else changed. Live Data now asks again, less and less often
  while it keeps failing, as the Dashboard does; with Live Data off, **Load** does. The message stays until
  the answer comes. A page that is not in view waits until it is opened.
- **Bond Geometry says when the model or the partial g(r) could not be loaded.** It showed no model card, and
  "No `PDFpartials.csv` in this run." though the folder had one.
- An answer cut off on its way is listed as a problem. It could blank the whole app.
- When the server does not answer, Atomic Density says so, no longer "No structure data available in this
  folder".
