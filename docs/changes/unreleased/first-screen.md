### A first screen that says what to open

- **Before a run is open**, one line says what the app opens (the folder of an RMCProfile run:
  `.rmc6f`, `.log` and fit `.csv` files), that **Demo** shows an example, and where the files are
  read: in this browser, or by the app's own server, and not uploaded. The file names in full, and
  what a cloud AI model receives, are behind its `?`. It replaces *Open a run folder.* on the
  Dashboard.
- **Local server, fresh clone:** the app no longer opens with "Run folder: Directory not found". It
  starts in `data`, which a clone does not have; without it the first screen shows, on every page.
  A `data` folder that exists opens as before, and a folder you load that does not exist is still
  an error.
- **Phone:** pressing a control just under the pinned header no longer scrolls the page. Controls
  reached with Tab or Shift+Tab still stop clear of the header.
