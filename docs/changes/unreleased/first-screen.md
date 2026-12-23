### A first screen that says what to open

- **Before a run is open**, one line says what the app opens (the folder of an RMCProfile run:
  `.rmc6f`, `.log` and fit `.csv` files), that **Demo** shows an example, and where the files are
  read: in this browser, or by the app's own server, and not uploaded. Behind its `?` are example
  file names for each kind of fit and what a cloud AI model receives. It replaces *Open a run
  folder.* on the Dashboard of the browser version.
- **What a cloud AI model receives** is stated in full there and in the README: your questions,
  summaries, analysis results and names (folder or its path, title, material, files), never the
  files themselves. The old README sentence left out the names. What is sent has not changed.
- **Local server, fresh clone:** the app no longer opens with "Run folder: Directory not found". It
  starts in `data`, which a clone does not have; without it the first screen shows, on every page.
  A `data` folder that exists opens as before; one with no files in it, as in the Docker image until
  runs are mounted, still shows *Open a run folder.* A folder you load that does not exist is still
  an error.
- **Phone:** pressing a control just under the pinned header no longer scrolls the page. Controls
  reached with Tab or Shift+Tab still stop clear of the header, and so does a box that Compute finds
  empty, except in Safari, which leaves that box where it is, as before.
