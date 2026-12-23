### Two runs in one picked folder: the partial g(r) is the open model's

- **Bond Geometry** draws the partial g(r) of the model it shows. With two runs in the picked folder
  it could draw the other run's, and bond windows were set against the wrong peak. A model without a
  `PDFpartials.csv` of its own now shows none, also when the other run is in the same folder. Partials
  under another name are still used when nothing else in that folder has their name.
- The **Copilot** reads the g(r) peaks, first shells and coordination numbers from the same file. For a
  folder with one run nothing it is given changes.
- The **Dashboard** says when the picked folder holds more than one run folder, and which one the model
  is from. It still charts all of them.
- With **Live Data**, when a new log makes another run's model the open one, the Dashboard reads that
  model. It kept showing the previous one. This holds for a picked folder. With a server folder
  (Flask), a change of the open model without a changed `.rmc6f` is not noticed yet.
