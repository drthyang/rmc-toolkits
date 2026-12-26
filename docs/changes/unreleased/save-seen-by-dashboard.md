### A new save on the local server is followed on every page

- With Live Data off, a model saved just as **Load** listed the folder could show on the Dashboard
  alone: the Copilot still sent its earlier answers to the model as current, and the other pages kept
  the model before. The Copilot did so too when **Load** could not list the folder at first and the new
  structure could not be read. The new save now counts as soon as the Dashboard lists it.
- While the Dashboard page could not be displayed, Bond Geometry did not follow a partials file that was
  rewritten alone, and no analysis page asked again for an answer that had failed. Live Data and
  **Load** now do both.
