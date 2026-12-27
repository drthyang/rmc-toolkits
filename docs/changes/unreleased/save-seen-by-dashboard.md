### Every page shows the same save after a Load

- With Live Data off, a model saved while **Load** was running could show on the Dashboard alone: the
  Copilot still sent its earlier answers to the model as current, and the other pages kept the model
  before. In a folder where a log had grown, that could happen until the structure was read. **Load** now
  lists the folder once for all pages. A file saved while **Load** is running is shown at the next
  **Load**, or at the next check with Live Data on.
- When a **Load** and a Live Data check overlapped, the older listing could arrive last: a new plot left the
  screen, a partials curve disappeared, or one save cleared the Copilot's answers several times. The listing
  asked for last now counts.
- If **Load** could not list the folder at first and the new structure could not be read, the Copilot also
  kept its earlier answers. The new save now counts once the folder is listed and the structure was read or refused.
- While the Dashboard page could not be displayed, Bond Geometry did not follow a partials file that was
  rewritten alone, and no analysis page asked again for an answer that had failed. Live Data and
  **Load** now do both.
- A folder listing that arrives cut off is an error, not an empty folder.
