### A failed page or answer leaves the rest of the Workbench open

- A page that cannot be displayed offers **Try again**. It also retries on **Load** or when its data change.
  On the Dashboard, **Try again** lists the server folder again just as **Load** does.
  Once the app sees a new save, the Copilot holds back earlier answers from the model.
  A **Show in** request applies once, only in the run where you made it.
  If the Dashboard or PCA Ellipsoid fails, the Copilot drops the data from that page.
  Once you have asked a question in this run, the conversation and draft stay on screen if
  the Dashboard fails. A running answer stops, and new questions wait for the run's data.
- The Copilot shows an answer or note it cannot format as plain text. If the whole panel
  fails, **Try again** starts a new conversation.
- Opening another folder clears the previous folder’s site table from the pages and the Copilot.
  Server saves keep the table visible. A picked folder clears it while reading a new file.
