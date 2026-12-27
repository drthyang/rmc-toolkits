### Copilot: the watchdog's note belongs to its run

- The note beside the convergence badge no longer stays when another run is opened, or another server
  address or model is chosen: it goes, and the new one is asked for a note of its own. Before, with
  the same verdict, the note written for the first run was shown for the second. A Live Data save
  keeps the note while the verdict stays the same. The usual interval and change rules still apply.
- A new server address, model or interval is used two seconds after the last change, so a model name
  typed by hand makes one request, with the whole name.
- While an API key is retyped, the watchdog no longer sends the text at the moment it equals the key
  saved before, nor a part of a key when the badge first appears in the middle of the typing. It
  asks two seconds after the last character. A pause of more than two seconds in the middle of a key
  still sends that part, to the key's own address only.
