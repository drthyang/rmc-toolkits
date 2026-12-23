### The Demo opens although one of its files cannot be loaded

- Behind a network filter that refuses a single file, pressing **Demo** gave only "Could not load demo
  file GTS_250K.dat (403)" and nothing opened. The Demo now opens with the files that did load, as a run
  folder that lacks the others does, and a line in the header names what is missing and what that costs:
  "The Demo opened without GTS_250K.dat (403): the run settings are missing." The line stays while the
  Demo is open, or until you close it.
- A refused request, a lost connection, an empty answer and a web page sent in place of the file all
  count as not loaded. Without the model, `GTS_250K.rmc6f`, the Demo is still an error.
- With all ten files nothing changes, what the Copilot is sent included.
