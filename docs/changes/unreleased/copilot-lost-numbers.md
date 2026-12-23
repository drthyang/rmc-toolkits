### Copilot: typed and computed numbers side by side

- When the Copilot types a number directly before the number computed by an analysis, the chat shows
  the computed one in brackets: "2.64 Å (2.637)". It used to replace the typed number, and with it
  numbers that were something else: "between 3 and 3.23 Å" was shown as "between 3.23 and Å", and
  "Site 3 has 3.23 Å" as "Site 3.23 has Å". What the Copilot typed is no longer changed or removed.
- The same digits are shown once ("3.23 Å", "3.25 Se per Ta"). A whole number without a unit shows
  both, "6 (6) neighbours", because it may be the number of a site or a shell.
- The rule looks only at the text just before the computed number, so a digit typed directly after it
  still touches it.
