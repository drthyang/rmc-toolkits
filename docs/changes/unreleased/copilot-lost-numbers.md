### Copilot: typed and computed numbers side by side

- When the Copilot types a number directly before the number computed by an analysis, the chat shows
  the computed one in brackets: "2.64 Å (2.637)". It used to replace the typed number, and with it
  numbers that were something else: "between 3 and 3.23 Å" was shown as "between 3.23 and Å", and
  "Site 3 has 3.23 Å" as "Site 3.23 has Å". No number the Copilot typed is changed or removed.
- The same digits are shown once ("3.23 Å", "3.25 Se per Ta"). Only the computed number is left out,
  and one space before it unless the next characters would then touch. An uncertainty or the end of
  a range shows both ("2.64 ± 0.125 (0.125)"), and so does a whole number without a unit,
  "6 (6) neighbours", because it may be the number of a site or a shell.
- A typed number and its computed one count as two where a long answer folds, so an answer with many
  such pairs folds earlier; nothing is lost.
- The rule looks only at the text just before the computed number, so a digit typed directly after it
  still touches it.
