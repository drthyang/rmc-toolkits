### Copilot: numbers are no longer deleted from its answers

- When the model types a number and then quotes the same value from a result, the chat shows it once.
  The rule was too wide and also removed numbers that were not repeats: "between 3 and 3.23 Å" was
  shown as "between 3.23 and Å", and "Site 3 has 3.23 Å" as "Site 3.23 has Å".
- A number is now dropped only when it is certainly the same quantity: the same value and sign, with
  nothing between the two but a unit or an "X per Y" that the result itself has. Range ends, limits,
  uncertainties, site numbers, list items and table columns stay.
- Where that is not certain, both numbers are shown, so a repeat such as "3.2 Å 3.23" or "6 6 peaks"
  can appear. This is display only: the checks and the Outcome judge what the model wrote, as before.
