### Copilot: numbers are no longer deleted from its answers

- When the model types a number and then quotes the same value from a result, the chat shows it once.
  The rule was too wide and also removed numbers that were not repeats: "between 3 and 3.23 Å" was
  shown as "between 3.23 and Å", and "Site 3 has 3.23 Å" as "Site 3.23 has Å".
- The chat now leaves out only a repeat of the number written just before it, digit for digit, with
  nothing between but a unit or an "X per Y" that the result itself has. A typed number is never
  removed or changed, and nothing is left out in code.
- A repeat therefore shows more often than before, above all after a rounded number ("2.64 Å 2.637")
  and after a count without its label ("6 6 neighbours").
- A number written in from a result no longer runs into what stands beside it: "has 6" and a result 6
  could read "66 neighbours", and formulas, which drop spaces, "2.6372.637". There is now always a
  visible gap, also before a unit ("2.637 Å"), in formulas, and while the answer is being written.
- After Stop or an error, the text the Copilot remembers keeps both numbers, as it does for a
  finished answer. The checks and the Outcome judge what the model wrote, as before.
