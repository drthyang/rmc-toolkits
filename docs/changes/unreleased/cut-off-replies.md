### Copilot: a cut-off reply is no longer taken for a whole one

- An answer that did not arrive whole now ends with "This answer may be incomplete." and is at most
  **Partial**; the Outcome says why: the length limit, a content filter, or a reply that ended without
  the server marking it finished. Before, only the length limit was noticed.
- Some servers never mark the end of a reply. Their answers get no notice, so a cut-off answer from
  one of them can still go unnoticed.
- An analysis request that was only partly received is never run. Before, one cut off after its name
  ran with the default settings.
- The last line of a reply is kept when the server ends it without a line break.
- A connection that breaks during a reply says so in the same words in every browser, with what to
  check, and an error that a provider sends as a list (Gemini) shows its reason.
- The watchdog no longer shows a note that was cut off.
- The Copilot's validation has a new protocol version, 2026-12-22.1; its records and those of
  2026-11-01.1 are not strictly comparable.
