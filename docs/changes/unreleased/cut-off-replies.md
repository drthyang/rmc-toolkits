### Copilot: a cut-off reply is no longer taken for a whole one

- An answer that did not arrive whole now ends with "This answer may be incomplete." and is at most
  **Partial**; the Outcome says why: the length limit, a content filter, an error on the
  server, a part that could not be read, or a reply that ended without the server marking it
  finished. Before, only the length limit was noticed.
- Some servers never mark the end of a reply. Their answers get no notice, so a cut-off answer from
  one of them can still go unnoticed. A server that marks some replies and not others is treated as
  one that does after its first marked reply: from then on its unmarked answers get the notice and
  its unmarked analysis requests are not run.
- An analysis request that was only partly received is never run. Before, one cut off after its name
  ran with the default settings.
- The last line of a reply is kept when the server ends it without a line break.
- A connection that breaks during a reply says so in the same words in every browser, with what to
  check, and an error that a provider sends as a list (Gemini) shows its reason.
- The watchdog no longer shows a note that was cut off, and a server that does not answer no longer
  holds up the notes from the next one. While an API key is typed it asks for nothing; a note that
  is due then is asked for once, two seconds after the last character. A note that the server
  refused for want of a key is not asked for again until the run brings new data.
- The Copilot's validation has a new protocol version, 2026-12-22.1; its records and those of
  2026-11-01.1 are not strictly comparable.
