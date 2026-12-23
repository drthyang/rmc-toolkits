### Copilot: an API key belongs to one server address

- Each server address keeps its own API key, and a key is sent only to the address it was saved for.
  Choosing another provider, or typing another address, shows that address's key or an empty box.
- The key saved by an earlier version moves to the address in use. Check it once: if the **API key**
  box shows a key that belongs to another provider, clear it and paste it there. An old key saved with
  an incomplete address is deleted, not moved.
- A typed **Server URL** is saved and asked for its models on leaving the box, on Enter or on
  **Test**, once, not at every character. An empty or incomplete address is refused with a message
  and nothing is sent. Invisible spaces pasted around an address are removed.
- The **API key** box is shown for local servers too, for a local proxy that needs a key.
- **Test** works while the automatic check is still running, and a late answer from an earlier check
  no longer replaces the result of the last one.
