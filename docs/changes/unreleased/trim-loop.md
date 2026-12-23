### Copilot: a long result no longer freezes the page

- With many elements or many ordered points, `analyze_modulations` could freeze the browser tab.
  Shortening a result that is too long for the model never ended once a list inside a list was down
  to two items. It now always ends. Results that were shortened correctly before are unchanged.
