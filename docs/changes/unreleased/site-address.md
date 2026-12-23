### The hosted site moved to drthyang.com

- The app is now at <https://drthyang.com/rmc-toolkits/>; links to the old address lead there.
- **If you use a local Ollama with the hosted site, allow the new address** and restart Ollama:
  `launchctl setenv OLLAMA_ORIGINS "https://drthyang.com"`. With only `https://drthyang.github.io`
  allowed, *Test* says "Could not reach". The example proxy of the Copilot setup page needs
  `SITE=https://drthyang.com`.
- Copilot settings and API keys saved in the browser at the old address do not move, because a
  browser keeps them for each address: enter them again. A key saved there stays in that browser as
  plain text; to remove it, delete the site data of `drthyang.github.io` in the browser's settings.
- The Copilot's setup guide now always shows the address of the page that is open (the hosted site,
  `localhost` or your own server). One of its lines named the hosted site's old address everywhere.
