### Local server: which pages it answers, and what the converter writes

- **Another site's page can no longer read your runs through the Flask server.** It accepted calls
  from any web page. A request must now name the server as `localhost`, an IP address or a listed
  name (`Host`), and a call from a page (`Origin`) must come from the server's own page, a page on
  this machine (any port, so the Vite dev server works unchanged) or a listed origin. Anything else
  is a 403 that names the setting.
- **A plot or the app embedded in another site's page stops showing** until that page's origin is in
  `RMC_TOOLKITS_ALLOWED_ORIGINS`. Framing the app from another port of this machine (a notebook)
  needs the same. Links to the app work. On a server opened over plain `http` at an address other
  than this machine's, browsers do not mark such requests: images still show there, frames do not.
- **If you open a self-hosted server by a name** (`runs.example.org`, `lab-server`), set
  `RMC_TOOLKITS_ALLOWED_HOSTS` to that name; until then every page is a 403. Opening it as
  `localhost` or by IP address, Docker included, needs nothing.
- **Behind a proxy that changes `Host` (nginx's default) the page is blank** until its public address,
  such as `https://runs.example.org`, is in `RMC_TOOLKITS_ALLOWED_ORIGINS`.
- A malformed value, `RMC_TOOLKITS_HOST` included, stops the server with one line naming the variable.
- **`POST /api/convert/frac` writes only `Frac*.txt` files.** With `overwrite` it could replace any
  file in the data folder. Another `outputPath` name, a link to another file, or a name that would
  replace `FRAC_A.TXT` on a disk that ignores case, is now a 400. `write_frac_from_rmc6f` in Python is
  unchanged.
- Tests: `tests/test_backend_access.py`.
