### Local server: which pages it answers, and what the converter writes

- **Another site's page can no longer read your runs through the Flask server.** It accepted calls
  from any web page. A request must now name the server as `localhost`, an IP address or a listed
  name (`Host`), and a call from a page (`Origin`) must come from the server's own page, a page on
  this machine (any port, so the Vite dev server works unchanged) or a listed origin. Anything else
  is a 403 that names the setting.
- **A plot or the app embedded in another site's page stops showing** until that page's origin is in
  `RMC_TOOLKITS_ALLOWED_ORIGINS`. Framing the app from another port of this machine (a notebook)
  needs the same. Links to the app work. Three cases are not covered, for images only (frames, data and
  POSTs are refused): a server that can be reached over plain `http` by a name or network address,
  even if you open it at `localhost` (a container published on the network counts); a page on a
  sibling subdomain, over `https` too (`other.example.org` beside `runs.example.org`); and a browser
  from before 2023, which does not send `Sec-Fetch-Site`.
- **If you open a self-hosted server by a name** (`runs.example.org`, `lab-server`), set
  `RMC_TOOLKITS_ALLOWED_HOSTS` to that name; until then every page is a 403. Opening it as
  `localhost` or by IP address, Docker included, needs nothing. `http://0.0.0.0:5000` is no longer
  answered: open `localhost`, as the start-up line now says. Listening on `0.0.0.0` is unchanged.
- **Behind a proxy that changes `Host` (nginx's default) the page is blank or a 403.** Simplest: let
  the proxy pass `Host` on (`proxy_set_header Host $http_host;`) and list the public name in
  `RMC_TOOLKITS_ALLOWED_HOSTS`. Otherwise list the public address (`https://runs.example.org`) in
  `RMC_TOOLKITS_ALLOWED_ORIGINS` and, if the proxy reaches the server by a name (`rmc-backend`), that
  name in `RMC_TOOLKITS_ALLOWED_HOSTS`.
- A malformed value, `RMC_TOOLKITS_HOST` included, stops the server with one line naming the variable.
- **`POST /api/convert/frac` writes only `Frac*.txt` files.** With `overwrite` it could replace any
  file in the data folder. Another `outputPath` name, a link to another file, or a name that would
  replace `FRAC_A.TXT` on a disk that ignores case, is now a 400. `write_frac_from_rmc6f` in Python is
  unchanged.
- Tests: `tests/test_backend_access.py`.
