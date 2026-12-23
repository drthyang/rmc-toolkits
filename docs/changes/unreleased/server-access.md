### Local server: which pages it answers, and what the converter writes

- **The Flask server answers only its own page, pages on this machine and what you configure.** It
  accepted calls from any web page. Every request's `Host` must now be `localhost`, an IP address or
  a listed name, and its `Origin`, when the browser sends one, the server's own page, a page on this
  machine (any port, so the Vite dev server works unchanged) or a listed origin. Anything else is a
  403 that names the setting.
- **If you open a self-hosted server by a name** (`runs.example.org`, `lab-server`), set
  `RMC_TOOLKITS_ALLOWED_HOSTS` to that name; until then every page is a 403. A front end served from
  another address needs `RMC_TOOLKITS_ALLOWED_ORIGINS`. Opening it as `localhost` or by IP address,
  Docker included, needs nothing. A malformed value stops the server.
- **`POST /api/convert/frac` writes only `Frac*.txt` files.** With `overwrite` it could replace any
  file in the data folder; another `outputPath` name, or a link to another file, is now a 400.
  `write_frac_from_rmc6f` in Python is unchanged.
- Tests: `tests/test_backend_access.py`.
