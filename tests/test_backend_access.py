# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Tsung-Han Yang

"""Which hosts and origins the backend answers, and what the converter may write.

The API has no login, so the server itself must tell its own page (and the
Vite dev server) from any other web page. Two checks are needed: ``Origin``
names the page that sent a cross-site request, and ``Host`` names the server
the browser believes it is talking to, which exposes a foreign name pointed at
this machine (such a page is same-origin, so an origin rule never sees it).
"""

from pathlib import Path
import importlib.util
import os
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

from werkzeug.test import EnvironBuilder, run_wsgi_app
from werkzeug.wrappers import Response


ROOT = Path(__file__).resolve().parents[1]
BACKEND = ROOT / "web_app" / "backend"
if str(BACKEND) not in sys.path:
    sys.path.insert(0, str(BACKEND))

os.environ.setdefault("RMC_TOOLKITS_DATA_ROOT", str(ROOT))
os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "rmc_toolkits_matplotlib"))
Path(os.environ["MPLCONFIGDIR"]).mkdir(parents=True, exist_ok=True)

import app as backend_app  # noqa: E402

RMC6F = """(Version 6f format configuration file)
Number of atoms: 1
Supercell dimensions: 1 1 1
Lattice vectors (Ang):
4.0 0.0 0.0
0.0 4.0 0.0
0.0 0.0 4.0
Atoms:
1 Ga [1] 0.25 0.25 0.25 1 0 0 0
"""


def configured_app(**environ):
    """A second copy of the backend module, imported under ``environ``."""
    spec = importlib.util.spec_from_file_location("backend_app_configured", BACKEND / "app.py")
    module = importlib.util.module_from_spec(spec)
    with mock.patch.dict(os.environ, environ):
        spec.loader.exec_module(module)
    return module


class AccessTests(unittest.TestCase):
    def setUp(self):
        self.client = backend_app.app.test_client()

    def get(self, host="127.0.0.1:5000", origin=None, client=None, path="/api/health", **kwargs):
        # Straight to the app: the test client parses the Host header itself, and newer
        # Pythons raise there on a malformed one, before the app is asked.
        headers = {"Host": host, **({} if origin is None else {"Origin": origin})}
        builder = EnvironBuilder(path, headers=headers, **kwargs)
        self.addCleanup(builder.close)
        app = (client or self.client).application
        return Response(*run_wsgi_app(app, builder.get_environ(), buffered=True))

    def assert_refused(self, response, fragment):
        self.assertEqual(response.status_code, 403, response.get_data(as_text=True))
        self.assertIn(fragment, response.get_json()["error"])
        self.assertNotIn("Access-Control-Allow-Origin", response.headers)

    def test_a_foreign_origin_is_refused(self):
        for origin in (
            "https://evil.example",
            "null",
            "",
            "http://localhost.evil.example",
            "http://localhost:5173.evil.example",
            "http://127.0.0.1.evil.example:5000",
            "http://evil.example/http://localhost:5173",
            "http://localhost:5173\\@evil.example",
            "http://[:::]:5173",
            "http://[",
            "file://localhost",
        ):
            with self.subTest(origin=origin):
                self.assert_refused(self.get(origin=origin), "RMC_TOOLKITS_ALLOWED_ORIGINS")

    def test_a_foreign_preflight_and_post_are_refused(self):
        preflight = self.get(
            origin="https://evil.example", path="/api/convert/frac", method="OPTIONS",
        )
        self.assert_refused(preflight, "evil.example")
        # A "simple" POST is sent without a preflight: hiding the answer is not enough.
        with mock.patch.object(backend_app, "_choose_folder") as chooser:
            posted = self.get(origin="https://evil.example", path="/api/dialog/folder", method="POST")
        self.assert_refused(posted, "evil.example")
        chooser.assert_not_called()

    def test_a_local_page_is_served(self):
        # The Vite dev server (5173) and preview (5174) call the API on another port.
        for origin in (
            "http://localhost:5173",
            "http://127.0.0.1:5174",
            "http://[::1]:5173",
            "http://localhost",
        ):
            with self.subTest(origin=origin):
                response = self.get(host="localhost:5050", origin=origin)
                self.assertEqual(response.status_code, 200)
                self.assertEqual(response.headers["Access-Control-Allow-Origin"], origin)
        preflight = self.client.options(
            "/api/convert/frac",
            headers={
                "Host": "localhost:5050",
                "Origin": "http://localhost:5173",
                "Access-Control-Request-Method": "POST",
                "Access-Control-Request-Headers": "content-type",
            },
        )
        self.assertEqual(preflight.status_code, 200)
        self.assertEqual(preflight.headers["Access-Control-Allow-Origin"], "http://localhost:5173")
        self.assertIn("POST", preflight.headers["Access-Control-Allow-Methods"])
        self.assertIn("content-type", preflight.headers["Access-Control-Allow-Headers"])

    def test_a_foreign_host_name_is_refused(self):
        # A same-origin page under a foreign name: Origin and Host agree, or no Origin is sent.
        self.assert_refused(
            self.get(host="evil.example:5000", origin="http://evil.example:5000"),
            "RMC_TOOLKITS_ALLOWED_HOSTS",
        )
        for host in (
            "evil.example",
            "evil.example:5000",
            "localhost.evil.example:5000",
            "127.0.0.1.evil.example:5000",
            "localhost:5000@evil.example",
            "localhost:5000,evil.example",
            "",
        ):
            for path in ("/api/files", "/", "/api/unknown"):
                with self.subTest(host=host, path=path):
                    self.assert_refused(self.get(host=host, path=path), "RMC_TOOLKITS_ALLOWED_HOSTS")

    def test_localhost_and_ip_addresses_are_served(self):
        # An address in Host cannot be a foreign name pointed here, so Docker or a
        # network bind opened by address needs no configuration.
        for host in ("localhost", "LOCALHOST:5000", "127.0.0.1:5000", "[::1]:5000",
                     "192.168.1.20:5000", "[fd00::5]:5000", "[2001:db8::5]", "[fe80::5]:5000"):
            with self.subTest(host=host):
                self.assertEqual(self.get(host=host).status_code, 200)
                self.assertEqual(self.get(host=host, origin=f"http://{host.lower()}").status_code, 200)
        self.assert_refused(
            self.get(host="192.168.1.20:5000", origin="http://192.168.1.21:5000"), "192.168.1.21")

    def test_other_spellings_of_this_machine_are_refused(self):
        # These reach a server bound to 127.0.0.1 or [::1], but a browser does not treat them
        # as this machine and sends no Sec-Fetch-Site, so a foreign image would be served.
        # Listing or binding to one changes nothing.
        bound = configured_app(RMC_TOOLKITS_HOST="0.0.0.0").app.test_client()
        bound_v6 = configured_app(RMC_TOOLKITS_HOST="::").app.test_client()
        for host in ("0.0.0.0", "0.0.0.1", "[::]", "[0:0::0]", "[::ffff:127.0.0.1]", "[::ffff:7f00:1]",
                     "[::ffff:0:0]", "[::ffff:192.168.1.20]", "[::127.0.0.1]", "[::ffff:0:7f00:1]",
                     "[64:ff9b::7f00:1]", "[64:ff9b:1::7f00:1]", "[2002:7f00:1::]", "[2001:0:7f00:1::]",
                     "0", "127.1", "0x7f.0.0.1", "0x7f000001", "2130706433", "127.0.0.01", "localhost.",
                     "x.localhost", "[::1%lo0]", "[:::]", "[", "[::1", "localhost:0", "localhost:65536"):
            for client in (self.client, bound, bound_v6):
                with self.subTest(host=host):
                    address = host if host.startswith("localhost:") else f"{host}:5000"
                    self.assert_refused(self.get(host=address, client=client), "Open it as localhost")

    def test_a_proxy_with_its_own_upstream_name_needs_both_settings(self):
        both = {"RMC_TOOLKITS_ALLOWED_HOSTS": "rmc-backend",
                "RMC_TOOLKITS_ALLOWED_ORIGINS": "https://runs.example.org"}
        call = {"host": "rmc-backend:5000", "origin": "https://runs.example.org"}
        client = configured_app(**both).app.test_client()
        self.assertEqual(self.get(client=client, **call).status_code, 200)
        for name in both:
            with self.subTest(missing=name):
                client = configured_app(**{**both, name: ""}).app.test_client()
                response = self.get(client=client, **call)
                self.assertEqual(response.status_code, 403)
                self.assertIn(name, response.get_json()["error"])

    def test_a_hosted_name_is_served_once_configured(self):
        hosted = configured_app(RMC_TOOLKITS_ALLOWED_HOSTS="runs.example.org, Lab-Server").app.test_client()
        # Behind a TLS proxy the browser's origin is https and carries no port.
        for host, origin in (
            ("runs.example.org", "https://runs.example.org"),
            ("runs.example.org:443", "https://runs.example.org"),
            ("lab-server:5000", "http://lab-server:5000"),
        ):
            with self.subTest(host=host):
                self.assertEqual(self.get(host=host, client=hosted).status_code, 200)
                self.assertEqual(self.get(host=host, origin=origin, client=hosted).status_code, 200)
        self.assertEqual(self.get(client=hosted).status_code, 200)  # localhost still works
        self.assert_refused(self.get(host="sub.runs.example.org", client=hosted), "sub.runs.example.org")
        self.assert_refused(
            self.get(host="lab-server:5000", origin="http://lab-server:8000", client=hosted), "8000")

    def test_a_configured_origin_is_served(self):
        module = configured_app(
            RMC_TOOLKITS_ALLOWED_ORIGINS="https://Pages.example.org:443/, http://10.0.0.7:5173,"
            "https://zero.example.org:00443,http://zero.example.org:0080,http://zero.example.org:08080,"
            "https://[2001:DB8:0:0::1]:8443")
        client = module.app.test_client()
        for origin in ("https://pages.example.org", "http://10.0.0.7:5173", "https://zero.example.org",
                       "http://zero.example.org", "http://zero.example.org:8080",
                       "https://[2001:db8::1]:8443"):
            with self.subTest(origin=origin):
                response = self.get(origin=origin, client=client)
                self.assertEqual(response.status_code, 200)
                self.assertEqual(response.headers["Access-Control-Allow-Origin"], origin)
        for origin in ("http://pages.example.org", "https://pagesXexample.org",
                       "https://pages.example.org.evil.example", "http://10.0.0.7:51730"):
            with self.subTest(origin=origin):
                self.assert_refused(self.get(origin=origin, client=client), origin)

    def test_the_bind_name_counts_as_configured(self):
        client = configured_app(RMC_TOOLKITS_HOST="lab-server").app.test_client()
        self.assertEqual(self.get(host="lab-server:5000", client=client).status_code, 200)

    def fetch(self, site, mode="no-cors", dest="image", client=None, **headers):
        """A request as a browser labels it (Fetch Metadata), sent without an Origin."""
        return (client or self.client).get("/api/health", headers={
            "Host": "127.0.0.1:5000", "Sec-Fetch-Site": site, "Sec-Fetch-Mode": mode,
            "Sec-Fetch-Dest": dest, **headers})

    def test_a_foreign_page_cannot_embed_without_an_origin(self):
        # Images, scripts, frames and downloads of another site carry no Origin header.
        for mode, dest in (("no-cors", "image"), ("no-cors", "script"), ("navigate", "iframe"),
                           ("navigate", "embed"), ("navigate", ""), ("cors", "document")):
            for referer in ({}, {"Referer": "https://evil.example/"}, {"Referer": "not a url"},
                            {"Referer": "https://evil.example/http://localhost:5173/"},
                            {"Referer": "http://[:::]/"}, {"Referer": "http://["},
                            {"Referer": "http://localhost:5173@evil.example/"}):
                with self.subTest(mode=mode, dest=dest, **referer):
                    self.assert_refused(
                        self.fetch("cross-site", mode, dest, **referer), "RMC_TOOLKITS_ALLOWED_ORIGINS")

    def test_links_own_requests_and_plain_clients_are_served(self):
        for site, mode, dest in (
            ("cross-site", "navigate", "document"),  # a link on another site opens the app
            ("none", "navigate", "document"),        # typed, or a bookmark
            ("same-origin", "cors", "empty"),
            ("same-site", "no-cors", "image"),       # another port of localhost
        ):
            with self.subTest(site=site, mode=mode, dest=dest):
                self.assertEqual(self.fetch(site, mode, dest).status_code, 200)
        self.assertEqual(self.get().status_code, 200)  # curl, scripts, old browsers: no header

    def test_an_allowed_page_may_embed(self):
        configured = configured_app(
            RMC_TOOLKITS_ALLOWED_ORIGINS="https://pages.example.org").app.test_client()
        listed = {"Referer": "https://pages.example.org/report?x=1"}
        self.assertEqual(self.fetch("cross-site", client=configured, **listed).status_code, 200)
        self.assertEqual(
            self.fetch("cross-site", "navigate", "iframe", client=configured, **listed).status_code, 200)
        self.assert_refused(self.fetch("cross-site", **listed), "RMC_TOOLKITS_ALLOWED_ORIGINS")
        # localhost and 127.0.0.1 are two sites to a browser, but one machine.
        local = {"Referer": "http://localhost:5173/"}
        self.assertEqual(self.fetch("cross-site", **local).status_code, 200)
        # A configured page's scripted call is cross-site too, and says so in Origin.
        self.assertEqual(self.fetch(
            "cross-site", "cors", "empty", client=configured, Origin="https://pages.example.org",
        ).status_code, 200)

    def test_only_own_and_configured_pages_may_frame_the_app(self):
        configured = configured_app(
            RMC_TOOLKITS_ALLOWED_ORIGINS="https://Pages.example.org:443/, http://10.0.0.7:5173")
        for module, policy in (
            (backend_app, "frame-ancestors 'self'"),
            (configured, "frame-ancestors 'self' https://pages.example.org http://10.0.0.7:5173"),
        ):
            for path in ("/", "/api/health", "/api/unknown"):
                with self.subTest(policy=policy, path=path):
                    response = self.get(path=path, client=module.app.test_client())
                    self.addCleanup(response.close)
                    self.assertEqual(response.headers.getlist("Content-Security-Policy"), [policy])

    def test_a_malformed_setting_is_one_line_and_exit_2(self):
        for name, value in (("RMC_TOOLKITS_ALLOWED_HOSTS", "https://x"), ("RMC_TOOLKITS_HOST", "*"),
                            ("RMC_TOOLKITS_ALLOWED_ORIGINS", "https://x.example:99999"),
                            ("PORT", "abc")):
            with self.subTest(name=name):
                run = subprocess.run(
                    [sys.executable, str(BACKEND / "app.py")], env={**os.environ, name: value},
                    capture_output=True, text=True, timeout=30)
                self.assertEqual(run.returncode, 2, run.stderr)
                self.assertEqual(len(run.stderr.strip().splitlines()), 1, run.stderr)
                self.assertIn(f"rmc-toolkits backend: error: {name} must", run.stderr)

    def test_a_malformed_setting_stops_the_server(self):
        for name, value in (
            ("RMC_TOOLKITS_ALLOWED_HOSTS", "https://runs.example.org"),
            ("RMC_TOOLKITS_ALLOWED_HOSTS", "runs.example.org:5000"),
            ("RMC_TOOLKITS_ALLOWED_HOSTS", "*"),
            ("RMC_TOOLKITS_ALLOWED_HOSTS", ".example.org"),
            ("RMC_TOOLKITS_ALLOWED_HOSTS", "runs.example.org."),
            ("RMC_TOOLKITS_ALLOWED_ORIGINS", "https://.example.org"),
            ("RMC_TOOLKITS_ALLOWED_ORIGINS", "https://runs.example.org:99999"),
            ("RMC_TOOLKITS_ALLOWED_ORIGINS", "https://runs.example.org:0"),
            ("RMC_TOOLKITS_ALLOWED_ORIGINS", "https://runs.example.org:"),
            ("RMC_TOOLKITS_ALLOWED_ORIGINS", "https://runs.example.org////"),
            ("RMC_TOOLKITS_ALLOWED_ORIGINS", "https://runs.example.org/?"),
            ("RMC_TOOLKITS_ALLOWED_ORIGINS", "https://[:::]"),
            ("RMC_TOOLKITS_ALLOWED_ORIGINS", "https://999.1.1.1"),
            ("RMC_TOOLKITS_ALLOWED_ORIGINS", "http://0.0.0.0:5173"),
            ("RMC_TOOLKITS_ALLOWED_HOSTS", "0.0.0.0"),
            ("RMC_TOOLKITS_ALLOWED_HOSTS", "999.1.1.1"),
            ("RMC_TOOLKITS_HOST", "999.1.1.1"),
            ("RMC_TOOLKITS_HOST", "[::1]"),
            ("RMC_TOOLKITS_HOST", "::ffff:127.0.0.1"),
            ("RMC_TOOLKITS_HOST", "a.example,b.example"),
            ("RMC_TOOLKITS_HOST", "*"),
            ("RMC_TOOLKITS_HOST", "https://a.example"),
            ("RMC_TOOLKITS_HOST", "a.example:5000"),
            ("RMC_TOOLKITS_ALLOWED_ORIGINS", "runs.example.org"),
            ("RMC_TOOLKITS_ALLOWED_ORIGINS", "https://runs.example.org/app"),
            ("RMC_TOOLKITS_ALLOWED_ORIGINS", "*"),
        ):
            with self.subTest(name=name, value=value):
                with self.assertRaisesRegex(ValueError, name):
                    configured_app(**{name: value})


class ConverterOutputTests(unittest.TestCase):
    def setUp(self):
        self.client = backend_app.app.test_client()
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.folder = Path(scratch.name).resolve()
        (self.folder / "run.rmc6f").write_text(RMC6F, encoding="utf-8")
        self.notes = self.folder / "notes.md"
        self.notes.write_text("my notes\n", encoding="utf-8")
        for patcher in (
            mock.patch.object(backend_app, "DATA_ROOT", self.folder),
            mock.patch.object(backend_app, "SELECTED_DATA_ROOTS", set()),
        ):
            patcher.start()
            self.addCleanup(patcher.stop)

    def convert(self, output=None):
        payload = {"path": "run.rmc6f", "overwrite": True}
        return self.client.post(
            "/api/convert/frac", json=payload if output is None else {**payload, "outputPath": output})

    def test_only_frac_text_files_are_written(self):
        before = sorted(self.folder.rglob("*"))
        for output in ("notes.md", "new.txt", "Frac_coord.txt.md", "Frac_coord.csv", "Frac_x.txt/notes.md",
                       "sub/xFrac.txt"):
            with self.subTest(output=output):
                response = self.convert(output)
                self.assertEqual(response.status_code, 400, response.get_data(as_text=True))
                self.assertIn("Frac*.txt", response.get_json()["error"])
        self.assertEqual(self.notes.read_text(encoding="utf-8"), "my notes\n")
        self.assertEqual(sorted(self.folder.rglob("*")), before)

    def test_the_requested_name_itself_must_match(self):
        # Even where the disk ignores case and would open Frac_a.txt for it.
        (self.folder / "Frac_a.txt").write_text("old\n", encoding="utf-8")
        self.assertEqual(self.convert("frac_a.txt").status_code, 400)
        self.assertEqual((self.folder / "Frac_a.txt").read_text(encoding="utf-8"), "old\n")

    def test_a_frac_link_to_another_file_does_not_reach_it(self):
        (self.folder / "Frac_link.txt").symlink_to(self.notes)
        self.assertEqual(self.convert("Frac_link.txt").status_code, 400)
        self.assertEqual(self.notes.read_text(encoding="utf-8"), "my notes\n")

    def test_a_file_differing_only_in_case_is_not_replaced(self):
        # A case-insensitive disk (macOS, Windows) opens FRAC_NOTES.TXT as Frac_notes.txt.
        for name, output in (("FRAC_NOTES.TXT", "Frac_notes.txt"), ("FRAC_COORD_RUN.TXT", None)):
            with self.subTest(output=output):
                kept = self.folder / name
                kept.write_text("my notes\n", encoding="utf-8")
                if not (self.folder / name.lower()).exists():
                    self.skipTest("this disk is case-sensitive: the two names are two files")
                response = self.convert(output)
                self.assertEqual(response.status_code, 400, response.get_data(as_text=True))
                self.assertIn(name, response.get_json()["error"])
                self.assertEqual(kept.read_text(encoding="utf-8"), "my notes\n")

    def test_an_output_outside_the_data_folder_is_refused(self):
        with tempfile.TemporaryDirectory() as raw:
            outside = Path(raw).resolve()
            (self.folder / "link").symlink_to(outside, target_is_directory=True)
            for output in (str(outside / "Frac_x.txt"), f"../{outside.name}/Frac_x.txt",
                           "link/Frac_x.txt"):
                with self.subTest(output=output):
                    response = self.convert(output)
                    self.assertEqual(response.status_code, 403, response.get_data(as_text=True))
                    self.assertEqual(list(outside.iterdir()), [])

    def test_the_default_and_a_named_frac_file_are_written(self):
        for output, name in ((None, "Frac_coord_run.txt"), ("Frac.txt", "Frac.txt"),
                             ("sub/Frac_300K.txt", "Frac_300K.txt")):
            with self.subTest(output=output):
                response = self.convert(output)
                self.assertEqual(response.status_code, 200, response.get_data(as_text=True))
                self.assertEqual(response.get_json()["name"], name)
                self.assertTrue(Path(response.get_json()["path"]).is_file())


if __name__ == "__main__":
    unittest.main()
