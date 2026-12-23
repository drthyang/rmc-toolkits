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
import sys
import tempfile
import unittest
from unittest import mock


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
        headers = {"Host": host, **({} if origin is None else {"Origin": origin})}
        return (client or self.client).open(path, headers=headers, **kwargs)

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
        for host in ("localhost", "LOCALHOST:5000", "127.0.0.1:5000", "[::1]:5000", "0.0.0.0:5000",
                     "192.168.1.20:5000", "[fd00::5]:5000"):
            with self.subTest(host=host):
                self.assertEqual(self.get(host=host).status_code, 200)
                self.assertEqual(self.get(host=host, origin=f"http://{host.lower()}").status_code, 200)
        self.assert_refused(
            self.get(host="192.168.1.20:5000", origin="http://192.168.1.21:5000"), "192.168.1.21")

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
            RMC_TOOLKITS_ALLOWED_ORIGINS="https://Pages.example.org:443/, http://10.0.0.7:5173")
        client = module.app.test_client()
        for origin in ("https://pages.example.org", "http://10.0.0.7:5173"):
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

    def test_a_malformed_setting_stops_the_server(self):
        for name, value in (
            ("RMC_TOOLKITS_ALLOWED_HOSTS", "https://runs.example.org"),
            ("RMC_TOOLKITS_ALLOWED_HOSTS", "runs.example.org:5000"),
            ("RMC_TOOLKITS_ALLOWED_HOSTS", "*"),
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

    def test_a_frac_link_to_another_file_does_not_reach_it(self):
        (self.folder / "Frac_link.txt").symlink_to(self.notes)
        self.assertEqual(self.convert("Frac_link.txt").status_code, 400)
        self.assertEqual(self.notes.read_text(encoding="utf-8"), "my notes\n")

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
