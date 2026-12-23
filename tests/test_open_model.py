# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Tsung-Han Yang

"""The table of which model a server folder opens, shared with the browser."""

import json
import unittest

try:
    import web_app.backend.app as backend_app
except ImportError:  # Flask not installed
    backend_app = None

try:
    import generate_open_model_fixture as generator
except ModuleNotFoundError:
    from tests import generate_open_model_fixture as generator


@unittest.skipIf(backend_app is None, "Flask backend not importable")
class OpenModelTableTest(unittest.TestCase):
    def test_committed_table_is_what_the_server_answers(self):
        stale = "open_model_fixture.json is stale: run `python tests/generate_open_model_fixture.py`"
        self.assertEqual(json.loads(generator.OUT.read_text(encoding="utf-8")), generator.build(), stale)


if __name__ == "__main__":
    unittest.main()
