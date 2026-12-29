# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Tsung-Han Yang

"""Regenerate the shared table of which ``.rmc6f`` of a server folder is open.

Writes ``web_app/frontend/src/__tests__/fixtures/open_model_fixture.json``:
invented run folders, each with its listing as ``/api/files`` gives it and the
model ``/api/structure`` reads there (``null`` when it answers with an error).
``modelFile.test.js`` must name the same model from the listing alone;
``tests/test_open_model.py`` regenerates the table in memory and fails if the
committed file is stale.

    PYTHONPATH=. python tests/generate_open_model_fixture.py
"""

from __future__ import annotations

import json
import os
from pathlib import Path
import sys
import tempfile
from unittest import mock

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "web_app" / "frontend" / "src" / "__tests__" / "fixtures" / "open_model_fixture.json"

MODEL = """(Version 6f format configuration file)
Number of atoms: 1
Supercell dimensions: 1 1 1
Cell (Ang/deg): 5.0 5.0 5.0 90.0 90.0 90.0
Lattice vectors (Ang):
5.0 0.0 0.0
0.0 5.0 0.0
0.0 0.0 5.0
Atoms:
1 Kr [1] 0.1 0.1 0.1 1 0 0 0
"""
NO_ATOMS = "(Version 6f format configuration file)\nNumber of atoms: 1\n"

# { case: names }; a trailing slash is a sub-folder. `.rmc6f` files hold MODEL
# unless the name is a key of a dict case, whose value is its text.
CASES: dict[str, list[str] | dict[str, str | None]] = {
    "no model": ["box-00.log", "box_FQ1.csv"],
    "empty folder": [],
    "one model, no outputs": ["box.rmc6f"],
    "one model, another run's log": ["box.rmc6f", "other-00.log"],
    "two models, no outputs: first by name": ["beta.rmc6f", "alpha.rmc6f"],
    "two models: the one with a log": ["alpha.rmc6f", "beta.rmc6f", "beta-00.log"],
    "a log counts before a fit": ["alpha.rmc6f", "beta.rmc6f", "alpha_FQ1.csv", "beta-03.log"],
    "a fit counts before a Frac file": ["alpha.rmc6f", "beta.rmc6f", "Frac_coord_alpha.txt", "beta_bragg.csv"],
    "a Frac file alone": ["alpha.rmc6f", "beta.rmc6f", "Frac_coord_beta.txt"],
    "both have logs: first by log name": ["alpha.rmc6f", "beta.rmc6f", "alpha-01.log", "beta-00.log"],
    "a later log of the other run changes nothing": ["a.rmc6f", "b.rmc6f", "a-00.log", "b-00.log", "b-01.log"],
    "every kind of fit": ["a.rmc6f", "b.rmc6f", "b_FT_XFQ1.csv"],
    "transform of the other run's data": ["a.rmc6f", "b.rmc6f", "b_SQ1.csv", "a_unknown.csv"],
    "xPDF of the other run": ["a.rmc6f", "b.rmc6f", "b_PDF1.csv"],
    "partials of the other run": ["a.rmc6f", "b.rmc6f", "b_PDFpartials.csv"],
    "EXAFS of the other run": ["a.rmc6f", "b.rmc6f", "b-EXAFS-Kr_edge_Q_OUTPUT.csv"],
    "partials of a fit are no output": ["a.rmc6f", "b.rmc6f", "b_FQ1partials.csv"],
    "capitals sort first by model name": ["alpha.rmc6f", "Beta.rmc6f"],
    "capitals do not count in an output's name": ["alpha.rmc6f", "Beta.rmc6f", "alpha-00.log", "Beta-00.log"],
    "a log for another spelling": ["Box_a.rmc6f", "cell.rmc6f", "box_a-00.log"],
    "an ending in capitals is no log": ["a.rmc6f", "b.rmc6f", "b-00.LOG"],
    "a name inside the other": ["run.rmc6f", "run_5K.rmc6f", "run_5K-00.log", "run-00.log"],
    "a dash and an underscore": ["run-a.rmc6f", "run_a.rmc6f", "run-a-00.log", "run_a-00.log"],
    "accents": ["zeta.rmc6f", "éta.rmc6f"],
    "numbers sort as text": ["box10.rmc6f", "box9.rmc6f", "box10-00.log", "box9-00.log"],
    "spaces and points": ["box 1.rmc6f", "box.1.rmc6f", "box.1_FQ1.csv"],
    "one digit is no log": ["a.rmc6f", "b.rmc6f", "b-1.log"],
    "sub-folders do not count": ["a.rmc6f", "b.rmc6f", "b-00.log/", "a.rmc6f.d/", "c/"],
    "a sub-folder named as a model": ["b.rmc6f", "a_model/"],
    "an empty model is passed over": {"a.rmc6f": "", "b.rmc6f": MODEL, "a-00.log": ""},
    "only an empty model": {"a.rmc6f": ""},
}
# Where a listing cannot say it: the server passes over a file without an Atoms
# section. The structure answer settles it (serverConfiguration in modelFile.js).
UNLISTED = {
    "a model without atoms is passed over": {"a.rmc6f": NO_ATOMS, "b.rmc6f": MODEL, "a-00.log": ""},
}


def build() -> list[dict]:
    if str(ROOT) not in sys.path:
        sys.path.insert(0, str(ROOT))
    from web_app.backend import app as backend

    rows = []
    with tempfile.TemporaryDirectory() as scratch:
        root = Path(scratch).resolve()
        client = backend.app.test_client()
        with mock.patch.object(backend, "DATA_ROOT", root):
            for index, (case, names) in enumerate({**CASES, **UNLISTED}.items()):
                folder = root / f"case{index}"
                folder.mkdir()
                texts = names if isinstance(names, dict) else dict.fromkeys(names)
                for name, text in texts.items():
                    path = folder / name
                    if name.endswith("/"):
                        path.mkdir()
                    else:
                        default = MODEL if name.endswith(".rmc6f") else "x\n"
                        path.write_text(default if text is None else text, encoding="utf-8")
                    os.utime(path, (1000, 1000))
                listing = client.get("/api/files", query_string={"dir": str(folder)}).get_json()["files"]
                answer = client.get("/api/structure", query_string={"dir": str(folder)})
                rows.append({
                    "case": case,
                    "predictable": case in CASES,
                    "listing": [
                        # A folder's size is null already; its time and the save are the machine's.
                        {key: value for key, value in entry.items() if key != "modelSave"}
                        | {"path": f"/run/{entry['name']}", "modified": 1000} for entry in listing
                    ],
                    "model": Path(answer.get_json()["source"]).name if answer.status_code == 200 else None,
                })
    return rows


def dumps(rows: list[dict]) -> str:
    return "[\n" + ",\n".join(json.dumps(row) for row in rows) + "\n]\n"


if __name__ == "__main__":
    OUT.write_text(dumps(build()), encoding="utf-8")
    print(f"wrote {OUT}")
