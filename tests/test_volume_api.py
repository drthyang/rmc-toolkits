# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Tsung-Han Yang

"""GET /api/volume hands out a run's 3D volume pairs and nothing else.

The files here are invented: the route looks at the name, the place, the kind
of file and its first eight bytes, never at the volume inside.
"""

import os
from pathlib import Path
import socket
import sys
import tempfile
import threading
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

SIGNATURE = b"\x89HDF\r\n\x1a\n"
DATA = SIGNATURE + b"MEASURED " * 300_000  # 2.7 MB: more than two blocks
CALC = SIGNATURE + b"calculated " * 10
RMC6F = "(Version 6f format configuration file)\nAtoms:\n1 Ga [1] 0.25 0.25 0.25 1 0 0 0\n"


class VolumeRouteTests(unittest.TestCase):
    def setUp(self):
        backend_app.app.config.update(TESTING=True)
        self.client = backend_app.app.test_client()
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.base = Path(folder.name).resolve()
        self.root = self.base / "root"
        self.run_dir = self.root / "run"
        (self.run_dir / "inputs").mkdir(parents=True)
        self.outside = self.base / "outside"
        self.outside.mkdir()
        patch = mock.patch.multiple(backend_app, DATA_ROOT=self.root, SELECTED_DATA_ROOTS=set())
        patch.start()
        self.addCleanup(patch.stop)
        self.pair(self.run_dir / "inputs")

    def pair(self, folder, stem="v", suffix=".h5"):
        (folder / f"{stem}{suffix}").write_bytes(DATA)
        (folder / f"{stem}_calc.h5").write_bytes(CALC)

    def ask(self, data=None, part=None, directory="run", **kwargs):
        query = {"dir": directory, "data": data, "part": part}
        response = self.client.get(
            "/api/volume", query_string={k: v for k, v in query.items() if v is not None}, **kwargs
        )
        self.addCleanup(response.close)
        return response

    def assert_refused(self, response, status, *fragments):
        self.assertEqual(response.status_code, status, response.get_data()[:200])
        sentence = response.get_json()["error"]
        for fragment in fragments:
            self.assertIn(fragment, sentence)
        self.assertNotIn(str(self.base), sentence)
        self.assertNotIn(b"MEASURED", response.get_data())
        self.assertNotIn(b"secret", response.get_data())

    # --- what it hands out

    def test_the_two_files_come_whole(self):
        for part, known in (("data", DATA), ("calc", CALC)):
            response = self.ask("inputs/v.h5", part)
            self.assertEqual((response.status_code, response.mimetype), (200, "application/octet-stream"))
            self.assertEqual(response.headers["Content-Length"], str(len(known)))
            self.assertEqual(response.headers["Cache-Control"], "no-store")
            self.assertEqual(response.get_data(), known)

    def test_every_extension_of_a_data_file(self):
        for suffix in (".hdf5", ".nx", ".H5"):
            self.pair(self.run_dir, f"w{suffix[1:]}", suffix)
            self.assertEqual(self.ask(f"w{suffix[1:]}{suffix}", "calc").get_data(), CALC)

    def test_a_data_file_whose_own_name_ends_in_calc(self):
        self.pair(self.run_dir, "observed_calc")
        for part, known in (("data", DATA), ("calc", CALC)):
            self.assertEqual(self.ask("observed_calc.h5", part).get_data(), known)

    def test_the_control_file_and_the_names_of_the_folder_itself(self):
        (self.run_dir / "a.rmc6f").write_text(RMC6F)
        (self.run_dir / "a.dat").write_bytes(b"\xef\xbb\xbfTITLE :: box\r\nLOG\x0b::\n")
        (self.run_dir / "chi2.dat").write_text("1 2\n")
        (self.run_dir / "t.dat").write_text("1 1\n")
        (self.run_dir / "t_calc.dat").write_text("1 1\n")
        (self.run_dir / "folder.h5").mkdir()
        self.pair(self.run_dir, "x")
        answer = self.ask()
        self.assertEqual(answer.status_code, 200)
        self.assertEqual(answer.get_json(), {
            "control": {"name": "a.dat", "text": "\ufeffTITLE :: box\r\nLOG\x0b::\n", "problem": None},
            "files": ["t.dat", "t_calc.dat", "x.h5", "x_calc.h5"],
        })

    def test_a_control_file_too_large_to_be_one_is_not_cut_off(self):
        (self.run_dir / "a.rmc6f").write_text(RMC6F)
        (self.run_dir / "a.dat").write_bytes(b"x" * 1_000_001)
        control = self.ask().get_json()["control"]
        self.assertEqual((control["name"], control["text"]), ("a.dat", None))
        self.assertIn("1 MB", control["problem"])

    def test_without_a_model_or_its_control_file(self):
        self.assertEqual(self.ask().get_json(), {"control": None, "files": []})
        (self.run_dir / "a.rmc6f").write_text(RMC6F)
        (self.run_dir / "other.dat").write_text("LOGARITHMIC ::\n")
        self.assertIsNone(self.ask().get_json()["control"])

    def test_a_control_file_that_is_a_link_out_of_the_roots_is_not_read(self):
        (self.outside / "a.dat").write_text("secret")
        (self.run_dir / "a.rmc6f").write_text(RMC6F)
        (self.run_dir / "a.dat").symlink_to(self.outside / "a.dat")
        answer = self.ask()
        self.assertIsNone(answer.get_json()["control"])
        self.assertNotIn(b"secret", answer.get_data())

    # --- what it refuses

    def test_a_file_that_is_no_volume_pair(self):
        (self.run_dir / "notes.txt").write_text("secret")
        (self.run_dir / "alone.h5").write_bytes(SIGNATURE + b"secret")
        (self.run_dir / "fake.h5").write_text("secret, no HDF5")
        (self.run_dir / "fake_calc.h5").write_bytes(CALC)
        (self.run_dir / "half.h5").write_bytes(DATA)
        (self.run_dir / "half_calc.h5").write_text("secret, no HDF5")
        self.pair(self.run_dir, "other", ".mat")
        for part in ("data", "calc"):
            self.assert_refused(self.ask("notes.txt", part), 400, "notes.txt")
            self.assert_refused(self.ask("other.mat", part), 400, "other.mat")
            self.assert_refused(self.ask("alone.h5", part), 404, "alone_calc.h5")
            self.assert_refused(self.ask("fake.h5", part), 400, "fake.h5")
            self.assert_refused(self.ask("half.h5", part), 400, "half_calc.h5")
            self.assert_refused(self.ask("none.h5", part), 404, "none.h5")
            self.assert_refused(self.ask("inputs/v_calc.h5", part), 404, "v_calc_calc.h5")
            self.assert_refused(self.ask("inputs", part), 400)
            self.assert_refused(self.ask("", part), 400)
        for part in (None, "", "control", "../v"):
            self.assert_refused(self.ask("inputs/v.h5", part), 400, "part")

    def test_a_path_out_of_the_roots(self):
        self.pair(self.outside)
        for name in ("../../outside/v.h5", "inputs/../../../outside/v.h5"):
            self.assert_refused(self.ask(name, "data"), 403)
        self.assert_refused(self.ask("v.h5", "data", directory=str(self.outside)), 403)
        self.assert_refused(self.ask(directory="../outside"), 403)
        self.assert_refused(self.ask(directory="../missing"), 403)

    def test_a_name_outside_the_roots_is_refused_alike_whether_it_exists_or_not(self):
        self.pair(self.outside)
        (self.outside / "folder.h5").mkdir()
        (self.outside / "loop.h5").symlink_to(self.outside / "loop.h5")
        (self.run_dir / "away").symlink_to(self.outside)
        for start in ("../../outside", "away"):
            answers = {
                (answer.status_code, answer.get_json()["error"].replace(name, "NAME"))
                for name in ("v.h5", "absent.h5", "folder.h5", "deep/er.h5", "loop.h5", "loop.h5/er.h5")
                for answer in [self.ask(f"{start}/{name}", "data")]
            }
            self.assertEqual(len(answers), 1, answers)
            self.assertEqual({status for status, _ in answers}, {403})
        for directory in ("../outside/loop.h5", "run/away/loop.h5"):
            self.assert_refused(self.ask(directory=directory), 403)
        (self.run_dir / "round.h5").symlink_to(self.run_dir / "round.h5")
        self.assert_refused(self.ask("round.h5", "data"), 404)
        self.assert_refused(self.ask(directory="run/round.h5"), 404)

    def test_dots_that_stay_inside_the_roots(self):
        self.pair(self.root / "run", "x")
        self.assertEqual(self.ask("../run/./x.h5", "calc").get_data(), CALC)
        self.assertEqual(self.ask("x.h5", "calc", directory="run/inputs/..").get_data(), CALC)

    def test_names_that_are_not_a_path_below_the_folder(self):
        inside = str(self.run_dir / "inputs" / "v.h5")
        for name in (inside, "~/v.h5", "inputs\\v.h5", "inputs/v\0.h5", "v" * 5000 + ".h5"):
            self.assert_refused(self.ask(name, "data"), 400)
        self.assert_refused(self.ask("inputs/" + "v" * 300 + ".h5", "data"), 404)
        self.assert_refused(self.ask(directory="run\0"), 400)
        self.assert_refused(self.ask(directory="r" * 5000), 404)
        self.assert_refused(self.ask(directory="nowhere"), 404)
        self.assert_refused(self.ask(directory="run/inputs/v.h5"), 404)

    def test_a_link_is_followed_only_inside_the_roots(self):
        self.pair(self.outside)
        self.pair(self.root, "real")
        for stem, folder in (("in", self.root), ("out", self.outside)):
            real = "real" if stem == "in" else "v"
            (self.run_dir / f"{stem}.h5").symlink_to(folder / f"{real}.h5")
            (self.run_dir / f"{stem}_calc.h5").symlink_to(folder / f"{real}_calc.h5")
        self.assertEqual(self.ask("in.h5", "data").get_data(), DATA)
        self.assert_refused(self.ask("out.h5", "data"), 403)
        # One half inside, the other a link out.
        (self.run_dir / "mix.h5").write_bytes(DATA)
        (self.run_dir / "mix_calc.h5").symlink_to(self.outside / "v_calc.h5")
        for part in ("data", "calc"):
            self.assert_refused(self.ask("mix.h5", part), 403)
        (self.run_dir / "away").symlink_to(self.outside)
        self.assert_refused(self.ask("away/v.h5", "data"), 403)

    def test_a_system_that_cannot_open_step_by_step_keeps_the_same_rules(self):
        self.pair(self.outside)
        self.pair(self.root, "real")
        for part, end in (("data", ""), ("calc", "_calc")):
            (self.run_dir / f"in{end}.h5").symlink_to(self.root / f"real{end}.h5")
            (self.run_dir / f"out{end}.h5").symlink_to(self.outside / f"v{end}.h5")
        (self.run_dir / "dir.h5").mkdir()
        with mock.patch.object(backend_app, "OPENS_STEP_BY_STEP", False):
            for name in ("inputs/v.h5", "in.h5"):
                self.assertEqual(self.ask(name, "calc").get_data(), CALC)
            self.assert_refused(self.ask("out.h5", "data"), 403)
            self.assert_refused(self.ask("../../outside/none.h5", "data"), 403)
            self.assert_refused(self.ask("none.h5", "data"), 404)
            self.assert_refused(self.ask("dir.h5", "data"), 400, "not a file")

            # A link put there just before the file is opened: the second look sees it.
            target = self.run_dir / "inputs" / "v.h5"
            real_open = os.open

            def swap_then_open(path, *args, **kwargs):
                if str(path).endswith("v.h5") and not target.is_symlink():
                    target.unlink()
                    target.symlink_to(self.outside / "v.h5")
                return real_open(path, *args, **kwargs)

            with mock.patch.object(backend_app.os, "open", swap_then_open):
                self.assert_refused(self.ask("inputs/v.h5", "data"), 403)

    def test_a_link_to_the_data_folder_itself(self):
        (self.run_dir / "root.h5").symlink_to(self.root)
        self.assert_refused(self.ask("root.h5", "data"), 400, "not a file")

    def test_a_link_swapped_in_after_the_look_at_the_name(self):
        """The file that was opened is the one that is checked and sent."""
        self.pair(self.outside)
        (self.outside / "v.h5").write_bytes(SIGNATURE + b"secret")
        target = self.run_dir / "inputs" / "v.h5"
        real_open = os.open

        def swap_then_open(path, *args, **kwargs):
            if str(path).endswith("v.h5") and not target.is_symlink():
                target.unlink()
                target.symlink_to(self.outside / "v.h5")
            return real_open(path, *args, **kwargs)

        with mock.patch.object(backend_app.os, "open", swap_then_open):
            self.assert_refused(self.ask("inputs/v.h5", "data"), 404)
        self.assertTrue(target.is_symlink())

        # Swapped back before the place is checked: what was opened is another file than the one there.
        target.unlink()
        target.write_bytes(DATA)

        def swap_open_restore(path, *args, **kwargs):
            if not str(path).endswith("v.h5"):
                return real_open(path, *args, **kwargs)
            kept = target.with_name("kept")
            target.rename(kept)
            target.symlink_to(self.outside / "v.h5")
            descriptor = real_open(path, *args, **kwargs)
            target.unlink()
            kept.rename(target)
            return descriptor

        with mock.patch.object(backend_app.os, "open", swap_open_restore):
            self.assert_refused(self.ask("inputs/v.h5", "data"), 404)

    def swapped_at_every_step(self, target, away, ask):
        """The answers of ``ask()`` while ``target`` is a link to ``away`` during any one or two
        stretches of the calls that touch the disk, and the real one otherwise."""
        kept = target.with_name("kept")

        def turn(outwards):
            if outwards and not target.is_symlink():
                target.rename(kept)
                target.symlink_to(away)
            elif not outwards and target.is_symlink():
                target.unlink()
                kept.rename(target)

        steps = range(11)
        stretches = [(a, b, b, b) for a in steps for b in steps if a < b]
        stretches += [(a, b, c, d) for a in steps for b in steps for c in steps for d in steps if a < b < c < d]
        calls = [0]
        now = [None]

        def around(real):
            def call(*args, **kwargs):
                if now[0] is not None:
                    a, b, c, d = now[0]
                    now[0] = None  # turning the link touches the disk too
                    turn(a <= calls[0] < b or c <= calls[0] < d)
                    calls[0] += 1
                    now[0] = (a, b, c, d)
                return real(*args, **kwargs)
            return call

        with mock.patch.multiple(
            backend_app.os, open=around(os.open), stat=around(os.stat), scandir=around(os.scandir), listdir=around(os.listdir)
        ), mock.patch.object(backend_app, "_resolve_inside_root", around(backend_app._resolve_inside_root)):
            for stretch in stretches:
                calls[0], now[0] = 0, stretch
                answer = ask()
                now[0] = None
                turn(False)
                yield stretch, answer

    @unittest.skipUnless(backend_app.OPENS_STEP_BY_STEP, "this system cannot open a path step by step")
    def test_links_swapped_at_every_step_never_let_a_file_out(self):
        self.pair(self.outside)
        (self.outside / "v.h5").write_bytes(SIGNATURE + b"secret")
        (self.run_dir / "inputs" / "v.h5").write_bytes(SIGNATURE + b"inside")
        given = set()
        for target, away in ((self.run_dir / "inputs" / "v.h5", self.outside / "v.h5"), (self.run_dir / "inputs", self.outside)):
            for stretch, answer in self.swapped_at_every_step(target, away, lambda: self.ask("inputs/v.h5", "data")):
                self.assertNotIn(b"secret", answer.get_data(), (target.name, stretch))
                given.add(answer.status_code)
        self.assertLessEqual(given, {200, 400, 403, 404})
        self.assertIn(200, given)

    @unittest.skipUnless(backend_app.OPENS_STEP_BY_STEP, "this system cannot open a path step by step")
    def test_a_folder_swapped_at_every_step_never_lets_a_name_out(self):
        for name in ("secret.h5", "secret.dat", "secret_calc.dat"):
            (self.outside / name).write_text("")
        (self.run_dir / "x.h5").write_bytes(DATA)
        given = set()
        for stretch, answer in self.swapped_at_every_step(self.run_dir, self.outside, self.ask):
            self.assertNotIn(b"secret", answer.get_data(), stretch)
            given.add((answer.status_code, *answer.get_json().get("files", ())))
        self.assertLessEqual({status for status, *_ in given}, {200, 403, 404})
        self.assertIn((200, "x.h5"), given)

    @unittest.skipIf(not hasattr(os, "geteuid") or os.geteuid() == 0, "needs a user whom file modes stop")
    def test_a_folder_on_the_way_that_may_be_searched_but_not_listed(self):
        above = self.root / "above"
        (above / "deep").mkdir(parents=True)
        self.pair(above / "deep")
        above.chmod(0o311)
        self.addCleanup(above.chmod, 0o755)
        self.assertEqual(self.ask(directory="above/deep").get_json()["files"], ["v.h5", "v_calc.h5"])
        for part, known in (("data", DATA), ("calc", CALC)):
            self.assertEqual(self.ask("v.h5", part, directory="above/deep").get_data(), known)

    @unittest.skipUnless(hasattr(os, "mkfifo"), "needs named pipes")
    def test_a_pipe_a_socket_or_a_folder_is_refused_at_once(self):
        for stem in ("pipe", "dir", "sock"):
            (self.run_dir / f"{stem}_calc.h5").write_bytes(CALC)
        os.mkfifo(self.run_dir / "pipe.h5")
        (self.run_dir / "dir.h5").mkdir()
        previous = os.getcwd()
        os.chdir(self.run_dir)  # a socket's path must be short
        self.addCleanup(os.chdir, previous)
        with socket.socket(socket.AF_UNIX) as listener:
            listener.bind("sock.h5")
            os.chdir(previous)
            answers = {}

            def ask_all():
                for stem in ("pipe", "dir", "sock"):
                    answers[stem] = self.ask(f"{stem}.h5", "data")

            worker = threading.Thread(target=ask_all, daemon=True)
            worker.start()
            worker.join(5)
        self.assertEqual(sorted(answers), ["dir", "pipe", "sock"], "a request is still waiting")
        for answer in answers.values():
            self.assert_refused(answer, 400, "not a file")

    def test_a_name_in_other_capitals(self):
        """The disk decides, as it does for RMCProfile."""
        same_file = (self.run_dir / "INPUTS" / "V.H5").exists()
        answer = self.ask("INPUTS/V.H5", "calc")
        if same_file:
            self.assertEqual(answer.get_data(), CALC)
        else:
            self.assert_refused(answer, 404)

    def test_the_rule_for_pages_of_other_sites_holds_here_too(self):
        for headers in ({"Origin": "https://evil.example"}, {"Sec-Fetch-Site": "cross-site"}, {"Host": "evil.example"}):
            for query in ({}, {"data": "inputs/v.h5", "part": "data"}):
                self.assert_refused(self.ask(**query, headers=headers), 403)

    def test_only_reading(self):
        for method in ("post", "put", "delete"):
            self.assertEqual(getattr(self.client, method)("/api/volume?dir=run").status_code, 405)

    # --- a file that changes while it is sent

    def test_a_file_that_changes_is_never_sent_to_the_end(self):
        path = self.run_dir / "inputs" / "v.h5"
        for change in ("grown", "rewritten", "cut"):
            with self.subTest(change=change):
                path.write_bytes(DATA)
                os.utime(path, ns=(10**18, 10**18))
                response = self.ask("inputs/v.h5", "data", buffered=False)
                blocks = response.iter_encoded()
                got = [next(blocks)]
                if change == "cut":
                    os.truncate(path, 100)
                else:
                    with open(path, "ab" if change == "grown" else "r+b") as handle:
                        handle.write(b"new")
                with self.assertRaises(backend_app.SourceChangedError):
                    got.extend(blocks)
                self.assertLess(sum(map(len, got)), int(response.headers["Content-Length"]))

    def test_a_save_renamed_over_it_leaves_the_old_file_whole(self):
        path = self.run_dir / "inputs" / "v.h5"
        response = self.ask("inputs/v.h5", "data", buffered=False)
        blocks = response.iter_encoded()
        got = [next(blocks)]
        new = path.with_name("v.h5.tmp")
        new.write_bytes(SIGNATURE + b"new")
        os.replace(new, path)
        got.extend(blocks)
        self.assertEqual(b"".join(got), DATA)

    def test_no_file_stays_open(self):
        opened = []
        real_open = os.open

        def note(*args, **kwargs):
            opened.append(real_open(*args, **kwargs))
            return opened[-1]

        with mock.patch.object(backend_app.os, "open", note):
            self.ask("inputs/v.h5", "data").close()
            self.client.head("/api/volume?dir=run&data=inputs/v.h5&part=data").close()
            (self.run_dir / "inputs" / "v_calc.h5").write_text("no HDF5")
            self.ask("inputs/v.h5", "data").close()
        self.assertGreaterEqual(len(opened), 5)
        for descriptor in opened:
            with self.assertRaises(OSError):
                os.fstat(descriptor)


if __name__ == "__main__":
    unittest.main()
