"""Plan 4.3: the HTTPS proxy with a login, its user list, and who can reach the interface.

The proxy itself is tried in docker-validation, with the real containers.
"""

from __future__ import annotations

import os
import re
import runpy
import stat
import subprocess
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
HASH = "$2a$14$" + "A" * 53


class UserListTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.folder = Path(temp.name) / "proxy"
        self.seen = Path(temp.name) / "seen"
        # Stands in for caddy: records its arguments and what it is given to hash.
        self.caddy = Path(temp.name) / "caddy"
        self._caddy(HASH)

    def _caddy(self, answer):
        self.caddy.write_text(f"#!/bin/bash\n{{ echo \"args: $*\"; cat; }} >> '{self.seen}'\necho '{answer}'\n", encoding="utf-8")
        self.caddy.chmod(0o755)

    def _run(self, *arguments, password=None):
        return subprocess.run(
            [str(ROOT / "scripts" / "proxy_user.sh"), *arguments], input=password or "", capture_output=True, text=True,
            env={**os.environ, "PARAFISH_CADDY": str(self.caddy), "HOST_PROXY_DIR": str(self.folder)},
        )

    def _users(self):
        return (self.folder / "users").read_text(encoding="utf-8")

    def test_add_change_and_remove(self):
        self.assertEqual(self._run("add", "filipe", password="a long password\n").returncode, 0)
        self.assertEqual(self._run("add", "filipe.n", password="another password\n").returncode, 0)
        self.assertEqual(self._users(), f"filipe {HASH}\nfilipe.n {HASH}\n")
        other = HASH.replace("A", "B")
        self._caddy(other)
        self._run("add", "filipe", password="a new long password\n")
        self.assertEqual(self._users(), f"filipe.n {HASH}\nfilipe {other}\n")
        self.assertEqual(self._run("list").stdout.split(), ["filipe.n", "filipe"])
        self.assertEqual(self._run("remove", "filipe").returncode, 0)
        self.assertEqual(self._run("list").stdout.split(), ["filipe.n"])
        self.assertNotEqual(self._run("remove", "filipe").returncode, 0)

    def test_the_password_is_not_an_argument_and_the_files_are_private(self):
        result = self._run("add", "filipe", password="a long password\n")
        self.assertEqual(self.seen.read_text(encoding="utf-8"), "args: hash-password\na long password\n")
        self.assertNotIn("a long password", result.stdout + result.stderr + self._users())
        self.assertEqual(stat.S_IMODE((self.folder / "users").stat().st_mode), 0o600)
        self.assertEqual(stat.S_IMODE(self.folder.stat().st_mode), 0o700)

    def test_what_is_refused_changes_nothing(self):
        self._run("add", "filipe", password="a long password\n")
        before = self._users()
        for name, password in (("ana", "short"), ("ana", "x" * 73), ("a b", "a long password"), ("a\nb", "a long password"), ("-x", "a long password"), ("", "a long password")):
            with self.subTest(name=name, password=password):
                self.assertNotEqual(self._run("add", name, password=password + "\n").returncode, 0)
                self.assertEqual(self._users(), before)
        self._caddy("Error: no such container")
        self.assertNotEqual(self._run("add", "ana", password="a long password\n").returncode, 0)
        self.assertEqual(self._users(), before)


class SettingsTests(unittest.TestCase):
    def test_without_the_proxy_only_this_machine_reaches_the_interface(self):
        compose = (ROOT / "docker-compose.yml").read_text(encoding="utf-8")
        self.assertEqual(re.findall(r'- "(.*8050.*)"', compose), ["${PARAFISH_BIND:-127.0.0.1}:8050:8050"])
        self.assertNotIn("8050:", (ROOT / "docker-compose.https.yml").read_text(encoding="utf-8"))

    def test_nothing_is_served_before_the_login(self):
        caddyfile = (ROOT / "docker" / "Caddyfile").read_text(encoding="utf-8")
        site = caddyfile[caddyfile.index("\nhttps://"):]
        self.assertRegex(site, r"\n\tbasic_auth \{\n\t\timport /etc/parafish/users\n\t\}")  # no path: everything
        self.assertIn("header_up -Authorization", site)
        # http:// only redirects.
        plain = caddyfile[caddyfile.index("\nhttp://"):caddyfile.index("\nhttps://")]
        self.assertIn("redir https://", plain)
        self.assertNotIn("reverse_proxy", plain)

    def test_every_setting_of_the_proxy_is_in_the_example(self):
        example = (ROOT / ".env.example").read_text(encoding="utf-8")
        compose = (ROOT / "docker-compose.https.yml").read_text(encoding="utf-8")
        for name in set(re.findall(r"\$\{([A-Z_]+)", compose)):
            self.assertIn(f"# {name}=", example)

    def test_the_access_log_names_the_person(self):
        self.assertIn("%({x-parafish-user}i)s", runpy.run_path(str(ROOT / "gunicorn.conf.py"))["access_log_format"])


if __name__ == "__main__":  # pragma: no cover
    unittest.main()
