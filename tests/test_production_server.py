"""Plan 4.2: the image serves the app with gunicorn, and the settings follow the run mode."""

import importlib
import os
import runpy
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parent.parent


class SettingsTests(unittest.TestCase):
    def _settings(self, **env):
        with patch.dict(os.environ, env, clear=False):
            for key in ("PARAFISH_RUN_MODE", "PARAFISH_WEB_WORKERS"):
                if key not in env:
                    os.environ.pop(key, None)
            return runpy.run_path(str(ROOT / "gunicorn.conf.py"))

    def test_one_process_without_the_worker(self):
        # A run then lives in a thread of the web process; the guard is per process.
        self.assertEqual(self._settings()["workers"], 1)
        self.assertEqual(self._settings(PARAFISH_WEB_WORKERS="4")["workers"], 1)

    def test_several_processes_with_the_worker(self):
        # HOST is ignored: Conda's compiler activation sets it to the build triple.
        settings = self._settings(PARAFISH_RUN_MODE="queue", PARAFISH_WEB_WORKERS="3", PORT="9000", HOST="x86_64-conda-linux-gnu")
        self.assertEqual((settings["workers"], settings["bind"]), (3, "0.0.0.0:9000"))
        self.assertEqual((settings["accesslog"], settings["errorlog"]), ("-", "-"))

    def test_the_image_runs_gunicorn_and_checks_health(self):
        dockerfile = (ROOT / "Dockerfile").read_text()
        self.assertIn('CMD ["gunicorn", "--config", "gunicorn.conf.py", "wsgi:server"]', dockerfile)
        self.assertIn("http://127.0.0.1:8050/health", dockerfile)
        self.assertIn("gunicorn==", (ROOT / "requirements.lock").read_text())


class EntryPointTests(unittest.TestCase):
    def test_every_process_can_serve_the_scripts_before_any_page(self):
        with tempfile.TemporaryDirectory() as d, patch.dict(os.environ, {"RUNS_DIR": d}):
            sys.modules.pop("wsgi", None)
            wsgi = importlib.import_module("wsgi")
            client = wsgi.server.test_client()
            self.assertEqual(client.get("/health").json, {"ok": True})
            # The scripts the page lists are registered without this process rendering a page
            # for a browser first (several gunicorn processes behind one address).
            self.assertTrue(wsgi.app.registered_paths)
            sys.modules.pop("wsgi", None)


if __name__ == "__main__":
    unittest.main()
