"""``gunicorn --config gunicorn.conf.py wsgi:server``: the settings are core/gunicorn_settings.py."""

import runpy
from pathlib import Path

_settings = runpy.run_path(str(Path(__file__).resolve().parent / "core" / "gunicorn_settings.py"))
globals().update({name: value for name, value in _settings.items() if not name.startswith("_")})
