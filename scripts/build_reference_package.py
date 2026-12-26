#!/usr/bin/env python3
"""Same as ``parafish db build``: the code is in databases/package_builder.py."""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from databases.package_builder import *  # noqa: E402,F403
from databases.package_builder import main  # noqa: E402

if __name__ == "__main__":
    raise SystemExit(main())
