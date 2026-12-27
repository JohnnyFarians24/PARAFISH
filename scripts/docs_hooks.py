"""MkDocs hook (plan 5.1): the instructions name the version, as those of the release archive do."""

from pathlib import Path


def version() -> str:
    """``1.2.0rc3`` as its tag and image are written, ``1.2.0-rc3`` (scripts/release_bundle.py)."""
    import sys

    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import release_bundle

    return release_bundle.version()


def on_page_markdown(markdown, page, config, files):
    return markdown.replace("X.Y.Z", version()) if page.file.src_path == "install.md" else markdown
