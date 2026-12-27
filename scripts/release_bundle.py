"""Plan 4.1: what a computer needs to run a published version, without the code.

    python scripts/release_bundle.py --image ghcr.io/johnnyfarians24/parafish:1.2.0@sha256:... --out dist
    python scripts/release_bundle.py --check-tag v1.2.0

The first writes ``dist/parafish-<version>.tar.gz`` (and its SHA-256): a folder ``parafish/`` with
the Compose files of this repository, starting that image and nothing built, the HTTPS proxy's
files, the instructions and the folders for the data. The second fails when a tag does not name
the version in pyproject.toml. Both are used by the docker-validation workflow, which publishes the
image only after it passed every check.

Only the standard library: it runs before anything is installed.
"""

from __future__ import annotations

import argparse
import hashlib
import io
import re
import sys
import tarfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FOLDER = "parafish"
FILES = {
    "docker-compose.https.yml": 0o644,
    "docker/Caddyfile": 0o644,
    "scripts/proxy_user.sh": 0o755,
    ".env.example": 0o644,
    "LICENSE": 0o644,
    "THIRD_PARTY_LICENSES.md": 0o644,
}
_IMAGE = re.compile(r"[a-z0-9][a-z0-9._/\-]*(:[A-Za-z0-9._\-]+)?(@sha256:[0-9a-f]{64})?")


def version() -> str:
    """``1.2.0rc3`` of pyproject.toml, as a tag writes it: ``1.2.0-rc3``."""
    found = re.search(r'^version\s*=\s*"([^"]+)"', (ROOT / "pyproject.toml").read_text(encoding="utf-8"), re.MULTILINE)
    return re.sub(r"(?<=\d)(a|b|rc)(\d+)$", r"-\1\2", found.group(1)) if found else sys.exit("pyproject.toml has no version")


def check_tag(tag: str) -> None:
    if tag != f"v{version()}":
        sys.exit(f"The tag is {tag} and pyproject.toml says v{version()}: correct one of them. Nothing was published.")


def _one(text: str, old: str, new: str, times: int = 1) -> str:
    if text.count(old) != times:
        sys.exit(f"docker-compose.yml changed: expected {times} x {old!r}, found {text.count(old)}")
    return text.replace(old, new)


def compose(image: str) -> str:
    """docker-compose.yml, starting ``image`` instead of building one."""
    text = (ROOT / "docker-compose.yml").read_text(encoding="utf-8")
    text, builds = re.subn(r"^    build:\n(?:^      .*\n)+", "", text, flags=re.MULTILINE)
    if builds != 1:
        sys.exit(f"docker-compose.yml changed: {builds} build blocks")
    head, services = text.split("\nx-parafish-volumes:", 1)
    text = f"# PARAFISH {version()}, from the published image. See INSTALL.md.\nx-parafish-volumes:{services}"
    text = _one(
        text, "    image: ${PARAFISH_IMAGE:-parafish:latest}\n",
        f"    image: ${{PARAFISH_IMAGE:-{image}}}\n"
        "    # The image is made for Intel and AMD processors; others (Apple's M1 and later) emulate them.\n"
        "    platform: linux/amd64\n"
        "    # The files it writes belong to this user of the computer (id -u, id -g), from .env.\n"
        '    user: "${PARAFISH_UID:-1000}:${PARAFISH_GID:-1000}"\n', 2,
    )
    # The image's own home folder belongs to user 1000.
    return _one(text, "  PARAFISH_IMAGE: ${PARAFISH_IMAGE:-}\n", f"  PARAFISH_IMAGE: ${{PARAFISH_IMAGE:-{image}}}\n  HOME: /tmp\n")


def data_folders(text: str) -> list:
    """The folders Compose mounts. Docker would make the missing ones as root, and PARAFISH could not write to them."""
    return sorted(set(re.findall(r"\$\{HOST_[A-Z_]+:-\./(data/[a-z]+)\}", text)) | {f"data/dbs/{name}" for name in re.findall(r"HOST_DB_ROOT:-\./data/dbs\}/(\w+):", text)})


def build(image: str, out: Path) -> Path:
    if not _IMAGE.fullmatch(image):
        sys.exit(f"{image!r} is not the name of an image")
    yml = compose(image)
    files = {name: ((ROOT / name).read_bytes(), mode) for name, mode in FILES.items()}
    files["docker-compose.yml"] = (yml.encode("utf-8"), 0o644)
    files["INSTALL.md"] = ((ROOT / "docs" / "install.md").read_text(encoding="utf-8").replace("X.Y.Z", version()).encode("utf-8"), 0o644)
    out.mkdir(parents=True, exist_ok=True)
    target = out / f"parafish-{version()}.tar.gz"
    with tarfile.open(target, "w:gz") as archive:
        for name in ["", *data_folders(yml)]:
            entry = tarfile.TarInfo(f"{FOLDER}/{name}".rstrip("/"))
            entry.type, entry.mode = tarfile.DIRTYPE, 0o755
            archive.addfile(entry)
        for name, (content, mode) in sorted(files.items()):
            entry = tarfile.TarInfo(f"{FOLDER}/{name}")
            entry.size, entry.mode = len(content), mode
            archive.addfile(entry, io.BytesIO(content))
    digest = hashlib.sha256(target.read_bytes()).hexdigest()
    target.with_name(target.name + ".sha256").write_text(f"{digest}  {target.name}\n", encoding="utf-8")
    return target


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--image", help="the image to start, with its digest")
    parser.add_argument("--out", type=Path, default=Path("dist"))
    parser.add_argument("--check-tag", metavar="TAG", help="only check that the tag is the version of the code")
    args = parser.parse_args()
    if args.check_tag:
        check_tag(args.check_tag)
    elif args.image:
        print(build(args.image, args.out))
    else:
        parser.error("--image or --check-tag")


if __name__ == "__main__":
    main()
