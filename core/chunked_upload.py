"""Plan 3.5: a browser upload in parts, that resumes where it stopped.

dcc.Upload reads every file whole into the page as base64 and posts it in one request, so
browsers give up past a few hundred MB (Firefox at about 150 MB) and an interrupted upload
starts over. Here the page (assets/chunked_upload.js) sends each file in 8 MB parts to
two plain HTTP routes; the server appends each part to ``<file>.part`` only if it starts
exactly where the file on disk ends, so a part sent twice or out of order is refused, and
an upload cut off (network, closed laptop) resumes from the last part received when the
same file is chosen again. When the last byte arrives the file is renamed to its name.

The files land in a staging folder per upload batch under the runs folder; the Samples page
then moves them into the run's input folder, as for any upload. Only FASTQ and ZIP names
are accepted, and names are reduced to their last component.
"""

from __future__ import annotations

import os
import re
from pathlib import Path
from typing import Optional

CHUNK_BYTES = 8 * 1024 * 1024
MAX_FILE_BYTES = int(os.environ.get("PARAFISH_MAX_UPLOAD_BYTES", str(200 * 1024**3)))
ACCEPTED_SUFFIXES = (".fastq", ".fq", ".fastq.gz", ".fq.gz", ".zip")
_BATCH = re.compile(r"^[A-Za-z0-9_-]{8,64}$")


class UploadRefused(ValueError):
    pass


def staging_root() -> Path:
    from core.config import get_runs_dir

    return Path(get_runs_dir()) / "_uploads"


def _target(batch: str, filename: str, root: Optional[Path] = None, create: bool = False) -> Path:
    if not _BATCH.match(batch or ""):
        raise UploadRefused("bad upload id")
    from core.path_guard import NameRefused, upload_name

    try:
        name = upload_name(filename)
    except NameRefused as exc:
        raise UploadRefused(str(exc)) from exc
    if not name.lower().endswith(ACCEPTED_SUFFIXES):
        raise UploadRefused(f"not a FASTQ or ZIP file: {name}")
    folder = (root or staging_root()) / batch
    if create:
        folder.mkdir(parents=True, exist_ok=True)
    return folder / name


def received(batch: str, filename: str, root: Optional[Path] = None) -> int:
    """Bytes already on the server for this file: where the page resumes. A finished file counts whole."""
    target = _target(batch, filename, root)
    if target.exists():
        return target.stat().st_size
    part = target.with_name(target.name + ".part")
    return part.stat().st_size if part.exists() else 0


def append(batch: str, filename: str, offset: int, total: int, data: bytes, root: Optional[Path] = None) -> dict:
    """Write one part. Returns ``{"received": bytes on disk, "done": finished}``.

    A part that does not start where the file ends is not written; the answer gives the
    right offset, and the page continues from there.
    """
    if total < 0 or total > MAX_FILE_BYTES:
        raise UploadRefused(f"file larger than the limit ({MAX_FILE_BYTES} bytes)")
    target = _target(batch, filename, root, create=True)
    if target.exists() and target.stat().st_size == total:
        return {"received": total, "done": True}
    part = target.with_name(target.name + ".part")
    size = part.stat().st_size if part.exists() else 0
    if offset != size or size + len(data) > total:
        return {"received": size, "done": False}
    with part.open("ab") as handle:
        handle.write(data)
    size += len(data)
    if size == total:
        part.replace(target)
        return {"received": size, "done": True}
    return {"received": size, "done": False}


def finished_files(batch: str, root: Optional[Path] = None) -> list[Path]:
    """The completed files of an upload batch (``.part`` files are still arriving)."""
    if not _BATCH.match(batch or ""):
        return []
    folder = (root or staging_root()) / batch
    if not folder.is_dir():
        return []
    return sorted(path for path in folder.iterdir() if path.is_file() and not path.name.endswith(".part"))


def register_routes(server) -> None:
    """``POST /upload/part`` (body = the part's bytes) and ``GET /upload/received``."""
    from flask import jsonify, request

    def _args():
        return request.args.get("batch", ""), request.args.get("name", "")

    @server.route("/upload/received", methods=["GET"])
    def _upload_received():
        batch, name = _args()
        try:
            return jsonify({"received": received(batch, name)})
        except UploadRefused as exc:
            return jsonify({"error": str(exc)}), 400

    @server.route("/upload/part", methods=["POST"])
    def _upload_part():
        batch, name = _args()
        try:
            offset = int(request.args.get("offset", "-1"))
            total = int(request.args.get("total", "-1"))
            data = request.get_data(cache=False)
            if len(data) > 2 * CHUNK_BYTES:
                raise UploadRefused("part too large")
            return jsonify(append(batch, name, offset, total, data))
        except (UploadRefused, ValueError) as exc:
            return jsonify({"error": str(exc)}), 400
