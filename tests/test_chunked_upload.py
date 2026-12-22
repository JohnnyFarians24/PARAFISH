"""Plan 3.5: browser uploads in parts that resume where they stopped (core/chunked_upload.py)."""

import tempfile
import unittest
import zipfile
from pathlib import Path
from unittest.mock import patch

from core import chunked_upload as up
from core.chunked_upload import UploadRefused

BATCH = "u0123456789abcdef"


class PartTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.data = bytes(range(256)) * 100  # 25,600 bytes

    def tearDown(self):
        self.tmp.cleanup()

    def _send(self, offset, size, name="s_R1.fastq.gz"):
        return up.append(BATCH, name, offset, len(self.data), self.data[offset : offset + size], self.root)

    def test_parts_in_order_make_the_file(self):
        offset = 0
        while True:
            answer = self._send(offset, 10_000)
            offset = answer["received"]
            if answer["done"]:
                break
        target = self.root / BATCH / "s_R1.fastq.gz"
        self.assertEqual(target.read_bytes(), self.data)
        self.assertFalse(target.with_name("s_R1.fastq.gz.part").exists())
        self.assertEqual(up.finished_files(BATCH, self.root), [target])
        self.assertEqual(up.received(BATCH, "s_R1.fastq.gz", self.root), len(self.data))

    def test_a_cut_upload_resumes_from_what_the_server_has(self):
        self._send(0, 10_000)
        self.assertEqual(up.received(BATCH, "s_R1.fastq.gz", self.root), 10_000)
        self.assertEqual(up.finished_files(BATCH, self.root), [])  # still arriving
        # A repeated or skipped part is not written; the answer gives the right offset.
        self.assertEqual(self._send(0, 10_000), {"received": 10_000, "done": False})
        self.assertEqual(self._send(20_000, 5_600), {"received": 10_000, "done": False})
        self._send(10_000, 10_000)
        self.assertEqual(self._send(20_000, 5_600), {"received": 25_600, "done": True})
        self.assertEqual((self.root / BATCH / "s_R1.fastq.gz").read_bytes(), self.data)

    def test_names_and_ids_are_checked(self):
        for name in ("../../etc/passwd", "notes.txt", ".hidden.fastq", ""):
            with self.subTest(name=name), self.assertRaises(UploadRefused):
                up.append(BATCH, name, 0, 1, b"x", self.root)
        for batch in ("../x", "short", "a" * 65, "a b c d e f"):
            with self.subTest(batch=batch), self.assertRaises(UploadRefused):
                up.received(batch, "s_R1.fastq", self.root)
        # A path in the name keeps only its last part, inside the batch folder.
        up.append(BATCH, "C:\\Users\\x\\s_R2.fq", 0, 1, b"x", self.root)
        self.assertTrue((self.root / BATCH / "s_R2.fq").exists())

    def test_size_limit(self):
        with patch.object(up, "MAX_FILE_BYTES", 10), self.assertRaises(UploadRefused):
            up.append(BATCH, "s_R1.fq", 0, 11, b"x", self.root)


class RouteTests(unittest.TestCase):
    def test_the_page_routes(self):
        from flask import Flask

        app = Flask(__name__)
        up.register_routes(app)
        client = app.test_client()
        with tempfile.TemporaryDirectory() as d, patch.object(up, "staging_root", lambda: Path(d)):
            self.assertEqual(client.get(f"/upload/received?batch={BATCH}&name=a_R1.fq").json, {"received": 0})
            answer = client.post(f"/upload/part?batch={BATCH}&name=a_R1.fq&offset=0&total=4", data=b"ACGT")
            self.assertEqual(answer.json, {"received": 4, "done": True})
            self.assertEqual(client.get("/upload/received?batch=../x&name=a_R1.fq").status_code, 400)
            self.assertEqual(client.post(f"/upload/part?batch={BATCH}&name=x.exe&offset=0&total=1", data=b"x").status_code, 400)


class MoveTests(unittest.TestCase):
    def test_files_and_zip_members_move_into_the_run(self):
        from ui.callbacks_samples import _move_into_run

        with tempfile.TemporaryDirectory() as d:
            staging = Path(d) / "u0123456789"
            staging.mkdir()
            (staging / "a_R1.fastq").write_text("@r\nA\n+\nI\n")
            with zipfile.ZipFile(staging / "pack.zip", "w") as archive:
                archive.writestr("run/b_R1.fq.gz", b"x")
                archive.writestr("run/readme.txt", b"x")
            written = _move_into_run(sorted(staging.iterdir()), Path(d) / "input")
            self.assertEqual(sorted(item["filename"] for item in written), ["a_R1.fastq", "b_R1.fq.gz"])
            self.assertFalse(staging.exists())


if __name__ == "__main__":
    unittest.main()
