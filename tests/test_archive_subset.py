import hashlib
from io import BytesIO
import json
from pathlib import Path
import sys
import tarfile
from tempfile import TemporaryDirectory
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from prepare_public_subset import extract


class ArchiveCase(unittest.TestCase):
    def test_projection_and_damaged_archive(self):
        with TemporaryDirectory() as td:
            base = Path(td)
            tar = base / "test.tar"
            with tarfile.open(tar, "w") as f:
                node = tarfile.TarInfo("large/subset.xtc")
                node.size = 7
                f.addfile(node, BytesIO(b"example"))
            spec = {
                "bytes": tar.stat().st_size,
                "md5": hashlib.md5(tar.read_bytes(), usedforsecurity=False).hexdigest(),
                "bounded_member": node.name,
            }
            lock = {"doi": "test", "archives": {tar.name: spec}}
            result = extract(tar, base / "selected", lock)
            self.assertEqual(result["member_sha256"], hashlib.sha256(b"example").hexdigest())
            self.assertEqual(json.loads((base / "selected/source_receipt.json").read_bytes()), result)
            with self.assertRaisesRegex(ValueError, "new output"):
                extract(tar, base / "selected", lock)
            spec["md5"] = "0" * 32
            with self.assertRaisesRegex(ValueError, "digest"):
                extract(tar, base / "bad", lock)
            self.assertFalse((base / "bad").exists())

    def test_symlink_never_becomes_a_coordinate_file(self):
        with TemporaryDirectory() as td:
            base = Path(td)
            tar = base / "test.tar"
            with tarfile.open(tar, "w") as f:
                node = tarfile.TarInfo("traj.xtc")
                node.type = tarfile.SYMTYPE
                node.linkname = "../elsewhere"
                f.addfile(node)
            spec = {
                "bytes": tar.stat().st_size,
                "md5": hashlib.md5(tar.read_bytes(), usedforsecurity=False).hexdigest(),
                "bounded_member": "traj.xtc",
            }
            with self.assertRaisesRegex(ValueError, "regular file"):
                extract(tar, base / "out", {"doi": "test", "archives": {tar.name: spec}})
            self.assertFalse((base / "out").exists())
