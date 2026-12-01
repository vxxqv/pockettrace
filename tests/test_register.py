"""A local manifest records actual file identities and preserves an existing declaration."""

from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from pockettrace.register import bind


class RegisterInputs(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.topology = self.root / "sample.tpr"
        self.topology.write_bytes(b"test topology identity")
        self.reference = self.root / "sample.gro"
        self.reference.write_bytes(b"reference")
        self.frames = self.root / "sample.xtc"
        self.frames.write_bytes(b"frame bytes")
        self.selection = self.root / "selection.json"
        self.selection.write_text(json.dumps({"topology_evidence": {
            "sha256": sha256(self.topology.read_bytes()).hexdigest()}}), encoding="utf-8")
        self.output = self.root / "manifest.json"

    def bind(self, **changes):
        args = dict(output=self.output, topology=self.topology, reference=self.reference, selection=self.selection,
                    frames=self.frames, origin="unit-test file identities", replica="replica-1", order="same_as_topology")
        return bind(**(args | changes))

    def test_relative_hashes_and_exclusive_output(self):
        result = self.bind()
        self.assertEqual(result["trajectory"]["file"], "sample.xtc")
        self.assertEqual(result["trajectory"]["sha256"], sha256(b"frame bytes").hexdigest())
        self.assertEqual(result["reference"]["sha256"], result["trajectory"]["reference_sha256"])
        original = self.output.read_bytes()
        with self.assertRaises(FileExistsError):
            self.bind()
        self.assertEqual(self.output.read_bytes(), original)

    def test_wrong_topology_or_missing_provenance_leaves_no_manifest(self):
        for values in ({"origin": " "}, {"replica": ""}, {"order": "unknown"}):
            with self.subTest(values=values), self.assertRaises(ValueError):
                self.bind(**values)
        self.topology.write_bytes(b"other topology")
        with self.assertRaisesRegex(ValueError, "digest"):
            self.bind()
        self.assertFalse(self.output.exists())

    def test_external_files_and_format_mismatch(self):
        with TemporaryDirectory() as folder:
            foreign = Path(folder) / "other.xtc"
            foreign.write_bytes(b"x")
            with self.assertRaisesRegex(ValueError, "inside"):
                self.bind(frames=foreign)
        with self.assertRaisesRegex(ValueError, "XTC or TRR"):
            self.bind(frames=self.selection)
        self.assertFalse(self.output.exists())
