"""Verify bundled report receipts across endpoint, trajectory, generated and execution modes."""
from hashlib import sha256
import json
from pathlib import Path
import unittest
from zipfile import ZipFile

from pockettrace.artifacts import fingerprint

ROOT=Path(__file__).resolve().parents[1]


class ExampleReceipts(unittest.TestCase):
    def test_scientific_identity_and_implementation_hashes(self):
        archived = json.loads((ROOT / "release/files-v0.1.0.json").read_bytes())
        self.assertEqual(archived["version"], "0.1.0")
        sources = {
            Path(name).name: identity["sha256"]
            for name, identity in archived["files"].items()
            if name.startswith("src/pockettrace/") and name.endswith(".py")
        }
        modes={"3ptb":"endpoints","public-trajectory":"trajectory","adk":"trajectory","trajectory":"trajectory","smoke":"smoke"}
        for name,mode in modes.items():
            with self.subTest(case=name):
                receipt_path = f"examples/{name}/run_manifest.json"
                raw = (ROOT / receipt_path).read_bytes()
                identity = archived["files"][receipt_path]
                self.assertEqual({"sha256": sha256(raw).hexdigest(), "bytes": len(raw)}, identity)
                receipt = json.loads(raw)
                self.assertEqual(mode,receipt["mode"])
                self.assertEqual(receipt["execution"]["source_files_sha256"],sources)
                expected=None if mode=="smoke" else fingerprint(receipt["scientific_definition"])
                self.assertEqual(expected,receipt["scientific_fingerprint_sha256"])

    def test_trajectory_downloads_match_embedded_standalone_reports(self):
        for name,archive in (("public-trajectory","public-trajectory.zip"),("adk","domain-motion.zip")):
            with self.subTest(case=name),ZipFile(ROOT/"web/downloads"/archive) as z:
                folder=ROOT/"examples"/name
                self.assertEqual((folder/"report.html").read_bytes(),z.read("report.html"))
                self.assertEqual((folder/"run_manifest.json").read_bytes(),z.read("run_manifest.json"))
                receipt=json.loads(z.read("run_manifest.json"))
                for member,details in receipt["outputs"].items():
                    payload=z.read(member)
                    self.assertEqual(sha256(payload).hexdigest(),details["sha256"])
                    self.assertEqual(len(payload),details["bytes"])
