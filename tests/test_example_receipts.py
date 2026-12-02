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
        sources={p.name:sha256(p.read_bytes()).hexdigest() for p in (ROOT/"src/pockettrace").glob("*.py")}
        modes={"3ptb":"endpoints","public-trajectory":"trajectory","adk":"trajectory","trajectory":"trajectory","smoke":"smoke"}
        for name,mode in modes.items():
            with self.subTest(case=name):
                raw=(ROOT/"examples"/name/"run_manifest.json").read_bytes()
                receipt=json.loads(raw)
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
