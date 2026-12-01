"""Verify the public download contracts against the bundled examples and erroneous records."""

import copy
import json
from pathlib import Path
import unittest
from zipfile import ZipFile

try:
    from jsonschema import Draft202012Validator
except ImportError:
    Draft202012Validator = None


ROOT = Path(__file__).resolve().parents[1]


@unittest.skipUnless(Draft202012Validator, "Install jsonschema==4.26.0 to validate the interchange schemas.")
class OutputContracts(unittest.TestCase):
    def load_case(self, schema, bundle, entry):
        spec = json.loads((ROOT / "schemas" / (schema + ".schema.json")).read_bytes())
        Draft202012Validator.check_schema(spec)
        with ZipFile(ROOT / "web/downloads" / bundle) as archive:
            data = json.loads(archive.read(entry))
        validator = Draft202012Validator(spec)
        validator.validate(data)
        return validator, data

    def test_deposited_replay_and_units(self):
        validator, data = self.load_case("pocket-replay", "3ptb-endpoints.zip", "replay/replay.json")
        self.assertFalse(validator.is_valid(dict(data, units="angstrom")))
        self.assertFalse(validator.is_valid(dict(data, structures=3)))
        bad = copy.deepcopy(data)
        bad["residues"][0]["initial_ca"].append(0)
        self.assertFalse(validator.is_valid(bad))

    def test_replica_measurements_and_denominators(self):
        validator, data = self.load_case("replicate-summary", "fixture-series.zip", "replicas/replicates.json")
        self.assertFalse(validator.is_valid(dict(data, replicas=data["replicas"][:1])))
        bad = copy.deepcopy(data)
        bad["residues"][0]["replicas"][0]["occupancy"] = 1.1
        self.assertFalse(validator.is_valid(bad))
        del bad["compatibility"]["topology"]
        self.assertFalse(validator.is_valid(bad))
