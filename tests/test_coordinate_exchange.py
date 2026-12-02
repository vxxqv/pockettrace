"""Check interchange units, stable identities, invalid coordinates and downloadable bytes."""
from copy import deepcopy
from hashlib import sha256
import json
from pathlib import Path
import sys
import unittest
from zipfile import ZipFile

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
from export_mmcif import models


class CoordinateExchange(unittest.TestCase):
    def setUp(self):
        self.case={"mode":"endpoints","structures":2,"units":"nm","residues":[{"resid":30}],
                   "atom_map":{"atoms":[{"serial":24,"resid":30,"resname":"GLY","name":"CA","element":"C",
                                "role":"protein","residue_index":0,"initial":[0,0,1.0],"final":[1.0,0,-0.25]}]}}

    def test_export_in_angstroms_and_model_map(self):
        cif, ids=models(self.case)
        self.assertIn(b"0.0000000 0.0000000 10.0000000",cif)
        self.assertIn(b"10.0000000 0.0000000 -2.5000000",cif)
        self.assertIn(b"2\t2\t24\tprotein\t30\tGLY\tCA\tA\n",ids)

    def test_invalid_coordinate_or_mapping(self):
        for tag in ["units","missing","duplicate","residue"]:
            case=deepcopy(self.case)
            atom=case["atom_map"]["atoms"][0]
            if tag=="units":case["units"]="angstrom"
            if tag=="missing":atom["final"][1]=float("nan")
            if tag=="duplicate":case["atom_map"]["atoms"].append(atom.copy())
            if tag=="residue":atom["residue_index"]=7
            with self.subTest(tag=tag),self.assertRaises(ValueError):
                models(case)

    def test_shipped_bundle_rebuilds_from_recorded_replay(self):
        with ZipFile(ROOT/"web/downloads/3ptb-endpoints.zip") as z:
            raw=z.read("replay/replay.json")
        with ZipFile(ROOT/"web/downloads/aligned-pocket-mmcif.zip") as z:
            receipt=json.loads(z.read("coordinate_manifest.json"))
            coords,ids=models(json.loads(raw))
            self.assertEqual(receipt["source_replay_sha256"],sha256(raw).hexdigest())
            self.assertEqual(z.read("pocket-endpoints.cif"),coords)
            self.assertEqual(z.read("atom-identity.tsv"),ids)
            self.assertEqual((receipt["models"],receipt["atoms_per_model"]),(2,156))
