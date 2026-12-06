"""Tests for the atlas's geometry and shipped, offline case data."""

from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from pockettrace.atlas import compare, paired_residues, read_structure
from scripts.build_structure_atlas import source_bytes


ROOT = Path(__file__).resolve().parents[1]


def record(serial, atom, residue, number, position, *, tag="ATOM", chain="A", alt=" ",
           occupancy=1.0, element="C"):
    x, y, z = position
    return (f"{tag:6s}{serial:5d} {atom:>4s}{alt}{residue:>3s} {chain}{number:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}{occupancy:6.2f}{0:6.2f}          {element:>2s}")


def fixture(transform=lambda xyz: xyz, *, ligand=(0, 2, 0), mutation=False):
    atoms = [record(i, "CA", "SER" if mutation and i == 2 else "ALA", i, transform(xyz))
             for i, xyz in enumerate(((0, 0, 0), (8, 0, 0), (0, 8, 0), (0, 0, 8)), start=1)]
    atoms.append(record(5, "C1", "LIG", 98, transform(ligand), tag="HETATM"))
    return read_structure("\n".join(atoms), "A", {"code": "LIG", "residue": "98"})


class StructureAtlasTest(unittest.TestCase):
    def test_rigid_motion_is_removed_but_ligand_shift_is_retained(self):
        rotate = lambda xyz: (17 - xyz[1], xyz[0] + 21, xyz[2] - 5)
        result = compare(fixture(), fixture(rotate, ligand=(0, 5, 0)), min_residues=4)
        self.assertEqual(result["coverage"], [1.0, 1.0])
        self.assertAlmostEqual(result["rmsd_nm"], 0, places=6)
        nearest = result["residues"][0]
        self.assertEqual(nearest["reference_contact"], [0.2, "CA", "C1"])
        self.assertEqual(nearest["comparison_contact"], [0.5, "CA", "C1"])
        reference = np.array(result["trace"]["reference_ligand"])[0]
        comparison = np.array(result["trace"]["comparison_ligand"])[0]
        np.testing.assert_allclose(comparison - reference, [0, 0.3, 0], atol=1e-4)

    def test_alternate_conformer_and_first_model(self):
        rows = [
            record(1, "CA", "ALA", 1, (1, 0, 0), alt="A", occupancy=0.3),
            record(2, "CA", "ALA", 1, (2, 0, 0), alt="B", occupancy=0.7),
            record(3, "CB", "ALA", 1, (2, 1, 0)),
            record(4, "HB1", "ALA", 1, (2, 1, 1), element="H"),
            "ENDMDL",
            record(5, "CA", "ALA", 1, (80, 0, 0)),
        ]
        residue = read_structure("\n".join(rows), "A").residues[(1, "")]
        self.assertEqual(list(residue.atoms), ["CA", "CB"])
        self.assertEqual(residue.atoms["CA"].xyz, (0.2, 0, 0))
        with self.assertRaisesRegex(ValueError, "selected ligand.*is absent"):
            read_structure("\n".join(rows), "A", {"code": "LIG", "residue": "19"})

    def test_pairing_rejects_conflicts_and_inadequate_coverage(self):
        with self.assertRaisesRegex(ValueError, "conflicting residue identities"):
            paired_residues(fixture(), fixture(mutation=True), min_residues=4)
        with self.assertRaisesRegex(ValueError, "only 4 matched"):
            paired_residues(fixture(), fixture())

    def test_source_bytes_reject_unpinned_contents(self):
        with TemporaryDirectory() as temp:
            cache = Path(temp)
            (cache / "1ABC.pdb").write_text("unexpected payload", encoding="ascii")
            identity = {"bytes": 18, "sha256": sha256(b"some other deposit").hexdigest()}
            with self.assertRaisesRegex(ValueError, "length or SHA-256 differs"):
                source_bytes(cache, "1ABC", identity, fetch=False)

    def test_bundled_cases_are_unique_and_match_the_source_lock(self):
        manifest = json.loads((ROOT / "cases/atlas/manifest.json").read_text(encoding="utf-8"))
        script = (ROOT / "web/atlas-data.js").read_text(encoding="ascii")
        data = json.loads(script.split("globalThis.POCKET_ATLAS = ", 1)[1].strip().removesuffix(";"))
        self.assertEqual((data["units"], data["schema_version"]), ("nm", 1))
        self.assertGreaterEqual(len(data["cases"]), 35)
        self.assertGreaterEqual(len({case["system"] for case in data["cases"]}), 15)
        self.assertEqual({case["id"] for case in data["cases"]}, {case["id"] for case in manifest["cases"]})
        self.assertEqual(set(data["sources"]), set(manifest["sources"]))
        for accession, identity in manifest["sources"].items():
            self.assertEqual(data["sources"][accession]["sha256"], identity["sha256"])
            self.assertEqual(data["sources"][accession]["bytes"], identity["bytes"])

        kinds = set()
        pairs = set()
        for case in data["cases"]:
            with self.subTest(case=case["id"]):
                pair = frozenset((case[key]["pdb"], case[key]["chain"]) for key in ("reference", "comparison"))
                self.assertNotIn(pair, pairs)
                pairs.add(pair)
                kinds.add(case["kind"])
                self.assertGreaterEqual(min(case["coverage"]), 0.90)
                self.assertEqual(len(case["residues"]), case["matched_residues"])
                self.assertEqual(len({row["residue"] for row in case["residues"]}), case["matched_residues"])
                a = np.array(case["trace"]["reference"])
                b = np.array(case["trace"]["comparison"])
                shifts = np.linalg.norm(a - b, axis=1)
                np.testing.assert_allclose(shifts, [row["shift_nm"] for row in case["residues"]], atol=2e-4)
                self.assertAlmostEqual(np.sqrt(np.mean(shifts**2)), case["rmsd_nm"], delta=2e-4)
                for side in ("reference", "comparison"):
                    track = side + "_contact"
                    if case[side].get("ligand"):
                        self.assertTrue(all(row[track][0] >= 0 for row in case["residues"]))
                        self.assertTrue(case["trace"][side + "_ligand"])
                    else:
                        self.assertTrue(all(row[track] is None for row in case["residues"]))
        self.assertEqual(kinds, {"backbone", "single-pocket", "matched-pocket"})
