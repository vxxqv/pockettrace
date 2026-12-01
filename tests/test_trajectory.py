import json
import unittest

import numpy as np
from pockettrace.trajectory import analyze, library
from support import asset, dump, toy


class TrajectoryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        try:
            library()
        except ValueError as error:
            raise unittest.SkipTest(str(error))

    def test_known_occupancy_events_dwell_and_per_atom_rmsf(self):
        root, _, _ = toy(self)
        result = analyze(root / "series.json")
        a, _, _, v = result.residues
        self.assertEqual(result.qc["valid_frames"], 5)
        self.assertEqual(result.qc["stride_ps"], 1)
        self.assertEqual((a["contact_frames"], a["valid_frames"], a["occupancy"]), (4, 5, .8))
        self.assertEqual((a["contact_entries"], a["contact_exits"], a["longest_sampled_run_frames"]), (1,1,2))
        self.assertEqual((a["first_contact_ps"], a["last_contact_ps"]), (0,4))
        self.assertAlmostEqual(v["ca_rmsf_nm"], np.sqrt(.0018), places=12)
        np.testing.assert_allclose([r["ca_rmsf_nm"] for r in result.residues[:3]], 0, atol=1e-12)

    def test_stationary_rigid_and_periodic_frames(self):
        for variant in ("stationary", "rigid", "boundary"):
            with self.subTest(variant=variant):
                root, _, _ = toy(self, variant=variant)
                result = analyze(root / "series.json")
                if variant == "boundary":
                    self.assertAlmostEqual(result.residues[0]["occupancy"], .8)
                else:
                    self.assertTrue(all(row["ca_rmsf_nm"] < 1e-12 for row in result.residues))
                    self.assertTrue(all(row["ligand_named_rmsd_nm"] < 1e-12 for row in result.frames))

    def test_xtc_and_gro_windows_agree_with_quantization(self):
        root, _, _ = toy(self, write_xtc=True)
        gro = analyze(root / "series.json", start=0, stop=5, stride=2)
        xtc = analyze(root / "binary-series.json", start=0, stop=5, stride=2)
        self.assertEqual([row["time_ps"] for row in xtc.frames], [0,2,4])
        self.assertEqual(xtc.qc["stride_ps"], 2)
        self.assertEqual(gro.contacts_by_frame, xtc.contacts_by_frame)
        np.testing.assert_allclose([r["ca_rmsf_nm"] for r in gro.residues], [r["ca_rmsf_nm"] for r in xtc.residues], atol=1e-6)
        self.assertEqual(gro.residues[0]["occupancy"], 2/3)
        manifest = json.loads((root / "binary-series.json").read_bytes())
        manifest["trajectory"]["topology_sha256"] = "a"*64
        dump(root / "unbound.json",manifest)
        with self.assertRaisesRegex(ValueError,"binding"):
            analyze(root / "unbound.json")

    def test_short_mixed_repeated_or_unordered_frames_are_rejected(self):
        root, _, _ = toy(self)
        original = json.loads((root / "series.json").read_bytes())
        for label, modify in (
            ("two", lambda m: m.update(frames=m["frames"][:2])),
            ("unordered", lambda m: m["frames"].reverse()),
            ("uneven", lambda m: m["frames"][3].update(time_ps=3.5)),
            ("reused", lambda m: m["frames"][1].update({k:m["frames"][0][k] for k in ("file","sha256")})),
            ("units", lambda m: m["units"].update(length="angstrom")),
            ("bad-hash", lambda m: m["frames"][2].update(sha256="1"*64)),
            ("source-mixed", lambda m: m.update(kind="provided_trajectory")),
        ):
            with self.subTest(case=label):
                manifest = json.loads(json.dumps(original))
                modify(manifest)
                path = root / f"{label}.json"
                dump(path, manifest)
                with self.assertRaises(ValueError):
                    analyze(path)
        with self.assertRaisesRegex(ValueError, "three"):
            analyze(root / "series.json", start=3)
        with self.assertRaisesRegex(ValueError, "exceeds"):
            analyze(root / "series.json", stop=9)

    def test_rehashed_but_wrong_atom_order_and_false_time_are_rejected(self):
        root, _, _ = toy(self)
        source = root / "series.json"
        manifest = json.loads(source.read_bytes())
        path = root / manifest["frames"][2]["file"]
        rows = path.read_text().splitlines()
        rows[2], rows[3] = rows[3], rows[2]
        path.write_text("\n".join(rows)+"\n", encoding="ascii")
        manifest["frames"][2].update(asset(path))
        dump(source, manifest)
        with self.assertRaisesRegex(ValueError, "order"):
            analyze(source)
        rows[2], rows[3] = rows[3], rows[2]
        rows[0] = "t=700.0000"
        path.write_text("\n".join(rows)+"\n", encoding="ascii")
        manifest["frames"][2].update(asset(path))
        dump(source, manifest)
        with self.assertRaisesRegex(ValueError, "title time"):
            analyze(source)

    def test_topology_and_periodic_geometry_are_checked(self):
        root, _, _ = toy(self)
        manifest = json.loads((root / "series.json").read_bytes())
        original = root / "reference.gro"
        badtop = root / "renamed.gro"
        badtop.write_bytes(original.read_bytes().replace(b"ALA", b"GLY",1))
        manifest["topology"] = asset(badtop)
        dump(root / "bad-topology.json",manifest)
        with self.assertRaisesRegex(ValueError, "topology"):
            analyze(root / "bad-topology.json")
        manifest["topology"] = asset(original)
        frame = root / manifest["frames"][3]["file"]
        lines = frame.read_text().splitlines()
        lines[-1] = "4 4 4 0 0 .1 0 0 0"
        frame.write_text("\n".join(lines) + "\n",encoding="ascii")
        manifest["frames"][3].update(asset(frame))
        dump(root / "tilted.json",manifest)
        with self.assertRaisesRegex(ValueError, "tilted"):
            analyze(root / "tilted.json")
