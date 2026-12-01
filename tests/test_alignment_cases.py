import unittest

import numpy as np

from pockettrace.atom_map import measure
from pockettrace.sensitivity import replay, threshold_sweep
from support import moved, toy


class AlignmentCases(unittest.TestCase):
    def test_rigid_rotation_and_translation_carry_to_ligand(self):
        _, spec, ref = toy(self)
        rotation = np.array([[0,1,0],[-1,0,0],[0,0,1]])
        altered = moved(ref, (ref.xyz @ rotation + [2.5, .5, .3]) % ref.box)
        data = replay(ref, altered, spec, cutoffs=[.4], pocket_shell=1.)
        for fit in data["fits"]:
            self.assertEqual(fit["status"], "available")
            self.assertLess(fit["ligand_named_rmsd_nm"], 1.e-12)
        self.assertEqual(len(data["pocket_distances"]), 6)
        np.testing.assert_allclose([p["delta_nm"] for p in data["pocket_distances"]], 0., atol=1e-12)

    def test_planted_shift_and_unavailable_local_fit(self):
        _, spec, ref = toy(self)
        xyz = ref.xyz.copy()
        xyz[-2:,2] += .15
        data = replay(ref, moved(ref,xyz),spec,cutoffs=[.4],pocket_shell=.05)
        self.assertAlmostEqual(data["fits"][0]["ligand_named_rmsd_nm"],.15)
        self.assertEqual(data["fits"][1]["status"],"unavailable")
        self.assertTrue(all(abs(r["delta_nm"])<1e-12 for r in data["bonds"]))

    def test_sweep_bounds_and_empty_union(self):
        rows=[{"initial_nm":.30,"final_nm":.40},{"initial_nm":.60,"final_nm":.50}]
        values=threshold_sweep(rows,[.20,.30,.40,.50,.60,.40])
        self.assertIsNone(values[0]["jaccard"])
        self.assertEqual((values[1]["lost"],values[2]["retained"],values[3]["gained"]),(1,1,1))
        with self.assertRaises(ValueError):
            threshold_sweep(rows,[float("nan")])

    def test_fixed_atom_periodic_ruler(self):
        atoms={"atoms":[{"serial":5,"wrapped_initial":[.04,0,0],"wrapped_final":[.14,0,0]},
                        {"serial":9,"wrapped_initial":[1.96,0,0],"wrapped_final":[1.96,0,0]}]}
        observed=measure(atoms,[[2,2,2],[2,2,2]],5,9)
        self.assertAlmostEqual(observed["initial_nm"],.08)
        self.assertAlmostEqual(observed["final_nm"],.18)
        self.assertAlmostEqual(observed["delta_nm"],.10)
        for a,b in ((5,5),(5,7)):
            with self.assertRaises(ValueError):
                measure(atoms,[[2,2,2],[2,2,2]],a,b)
