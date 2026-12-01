import unittest

import numpy as np

from pockettrace.gro import Atom, Frame
from pockettrace.hydration import paths


class WaterPaths(unittest.TestCase):
    def setUp(self):
        self.solvent = {"residue_name": "SOL", "oxygen_atom": "OW"}
        atoms = (
            Atom(1, "SER", "OG", 1),
            Atom(2, "LIG", "N1", 2),
            Atom(3, "SOL", "OW", 3),
            Atom(4, "SOL", "OW", 4),
            Atom(1, "SER", "CA", 5),
        )
        self.frame = Frame(
            atoms,
            np.array([[0.25, 0, 0], [1.75, 0, 0], [0, 0, 0], [1, 0, 0], [0, 0, 0]]),
            np.array([2.0, 2.0, 2.0]),
        )

    def test_boundary_both_legs_and_exact_cutoff(self):
        data = paths(self.frame, [0, 4], [1], self.solvent, 0.25)
        self.assertEqual(
            (data["water_oxygens"], data["protein_polar_atoms"], data["ligand_polar_atoms"]), (2, 1, 1)
        )
        self.assertEqual(len(data["paths"]), 1)
        hit = data["paths"][0]
        self.assertEqual((hit["protein_serial"], hit["water_serial"], hit["ligand_serial"]), (1, 3, 2))
        self.assertAlmostEqual(hit["ligand_water_nm"], 0.25)
        self.assertAlmostEqual(hit["water_protein_nm"], 0.25)
        self.assertEqual(paths(self.frame, [0], [1], self.solvent, 0.24999)["paths"], [])

    def test_single_leg_does_not_connect_two_sites(self):
        f = Frame(self.frame.atoms, self.frame.xyz.copy(), self.frame.box)
        f.xyz[0] = [0.6, 0, 0]
        self.assertEqual(paths(f, [0], [1], self.solvent, 0.35)["paths"], [])

    def test_invalid_or_missing_selections(self):
        for config, cutoff, protein in (
            (self.solvent, 1.0, [0]),
            ({"residue_name": "W", "oxygen_atom": "O"}, 0.3, [0]),
            (self.solvent, 0.3, [0, 1]),
            (self.solvent, 0.3, [4]),
        ):
            with (
                self.subTest(cutoff=cutoff, config=config, protein=protein),
                self.assertRaises(ValueError),
            ):
                paths(self.frame, protein, [1], config, cutoff)
