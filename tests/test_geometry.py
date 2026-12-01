import copy
import numpy as np
import unittest

from pockettrace.endpoints import endpoint_geometry
from pockettrace.geometry import ca_rmsf, fit_protein, minimum_image, rmsd, unwrap_chain
from pockettrace.gro import Atom, Frame, box_lengths, read_gro, require_same_atoms
from pockettrace.selections import ligand_graph, resolve, subset_ids, whole_selection
from support import coordinates, gro_bytes, moved, toy


class GeometryTests(unittest.TestCase):
    def test_rigid_motion_is_removed_from_ligand_and_measured_ca(self):
        _, spec, ref = toy(self)
        rot = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
        xyz = (ref.xyz @ rot + [2.5, .4, .8]) % ref.box
        metrics, qc, _, _ = endpoint_geometry(ref, moved(ref, xyz), spec)
        self.assertAlmostEqual(qc["rotation_determinant"], 1.0, places=12)
        self.assertLess(metrics["ligand_named_rmsd_nm"], 1e-12)
        self.assertLess(metrics["ca_rmsd_nm"], 1e-12)
        self.assertEqual(len(qc["fit_ca_serials"]), 3)
        self.assertEqual(len(qc["measured_ca_serials"]), 4)

    def test_shift_ligand_only_recovers_planted_length(self):
        _, spec, ref = toy(self)
        xyz = ref.xyz.copy()
        xyz[-2:] += [.03, .04, 0]
        metrics, _, _, _ = endpoint_geometry(ref, moved(ref, xyz), spec)
        self.assertAlmostEqual(metrics["ligand_named_rmsd_nm"], .05, places=12)
        self.assertAlmostEqual(metrics["ligand_centroid_displacement_nm"], .05, places=12)
        self.assertLess(metrics["ca_rmsd_nm"], 1e-12)

    def test_reflections_are_not_rotations(self):
        tetra = np.array([[0,0,0], [1,0,0], [0,1,0], [0,0,1]], dtype=float)
        reflected = tetra * [-1,1,1]
        transform = fit_protein(reflected, tetra)
        self.assertAlmostEqual(np.linalg.det(transform.rotation), 1.0)
        self.assertGreater(rmsd(transform.apply(reflected), tetra), .1)
        with self.assertRaisesRegex(ValueError, "degenerate"):
            fit_protein([[0,0,0],[1,0,0],[2,0,0]], [[1,0,0],[2,0,0],[3,0,0]])

    def test_periodic_imaging_recovers_boundary_crossing(self):
        _, spec, ref = toy(self)
        shifted = moved(ref, (ref.xyz + [2.90, 2.92, 0]) % ref.box)
        metrics, _, rows, _ = endpoint_geometry(ref, shifted, spec)
        self.assertLess(metrics["ligand_named_rmsd_nm"], 1e-12)
        self.assertEqual(metrics["contact_counts"]["gained"], 0)
        for row in rows:
            self.assertAlmostEqual(row["initial_nm"], row["final_nm"])
        with self.assertRaisesRegex(ValueError, "half a box"):
            minimum_image([2,0,0], [4,4,4], require_unique=True)

    def test_named_and_graph_equivalent_maps_are_distinct(self):
        _, spec, ref = toy(self)
        xyz = ref.xyz.copy()
        xyz[-2:] = xyz[[-1,-2]]
        metrics, qc, _, _ = endpoint_geometry(ref, moved(ref, xyz), spec)
        self.assertAlmostEqual(metrics["ligand_named_rmsd_nm"], .12)
        self.assertLess(metrics["ligand_equivalent_rmsd_nm"], 1e-12)
        self.assertEqual(qc["winning_mapping_reference_to_final"], {"C1":"C2","C2":"C1"})
        malformed = copy.deepcopy(spec["ligand"])
        malformed["heavy_atoms"]["C1"][2] = .2
        with self.assertRaisesRegex(ValueError, "typed vertex"):
            ligand_graph(malformed)

    def test_repeated_residue_numbers_require_a_name_to_disambiguate(self):
        residues = [(183,"VAL"), (184,"GLY"), (184,"TYR"), (185,"LEU")]
        self.assertEqual(subset_ids(["184/TYR"], residues, 1).tolist(), [2])
        with self.assertRaisesRegex(ValueError, "ambiguous"):
            subset_ids([184], residues, 1)

    def test_invalid_gro_count_precision_order_identity_and_units(self):
        _, spec, ref = toy(self)
        data = gro_bytes(coordinates(.3,0), 0)
        for broken in [data + data, data.replace(b"   1.000", b"     NaN", 1),
                       data.replace(b"   1.000", b"   1.00 ", 1),
                       data.replace(b"   CA    2", b"   CA    1", 1)]:
            with self.subTest(broken=broken[:35]), self.assertRaises(ValueError):
                read_gro(broken)
        with self.assertRaisesRegex(ValueError, "atom count"):
            require_same_atoms(ref, Frame(ref.atoms[:-1], ref.xyz[:-1], ref.box))
        with self.assertRaisesRegex(ValueError, "order"):
            require_same_atoms(ref, Frame(ref.atoms[::-1], ref.xyz[::-1], ref.box))
        bad = copy.deepcopy(spec)
        bad["units"] = "angstrom"
        with self.assertRaisesRegex(ValueError, "nm"):
            resolve(ref, bad)
        for values in ([0,4,4], [4,float("nan"),4], [4,4,4,0,0,.1,0,0,0]):
            with self.assertRaises(ValueError):
                box_lengths(values)

    def test_disconnected_protein_and_missing_or_ambiguous_ligand_fail(self):
        _, spec, ref = toy(self)
        x = ref.xyz.copy()
        x[2] += [1,0,0]
        with self.assertRaisesRegex(ValueError, "discontinuous"):
            whole_selection(moved(ref, x), resolve(ref,spec))
        atoms = list(ref.atoms)
        atoms[-1] = Atom(5,"BEN","C1",99)
        with self.assertRaisesRegex(ValueError, "ambiguous"):
            resolve(Frame(tuple(atoms),ref.xyz,ref.box),spec)
        with self.assertRaisesRegex(ValueError, "heavy-atom identities"):
            resolve(Frame(ref.atoms[:-1],ref.xyz[:-1],ref.box),spec)
        with self.assertRaisesRegex(ValueError, "finite"):
            unwrap_chain([[float("nan"),0,0]], [4,4,4], .55)

    def test_rmsf_uses_each_atoms_own_mean(self):
        frame = np.array([[0,1,0],[1,2,3]],dtype=float)
        series = np.stack([frame.copy() for _ in range(3)])
        series[:,0,1] += [-.09,0,.09]
        np.testing.assert_allclose(ca_rmsf(series), [.09*np.sqrt(2/3),0])
        with self.assertRaisesRegex(ValueError, "three"):
            ca_rmsf(series[:2])


if __name__ == "__main__":
    unittest.main()
