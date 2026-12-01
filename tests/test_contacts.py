import unittest
from pockettrace.contacts import change_class, in_contact
from pockettrace.endpoints import endpoint_geometry
from support import moved, toy


class ContactTests(unittest.TestCase):
    def test_cutoff_equality_and_all_four_transitions(self):
        self.assertTrue(in_contact(.4,.4))
        self.assertFalse(in_contact(.40001,.4))
        self.assertEqual([change_class(a,b) for a,b in [(False,True),(True,False),(True,True),(False,False)]],
                         ["gained","lost","retained","absent"])

    def test_closest_atom_receipt_carries_identity_and_quantitative_delta(self):
        _, spec, ref = toy(self)
        xyz = ref.xyz.copy()
        xyz[-2:,2] += .2
        _, _, rows, _ = endpoint_geometry(ref,moved(ref,xyz),spec)
        row = rows[0]
        self.assertEqual((row["resname"], row["class"]), ("ALA","lost"))
        self.assertEqual((row["initial_protein_serial"],row["initial_ligand_serial"]), (1,5))
        self.assertAlmostEqual(row["initial_nm"], .3)
        self.assertAlmostEqual(row["final_nm"], .5)
        self.assertAlmostEqual(row["delta_nm"], .2)
