"""Check the exact denominator and the inclusive reference-contact criterion."""

from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from adk_contact_map import reference_retention


class ReferenceContacts(unittest.TestCase):
    def test_cutoff_and_pair_specific_threshold(self):
        self.assertEqual(reference_retention([0.59, 0.97, 0.01], [0.5, 0.8, 1.0]), (1, 2, 0.5))
        self.assertEqual(reference_retention([0.60, 0.96], [0.5, 0.8]), (2, 2, 1.0))

    def test_empty_reference_has_no_fraction(self):
        self.assertEqual(reference_retention([0.01], [1.00]), (0, 0, None))

    def test_invalid_distances_are_rejected(self):
        for a, b in [([-1], [0]), ([0], [float("nan")]), ([0, 1], [0])]:
            with self.subTest(a=a, b=b), self.assertRaises(ValueError):
                reference_retention(a, b)
