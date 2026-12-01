import unittest

import numpy as np

from pockettrace.hydrogen_bonds import geometry, qualifies


class DirectionalGeometry(unittest.TestCase):
    def test_angles_and_inclusive_distance(self):
        d, h, a = np.array([0., 0, 0]), np.array([.1, 0, 0]), np.array([.3, 0, 0])
        observed = geometry(d, h, a, [2, 2, 2])
        self.assertAlmostEqual(observed[0], .3)
        self.assertAlmostEqual(observed[1], 180.)
        self.assertTrue(qualifies(*observed))
        self.assertFalse(qualifies(.30001, 180))
        self.assertFalse(qualifies(.28, 150.))
        self.assertFalse(qualifies(*geometry(d, h, [.1, .15, 0], [2, 2, 2])))

    def test_periodic_translation(self):
        coords = np.array([[1.91, .3, 0], [2.01, .3, 0], [2.20, .3, 0]]) % 2
        distance, angle = geometry(*coords, [2, 2, 2])
        self.assertAlmostEqual(distance, .29)
        self.assertAlmostEqual(angle, 180.)

    def test_ambiguous_and_degenerate_images(self):
        with self.assertRaisesRegex(ValueError, "coincident"):
            geometry([0,0,0], [0,0,0], [.2,0,0], [2,2,2])
        with self.assertRaisesRegex(ValueError, "ambiguous"):
            geometry([0,0,0], [.1,0,0], [1,0,0], [2,2,2])
