import unittest
import numpy as np

from pockettrace.contact_states import representatives
from pockettrace.published_series import principal_plane, radius_fluctuations, segments


class TutorialGeometry(unittest.TestCase):
    def test_time_reset_is_a_hard_boundary(self):
        self.assertEqual(
            segments([0.0, 2.0, 4.0, 1.0, 3.0, 5.0, 1.0, 3.0, 5.0]), [(0, 3), (3, 6), (6, 9)]
        )
        for bad in ([0, 1], [0, 1, 0, 1, 2], [1, 2, float("nan")]):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                segments(bad)

    def test_single_motion_axis(self):
        xyz = np.zeros((5, 2, 3))
        xyz[:, 0, 0] = [-2, -1, 0, 1, 2]
        pca = principal_plane(xyz)
        np.testing.assert_allclose(pca["explained_fraction"], [1.0, 0.0], atol=1e-14)
        np.testing.assert_allclose(np.asarray(pca["scores"])[:, 0], [-2, -1, 0, 1, 2], atol=1e-14)
        np.testing.assert_allclose(radius_fluctuations(xyz), [np.sqrt(2), 0])
        self.assertEqual(principal_plane(np.zeros((4, 2, 3)))["explained_fraction"], [0.0, 0.0])

    def test_distinct_contacts_have_existing_representatives(self):
        flags = np.array([[1, 0], [1, 0], [0, 1], [0, 1], [0, 0]], dtype=bool)
        result = representatives(flags)
        self.assertEqual(sorted(result["members"]), [1, 2, 2])
        self.assertAlmostEqual(result["mean_distance_to_representative"], 0.0)
        for i, slot in enumerate(result["assignments"]):
            np.testing.assert_array_equal(flags[i], flags[result["representative_offsets"][slot]])
        self.assertEqual(representatives(np.zeros((4, 3), dtype=bool))["members"], [4])
