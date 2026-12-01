"""Known centroid triangles, rigid transforms, bad input and cache integrity."""

import json
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
import numpy as np

from pockettrace.domains import acquire, opening


class DomainGeometry(unittest.TestCase):
    def test_right_triangle(self):
        got = opening([[0, 0, 0], [3, 0, 0], [0, 4, 0]])
        self.assertEqual(got, {"core_lid_nm": 3, "core_nmp_nm": 4, "lid_nmp_nm": 5, "opening_deg": 90})

    def test_rigid_and_isotropic_scaling(self):
        triangle = np.array([[2, 1, 0], [2, 4, 1], [4, 2, 3]], dtype=float)
        rotation = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
        first = opening(triangle)
        transformed = opening(2.5 * (triangle @ rotation) + np.array([15, -20, 3]))
        for axis, expected in first.items():
            self.assertAlmostEqual(transformed[axis], expected * (1 if axis == "opening_deg" else 2.5))

    def test_invalid_centers(self):
        for points in (np.zeros((3, 3)), np.ones((2, 3)), np.full((3, 3), np.inf)):
            with self.subTest(points=points), self.assertRaises(ValueError):
                opening(points)

    def test_invalid_cache_is_rejected_before_retrieval(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            spec = {"bytes": 3, "sha256": sha256(b"abc").hexdigest()}
            record = root / "source.json"
            record.write_text(json.dumps({"files": {"test.pdb": spec}}), encoding="utf-8")
            (root / "test.pdb").write_bytes(b"abc")
            acquire(record, root)
            (root / "test.pdb").write_bytes(b"abd")
            with self.assertRaises(ValueError):
                acquire(record, root)
