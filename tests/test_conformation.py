from math import cos, radians, sin
import unittest

import numpy as np

from pockettrace.conformation import coordinates_by_path, geometry_degrees
from pockettrace.contact_memory import retention


class InternalCoordinates(unittest.TestCase):
    def test_signed_torsion_reversal_and_rigid_invariance(self):
        for expected in (-175, -60, 0, 60, 175):
            radians_ = radians(expected)
            points = np.array([[0,1,0],[0,0,0],[1,0,0],[1,cos(radians_),sin(radians_)]], dtype=float)
            self.assertAlmostEqual(geometry_degrees(points), expected)
            rot = np.array([[0,1,0],[-1,0,0],[0,0,1]])
            self.assertAlmostEqual(geometry_degrees(points[::-1] @ rot + 6), expected)

    def test_shortest_signed_change_and_all_graph_paths(self):
        def point(theta):
            return [1, cos(radians(theta)), sin(radians(theta))]
        xyz = [[0,1,0],[0,0,0],[1,0,0],point(175)]
        final = [*xyz[:3],point(-175)]
        atoms = [dict(name=k,serial=i+1,initial=a,final=b) for i,(k,a,b) in enumerate(zip("ABCD",xyz,final))]
        edges = [dict(left=a,right=b) for a,b in zip("ABC","BCD")]
        values = coordinates_by_path(atoms,edges)
        self.assertEqual([r["type"] for r in values], ["angle","angle","torsion"])
        self.assertAlmostEqual(values[-1]["delta_deg"], 10)
        with self.assertRaisesRegex(ValueError, "edge"):
            coordinates_by_path(atoms, [*edges, edges[0]])

    def test_undefined_and_invalid_coordinates(self):
        self.assertIsNone(geometry_degrees([[0,0,0],[1,0,0],[2,0,0],[3,0,0]]))
        self.assertIsNone(geometry_degrees([[0,0,0],[0,0,0],[0,1,0]]))
        self.assertAlmostEqual(geometry_degrees([[0,1,0],[0,0,0],[1,0,0]]), 90)
        with self.assertRaises(ValueError):
            geometry_degrees([[float("nan"),0,0]]*4)


class SampledContactMemory(unittest.TestCase):
    def test_interruption_and_return(self):
        values = retention([True, True, False, True, True], 1.5)
        self.assertEqual([r["eligible_on_starts"] for r in values], [4,3,2,2,1])
        self.assertEqual([r["on_at_lag"] for r in values], [4,2,1,2,1])
        self.assertEqual([r["on_throughout"] for r in values], [4,2,0,0,0])
        self.assertEqual(values[3]["lag_ps"], 4.5)

    def test_no_eligible_starts_and_invalid_inputs(self):
        self.assertIsNone(retention([False]*4, 1)[1]["continuous_fraction"])
        self.assertEqual(retention([True]*4, 1, max_lag=1)[1]["continuous_fraction"], 1)
        for states, dt in (([True,False],1),([0,1,0],1),([False]*4,float("nan"))):
            with self.assertRaises(ValueError):
                retention(states, dt)
