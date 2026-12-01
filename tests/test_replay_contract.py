import json
import unittest

from pockettrace.dynamics import analyze_states, sample_windows
from pockettrace.trajectory import analyze
from support import toy


class ReplayEvidence(unittest.TestCase):
    def test_synchronized_frames_match_saved_times_and_coordinates(self):
        root, _, _=toy(self)
        series=analyze(root/"series.json",start=0,stop=5,stride=2)
        self.assertEqual([r["time_ps"] for r in series.frames],[0.,2.,4.])
        frames=series.coordinates["frame_map"]
        self.assertEqual([r["time_ps"] for r in frames],[0.,2.,4.])
        self.assertEqual([r["ligand"][0][2] for r in frames],[1.3,1.5,1.3])
        self.assertEqual(series.residues[0]["occupancy"],2/3)

    def test_observed_transitions_and_censored_intervals(self):
        root, _, _=toy(self)
        data=analyze_states(analyze(root/"series.json"))
        r=data["residues"][0]
        self.assertEqual(r["transitions"],[[0,1],[1,2]])
        self.assertEqual(r["first_half_occupancy"],1.)
        self.assertEqual(r["second_half_occupancy"],2/3)
        self.assertEqual([w["observations"] for w in r["contact_windows"]],[2,2])
        self.assertEqual([w["starts_at_window_edge"] for w in r["contact_windows"]],[True,False])
        self.assertEqual([w["ends_at_window_edge"] for w in r["contact_windows"]],[False,True])
        self.assertEqual(data["contact_pairs"],[{"a":0,"b":1,"together_frames":2,"either_frames":4,"jaccard":.5}])
        self.assertEqual(sample_windows([False,False],[0.,1.]),[])
        with self.assertRaisesRegex(ValueError,"grids"):
            sample_windows([True],[])

    def test_case_examples_validate_in_both_modes(self):
        from support import ROOT
        for dest,mode in (("3ptb","endpoints"),("smoke","smoke"),("trajectory","trajectory")):
            manifest=json.loads((ROOT/"examples"/dest/"run_manifest.json").read_bytes())
            self.assertEqual(manifest["mode"],mode)
            if mode=="smoke":
                self.assertIsNone(manifest["scientific_fingerprint_sha256"])
            else:
                self.assertEqual(len(manifest["scientific_fingerprint_sha256"]),64)
