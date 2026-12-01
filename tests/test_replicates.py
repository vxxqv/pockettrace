import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from pockettrace.replicates import panel
from support import dump, generate


class MatchedReplicas(unittest.TestCase):
    def setUp(self):
        temp=TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root=Path(temp.name)
        self.sources=[]
        for seed in (41,42,43):
            dest=self.root/str(seed)
            generate(dest,seed=seed)
            self.sources.append(dest/"series.json")

    def test_equal_replica_weights_and_separate_series(self):
        data=panel(self.sources,0,None,1)
        ala=data["residues"][0]
        self.assertEqual([v["occupancy"] for v in ala["replicas"]],[.4,.6,.6])
        self.assertAlmostEqual(ala["mean_occupancy"],1.6/3)
        self.assertEqual((ala["min_occupancy"],ala["max_occupancy"]),(.4,.6))
        self.assertEqual([r["frames"] for r in data["replicas"]],[5,5,5])
        self.assertEqual(len({r["frame_source_sha256"] for r in data["replicas"]}),3)

    def test_duplicate_replica_and_renamed_duplicate_frames(self):
        with self.assertRaisesRegex(ValueError,"distinct"):
            panel([self.sources[0],self.sources[0]],0,None,1)
        clone=json.loads(self.sources[0].read_bytes())
        clone["replica_id"]="renamed"
        path=self.sources[0].parent/"renamed.json"
        dump(path,clone)
        with self.assertRaisesRegex(ValueError,"same frame series"):
            panel([self.sources[0],path],0,None,1)

    def test_different_selected_window_and_insufficient_sources(self):
        with self.assertRaisesRegex(ValueError,"between two"):
            panel(self.sources[:1],0,None,1)
        shortened=json.loads(self.sources[1].read_bytes())
        shortened["frames"]=shortened["frames"][1:]
        path=self.sources[1].parent/"short.json"
        dump(path,shortened)
        with self.assertRaisesRegex(ValueError,"time grids"):
            panel([self.sources[0],path],0,None,1)
