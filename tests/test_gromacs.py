from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from pockettrace.gromacs import check_bounds, inspect_tpr, run_smoke


class SmokeTests(unittest.TestCase):
    def test_budgets_are_validated_before_any_files_or_programs(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            for bad in (0, -1, 1001, True, 2.2, "2"):
                with self.subTest(steps=bad), self.assertRaisesRegex(ValueError, "steps"):
                    run_smoke(root, root, root/"out", "unused", steps=bad)
            self.assertFalse((root/"out").exists())
        for settings in ((250,0,2), (250,301,2), (250,120,8)):
            with self.assertRaises(ValueError):
                check_bounds(*settings)

    def test_inspection_reads_both_output_cadences(self):
        raw = "\n".join([" integrator = md"," nsteps = 250000000"," init-step = 0"," dt = 0.002",
                         " natoms = 35056"," pbc = xyz"," nstxout = 0"," nstxout-compressed = 5000"])
        info = inspect_tpr(raw)
        self.assertEqual(info["nstxout-compressed"], 5000)
        self.assertEqual(info["natoms"], 35056)
        with self.assertRaisesRegex(ValueError, "missing"):
            inspect_tpr(raw.split(" nstxout-compressed")[0])
        with self.assertRaisesRegex(ValueError, "unsupported"):
            inspect_tpr(raw.replace("dt = 0.002", "dt = nan"))
