from pathlib import Path
import json
import sys
from tempfile import TemporaryDirectory

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from make_series import asset, coordinates, dump, generate, gro_bytes
from pockettrace.gro import Frame, read_gro


def toy(test, **options):
    temporary = TemporaryDirectory()
    test.addCleanup(temporary.cleanup)
    case = Path(temporary.name) / "toy"
    generate(case, **options)
    spec = json.loads((case / "selection.json").read_bytes())
    frame = read_gro((case / "reference.gro").read_bytes())
    return case, spec, frame


def moved(frame, xyz):
    return Frame(frame.atoms, np.asarray(xyz, dtype=float), frame.box, frame.title)
