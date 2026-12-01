"""Re-measure every registered ligand bond angle and torsion from the original GRO endpoints."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import MDAnalysis as mda
from MDAnalysis.lib.distances import calc_angles, calc_dihedrals
import numpy as np


def verify(case, inputs, run):
    record = json.loads((case / "source.json").read_bytes())
    hashes = {v["filename"]: v["sha256"] for v in record["files"]}
    receipt = json.loads((run / "run_manifest.json").read_bytes())
    raw = (run / "replay.json").read_bytes()
    if receipt["mode"] != "endpoints" or sha256(raw).hexdigest() != receipt["outputs"]["replay.json"]["sha256"]:
        raise ValueError("The replay does not match its source receipt")
    replay = json.loads(raw)
    rows = replay["internal_coordinates"]
    errors, total = {}, 0
    for state in ("initial", "final"):
        file = inputs / (state + ".gro")
        if sha256(file.read_bytes()).hexdigest() != hashes[file.name]:
            raise ValueError("Coordinates differ from the deposited input")
        u = mda.Universe(str(file))
        serials = {int(atom.id): atom.index for atom in u.atoms}
        errors[state] = {}
        for name, measure in (("angle", calc_angles), ("torsion", calc_dihedrals)):
            observations = []
            for entry in (r for r in rows if r["type"] == name):
                atoms = u.atoms[[serials[s] for s in entry["serials"]]]
                if list(atoms.names) != entry["atoms"] or set(atoms.resnames) != {"BEN"}:
                    raise ValueError("The named atoms differ from the original structure")
                deg = float(np.degrees(measure(*atoms.positions, box=u.dimensions)))
                expected = entry[state + "_deg"]
                if expected is None or not np.isfinite(deg):
                    raise ValueError("An angle is undefined in the registered molecular case")
                observations.append(abs((deg - expected + 180) % 360 - 180))
            errors[state][name] = {"measured": len(observations), "max_error_degrees": max(observations)}
            total += len(observations)
            if max(observations) > .002:
                raise ValueError(f"Independent {state} {name} difference exceeded 0.002 degrees")
    return {"schema_version": 1, "mode": "endpoints", "engine": "MDAnalysis", "version": mda.__version__,
            "source_replay_sha256": sha256(raw).hexdigest(), "tolerance_degrees": .002,
            "observations": total, "states": errors}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("case", "inputs", "run", "out"):
        parser.add_argument("--" + arg, type=Path, required=True)
    a = parser.parse_args()
    result = verify(a.case, a.inputs, a.run)
    with a.out.open("x", encoding="utf-8", newline="\n") as sink:
        json.dump(result, sink, indent=2, allow_nan=False)
        sink.write("\n")
    print(json.dumps(result))
