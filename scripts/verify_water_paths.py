"""Independently enumerate both legs of each water path from the deposited GRO coordinates."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import MDAnalysis as mda
from MDAnalysis.lib.distances import capped_distance


def verify(case, inputs, run):
    lock = json.loads((case / "source.json").read_bytes())
    named = json.loads((case / "selections.json").read_bytes())
    by_name = {v["filename"]: v["sha256"] for v in lock["files"]}
    raw = (run / "replay.json").read_bytes()
    receipt = json.loads((run / "run_manifest.json").read_bytes())
    if receipt["outputs"]["replay.json"]["sha256"] != sha256(raw).hexdigest():
        raise ValueError("Replay differs from receipt.")
    hydration = json.loads(raw)["solvent_paths"]
    observed = {}
    for side in ("initial", "final"):
        file = inputs / (side + ".gro")
        if sha256(file.read_bytes()).hexdigest() != by_name[file.name]:
            raise ValueError("Endpoint differs from its deposit.")
        u = mda.Universe(str(file))
        solv = named["solvent"]
        waters = u.select_atoms("resname " + solv["residue_name"] + " and name " + solv["oxygen_atom"])
        protein = u.select_atoms(
            "resname " + " ".join(named["protein_resnames"]) + " and (name N* or name O*)"
        )
        ligand = u.select_atoms("resname BEN and resid 247 and (name N* or name O*)")
        cutoff = 10 * solv["maximum_cutoff_nm"]
        lw, dist1 = capped_distance(
            ligand.positions, waters.positions, max_cutoff=cutoff, box=u.dimensions, method="bruteforce"
        )
        water_ids = sorted(set(map(int, lw[:, 1])))
        around = waters[water_ids]
        wp, dist2 = capped_distance(
            around.positions, protein.positions, max_cutoff=cutoff, box=u.dimensions, method="bruteforce"
        )
        hits = {}
        for (li, wi), first in zip(lw, dist1, strict=True):
            for (short, pi), second in zip(wp, dist2, strict=True):
                if water_ids[short] == wi:
                    hits[(int(ligand[li].id), int(waters[wi].id), int(protein[pi].id))] = (
                        first / 10,
                        second / 10,
                    )
        expected = {
            (r["ligand_serial"], r["water_serial"], r["protein_serial"]): (
                r["ligand_water_nm"],
                r["water_protein_nm"],
            )
            for r in hydration[side]["paths"]
        }
        if hits.keys() != expected.keys():
            raise ValueError("Independently enumerated atom triplets differ.")
        maxerr = max(
            (abs(x - y) for k, v in hits.items() for x, y in zip(v, expected[k], strict=True)),
            default=0.0,
        )
        if maxerr > 1e-6:
            raise ValueError("Water-leg discrepancy exceeded 1e-6 nm.")
        observed[side] = {
            "paths": len(hits),
            "waters_screened": len(waters),
            "ligand_atoms": len(ligand),
            "protein_atoms": len(protein),
            "measured_legs": 2 * len(hits),
            "max_error_nm": float(maxerr),
        }
    return {
        "schema_version": 1,
        "mode": "endpoints",
        "engine": "MDAnalysis",
        "version": mda.__version__,
        "source_replay_sha256": sha256(raw).hexdigest(),
        "states": observed,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("case", "inputs", "run", "out"):
        p.add_argument("--" + key, type=Path, required=True)
    a = p.parse_args()
    result = verify(a.case, a.inputs, a.run)
    with a.out.open("x", encoding="utf-8", newline="\n") as output:
        json.dump(result, output, indent=2, allow_nan=False)
        output.write("\n")
    print(json.dumps(result["states"]))
