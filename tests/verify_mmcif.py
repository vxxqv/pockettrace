"""Read the exported two-model mmCIF with Gemmi and compare every coordinate to the original replay."""

import argparse
import csv
from hashlib import sha256
import json
import math
from pathlib import Path

import gemmi


def verify(replay, folder):
    if gemmi.__version__ != "0.7.5":
        raise ValueError("Use gemmi==0.7.5 for this reference comparison.")
    data = json.loads(replay.read_bytes())
    receipt = json.loads((folder / "coordinate_manifest.json").read_bytes())
    if receipt["source_replay_sha256"] != sha256(replay.read_bytes()).hexdigest():
        raise ValueError("The export was built from a different replay.")
    coordinates = folder / "pocket-endpoints.cif"
    mapping = folder / "atom-identity.tsv"
    if (
        sha256(coordinates.read_bytes()).hexdigest() != receipt["cif_sha256"]
        or sha256(mapping.read_bytes()).hexdigest() != receipt["mapping_sha256"]
    ):
        raise ValueError("The exported coordinates or mapping have changed.")
    structure = gemmi.read_structure(str(coordinates))
    atoms = data["atom_map"]["atoms"]
    sources = {int(a["serial"]): a for a in atoms}
    with mapping.open(encoding="utf-8", newline="") as f:
        table = {(int(r["model"]), int(r["cif_atom_id"])): r for r in csv.DictReader(f, delimiter="\t")}
    if len(structure) != 2 or len(table) != 2 * len(atoms):
        raise ValueError("The two-model mapping differs.")
    seen = set()
    maximum = 0.0
    for model in structure:
        for chain in model:
            for residue in chain:
                for atom in residue:
                    key = (model.num, atom.serial)
                    info = table[key]
                    original = sources[int(info["source_serial"])]
                    if (
                        key in seen
                        or chain.name != info["assigned_chain"]
                        or residue.name != original["resname"]
                        or residue.seqid.num != original["resid"]
                        or atom.name != original["name"]
                        or atom.element.name.upper() != original["element"].upper()
                    ):
                        raise ValueError(f"An atom identity differs in model {model.num}: {key}")
                    seen.add(key)
                    xyz = original["initial" if model.num == 1 else "final"]
                    for cart, nm in zip((atom.pos.x, atom.pos.y, atom.pos.z), xyz, strict=True):
                        if not math.isfinite(cart):
                            raise ValueError("Missing coordinate.")
                        maximum = max(maximum, abs(cart - 10 * nm))
    if seen != set(table) or maximum > 5.1e-8:
        raise ValueError("Round-trip coordinates exceed the mmCIF serialization tolerance.")
    return {
        "reader": "Gemmi " + gemmi.__version__,
        "models": 2,
        "atom_identities": len(seen),
        "cartesian_values": 3 * len(seen),
        "maximum_difference_angstrom": maximum,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--replay", type=Path, required=True)
    p.add_argument("--export", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    value = verify(a.replay, a.export)
    with a.out.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(value, f, indent=2)
        f.write("\n")
    print(json.dumps(value))
