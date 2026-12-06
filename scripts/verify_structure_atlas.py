"""Cross-check atlas measurements with MDAnalysis QCP and SciPy distances."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
from platform import python_version

import MDAnalysis
from MDAnalysis.analysis.rms import rmsd as qcp_rmsd
import numpy as np
import scipy
from scipy.spatial.distance import cdist

from build_structure_atlas import ROOT, source_bytes
from pockettrace.atlas import paired_residues, read_structure


TOLERANCE_NM = 1e-6


def verify(atlas, manifest, cache):
    locks = manifest["sources"]
    coordinate_files = {name: source_bytes(cache, name, value, False) for name, value in locks.items()}
    counts = {"backbone_fits": 0, "residue_state_pairs": 0}
    errors = {"backbone_rmsd_nm": 0.0, "closest_distance_nm": 0.0, "recorded_atom_pair_nm": 0.0}
    for case in atlas["cases"]:
        structures = {}
        for side in ("reference", "comparison"):
            state = case[side]
            structures[side] = read_structure(coordinate_files[state["pdb"]], state["chain"], state.get("ligand"))
        keys, _ = paired_residues(structures["reference"], structures["comparison"])
        rows = case["residues"]
        if [(row["residue"], row["name"]) for row in rows] != [
            (f"{number}{code}", structures["reference"].residues[(number, code)].name) for number, code in keys
        ]:
            raise ValueError(f"{case['id']}: residue rows disagree with the source correspondence")
        initial, final = (np.array([structure.residues[key].atoms["CA"].xyz for key in keys])
                          for structure in structures.values())
        distance = qcp_rmsd(initial, final, center=True, superposition=True)
        errors["backbone_rmsd_nm"] = max(errors["backbone_rmsd_nm"], abs(distance - case["rmsd_nm"]))
        counts["backbone_fits"] += 1
        for side, structure in structures.items():
            if not structure.ligand:
                continue
            ligand_xyz = [atom.xyz for atom in structure.ligand.values()]
            for key, row in zip(keys, rows, strict=True):
                atoms = structure.residues[key].atoms
                measured, protein_atom, ligand_atom = row[side + "_contact"]
                nearest = cdist([atom.xyz for atom in atoms.values()], ligand_xyz).min()
                specified = cdist([atoms[protein_atom].xyz], [structure.ligand[ligand_atom].xyz])[0, 0]
                errors["closest_distance_nm"] = max(errors["closest_distance_nm"], abs(nearest - measured))
                errors["recorded_atom_pair_nm"] = max(errors["recorded_atom_pair_nm"], abs(specified - nearest))
                counts["residue_state_pairs"] += 1
    if max(errors.values()) > TOLERANCE_NM:
        raise ValueError(f"independent comparisons exceed {TOLERANCE_NM} nm tolerance: {errors}")
    return {"comparisons": len(atlas["cases"]), "deposit_count": len(locks),
            "counts": counts, "maximum_errors": errors, "absolute_tolerance_nm": TOLERANCE_NM,
            "runtime": {"python": python_version(), "numpy": np.__version__,
                        "mdanalysis": MDAnalysis.__version__, "scipy": scipy.__version__}}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=ROOT / ".cache/atlas")
    parser.add_argument("--out", type=Path, help="write the verification receipt to a new file")
    args = parser.parse_args()
    try:
        payload = (ROOT / "web/atlas-data.js").read_bytes()
        lock = (ROOT / "cases/atlas/manifest.json").read_bytes()
        json_text = payload.decode("ascii").split("globalThis.POCKET_ATLAS = ", 1)[1].strip().removesuffix(";")
        result = verify(json.loads(json_text), json.loads(lock), args.cache)
        result["inputs"] = {"atlas_js_sha256": sha256(payload).hexdigest(), "manifest_sha256": sha256(lock).hexdigest()}
        output = json.dumps(result, indent=2) + "\n"
        if args.out:
            with args.out.open("x", encoding="utf-8", newline="\n") as stream:
                stream.write(output)
    except (ValueError, KeyError, OSError) as error:
        parser.exit(1, f"atlas verification: {error}\n")
    print(output, end="")


if __name__ == "__main__":
    main()
