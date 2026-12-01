"""Cross-check every public residue minimum with MDAnalysis and the cutoff crossing with GROMACS."""

import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import tempfile

import MDAnalysis as mda
from MDAnalysis.lib.distances import distance_array
import numpy as np


def verify(inputs, run, case, gmx):
    if mda.__version__ != "2.11.0":
        raise ValueError(f"validation requires MDAnalysis 2.11.0, found {mda.__version__}")
    source = json.loads((case / "source.json").read_text(encoding="utf-8"))
    selected = json.loads((case / "selections.json").read_text(encoding="utf-8"))
    manifest = json.loads((run / "run_manifest.json").read_text(encoding="utf-8"))
    table = run / "contacts.tsv"
    if manifest["mode"] != "endpoints" or sha256(table.read_bytes()).hexdigest() != manifest["outputs"]["contacts.tsv"]["sha256"]:
        raise ValueError("run mode or contact table verification failed")
    with table.open(encoding="utf-8", newline="") as file:
        rows = list(csv.DictReader(file, delimiter="\t"))
    if len(rows) != 223 or len({(row["resid"], row["resname"]) for row in rows}) != 223:
        raise AssertionError("unexpected residue count or ambiguous identities")
    differences, pairs = [], 0
    named = {record["filename"]: record for record in source["files"]}
    for state in ("initial", "final"):
        path = inputs / f"{state}.gro"
        if sha256(path.read_bytes()).hexdigest() != named[path.name]["sha256"]:
            raise ValueError("input does not match the deposit")
        u = mda.Universe(str(path))
        # MDAnalysis returns Å by default. The calculation below remains in Å until the final conversion.
        lig = u.atoms[(u.atoms.resids == selected["ligand"]["resid"]) &
                      (u.atoms.resnames == selected["ligand"]["resname"]) &
                      np.isin(u.atoms.names, list(selected["ligand"]["heavy_atoms"]))]
        heavy = u.atoms[np.isin(u.atoms.resnames, selected["protein_resnames"]) &
                        np.asarray([not name.lstrip("0123456789").startswith("H") for name in u.atoms.names])]
        distances = distance_array(heavy.positions, lig.positions, box=u.dimensions, backend="serial") / 10.0
        for row in rows:
            indexes = np.flatnonzero((heavy.resids == int(row["resid"])) & (heavy.resnames == row["resname"]))
            group = distances[indexes]
            i, j = np.unravel_index(int(np.argmin(group)), group.shape)
            differences.append(abs(float(group[i, j]) - float(row[f"{state}_nm"])))
            pair = (int(heavy.ids[indexes[i]]), int(lig.ids[j]))
            if pair != (int(row[f"{state}_protein_serial"]), int(row[f"{state}_ligand_serial"])):
                raise AssertionError(f"nearest pair differs for {state} {row['resid']}/{row['resname']}")
            pairs += 1
    if max(differences) > 2e-6:
        raise AssertionError(f"distance disagreement: {max(differences):.8g} nm")
    cut = selected["contacts"]["cutoff_nm"]
    counts = {"gained": 0, "lost": 0, "retained": 0, "absent": 0}
    for row in rows:
        before, after = float(row["initial_nm"]) <= cut, float(row["final_nm"]) <= cut
        label = {(False, False): "absent", (False, True): "gained", (True, False): "lost", (True, True): "retained"}[before, after]
        if row["class"] != label:
            raise AssertionError("contact classification disagrees with its distances")
        counts[label] += 1
    if counts != {"gained": 1, "lost": 0, "retained": 10, "absent": 212}:
        raise AssertionError(f"unexpected endpoint classifications: {counts}")
    crossing = next(row for row in rows if row["class"] == "gained")
    if (crossing["resname"], crossing["resid"]) != ("SER", "195"):
        raise AssertionError("unexpected crossing residue")
    result = {"residue_state_pairs": pairs, "nearest_atom_pairs_identical": pairs,
              "independent_library": f"MDAnalysis {mda.__version__}",
              "max_distance_error_nm": max(differences), "tolerance_nm": 2e-6,
              "classes": counts, "gromacs_distance_nm": None}
    if gmx:
        result["gromacs_distance_nm"] = {}
        with tempfile.TemporaryDirectory() as temporary:
            for state in ("initial", "final"):
                inp = (inputs / f"{state}.gro").resolve()
                output = Path(temporary) / f"{state}.xvg"
                expr = f"atomnr {crossing[state + '_protein_serial']} plus atomnr {crossing[state + '_ligand_serial']}"
                reply = subprocess.run([gmx, "distance", "-s", str(inp), "-f", str(inp), "-select", expr, "-oall",
                                        str(output), "-xvg", "none", "-normpbc", "-pbc"], capture_output=True,
                                       cwd=temporary, timeout=30)
                if reply.returncode:
                    raise RuntimeError(reply.stderr.decode(errors="replace")[-1800:])
                value = float(output.read_text().splitlines()[-1].split()[1])
                if abs(value - float(crossing[state + "_nm"])) > 0.00051:
                    raise AssertionError(f"GROMACS printed a different {state} distance")
                result["gromacs_distance_nm"][state] = value
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs", type=Path, required=True)
    p.add_argument("--run", type=Path, required=True)
    p.add_argument("--case", type=Path, default=Path("cases/3ptb"))
    p.add_argument("--gmx", help="also verify the crossing pair with this GROMACS executable")
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    result = verify(args.inputs, args.run, args.case, args.gmx)
    with args.out.open("x", encoding="utf-8", newline="\n") as file:
        json.dump(result, file, indent=2, allow_nan=False)
        file.write("\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
