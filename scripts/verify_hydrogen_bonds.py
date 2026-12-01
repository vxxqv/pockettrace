"""Compare the two endpoint hydrogen-bond tables with MDAnalysis HydrogenBondAnalysis."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import MDAnalysis as mda
from MDAnalysis.analysis.hydrogenbonds.hbond_analysis import HydrogenBondAnalysis

from pockettrace.sources import digest, source_files, verified_bytes


def verify(case, inputs, run):
    _, lock = source_files(case)
    for name in ("probe.tpr", "initial.gro", "final.gro"):
        verified_bytes(inputs / name, lock[name])
    receipt = json.loads((run / "run_manifest.json").read_bytes())
    raw = (run / "replay.json").read_bytes()
    if receipt["mode"] != "endpoints" or digest(raw) != receipt["outputs"]["replay.json"]:
        raise ValueError("The endpoint replay failed its receipt check")
    replay = json.loads(raw)
    expected = replay["atom_map"]["hydrogen_bonds"]
    spec = json.loads((case / "selections.json").read_bytes())
    metrics = []
    for side in ("initial", "final"):
        u = mda.Universe(str(inputs / "probe.tpr"), str(inputs / (side + ".gro")))
        # Express the restricted acceptor chemistry independently through MDAnalysis selections.
        candidates = u.select_atoms(
            "(resname " + " ".join(spec["protein_resnames"]) + " and name O) or "
            "(resname ASP and name OD1 OD2) or (resname GLU and name OE1 OE2) or "
            "(resname ASN and name OD1) or (resname GLN and name OE1)"
        )
        acceptors = [a.index for a in candidates if a.element == "O"
                     and [b.element for b in a.bonded_atoms] == ["C"]]
        if len(acceptors) != expected["typed_acceptors"]:
            raise AssertionError("Independent acceptor selections differ")
        analysis = HydrogenBondAnalysis(
            u, donors_sel=None, hydrogens_sel="resname BEN and name H4 H6 H7 H9",
            acceptors_sel="index " + " ".join(map(str, acceptors)),
            d_a_cutoff=10 * expected["distance_max_nm"],
            d_h_a_angle_cutoff=expected["dha_angle_strictly_above_degrees"], update_selections=False
        ).run()
        # The checked GRO file has contiguous, one-based serials in source order.
        raw_rows = (inputs / (side + ".gro")).read_text("ascii").splitlines()[2:-1]
        serials = [int(row[15:20]) for row in raw_rows]
        observed = {tuple(serials[int(i)] for i in row[1:4]): (row[4] / 10., row[5])
                    for row in analysis.results.hbonds}
        target = {tuple(row[k + "_serial"] for k in ("donor", "hydrogen", "acceptor")): row
                  for row in expected["triples"] if row["class"] in (
                      "retained", "lost" if side == "initial" else "gained")}
        if observed.keys() != target.keys():
            raise AssertionError(f"{side} donor/hydrogen/acceptor triples disagree")
        length_error = max((abs(observed[key][0] - target[key][side + "_da_nm"]) for key in target), default=0.)
        angle_error = max((abs(observed[key][1] - target[key][side + "_dha_deg"]) for key in target), default=0.)
        if length_error > 2e-6 or angle_error > .002:
            raise AssertionError("Independent geometry falls outside the registered tolerance")
        metrics.append({"state": side, "triples_identical": len(target),
                        "max_da_error_nm": length_error, "max_dha_error_deg": angle_error})
    return {"method": "MDAnalysis HydrogenBondAnalysis", "version": mda.__version__, "mode": "endpoints",
            "replay_sha256": sha256(raw).hexdigest(), "states": metrics}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", type=Path, default=Path("cases/3ptb"))
    for key in ("inputs", "run", "out"):
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    result = verify(args.case, args.inputs, args.run)
    with args.out.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")
    print(json.dumps(result["states"]))
