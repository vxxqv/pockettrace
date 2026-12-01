"""Test actual TPR mapping with generated coordinates in two binary formats and a short-run rejection."""

import argparse
import json
from pathlib import Path
import shutil

import MDAnalysis as mda
import numpy as np

from pockettrace.artifacts import json_bytes
from pockettrace.register import bind
from pockettrace.sources import source_files, verified_bytes
from pockettrace.trajectory import analyze


def check(case, inputs, out, smoke):
    _, locked = source_files(case)
    out.mkdir(parents=True, exist_ok=False)
    for name in ("probe.tpr", "initial.gro"):
        (out / name).write_bytes(verified_bytes(inputs / name, locked[name]))
    spec = out / "selections.json"
    spec.write_bytes((case / "selections.json").read_bytes())
    u = mda.Universe(str(out / "initial.gro"))
    original = u.atoms.positions.copy()
    report = {"data_kind": "generated topology validation", "transformation": "known uniform translations",
              "length_units": "nm", "formats": {}}
    for ext in ("trr", "xtc"):
        framefile = out / f"translated.{ext}"
        with mda.Writer(str(framefile), n_atoms=len(original)) as writer:
            for i in range(5):
                u.atoms.positions = original + i * np.array([.04, .02, -.03])  # native MDAnalysis display units are angstrom
                u.trajectory.ts.time = float(i)
                writer.write(u.atoms)
        manifest = out / f"{ext}-fixture.json"
        bind(manifest, out / "probe.tpr", out / "initial.gro", spec, framefile,
             "Five synthetic rigid translations of the registered 3PTB reference", f"rigid-{ext}", "same_as_topology",
             kind="topology_validation_fixture")
        result = analyze(manifest)
        maximum = max(r["ligand_named_rmsd_nm"] for r in result.frames)
        unstable = sum(r["occupancy"] not in (0., 1.) for r in result.residues)
        if maximum >= .0001 or unstable or result.qc["valid_frames"] != 5:
            raise ValueError(f"{ext} did not recover rigid-motion invariance")
        report["formats"][ext] = {"validated_frames": len(result.frames), "time_ps": [r["time_ps"] for r in result.frames],
                                  "max_ligand_rmsd_nm": maximum, "nonconstant_residue_contacts": unstable,
                                  "atom_count": result.qc["atom_count"], "source_kind": result.qc["data_kind"]}
    if smoke:
        actual = out / "smoke.xtc"
        shutil.copyfile(smoke, actual)
        path = out / "single-frame.json"
        bind(path, out / "probe.tpr", out / "initial.gro", spec, actual,
             "PocketTrace bounded 250-step GROMACS execution", "smoke", "same_as_topology")
        try:
            analyze(path)
        except ValueError as exc:
            if "at least three selected frames" not in str(exc):
                raise
            report["bounded_xtc_rejected"] = str(exc)
        else:
            raise ValueError("The short smoke output incorrectly passed the frame threshold.")
    (out / "verification.json").write_bytes(json_bytes(report))
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", required=True, type=Path)
    parser.add_argument("--inputs", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--smoke-xtc", type=Path)
    args = parser.parse_args()
    check(args.case, args.inputs, args.out, args.smoke_xtc)
