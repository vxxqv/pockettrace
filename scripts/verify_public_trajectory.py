"""Compare every public frame/residue distance and independent QCP fits to the recorded trajectory."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import MDAnalysis as mda
from MDAnalysis.analysis.align import rotation_matrix
from MDAnalysis.lib.distances import distance_array
import numpy as np


def check(inputs, run, source):
    record = json.loads(source.read_bytes())
    raw = (run / "public_series.json").read_bytes()
    result = json.loads(raw)
    receipt = json.loads((run / "run_manifest.json").read_bytes())
    if receipt["outputs"]["public_series.json"]["sha256"] != sha256(raw).hexdigest():
        raise ValueError("Public series differs from its receipt.")
    for name, spec in record["files"].items():
        if sha256((inputs / name).read_bytes()).hexdigest() != spec["sha256"]:
            raise ValueError("Source hash mismatch")
    ref = mda.Universe(str(inputs / "top.pdb"))
    u = mda.Universe(str(inputs / "top.pdb"), str(inputs / "traj.xtc"))
    ca = u.select_atoms("protein and name CA")
    ca0 = ref.select_atoms("protein and name CA").positions.astype(float)
    heavy = u.select_atoms("protein and not element H")
    lig = u.select_atoms("chainID G and resname LIG and not element H")
    lig0 = ref.atoms[lig.indices].positions.astype(float)
    starts = np.r_[0, np.flatnonzero(np.diff(heavy.resindices)) + 1]
    selected = []
    aligned_ca = []
    poses = []
    max_distance = 0.0
    max_rmsd = 0.0
    perframe = []
    for ts, row in zip(u.trajectory, result["frames"], strict=True):
        if ts.frame != row["source_frame"] or float(ts.time) != row["stored_time_ps"]:
            raise ValueError("Frame map mismatch")
        distances = distance_array(heavy.positions, lig.positions, box=ts.dimensions)
        minimum = np.minimum.reduceat(distances.min(axis=1), starts) / 10.0
        selected.append(minimum)
        max_distance = max(
            max_distance, float(np.max(np.abs(minimum - result["minimum_distances_nm"][ts.frame])))
        )
        a = ca.positions.astype(float)
        center = a.mean(axis=0)
        rotation, _ = rotation_matrix(a - center, ca0 - ca0.mean(axis=0))
        moved = (lig.positions.astype(float) - center) @ rotation.T + ca0.mean(axis=0)
        cal = (a - center) @ rotation.T + ca0.mean(axis=0)
        rmsd = float(np.sqrt(np.mean(np.sum((moved - lig0) ** 2, axis=1))) / 10)
        max_rmsd = max(max_rmsd, abs(rmsd - row["named_ligand_rmsd_nm"]))
        aligned_ca.append(cal / 10)
        poses.append(moved / 10)
        perframe.append(int(ts.frame))
    max_rmsf, max_occupancy, max_pca = 0.0, 0.0, 0.0
    for segment in result["segments"]:
        lo, hi = segment["start"], segment["stop"]
        positions = np.stack(aligned_ca[lo:hi])
        fluct = np.sqrt(positions.var(axis=0, ddof=0).sum(axis=1))
        max_rmsf = max(max_rmsf, float(np.abs(fluct - segment["ca_rmsf_nm"]).max()))
        contact = np.array(selected[lo:hi]) <= 0.4 + 1e-12
        max_occupancy = max(
            max_occupancy, float(np.abs(contact.mean(axis=0) - segment["occupancy_fraction"]).max())
        )
        matrix = np.array(poses[lo:hi]).reshape(hi - lo, -1)
        matrix = matrix - matrix.mean(axis=0)
        gram = matrix @ matrix.T
        eigen = np.maximum(np.linalg.eigvalsh(gram), 0)[::-1]
        max_pca = max(
            max_pca,
            float(np.max(np.abs(eigen[:2] / eigen.sum() - segment["pca"]["explained_fraction"]))),
        )
    if max(max_distance, max_rmsd, max_rmsf) > 2e-6 or max_occupancy > 0 or max_pca > 1e-7:
        raise ValueError("Numerical discrepancy exceeded tolerance.")
    return {
        "schema_version": 1,
        "mode": "public_tutorial_trajectory",
        "source_output_sha256": sha256(raw).hexdigest(),
        "engine": "MDAnalysis distance_array and QCP rotation; coordinate covariance eigenspectrum",
        "version": mda.__version__,
        "source_frames": len(perframe),
        "residue_distances": len(perframe) * len(ca),
        "aligned_ligand_rmsds": len(perframe),
        "segment_residue_occupancies": len(result["segments"]) * len(ca),
        "max_distance_error_nm": max_distance,
        "max_rmsd_error_nm": max_rmsd,
        "max_rmsf_error_nm": max_rmsf,
        "max_occupancy_error": max_occupancy,
        "max_pca_fraction_error": max_pca,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("source", "run", "inputs", "out"):
        p.add_argument("--" + name, type=Path, required=True)
    a = p.parse_args()
    value = check(a.inputs, a.run, a.source)
    with a.out.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(value, f, indent=2, allow_nan=False)
        f.write("\n")
    print(json.dumps(value))
