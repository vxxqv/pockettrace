"""Generate inspectable synthetic coordinates with a known contact switch and C-alpha fluctuation."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np


NAMES = [(1, "ALA", "CA"), (2, "GLY", "CA"), (3, "SER", "CA"), (4, "VAL", "CA"),
         (5, "BEN", "C1"), (5, "BEN", "C2")]
CA = np.array([[1, 1, 1], [1.36, 1, 1], [1.36, 1.36, 1], [1, 1.36, 1]])
HEIGHTS = {"intermittent": [.30, .40, .50, .40, .30], "stationary": [.30] * 5,
           "rigid": [.30] * 5, "boundary": [.30, .40, .50, .40, .30],
           "outside": [.55] * 5, "threshold": [.399, .400, .401, .400, .399]}


def dump(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8", newline="\n")


def asset(path):
    return {"file": path.name, "sha256": sha256(path.read_bytes()).hexdigest()}


def coordinates(height, offset):
    ca = CA.copy()
    ca[3, 2] += offset
    return np.vstack((ca, [[1, 1, 1 + height], [1.12, 1, 1 + height]]))


def gro_bytes(xyz, time, names=NAMES, box=(4, 4, 4)):
    lines = [f"PocketTrace synthetic fixture t={time:.4f}", str(len(names))]
    for i, ((resid, resname, name), (x, y, z)) in enumerate(zip(names, xyz, strict=True), 1):
        lines.append(f"{resid:5d}{resname:<5s}{name:>5s}{i:5d}{x:8.3f}{y:8.3f}{z:8.3f}")
    lines.append(" ".join(f"{value:.5f}" for value in box))
    return ("\n".join(lines) + "\n").encode("ascii")


def generate(out, variant="intermittent", write_xtc=False, seed=None):
    out.mkdir(parents=True, exist_ok=False)
    reference = out / "reference.gro"
    reference.write_bytes(gro_bytes(coordinates(.30, 0), 0))
    selection = {
        "schema_version": 1, "case_id": "fixture", "units": "nm", "protein_resnames": ["ALA", "GLY", "SER", "VAL"],
        "expected_protein_residues": 4, "fit_ca_resids": [1, 2, 3], "measure_ca_resids": "all",
        "max_ca_step_nm": .55, "pocket_anchor": {"resid": 1, "resname": "ALA", "name": "CA"},
        "ligand": {"resid": 5, "resname": "BEN", "imaging_anchor": "C1", "max_bond_nm": .19,
                   "heavy_atoms": {"C1": ["C", 1, 0.0], "C2": ["C", 1, 0.0]},
                   "heavy_bonds": [["C1", "C2", 1]], "equivalent_generators": [[["C1", "C2"]]]},
        "contacts": {"cutoff_nm": .4, "selection": "protein and ligand heavy atoms", "comparison": "inclusive"},
    }
    case_file = out / "selection.json"
    dump(case_file, selection)
    heights = HEIGHTS[variant]
    offsets = np.zeros(5) if variant in ("stationary", "rigid") else np.linspace(-.06, .06, 5)
    if seed is not None:
        rng = np.random.default_rng(seed)
        heights = np.round(np.asarray(heights) + rng.normal(0, .008, len(heights)), 3)
    frames = []
    arrays = []
    for i, (height, offset) in enumerate(zip(heights, offsets, strict=True)):
        xyz = coordinates(height, offset)
        if variant == "boundary":
            xyz = (xyz + [2.75, 0, 0]) % 4
        if variant == "rigid":
            angle = i * np.pi / 2
            rotation = np.array([[np.cos(angle), -np.sin(angle), 0], [np.sin(angle), np.cos(angle), 0], [0, 0, 1]])
            xyz = ((xyz - 1) @ rotation + 1 + i * np.array([.12, .03, .05])) % 4
        path = out / f"frame-{i:03d}.gro"
        path.write_bytes(gro_bytes(xyz, i))
        frames.append({**asset(path), "time_ps": float(i)})
        arrays.append(xyz)
    common = {"schema_version": 1, "kind": "synthetic_fixture",
              "source": f"PocketTrace generated {variant} geometry; seed {seed}", "replica_id": f"{variant}-{seed}",
              "units": {"length": "nm", "time": "ps"}, "reference": asset(reference), "topology": asset(reference),
              "selection": asset(case_file)}
    dump(out / "series.json", {**common, "frames": frames})
    if write_xtc:
        import MDAnalysis as mda
        u = mda.Universe(str(reference))
        xtc = out / "frames.xtc"
        with mda.Writer(str(xtc), n_atoms=u.atoms.n_atoms, precision=3) as writer:
            for i, xyz in enumerate(arrays):
                u.atoms.positions = xyz * 10.0
                u.trajectory.ts.time = float(i)
                writer.write(u.atoms)
        record = {**asset(xtc), "topology_sha256": common["topology"]["sha256"],
                  "reference_sha256": common["reference"]["sha256"], "atom_order": "same_as_topology"}
        dump(out / "binary-series.json", {**common, "trajectory": record})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--variant", choices=list(HEIGHTS), default="intermittent")
    parser.add_argument("--with-xtc", action="store_true")
    parser.add_argument("--seed", type=int, help="add independently seeded synthetic variation to ligand height")
    args = parser.parse_args()
    generate(args.out, args.variant, args.with_xtc, args.seed)
    print(f"Generated {args.variant} fixture in {args.out}")


if __name__ == "__main__":
    main()
