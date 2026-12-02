"""Measure C-alpha distance changes and reference-contact retention on the verified enzyme path."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

import numpy as np

from export_workbench import archive, read_run
from pockettrace.artifacts import json_bytes, tsv_bytes
from pockettrace.trajectory import library

ROOT = Path(__file__).resolve().parents[1]


def reference_retention(distances, reference, cutoff=0.8, factor=1.2):
    values, anchor = (np.asarray(a, dtype=float) for a in (distances, reference))
    if (
        values.shape != anchor.shape
        or values.ndim != 1
        or not np.isfinite(values).all()
        or not np.isfinite(anchor).all()
        or np.any(values < 0)
        or np.any(anchor < 0)
        or not np.isfinite([cutoff, factor]).all()
        or min(cutoff, factor) <= 0
    ):
        raise ValueError(
            "Distances must be matching finite nonnegative vectors with positive thresholds."
        )
    eligible = anchor <= cutoff
    total = int(np.count_nonzero(eligible))
    count = int(np.count_nonzero(values[eligible] <= factor * anchor[eligible]))
    return count, total, count / total if total else None


def build(inputs, run, out):
    mda = library()
    from MDAnalysis.lib.distances import self_distance_array

    m, content = read_run(run, "trajectory")
    source = ROOT / "cases/adk/source.json"
    reg = json.loads(source.read_bytes())
    if m["scientific_definition"]["source_sha256"] != sha256(source.read_bytes()).hexdigest():
        raise ValueError("Run and registered source differ.")
    for name, spec in reg["files"].items():
        if sha256((inputs / name).read_bytes()).hexdigest() != spec["sha256"]:
            raise ValueError("Input bytes differ from the recorded run: " + name)
    if out.exists():
        raise ValueError("Choose a new map directory.")
    u = mda.Universe(str(inputs / "adk.psf"), str(inputs / "adk_dims.dcd"))
    sites = u.select_atoms("name CA")
    if not np.array_equal(sites.resids, np.arange(1, 215)):
        raise ValueError("Expected an ordered C-alpha site for each of the 214 residues.")
    left, right = np.triu_indices(len(sites), k=1)
    keep = (right - left) >= 4
    i, j = left[keep], right[keep]
    traces = []
    maximum = 0.0
    for ts in u.trajectory:
        xyz = sites.positions.astype(float) / 10
        if ts.dimensions is not None or not np.isfinite(xyz).all():
            raise ValueError("The registered trajectory requires finite, nonperiodic coordinates.")
        distances = np.linalg.norm(xyz[i] - xyz[j], axis=1)
        external = self_distance_array(sites.positions)[keep] / 10
        maximum = max(maximum, float(np.max(np.abs(distances - external))))
        traces.append(distances)
    if len(traces) != reg["expected"]["frames"] or maximum > 1e-5:
        raise ValueError("Frame count or independent pair-distance tolerance differs.")
    domain_for = {
        int(r): d
        for d, sel in reg["domains"].items()
        for r in u.select_atoms("name CA and (" + sel + ")").resids
    }
    pairs = [
        [int(a + 1), int(b + 1), float(t0), float(t1)]
        for a, b, t0, t1 in zip(i, j, traces[0], traces[-1], strict=True)
    ]
    rows = []
    for frame, values in enumerate(traces):
        start = reference_retention(values, traces[0])
        end = reference_retention(values, traces[-1])
        rows.append(
            dict(
                frame=frame,
                first_count=start[0],
                first_total=start[1],
                first_fraction=start[2],
                last_count=end[0],
                last_total=end[1],
                last_fraction=end[2],
            )
        )
    data = {
        "case": reg["case_id"],
        "series_fingerprint": m["scientific_fingerprint_sha256"],
        "domain_labels": [domain_for[k] for k in range(1, 215)],
        "pairs": pairs,
        "frames": rows,
        "method": {
            "unit": "nm",
            "minimum_sequence_separation": 4,
            "reference_cutoff_nm": 0.8,
            "retention_factor": 1.2,
            "definition": "Q is the fraction of the reference contact set within 1.2 times that pair's own reference distance.",
        },
        "independent": {
            "implementation": "MDAnalysis self_distance_array",
            "pair_frame_distances": len(traces) * len(i),
            "maximum_difference_nm": maximum,
        },
    }
    files = {
        "contact_map.json": json_bytes(data),
        "domain_metrics_manifest.json": content["run_manifest.json"],
        "source.json": source.read_bytes(),
        "reference_contacts.tsv": tsv_bytes(rows, list(rows[0])),
    }
    table = [
        {
            "residue_a": a,
            "residue_b": b,
            "domain_a": domain_for[a],
            "domain_b": domain_for[b],
            "first_nm": d0,
            "last_nm": d1,
            "change_nm": d1 - d0,
        }
        for a, b, d0, d1 in pairs
    ]
    files["pair_distances.tsv"] = tsv_bytes(table, list(table[0]))
    close_pairs = [[a, b, round(d0, 7), round(d1, 7)] for a, b, d0, d1 in pairs]
    compact = {**data, "pairs": close_pairs}
    out.mkdir(parents=True)
    payload = json.dumps(compact, separators=(",", ":"), allow_nan=False)
    (out / "contact-map-data.js").write_text(
        "globalThis.POCKET_CONTACT_MAP=" + payload + ";\n", encoding="utf-8", newline="\n"
    )
    archive(out / "domain-contact-map.zip", files)
    print(
        f"Independently checked {len(i):,} pair distances in each of {len(traces)} frames. Maximum error {maximum:.3g} nm."
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("inputs", "run", "out"):
        p.add_argument("--" + arg, type=Path, required=True)
    a = p.parse_args()
    try:
        build(a.inputs, a.run, a.out)
    except (ValueError, OSError, KeyError) as error:
        p.exit(2, f"Contact map stopped: {error}\n")
