"""Compare like-for-like analysis windows while preserving the experimental unit."""

from hashlib import sha256
from statistics import mean
import numpy as np

from .artifacts import fingerprint, json_bytes, make_manifest, tsv_bytes, write_new
from .trajectory import analyze


def panel(manifests, start, stop, stride):
    if not 2 <= len(manifests) <= 24:
        raise ValueError("supply between two and 24 independently identified series")
    first = None
    replicas, residues, frame_ids, names = [], {}, set(), set()
    for path in manifests:
        series = analyze(path, start, stop, stride)
        inputs = series.definition["input_manifest"]
        identity = inputs.get("replica_id")
        if not isinstance(identity, str) or not identity.strip() or identity in names:
            raise ValueError("each series requires a distinct, nonempty replica_id")
        source_data = ([r["sha256"] for r in inputs["frames"]] if "frames" in inputs
                       else [inputs["trajectory"]["sha256"]])
        signature = fingerprint(source_data)
        if signature in frame_ids:
            raise ValueError("the same frame series was supplied more than once")
        names.add(identity)
        frame_ids.add(signature)
        qc = series.qc
        compatible = {"kind": qc["data_kind"], "reference": inputs["reference"]["sha256"],
                      "topology": inputs["topology"]["sha256"], "selection": inputs["selection"]["sha256"],
                      "units": inputs["units"], "cutoff_nm": qc["contacts_cutoff_nm"],
                      "residue_order": [[r["resid"], r["resname"]] for r in series.residues]}
        if first is None:
            first = compatible
        elif compatible != first:
            raise ValueError("replica evidence types, topology, reference, selections or residue identities differ")
        times = [r["time_ps"] for r in series.frames]
        if replicas and (len(times) != len(replicas[0]["time_ps"]) or
                         not np.allclose(times, replicas[0]["time_ps"], rtol=0, atol=1e-7)):
            raise ValueError("replica time grids differ for the declared analysis window")
        values = [r["ligand_named_rmsd_nm"] for r in series.frames]
        replicas.append({"replica_id": identity, "source_manifest_sha256": sha256(path.read_bytes()).hexdigest(),
                         "frame_source_sha256": signature, "time_ps": times, "frames": len(times),
                         "start_ps": qc["start_ps"], "end_ps": qc["end_ps"], "stride_ps": qc["stride_ps"],
                         "ligand_rmsd_nm": values, "mean_ligand_rmsd_nm": mean(values),
                         "fit_ca_count": qc["fit_atoms"], "measured_ca_count": qc["measured_ca_atoms"]})
        for row in series.residues:
            key = (row["resid"], row["resname"])
            residues.setdefault(key, []).append({"replica_id": identity, "occupancy": row["occupancy"],
                                                 "rmsf_nm": row["ca_rmsf_nm"]})
    metrics = []
    for (number, name), values in residues.items():
        occ = [x["occupancy"] for x in values]
        metrics.append({"resid": number, "resname": name, "replicas": values, "mean_occupancy": mean(occ),
                        "min_occupancy": min(occ), "max_occupancy": max(occ),
                        "missing_rmsf": sum(x["rmsf_nm"] is None for x in values)})
    return {"schema_version": 1, "mode": "replicates", "data_kind": first["kind"],
            "window": {"start": start, "stop_exclusive": stop, "stride": stride},
            "compatibility": first, "replicas": replicas, "residues": metrics,
            "interpretation": "Each series has equal weight. The range describes the observed replicas."}


def write_panel(manifests, out, start=0, stop=None, stride=1):
    result = panel(manifests, start, stop, stride)
    rows = [{"resid": row["resid"], "resname": row["resname"], **rep}
            for row in result["residues"] for rep in row["replicas"]]
    files = {"replicates.json": json_bytes(result), "replica_residues.tsv": tsv_bytes(rows)}
    definition = {"inputs": [r["source_manifest_sha256"] for r in result["replicas"]],
                  "window": result["window"], "compatibility": result["compatibility"],
                  "data_kind": result["data_kind"]}
    receipt = make_manifest("replicates", definition,
                            {"replicas": len(result["replicas"]), "residues": len(result["residues"])}, files)
    write_new(out, {**files, "run_manifest.json": json_bytes(receipt)})
    return result
