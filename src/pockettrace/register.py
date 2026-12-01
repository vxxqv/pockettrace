"""Bind one local XTC or TRR to an explicit reference, topology and atom-order declaration."""

from hashlib import sha256
from pathlib import Path
import json

from .artifacts import json_bytes


def asset(root, path):
    candidate = path.resolve(strict=True)
    if not candidate.is_file() or not candidate.is_relative_to(root):
        raise ValueError(f"Place {path.name} inside the manifest directory or one of its subdirectories.")
    with candidate.open("rb") as stream:
        digest = sha256()
        while chunk := stream.read(1048576):
            digest.update(chunk)
    return {"file": candidate.relative_to(root).as_posix(), "sha256": digest.hexdigest()}


def bind(output, topology, reference, selection, frames, origin, replica, order, kind="provided_trajectory"):
    root = output.resolve().parent
    if order != "same_as_topology" or not origin.strip() or not replica.strip():
        raise ValueError("Source, replica ID and the explicit atom-order declaration are required.")
    if kind not in ("provided_trajectory", "topology_validation_fixture"):
        raise ValueError("Unknown TPR-backed evidence type.")
    if topology.suffix.lower() != ".tpr" or reference.suffix.lower() != ".gro" or frames.suffix.lower() not in (".xtc", ".trr"):
        raise ValueError("Expected a TPR topology, a GRO reference and XTC or TRR coordinates.")
    top, ref, spec, trajectory = (asset(root, p) for p in (topology, reference, selection, frames))
    if json.loads(selection.read_bytes()).get("topology_evidence", {}).get("sha256") != top["sha256"]:
        raise ValueError("The selection contract must name the digest of this TPR.")
    result = {"schema_version": 1, "kind": kind, "source": origin, "replica_id": replica,
              "units": {"length": "nm", "time": "ps"}, "reference": ref, "topology": top, "selection": spec,
              "trajectory": {**trajectory, "topology_sha256": top["sha256"], "reference_sha256": ref["sha256"],
                             "atom_order": order}}
    with output.open("xb") as stream:
        stream.write(json_bytes(result))
    return result
