"""Measure domain opening in the registered biased adenylate kinase DIMS transition."""

from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import tarfile
from urllib.request import urlopen

import numpy as np

from .artifacts import json_bytes, make_manifest, tsv_bytes, write_new
from .geometry import fit_protein, rmsd
from .tutorial_source import check
from .trajectory import library


def acquire(source, path, archive=None):
    record = json.loads(source.read_bytes())
    path.mkdir(exist_ok=True, parents=True)
    missing = []
    for name, spec in record["files"].items():
        f = path / name
        if f.is_file():
            check(f.read_bytes(), spec, name)
        else:
            missing.append(name)
    if not missing:
        return
    with TemporaryDirectory(dir=path) as tmp:
        scratch = Path(tmp)
        pack = record["archive"]
        if archive is None:
            archive = scratch / "source.tar.gz"
            with urlopen(pack["url"], timeout=60) as src, archive.open("xb") as dst:
                size = 0
                while chunk := src.read(1024 * 1024):
                    size += len(chunk)
                    if size > pack["bytes"]:
                        raise ValueError("Source package exceeds its published size.")
                    dst.write(chunk)
        if archive.stat().st_size != pack["bytes"]:
            raise ValueError("Incomplete source archive.")
        check(archive.read_bytes(), pack, "MDAnalysisTests source archive")
        with tarfile.open(archive, "r:gz") as tar:
            for name in missing:
                entry = tar.getmember(pack["prefix"] + name)
                if not entry.isfile() or entry.size != record["files"][name]["bytes"]:
                    raise ValueError("Unexpected data member in the source package.")
                with tar.extractfile(entry) as file:
                    data = file.read()
                check(data, record["files"][name], name)
                (scratch / name).write_bytes(data)
        for name in missing:
            (scratch / name).replace(path / name)


def opening(centers):
    """Return an equal-weight Cα-centroid triangle in nm and degrees."""
    p = np.asarray(centers, dtype=float)
    if p.shape != (3, 3) or not np.isfinite(p).all():
        raise ValueError("Expected three finite three-dimensional domain centers.")
    lid, nmp = p[1] - p[0], p[2] - p[0]
    left, right = np.linalg.norm(lid), np.linalg.norm(nmp)
    if min(left, right) <= 1e-12:
        raise ValueError("Domain centers coincide and cannot define an opening angle.")
    return {
        "core_lid_nm": float(left),
        "core_nmp_nm": float(right),
        "lid_nmp_nm": float(np.linalg.norm(lid - nmp)),
        "opening_deg": float(np.degrees(np.arccos(np.clip(lid @ nmp / (left * right), -1, 1)))),
    }


def measure(source, inputs, out, archive=None):
    mda = library()
    from MDAnalysis.analysis.rms import RMSD
    from MDAnalysis.lib.distances import calc_angles, calc_bonds

    if out.exists():
        raise ValueError("Choose a new output directory.")
    acquire(source, inputs, archive)
    reg = json.loads(source.read_bytes())
    u = mda.Universe(str(inputs / "adk.psf"), str(inputs / "adk_dims.dcd"))
    refs = [mda.Universe(str(inputs / name)) for name in ("adk_closed.pdb", "adk_open.pdb")]

    def identities(group):
        return list(zip(group.resids, group.resnames, group.names, strict=True))

    if any(identities(ref.atoms) != identities(u.atoms) for ref in refs):
        raise ValueError("The two structural references must match all ordered PSF atom identities.")
    backbone = u.select_atoms("backbone")
    groups = list(reg["domains"])
    selections = ["backbone and (" + reg["domains"][key] + ")" for key in groups]
    bb = [u.select_atoms(sel).indices for sel in selections]
    ca = [u.select_atoms("name CA and (" + reg["domains"][key] + ")").indices for key in groups]
    exp = reg["expected"]
    observed = dict(
        atoms=len(u.atoms),
        residues=len(u.residues),
        backbone=len(backbone),
        frames=len(u.trajectory),
        bonds=len(u.bonds),
    )
    if (
        observed != exp
        or sorted(np.concatenate(bb)) != sorted(backbone.indices)
        or len(set(np.concatenate(ca))) != exp["residues"]
    ):
        raise ValueError("The registered domains, topology or frame counts differ.")
    ref0 = u.trajectory[0].positions.astype(float) / 10
    anchors = [ref.atoms.positions.astype(float)[backbone.indices] / 10 for ref in refs]
    bonds = u.bonds.indices
    rows = []
    lo, hi = np.inf, 0.0
    max_angle, max_center = 0.0, 0.0
    for ts in u.trajectory:
        xyz = ts.positions.astype(float) / 10
        if ts.dimensions is not None or not np.isfinite(xyz).all() or not np.isfinite(ts.time):
            raise ValueError(
                "This registered DIMS case requires finite whole coordinates without a periodic box."
            )
        lengths = np.linalg.norm(xyz[bonds[:, 0]] - xyz[bonds[:, 1]], axis=1)
        lo, hi = min(lo, float(lengths.min())), max(hi, float(lengths.max()))
        if lo < 0.03 or hi > 0.25:
            raise ValueError(
                "Covalent continuity is inconsistent with the registered whole-molecule trajectory."
            )
        coords = xyz[backbone.indices]
        transform = fit_protein(coords, ref0[backbone.indices])
        fitted = transform.apply(xyz)
        positions = np.stack([xyz[idx].mean(axis=0) for idx in ca])
        triangle = opening(positions)
        max_angle = max(
            max_angle,
            abs(
                triangle["opening_deg"]
                - np.degrees(calc_angles(positions[1], positions[0], positions[2]))
            ),
        )
        max_center = max(
            max_center, abs(triangle["lid_nmp_nm"] - float(calc_bonds(positions[1], positions[2])))
        )
        anchor_rms = [rmsd(fit_protein(coords, anchor).apply(coords), anchor) for anchor in anchors]
        rows.append(
            {
                "frame": int(ts.frame),
                "stored_time_ps": float(ts.time),
                "backbone_nm": rmsd(fitted[backbone.indices], ref0[backbone.indices]),
                **{
                    key.lower() + "_nm": rmsd(fitted[idx], ref0[idx])
                    for key, idx in zip(groups, bb, strict=True)
                },
                "closed_reference_nm": anchor_rms[0],
                "open_reference_nm": anchor_rms[1],
                **triangle,
            }
        )
    if any(b["stored_time_ps"] <= a["stored_time_ps"] for a, b in zip(rows, rows[1:])):
        raise ValueError("DIMS frame times must be strictly increasing.")
    external = RMSD(u, u, select="backbone", groupselections=selections, ref_frame=0).run().results.rmsd
    local = np.array([[r[col] for col in ("backbone_nm", "core_nm", "lid_nm", "nmp_nm")] for r in rows])
    delta = np.abs(external[:, 2:6] / 10 - local)
    if external.shape != (len(rows), 6) or np.max(delta) > 1e-5 or max_angle > 1e-3 or max_center > 1e-5:
        raise ValueError("Independent QCP/domain geometry exceeded tolerance.")
    checks = {
        "reference_engine": "MDAnalysis RMSD QCP, calc_angles and calc_bonds",
        "rmsd_values": int(delta.size),
        "max_rmsd_error_nm": float(np.max(delta)),
        "centroid_angles": len(rows),
        "max_angle_error_deg": float(max_angle),
        "centroid_distances": len(rows),
        "max_distance_error_nm": float(max_center),
    }
    definition = {
        "case_id": reg["case_id"],
        "data_kind": reg["data_kind"],
        "source_sha256": sha256(source.read_bytes()).hexdigest(),
        "input_files": reg["files"],
        "domains": reg["domains"],
        "geometry": "all-backbone fit to trajectory frame zero; independently fitted structural references; equal-weight C-alpha centers; lengths in nm",
    }
    metrics = {**observed, "shortest_bond_nm": lo, "longest_bond_nm": hi, "independent": checks}
    result = {
        "case_id": reg["case_id"],
        "data_kind": reg["data_kind"],
        "units": {"length": "nm", "angle": "degrees", "stored_time": "ps"},
        "domain_ca_counts": dict(zip(groups, map(len, ca), strict=True)),
        "frames": rows,
        "verification": checks,
    }
    files = {
        "domain_metrics.tsv": tsv_bytes(rows, list(rows[0])),
        "domain_motion.json": json_bytes(result),
    }
    receipt = make_manifest("trajectory", definition, metrics, files, {"mdanalysis": mda.__version__})
    write_new(out, {**files, "run_manifest.json": json_bytes(receipt)})
    return result
