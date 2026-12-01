"""Measure each continuous segment of the paired public ProLIF PDB/XTC teaching excerpt."""

from hashlib import sha256
import json
import numpy as np

from .artifacts import json_bytes, make_manifest, tsv_bytes, write_new
from .contact_states import representatives
from .geometry import fit_protein, minimum_image, rmsd
from .trajectory import library
from .tutorial_source import check


def segments(times):
    times = np.asarray(times, dtype=float)
    if times.ndim != 1 or len(times) < 3 or not np.isfinite(times).all():
        raise ValueError("Need a finite vector of at least three source timestamps.")
    cuts = np.flatnonzero(np.diff(times) <= 0) + 1
    blocks = np.split(np.arange(len(times)), cuts)
    if any(len(b) < 3 or np.any(np.diff(times[b]) <= 0) for b in blocks):
        raise ValueError("Each recorded time segment needs at least three strictly ordered samples.")
    return [(int(b[0]), int(b[-1]) + 1) for b in blocks]


def principal_plane(values):
    points = np.asarray(values, dtype=float)
    if points.ndim < 2 or len(points) < 3 or not np.isfinite(points).all():
        raise ValueError("Invalid feature matrix.")
    flat = points.reshape(len(points), -1)
    centered = flat - flat.mean(axis=0)
    _, s, v = np.linalg.svd(centered, full_matrices=False)
    if s[0] <= np.finfo(float).eps:
        return {"scores": np.zeros((len(points), 2)).tolist(), "explained_fraction": [0.0, 0.0]}
    axes = v[:2].copy()
    for axis in axes:
        if axis[np.argmax(np.abs(axis))] < 0:
            axis *= -1
    return {
        "scores": (centered @ axes.T).tolist(),
        "explained_fraction": ((s[:2] ** 2) / np.sum(s**2)).tolist(),
    }


def radius_fluctuations(xyz):
    data = np.asarray(xyz, dtype=float)
    return np.sqrt(np.mean(np.sum((data - data.mean(axis=0)) ** 2, axis=2), axis=0))


def analyze(source, inputs, out):
    record = json.loads(source.read_bytes())
    for name, spec in record["files"].items():
        check((inputs / name).read_bytes(), spec, name)
    mda = library()
    u = mda.Universe(str(inputs / "top.pdb"), str(inputs / "traj.xtc"))
    ref = mda.Universe(str(inputs / "top.pdb"))
    atoms = u.atoms
    identities = list(zip(atoms.chainIDs, atoms.resids, atoms.resnames, atoms.names, strict=True))
    ca = u.select_atoms("protein and name CA")
    protein = u.select_atoms("protein and not element H")
    ligand = u.select_atoms(
        "chainID "
        + record["ligand_chain"]
        + " and resname "
        + record["ligand_resname"]
        + " and not element H"
    )
    bounds = u.bonds.indices
    if (
        len(atoms) != record["atoms"]
        or len(set(identities)) != len(atoms)
        or len(ligand) != record["ligand_heavy_atoms"]
        or len(ca) != record["protein_ca"]
        or len(set(ca.resindices)) != len(ca)
        or len(u.trajectory) != record["source_frames"]
    ):
        raise ValueError("Topology or frame dimensions differ from the registered public pair.")
    if not np.array_equal(ca.resindices, protein.residues.resindices) or np.any(
        np.diff(protein.resindices) < 0
    ):
        raise ValueError("Each mapped protein residue must have one C-alpha and contiguous heavy atoms.")
    starts = np.r_[0, np.flatnonzero(np.diff(protein.resindices)) + 1]
    pidx, lidx, cidx = protein.indices, ligand.indices, ca.indices
    fragments = u.select_atoms("protein").fragments
    if len(fragments) != 2 or len(ligand.fragments) != 1:
        raise ValueError("Registered molecular fragments changed.")
    fragments = [group.indices for group in fragments] + [ligand.fragments[0].indices]
    reference = ref.atoms.positions.astype(float) / 10
    selected_labels = [{"chain": a.chainID, "resid": int(a.resid), "name": a.resname} for a in ca]
    times, minima, poses, aligned_ca, frame_info = [], [], [], [], []
    max_bond, max_fraction, max_anchor_error = 0.0, 0.0, 0.0
    for frame in u.trajectory:
        if frame.dimensions is None or not np.allclose(frame.dimensions[3:], 90, rtol=0, atol=1e-5):
            raise ValueError("The registered case requires an orthorhombic periodic cell.")
        xyz = atoms.positions.astype(float) / 10
        box = frame.dimensions[:3].astype(float) / 10
        if not np.isfinite(xyz).all() or not np.isfinite(box).all() or np.any(box <= 1.0):
            raise ValueError("Invalid coordinates or unit-cell lengths.")
        if frame.frame == 0:
            max_anchor_error = float(np.max(np.linalg.norm(minimum_image(xyz - reference, box), axis=1)))
            if max_anchor_error > 0.0002:
                raise ValueError("PDB does not geometrically match XTC frame zero in atom order.")
        # These deposited molecules are whole. Enforce that condition on every bond,
        # and carry the receptor fragments and ligand into the same reference image.
        lengths = np.linalg.norm(xyz[bounds[:, 0]] - xyz[bounds[:, 1]], axis=1)
        if lengths.max() > 0.25 or lengths.min() < 0.04:
            raise ValueError("Broken molecular image or implausible bonded distance.")
        max_bond = max(max_bond, float(lengths.max()))
        center = xyz[fragments[0]].mean(axis=0)
        for frag in fragments[1:]:
            offset = xyz[frag].mean(axis=0) - center
            imaged = minimum_image(offset, box, require_unique=True)
            max_fraction = max(max_fraction, float(np.max(np.abs(imaged / box))))
            xyz[frag] += imaged - offset
        raw = xyz[pidx, None, :] - xyz[None, lidx, :]
        image = minimum_image(raw, box)
        atom_min = np.min(np.einsum("ijk,ijk->ij", image, image), axis=1)
        minima.append(np.sqrt(np.minimum.reduceat(atom_min, starts)))
        transform = fit_protein(xyz[cidx], reference[cidx])
        cal = transform.apply(xyz[cidx])
        pose = transform.apply(xyz[lidx])
        aligned_ca.append(cal)
        poses.append(pose)
        times.append(float(frame.time))
        frame_info.append(
            {
                "source_frame": int(frame.frame),
                "stored_time_ps": float(frame.time),
                "protein_fit_rmsd_nm": rmsd(cal, reference[cidx]),
                "named_ligand_rmsd_nm": rmsd(pose, reference[lidx]),
            }
        )
    spans = segments(times)
    if [list(x) for x in spans] != record["segment_spans"]:
        raise ValueError("The published ordered-frame segments changed.")
    minima, poses, aligned_ca = map(np.asarray, (minima, poses, aligned_ca))
    ligand_names = list(map(str, ligand.names))
    pocket = np.argsort(minima.min(axis=0), kind="stable")[:18].tolist()
    ligand_bonds = [
        [list(lidx).index(i), list(lidx).index(j)] for i, j in bounds if i in lidx and j in lidx
    ]
    analyses = []
    for i, (lo, hi) in enumerate(spans):
        section = minima[lo:hi]
        fit = principal_plane(poses[lo:hi])
        fraction = (section <= 0.4 + 1e-12).mean(axis=0)
        analyses.append(
            {
                "id": i + 1,
                "start": lo,
                "stop": hi,
                "frames": hi - lo,
                "stored_time_first_ps": times[lo],
                "stored_time_last_ps": times[hi - 1],
                "occupancy_fraction": fraction.tolist(),
                "ca_rmsf_nm": radius_fluctuations(aligned_ca[lo:hi]).tolist(),
                "pca": fit,
                "contact_states": representatives(section <= 0.4 + 1e-12),
            }
        )
        for j in range(lo, hi):
            frame_info[j]["segment"] = i + 1
            frame_info[j]["within_segment_frame"] = j - lo
    result = {
        "case_id": record["case_id"],
        "data_kind": "public_tutorial_trajectory",
        "mode": "trajectory",
        "clock_note": record["time_convention"],
        "units": {"length": "nm", "stored_time": "ps"},
        "residues": selected_labels,
        "ligand_names": ligand_names,
        "ligand_bonds": ligand_bonds,
        "segments": analyses,
        "frames": frame_info,
        "minimum_distances_nm": minima.tolist(),
        "visual_pocket_indices": pocket,
        "aligned_pocket_ca_nm": aligned_ca[:, pocket, :].round(5).tolist(),
        "aligned_ligand_nm": poses.round(5).tolist(),
        "qc": {
            "first_frame_maximum_identity_error_nm": max_anchor_error,
            "max_bond_nm": max_bond,
            "max_fragment_center_box_fraction": max_fraction,
            "atom_identities": len(identities),
            "source_frames": len(times),
            "protein_ca_count": len(ca),
            "protein_heavy_atoms": len(protein),
            "ligand_heavy_atoms": len(ligand),
            "bonds_checked_each_frame": len(bounds),
            "clock_resets": len(spans) - 1,
        },
    }
    files = {"public_series.json": json_bytes(result), "frame_metrics.tsv": tsv_bytes(frame_info)}
    freqs = [
        {
            "segment": block["id"],
            "chain": r["chain"],
            "resid": r["resid"],
            "resname": r["name"],
            "valid_frames": block["frames"],
            "contact_fraction_0.40nm": block["occupancy_fraction"][j],
            "ca_rmsf_nm": block["ca_rmsf_nm"][j],
        }
        for block in analyses
        for j, r in enumerate(selected_labels)
    ]
    files["residue_metrics.tsv"] = tsv_bytes(freqs)
    definition = {
        "data_kind": result["data_kind"],
        "case_id": record["case_id"],
        "input_hashes": record["files"],
        "source_lock_sha256": sha256(source.read_bytes()).hexdigest(),
        "fit": "all 302 protein C-alpha, equal weights to PDB",
        "distance": "minimum periodic protein-residue and ligand heavy-atom separation in nm",
        "occupancy_cutoff_nm": 0.4,
        "source_frame_spans": record["segment_spans"],
        "pca": "per-segment centered named ligand heavy atoms in the protein-fitted frame",
        "rmsf": "per-segment population RMSF about each fitted C-alpha mean",
    }
    receipt = make_manifest(
        "trajectory", definition, result["qc"], files, {"mdanalysis": mda.__version__}
    )
    write_new(out, {**files, "run_manifest.json": json_bytes(receipt)})
    return result
