"""Validate an ordered topology/frame series before measuring occupancy and fluctuations."""

from dataclasses import dataclass
from hashlib import sha256
import json
import math
from pathlib import Path
import re

import numpy as np

from .contacts import closest_contacts, in_contact
from .geometry import fit_protein, rmsd
from .gro import Frame, box_lengths, read_gro, require_same_atoms
from .selections import resolve, whole_selection


MIN_FRAMES = 3
MAX_FRAMES = 10000
TIME = re.compile(r"(?:^|\s)t\s*=\s*([-+]?(?:\d*\.\d+|\d+)(?:[eE][-+]?\d+)?)\b")


def library():
    try:
        import MDAnalysis as mda
    except ImportError as error:
        raise ValueError("install the trajectory extra with python -m pip install 'pockettrace[trajectory]'") from error
    if mda.__version__ != "2.11.0":
        raise ValueError("the frame reader requires MDAnalysis 2.11.0")
    return mda


def hashed_input(root, entry):
    name = entry["file"]
    if not isinstance(name, str) or not name or Path(name).is_absolute() or ".." in Path(name).parts:
        raise ValueError("manifest filenames must be local relative paths")
    path = (root / name).resolve()
    if not path.is_relative_to(root.resolve()) or not path.is_file():
        raise ValueError(f"missing or external frame-series input {name}")
    with path.open("rb") as stream:
        actual = sha256()
        while chunk := stream.read(1024 * 1024):
            actual.update(chunk)
    if actual.hexdigest() != entry["sha256"]:
        raise ValueError(f"SHA-256 mismatch for {name}")
    return path


def load_reference(root, manifest, mda):
    kind = manifest["kind"]
    selection_path = hashed_input(root, manifest["selection"])
    spec = json.loads(selection_path.read_text(encoding="utf-8"))
    ref_path = hashed_input(root, manifest["reference"])
    reference = read_gro(ref_path.read_bytes())
    sel = resolve(reference, spec)
    topology_path = hashed_input(root, manifest["topology"])
    ref_u = mda.Universe(str(ref_path))
    topo = mda.Universe(str(topology_path))
    if (len(topo.atoms) != len(reference.atoms) or not np.array_equal(topo.atoms.names, ref_u.atoms.names) or
            not np.array_equal(topo.atoms.resnames, ref_u.atoms.resnames) or
            not np.array_equal(topo.atoms.resindices, ref_u.atoms.resindices)):
        raise ValueError("topology and reference disagree in atom order, residue names or residue membership")
    if kind in ("provided_trajectory", "topology_validation_fixture"):
        if topology_path.suffix.lower() != ".tpr":
            raise ValueError("a measured trajectory requires a matched TPR topology")
        if not manifest.get("source") or not isinstance(manifest["source"], str):
            raise ValueError("a measured trajectory requires a source description or accession")
        if spec.get("topology_evidence", {}).get("sha256") != manifest["topology"]["sha256"]:
            raise ValueError("selection graph and supplied TPR have different source digests")
        verify_ligand_topology(topo, spec, sel)
    elif kind == "synthetic_fixture":
        if spec["case_id"] != "fixture" or topology_path.suffix.lower() != ".gro":
            raise ValueError("a synthetic series requires its declared fixture topology and selection")
        require_same_atoms(reference, read_gro(topology_path.read_bytes()))
    else:
        raise ValueError("unknown frame-series evidence kind")
    return reference, sel, spec, topology_path


def verify_ligand_topology(universe, spec, sel):
    atoms = universe.atoms[sel.ligand]
    names = list(sel.ligand_names)
    graph = spec["ligand"]
    if list(atoms.names) != names:
        raise ValueError("registered ligand atoms disagree with the parsed TPR")
    by_index = {int(index): name for index, name in zip(sel.ligand, names)}
    actual_edges = {frozenset((by_index[i], by_index[j])) for i, j in universe.bonds.indices
                    if i in by_index and j in by_index}
    expected = {frozenset((i, j)) for i, j, _ in graph["heavy_bonds"]}
    if actual_edges != expected:
        raise ValueError("registered ligand connectivity differs from the parsed TPR")
    for name, atom in zip(names, atoms):
        if str(atom.element).upper() != graph["heavy_atoms"][name][0] or not math.isclose(
                atom.charge, graph["heavy_atoms"][name][2], rel_tol=1e-5, abs_tol=1e-6):
            raise ValueError("registered ligand element or charge differs from the parsed TPR")


def chronological(times):
    values = np.asarray(times, dtype=float)
    if values.ndim != 1 or not MIN_FRAMES <= len(values) <= MAX_FRAMES or not np.isfinite(values).all():
        raise ValueError(f"expected {MIN_FRAMES} to {MAX_FRAMES} finite frame times")
    gaps = np.diff(values)
    if np.any(gaps <= 0) or not np.allclose(gaps, gaps[0], atol=1e-7, rtol=1e-6):
        raise ValueError("frame times must be strictly increasing on the declared uniform sampling grid")
    return float(gaps[0])


def gro_frames(root, entries, mda, reference):
    pointers, raw_hashes = set(), set()
    for item in entries:
        path = hashed_input(root, item)
        if path in pointers or item["sha256"] in raw_hashes:
            raise ValueError("a frame file is repeated in the series")
        pointers.add(path)
        raw_hashes.add(item["sha256"])
        frame = read_gro(path.read_bytes())
        require_same_atoms(reference, frame)
        embedded = TIME.search(frame.title)
        if not embedded or not math.isclose(float(embedded[1]), item["time_ps"], abs_tol=1e-7, rel_tol=0):
            raise ValueError("the GRO frame title time and the frame manifest disagree")
        with mda.coordinates.GRO.GROReader(str(path), convert_units=False) as reader:
            ts = reader.ts
            if (reader.n_frames != 1 or ts.dimensions is None or
                    not np.allclose(ts.positions, frame.xyz, rtol=2e-7, atol=1e-6) or
                    not np.allclose(ts.dimensions[:3], frame.box, rtol=2e-7, atol=1e-6)):
                raise ValueError("independent frame reader disagrees about coordinate units, box or frame count")
        yield float(item["time_ps"]), frame


def binary_frames(root, record, mda, reference, start, stop, stride):
    path = hashed_input(root, record)
    if path.suffix.lower() not in (".xtc", ".trr"):
        raise ValueError("the binary adapter supports XTC and TRR")
    fmt = path.suffix.lower()[1:].upper()
    with mda.coordinates.core.reader(str(path), format=fmt, convert_units=False) as reader:
        if reader.n_atoms != len(reference.atoms) or reader.units.get("length") != "nm" or reader.units.get("time") != "ps":
            raise ValueError("trajectory atom count or native units differ from the matched topology")
        if stop is None:
            stop = reader.n_frames
        if not 0 <= start < stop <= reader.n_frames or not MIN_FRAMES <= len(range(start, stop, stride)) <= MAX_FRAMES:
            raise ValueError("a binary analysis window needs a bounded frame range with at least three selected frames")
        for ordinal in range(start, stop, stride):
            ts = reader[ordinal]
            if not ts.has_positions or ts.dimensions is None or not np.allclose(ts.dimensions[3:], 90, rtol=0, atol=1e-4):
                raise ValueError("unusable binary coordinates or a nonorthorhombic periodic cell")
            xyz = np.asarray(ts.positions, dtype=float).copy()
            if not np.isfinite(xyz).all():
                raise ValueError("binary frame contains nonfinite coordinates")
            yield float(ts.time), Frame(reference.atoms, xyz, box_lengths(ts.dimensions[:3]), f"frame {ordinal}")


@dataclass
class SeriesResult:
    definition: dict
    qc: dict
    frames: list
    residues: list
    contacts_by_frame: list
    coordinates: dict


def summarize(reference, selection, frames):
    ref_ca, ref_lig = whole_selection(reference, selection)
    mean = np.zeros((len(selection.measure), 3))
    m2 = np.zeros(len(mean))
    occupancy = np.zeros(len(selection.residues), dtype=int)
    runs = np.zeros_like(occupancy)
    longest = np.zeros_like(occupancy)
    entries = np.zeros_like(occupancy)
    exits = np.zeros_like(occupancy)
    first_seen, last_seen = [None] * len(occupancy), [None] * len(occupancy)
    last = None
    rows, frame_contacts, preview = [], [], []
    keep_preview = len(selection.ca) <= 512
    for n, (time, frame) in enumerate(frames, 1):
        require_same_atoms(reference, frame)
        ca, ligand = whole_selection(frame, selection)
        tf = fit_protein(ca[selection.fit], ref_ca[selection.fit])
        fitted_ca, ligand = tf.apply(ca[selection.measure]), tf.apply(ligand)
        if keep_preview and n <= 96:
            preview.append({"time_ps": time, "ca": tf.apply(ca).round(6).tolist(),
                            "ligand": ligand.round(6).tolist()})
        elif keep_preview:
            preview.clear()
            keep_preview = False
        delta = fitted_ca - mean
        mean += delta / n
        m2 += np.einsum("ij,ij->i", delta, fitted_ca - mean)
        nearest = closest_contacts(frame, selection)
        active = np.asarray([in_contact(pair.distance, selection.cutoff) for pair in nearest], dtype=bool)
        occupancy += active
        runs = np.where(active, runs + 1, 0)
        longest = np.maximum(longest, runs)
        if last is not None:
            entries += active & ~last
            exits += ~active & last
        last = active
        for idx in np.flatnonzero(active):
            if first_seen[idx] is None:
                first_seen[idx] = time
            last_seen[idx] = time
        frame_contacts.append(np.flatnonzero(active).tolist())
        rows.append({"frame": n - 1, "time_ps": time, "ca_rmsd_nm": rmsd(fitted_ca, ref_ca[selection.measure]),
                     "ligand_named_rmsd_nm": rmsd(ligand, ref_lig),
                     "ligand_equivalent_rmsd_nm": min(rmsd(ligand[list(order)], ref_lig) for order in selection.symmetries),
                     "ligand_centroid_displacement_nm": float(np.linalg.norm(ligand.mean(0) - ref_lig.mean(0))),
                     "contacts": int(active.sum())})
    stride_ps = chronological([row["time_ps"] for row in rows])
    count = len(rows)
    rmsf = {int(i): float(value) for i, value in zip(selection.measure, np.sqrt(np.maximum(0, m2 / count)))}
    residues = []
    for i, (number, name) in enumerate(selection.residues):
        residues.append({"resid": number, "resname": name, "valid_frames": count, "contact_frames": int(occupancy[i]),
                         "occupancy": float(occupancy[i] / count), "ca_rmsf_nm": rmsf.get(i),
                         "contact_entries": int(entries[i]), "contact_exits": int(exits[i]),
                         "longest_sampled_run_frames": int(longest[i]), "first_contact_ps": first_seen[i],
                         "last_contact_ps": last_seen[i]})
    qc = {"mode": "trajectory", "valid_frames": count, "excluded_frames": 0, "time_units": "ps", "length_units": "nm",
          "start_ps": rows[0]["time_ps"], "end_ps": rows[-1]["time_ps"], "stride_ps": stride_ps,
          "atom_count": len(reference.atoms), "fit_atoms": len(selection.fit), "measured_ca_atoms": len(selection.measure),
          "contact_residues": len(selection.residues), "occupancy_denominator": count,
          "contacts_cutoff_nm": selection.cutoff, "reader": "MDAnalysis 2.11.0"}
    coordinates = {"units": "nm", "display_precision_nm": 1e-6, "frame_map": preview,
                   "all_requested_frames_present": bool(preview),
                   "ca_residues": [list(key) for key in selection.residues],
                   "ligand_names": list(selection.ligand_names)}
    return qc, rows, residues, frame_contacts, coordinates


def analyze(manifest_path, start=0, stop=None, stride=1):
    if type(start) is not int or start < 0 or (stop is not None and (type(stop) is not int or stop <= start)):
        raise ValueError("invalid frame index range")
    if type(stride) is not int or stride < 1:
        raise ValueError("stride must be a positive integer")
    manifest_data = manifest_path.read_bytes()
    manifest = json.loads(manifest_data)
    if manifest.get("schema_version") != 1 or manifest.get("units") != {"length": "nm", "time": "ps"}:
        raise ValueError("expected a version 1 frame-series manifest in nm and ps")
    root = manifest_path.resolve().parent
    mda = library()
    reference, sel, spec, _ = load_reference(root, manifest, mda)
    if ("frames" in manifest) == ("trajectory" in manifest):
        raise ValueError("choose one ordered GRO series or one binary trajectory")
    if "frames" in manifest:
        records = manifest["frames"]
        chronological([item["time_ps"] for item in records])
        if stop is not None and stop > len(records):
            raise ValueError("requested window exceeds the available frames")
        selected = records[start:stop:stride]
        if len(selected) < MIN_FRAMES:
            raise ValueError("at least three distinct selected frames are required")
        frame_data = gro_frames(root, selected, mda, reference)
    else:
        record = manifest["trajectory"]
        if (record.get("topology_sha256") != manifest["topology"]["sha256"] or
                record.get("reference_sha256") != manifest["reference"]["sha256"] or
                record.get("atom_order") != "same_as_topology"):
            raise ValueError("binary frames need an explicit binding to the hashed topology and ordered reference")
        frame_data = binary_frames(root, record, mda, reference, start, stop, stride)
    qc, frames, residues, frame_contacts, coordinates = summarize(reference, sel, frame_data)
    for entry in (manifest["selection"], manifest["reference"], manifest["topology"]):
        hashed_input(root, entry)
    if "trajectory" in manifest:
        hashed_input(root, manifest["trajectory"])
        qc["order_evidence"] = "source-declared topology binding, verified identifiers in reference, binary atom count"
    else:
        qc["order_evidence"] = "atom identifiers matched against the reference in each selected GRO frame"
    qc["data_kind"] = manifest["kind"]
    qc["source_case"] = spec["case_id"]
    definition = {"data_kind": manifest["kind"], "source": manifest.get("source"),
                  "source_manifest_sha256": sha256(manifest_data).hexdigest(),
                  "input_manifest": manifest, "window": {"start": start, "stop_exclusive": stop, "stride": stride},
                  "reference": "the registered reference structure", "units": manifest["units"],
                  "rmsf": "population RMS distance about each aligned C-alpha temporal mean",
                  "occupancy": "contact-state count divided by selected valid frames",
                  "contact_retention": "At lags 0 to min(16, n-1), compare endpoint and uninterrupted contacts among eligible on-starts."}
    return SeriesResult(definition, qc, frames, residues, frame_contacts, coordinates)
