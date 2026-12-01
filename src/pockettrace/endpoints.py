"""Compare two verified coordinate states using a shared mapping and protein fit."""

from collections import Counter
from hashlib import sha256
import json

import numpy as np

from .contacts import compare_contacts
from .geometry import fit_protein, minimum_image, rmsd
from .gro import read_gro, require_same_atoms
from .selections import resolve, whole_selection
from .sources import source_files, verified_bytes


def endpoint_geometry(reference, final, selection_spec):
    require_same_atoms(reference, final)
    selection = resolve(reference, selection_spec)
    initial_ca, initial_ligand = whole_selection(reference, selection)
    final_ca, final_ligand = whole_selection(final, selection)
    transform = fit_protein(final_ca[selection.fit], initial_ca[selection.fit])
    aligned_ca, aligned_ligand = transform.apply(final_ca), transform.apply(final_ligand)
    candidates = [(rmsd(aligned_ligand[list(order)], initial_ligand), order) for order in selection.symmetries]
    best, permutation = min(candidates)
    contacts = compare_contacts(reference, final, selection)
    counts = Counter(row["class"] for row in contacts)
    identifiers = [[atom.resid, atom.resname, atom.name, atom.serial] for atom in reference.atoms]
    identity_sha = sha256(json.dumps(identifiers, separators=(",", ":")).encode("ascii")).hexdigest()
    metrics = {
        "ca_rmsd_nm": rmsd(aligned_ca[selection.measure], initial_ca[selection.measure]),
        "fit_ca_rmsd_nm": rmsd(aligned_ca[selection.fit], initial_ca[selection.fit]),
        "ligand_named_rmsd_nm": rmsd(aligned_ligand, initial_ligand),
        "ligand_equivalent_rmsd_nm": best,
        "ligand_centroid_displacement_nm": float(np.linalg.norm(aligned_ligand.mean(0) - initial_ligand.mean(0))),
        "contact_counts": {category: counts[category] for category in ("gained", "lost", "retained", "absent")},
        "initial_contacts": counts["retained"] + counts["lost"],
        "final_contacts": counts["retained"] + counts["gained"],
    }
    qc = {
        "mode": "endpoints", "structures": 2, "trajectory_frames": 0, "units": "nm",
        "ordered_atoms": len(reference.atoms), "ordered_atom_identity_sha256": identity_sha,
        "initial_box_nm": reference.box.tolist(), "final_box_nm": final.box.tolist(),
        "fit_ca_serials": [reference.atoms[selection.ca[i]].serial for i in selection.fit],
        "measured_ca_serials": [reference.atoms[selection.ca[i]].serial for i in selection.measure],
        "ligand_serials": {name: reference.atoms[i].serial for name, i in zip(selection.ligand_names, selection.ligand)},
        "protein_residues": len(selection.residues), "ligand_heavy_atoms": len(selection.ligand),
        "maximum_ca_step_nm": [float(np.max(np.linalg.norm(np.diff(ca, axis=0), axis=1)))
                               for ca in (initial_ca, final_ca)],
        "symmetry_mappings_checked": len(candidates),
        "winning_mapping_reference_to_final": {n: selection.ligand_names[i] for n, i in
                                               zip(selection.ligand_names, permutation)},
        "rotation_determinant": float(np.linalg.det(transform.rotation)),
        "transform_final_to_initial": {"row_vector_rotation": transform.rotation.tolist(),
                                       "translation_nm": transform.translation.tolist()},
        "contacts_cutoff_nm": selection.cutoff,
    }
    # The annotations occupy the same molecule images and fitted reference frame as the ligand.
    annotations = []
    row_for_residue = {residue: i for i, residue in enumerate(selection.residues)}
    atom_for_serial = {atom.serial: i for i, atom in enumerate(reference.atoms)}
    for row in contacts:
        if row["class"] not in ("gained", "lost"):
            continue
        i = row_for_residue[(row["resid"], row["resname"])]
        a0 = atom_for_serial[row["initial_protein_serial"]]
        a1 = atom_for_serial[row["final_protein_serial"]]
        p0 = initial_ca[i] + minimum_image(reference.xyz[a0] - reference.xyz[selection.ca[i]], reference.box)
        p1 = final_ca[i] + minimum_image(final.xyz[a1] - final.xyz[selection.ca[i]], final.box)
        annotations.append({"residue": f"{row['resname']} {row['resid']}", "class": row["class"],
                            "initial_protein_nm": p0.tolist(), "final_protein_nm": transform.apply([p1])[0].tolist(),
                            "initial_ligand": row["initial_ligand_name"], "final_ligand": row["final_ligand_name"]})
    overlay = {"ligand_names": list(selection.ligand_names), "initial_ligand_nm": initial_ligand.tolist(),
               "aligned_final_ligand_nm": aligned_ligand.tolist(),
               "bonds": [bond[:2] for bond in selection_spec["ligand"]["heavy_bonds"]], "annotations": annotations}
    return metrics, qc, contacts, overlay


def read_public_inputs(case, inputs):
    lock, records = source_files(case)
    selection_data = (case / "selections.json").read_bytes()
    spec = json.loads(selection_data)
    if spec["case_id"] != lock["case_id"] or spec["topology_evidence"]["sha256"] != records["probe.tpr"]["sha256"]:
        raise ValueError("selection contract disagrees with the registered public topology")
    frames = [read_gro(verified_bytes(inputs / name, records[name])) for name in ("initial.gro", "final.gro")]
    if any(len(frame.atoms) != lock["deposit"]["expected_atom_count"] for frame in frames):
        raise ValueError("coordinate atom count differs from the public case")
    info = {
        "kind": "public_deposited_endpoints", "case_id": lock["case_id"], "deposit": lock["deposit"],
        "structure": lock["structure"], "inputs": [records[name] for name in ("initial.gro", "final.gro")],
        "selection_sha256": sha256(selection_data).hexdigest(),
        "source_lock_sha256": sha256((case / "source.json").read_bytes()).hexdigest(),
    }
    return info, frames, spec


def public_case(case, inputs):
    info, frames, spec = read_public_inputs(case, inputs)
    return (info, *endpoint_geometry(*frames, spec))
