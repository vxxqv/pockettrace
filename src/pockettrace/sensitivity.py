"""Inspect endpoint contacts and distinguish alignment-dependent from internal distances."""

from collections import Counter
from itertools import combinations

import numpy as np

from .artifacts import fingerprint, json_bytes, make_manifest, tsv_bytes, write_new
from .contacts import change_class, compare_contacts, in_contact
from .conformation import coordinates_by_path
from .endpoints import read_public_inputs
from .geometry import fit_protein, minimum_image, rmsd
from .gro import require_same_atoms
from .hydration import FIELDS as WATER_FIELDS, inspect as inspect_waters
from .selections import finite_positive, resolve, whole_selection


def threshold_sweep(rows, cutoffs):
    result = []
    for cutoff in sorted({finite_positive(x, "contact cutoff") for x in cutoffs}):
        counts = Counter(change_class(in_contact(row["initial_nm"], cutoff), in_contact(row["final_nm"], cutoff))
                         for row in rows)
        union = len(rows) - counts["absent"]
        result.append({"cutoff_nm": cutoff, **{key: counts[key] for key in ("gained", "lost", "retained", "absent")},
                       "jaccard": counts["retained"] / union if union else None})
    if not result:
        raise ValueError("at least one contact cutoff is required")
    return result


def gyration(xyz):
    centered = xyz - xyz.mean(axis=0)
    return float(np.sqrt(np.mean(np.sum(centered ** 2, axis=1))))


def alignment(name, indices, ca0, ca1, ligand0, ligand1, names, symmetries):
    indices = np.asarray(indices, dtype=int)
    result = {"label": name, "residue_indices": indices.tolist(), "count": len(indices)}
    try:
        transform = fit_protein(ca1[indices], ca0[indices])
    except ValueError as error:
        return {**result, "status": "unavailable", "reason": str(error)}
    ca, ligand = transform.apply(ca1), transform.apply(ligand1)
    value, order = min((rmsd(ligand[list(order)], ligand0), order) for order in symmetries)
    return {**result, "status": "available", "fit_ca_rmsd_nm": rmsd(ca[indices], ca0[indices]),
            "all_ca_rmsd_nm": rmsd(ca, ca0), "ligand_named_rmsd_nm": rmsd(ligand, ligand0),
            "ligand_equivalent_rmsd_nm": value, "ligand_mapping": [names[i] for i in order],
            "centroid_shift_nm": float(np.linalg.norm(ligand.mean(0) - ligand0.mean(0))),
            "ca_displacement_nm": np.linalg.norm(ca - ca0, axis=1).tolist(),
            "rotation": transform.rotation.tolist(), "translation": transform.translation.tolist()}


def replay(reference, final, spec, cutoffs=(.30, .35, .40, .45, .50), pocket_shell=.60):
    require_same_atoms(reference, final)
    sel = resolve(reference, spec)
    ca0, lig0 = whole_selection(reference, sel)
    ca1, lig1 = whole_selection(final, sel)
    fitted = fit_protein(ca1[sel.fit], ca0[sel.fit])
    aligned_ca, aligned_lig = fitted.apply(ca1), fitted.apply(lig1)
    contacts = compare_contacts(reference, final, sel)
    sweep = threshold_sweep(contacts, (*cutoffs, sel.cutoff))
    pocket_shell = finite_positive(pocket_shell, "reference pocket shell")
    if 2 * max(pocket_shell, *(row["cutoff_nm"] for row in sweep)) >= min(*reference.box, *final.box):
        raise ValueError("a distance cutoff exceeds half of the shortest box length")
    pocket = [i for i, row in enumerate(contacts) if in_contact(row["initial_nm"], pocket_shell)]
    fits = [alignment(name, indices, ca0, ca1, lig0, lig1, sel.ligand_names, sel.symmetries)
            for name, indices in (("Registered C-alpha fit", sel.fit), ("Reference pocket fit", pocket))]
    serial = {atom.serial: i for i, atom in enumerate(reference.atoms)}
    residues = []
    for i, row in enumerate(contacts):
        atoms = [serial[row[prefix + "_protein_serial"]] for prefix in ("initial", "final")]
        ligand_atoms = [serial[row[prefix + "_ligand_serial"]] for prefix in ("initial", "final")]
        xyz, ligand_xyz = [], []
        for frame, trace, atom, ligand_atom in zip((reference, final), (ca0, ca1), atoms, ligand_atoms, strict=True):
            # Place the closest ligand atom in the same periodic image as the selected protein atom.
            pos = trace[i] + minimum_image(frame.xyz[atom] - frame.xyz[sel.ca[i]], frame.box, require_unique=True)
            xyz.append(pos)
            ligand_xyz.append(pos + minimum_image(frame.xyz[ligand_atom] - frame.xyz[atom], frame.box,
                                                   require_unique=True))
        residues.append({**row, "index": i, "ca_serial": reference.atoms[sel.ca[i]].serial,
                         "initial_ca": ca0[i].tolist(), "final_ca": aligned_ca[i].tolist(),
                         "initial_protein": xyz[0].tolist(), "final_protein": fitted.apply([xyz[1]])[0].tolist(),
                         "initial_partner": ligand_xyz[0].tolist(),
                         "final_partner": fitted.apply([ligand_xyz[1]])[0].tolist(),
                         "initial_margin_nm": sel.cutoff - row["initial_nm"],
                         "final_margin_nm": sel.cutoff - row["final_nm"],
                         "partner_changed": atoms[0] != atoms[1] or ligand_atoms[0] != ligand_atoms[1],
                         "ca_displacement_nm": float(np.linalg.norm(aligned_ca[i] - ca0[i])),
                         "reference_shell": i in pocket})
    ligand = [{"name": name, "serial": reference.atoms[index].serial,
               "initial": lig0[i].tolist(), "final": aligned_lig[i].tolist(),
               "displacement_nm": float(np.linalg.norm(aligned_lig[i] - lig0[i]))}
              for i, (name, index) in enumerate(zip(sel.ligand_names, sel.ligand, strict=True))]
    bonds = []
    for left, right, _ in spec["ligand"]["heavy_bonds"]:
        i, j = sel.ligand_names.index(left), sel.ligand_names.index(right)
        before, after = (float(np.linalg.norm(xyz[i] - xyz[j])) for xyz in (lig0, lig1))
        bonds.append({"left": left, "right": right, "initial_nm": before, "final_nm": after,
                      "delta_nm": after - before})
    internal = []
    for i, j in combinations(pocket, 2):
        before, after = (float(np.linalg.norm(xyz[i] - xyz[j])) for xyz in (ca0, ca1))
        internal.append({"a": i, "b": j, "initial_nm": before, "final_nm": after, "delta_nm": after - before})
    return {"schema_version": 1, "mode": "endpoints", "units": "nm", "structures": 2,
            "registered_cutoff_nm": sel.cutoff, "reference_shell_nm": pocket_shell,
            "positions_frame": "reference coordinates after applying the registered protein fit to the final state",
            "residues": residues, "ligand": ligand, "bonds": bonds, "fits": fits, "cutoffs": sweep,
            "pocket_distances": internal, "boxes_nm": [reference.box.tolist(), final.box.tolist()],
            "ca_radius_of_gyration_nm": [gyration(ca0), gyration(ca1)],
            "ligand_radius_of_gyration_nm": [gyration(lig0), gyration(lig1)]}


def write_replay(case, inputs, out, cutoffs, shell, with_topology=False):
    evidence, frames, spec = read_public_inputs(case, inputs)
    result = replay(*frames, spec, cutoffs=cutoffs, pocket_shell=shell)
    result["internal_coordinates"] = coordinates_by_path(result["ligand"], result["bonds"])
    if with_topology:
        from .atom_map import pocket_atoms
        result["atom_map"] = pocket_atoms(case, inputs, frames, spec, result)
    fields = ("resid", "resname", "class", "initial_nm", "final_nm", "delta_nm", "ca_serial", "ca_displacement_nm",
              "initial_protein_name", "initial_protein_serial", "initial_ligand_name", "initial_ligand_serial",
              "final_protein_name", "final_protein_serial", "final_ligand_name", "final_ligand_serial",
              "initial_margin_nm", "final_margin_nm", "partner_changed", "reference_shell")
    files = {"replay.json": json_bytes(result), "residues.tsv": tsv_bytes([{k: r[k] for k in fields}
              for r in result["residues"]]), "cutoffs.tsv": tsv_bytes(result["cutoffs"]),
             "ligand_bonds.tsv": tsv_bytes(result["bonds"]),
             "pocket_distances.tsv": tsv_bytes(result["pocket_distances"], ["a", "b", "initial_nm", "final_nm", "delta_nm"])}
    definition = {**evidence, "mode": "endpoint sensitivity", "units": "nm",
                  "ligand_internal_geometry": "All unique three- and four-atom bonded paths; signed circular torsion changes in degrees.",
                  "reference_shell_nm": shell, "cutoffs_nm": [s["cutoff_nm"] for s in result["cutoffs"]],
                  "registered_fit_selection_sha256": fingerprint(spec)}
    angular_fields = ["type", "atoms", "serials", "initial_deg", "final_deg", "delta_deg"]
    angular_rows = [{**r, "atoms": "-".join(r["atoms"]), "serials": "-".join(map(str, r["serials"]))}
                    for r in result["internal_coordinates"]]
    files["ligand_internal_coordinates.tsv"] = tsv_bytes(angular_rows, angular_fields)
    if "solvent" in spec:
        water = inspect_waters(frames, resolve(frames[0], spec), spec["solvent"])
        result["solvent_paths"] = water
        definition["solvent_rule"] = {key: water[key] for key in ("rule", "maximum_cutoff_nm", "residue_name", "oxygen_atom")}
        rows = [{"endpoint": side, **r} for side in ("initial", "final") for r in water[side]["paths"]]
        files["water_paths.tsv"] = tsv_bytes(rows, ("endpoint", *WATER_FIELDS))
        files["replay.json"] = json_bytes(result)
    if with_topology:
        definition["pocket_bond_topology_sha256"] = result["atom_map"]["topology_sha256"]
        hbonds = result["atom_map"]["hydrogen_bonds"]
        definition["hydrogen_bond_rule"] = {key: hbonds[key] for key in (
            "scope", "distance_max_nm", "dha_angle_strictly_above_degrees", "display_radius_nm")}
        fields = ["residue_index", "donor", "donor_serial", "hydrogen", "hydrogen_serial",
                  "acceptor", "acceptor_serial", "initial_da_nm", "initial_dha_deg",
                  "final_da_nm", "final_dha_deg", "class"]
        files["hydrogen_bonds.tsv"] = tsv_bytes(hbonds["triples"], fields)
    manifest = make_manifest("endpoints", definition,
                             {"residues": len(result["residues"]), "ligand_atoms": len(result["ligand"]),
                              "available_fits": sum(row["status"] == "available" for row in result["fits"])}, files)
    write_new(out, {**files, "run_manifest.json": json_bytes(manifest)})
    return result
