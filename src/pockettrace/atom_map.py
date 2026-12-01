"""Renderable heavy-atom coordinates and covalent bonds for the locked reference pocket."""

import numpy as np

from .geometry import fit_protein, minimum_image
from .hydrogen_bonds import inspect as inspect_hydrogen_bonds
from .selections import resolve, whole_selection
from .sources import source_files, verified_bytes
from .trajectory import library, verify_ligand_topology


def pocket_atoms(case, inputs, frames, spec, replay):
    _, locked = source_files(case)
    tpr = inputs / "probe.tpr"
    verified_bytes(tpr, locked["probe.tpr"])
    mda = library()
    u = mda.Universe(str(tpr))
    ref, end = frames
    selection = resolve(ref, spec)
    if len(u.atoms) != len(ref.atoms):
        raise ValueError("TPR and endpoint atom counts differ")
    keys = [atom.residue for atom in ref.atoms]
    membership = np.cumsum([0, *(int(a != b) for a, b in zip(keys, keys[1:]))])
    if (tuple(u.atoms.names) != tuple(atom.name for atom in ref.atoms)
            or tuple(u.atoms.resnames) != tuple(atom.resname for atom in ref.atoms)
            or not np.array_equal(u.atoms.resindices, membership)):
        raise ValueError("TPR and coordinate atom ordering or residue membership differ")
    verify_ligand_topology(u, spec, selection)
    ca0, lig0 = whole_selection(ref, selection)
    ca1, lig1 = whole_selection(end, selection)
    fit = fit_protein(ca1[selection.fit], ca0[selection.fit])
    rows, by_input = [], {}

    def store(index, residue_index, first_pos, second_pos, role):
        atom = ref.atoms[index]
        by_input[index] = len(rows)
        rows.append({"serial": atom.serial, "resid": atom.resid, "resname": atom.resname, "name": atom.name,
                     "element": str(u.atoms[index].element), "role": role, "residue_index": residue_index,
                     "initial": first_pos.tolist(), "final": fit.apply([second_pos])[0].tolist(),
                     "wrapped_initial": ref.xyz[index].tolist(), "wrapped_final": end.xyz[index].tolist()})

    for r in replay["residues"]:
        if not r["reference_shell"]:
            continue
        i = r["index"]
        for index in selection.heavy_by_residue[i]:
            pos0 = ca0[i] + minimum_image(ref.xyz[index] - ref.xyz[selection.ca[i]], ref.box, require_unique=True)
            pos1 = ca1[i] + minimum_image(end.xyz[index] - end.xyz[selection.ca[i]], end.box, require_unique=True)
            store(int(index), i, pos0, pos1, "protein")
    for j, index in enumerate(selection.ligand):
        store(int(index), None, lig0[j], lig1[j], "ligand")
    bonds = []
    for a, b in u.bonds.indices:
        if a not in by_input or b not in by_input:
            continue
        i, j = by_input[a], by_input[b]
        lengths = [float(np.linalg.norm(np.subtract(rows[i][state], rows[j][state]))) for state in ("initial","final")]
        if any(length <= 0 or length > .26 for length in lengths):
            raise ValueError("A deposited pocket bond spans inconsistent periodic images")
        bonds.append([i, j])
    if not bonds:
        raise ValueError("No covalent pocket edges were recovered from the TPR")
    return {"units":"nm", "topology_sha256":locked["probe.tpr"]["sha256"], "atoms":rows, "bonds":bonds,
            "hydrogen_bonds": inspect_hydrogen_bonds(u, selection, frames),
            "scope":"All heavy atoms in the reference pocket shell and registered ligand, with deposited TPR bonds."}


def measure(atom_map, boxes, first, second):
    by_serial = {r["serial"]:r for r in atom_map["atoms"]}
    if first == second or first not in by_serial or second not in by_serial:
        raise ValueError("Choose two different mapped heavy-atom serials")
    a, b = by_serial[first], by_serial[second]
    lengths = [float(np.linalg.norm(minimum_image(np.subtract(a[field], b[field]), box)))
               for field, box in zip(("wrapped_initial","wrapped_final"), boxes, strict=True)]
    return {"serial_a": first, "serial_b": second, "initial_nm": lengths[0], "final_nm": lengths[1],
            "delta_nm": lengths[1] - lengths[0], "geometry": "per-state minimum-image heavy-atom distance"}
