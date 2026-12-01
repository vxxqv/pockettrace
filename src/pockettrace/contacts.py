"""Minimum periodic heavy-atom distances and their closest mapped atom pairs."""

from dataclasses import dataclass
import numpy as np

from .geometry import minimum_image


@dataclass(frozen=True, slots=True)
class Closest:
    distance: float
    protein_index: int
    ligand_index: int


def in_contact(distance, cutoff):
    # A picometre-scale coordinate exactly at the cutoff can differ by a few floating-point ulps.
    return distance <= cutoff + 8 * np.finfo(float).eps * max(1.0, cutoff)


def closest_contacts(frame, selection):
    ligand_order = sorted(selection.ligand, key=lambda i: frame.atoms[i].serial)
    lig_xyz = frame.xyz[ligand_order]
    nearest = []
    for protein in selection.heavy_by_residue:
        delta = frame.xyz[protein, None, :] - lig_xyz[None, :, :]
        imaged = minimum_image(delta, frame.box)
        square = np.einsum("ijk,ijk->ij", imaged, imaged)
        # Both index dimensions use ascending atom serials. Exact ties resolve by that order.
        i, j = np.unravel_index(int(np.argmin(square)), square.shape)
        nearest.append(Closest(float(np.sqrt(square[i, j])), int(protein[i]), int(ligand_order[j])))
    return nearest


def change_class(initial, final):
    if initial:
        return "retained" if final else "lost"
    return "gained" if final else "absent"


def compare_contacts(reference, final, selection):
    rows = []
    for residue, old, new in zip(selection.residues, closest_contacts(reference, selection),
                                 closest_contacts(final, selection), strict=True):
        before, after = in_contact(old.distance, selection.cutoff), in_contact(new.distance, selection.cutoff)
        p0, l0 = reference.atoms[old.protein_index], reference.atoms[old.ligand_index]
        p1, l1 = final.atoms[new.protein_index], final.atoms[new.ligand_index]
        rows.append({
            "resid": residue[0], "resname": residue[1], "class": change_class(before, after),
            "initial_nm": old.distance, "final_nm": new.distance, "delta_nm": new.distance - old.distance,
            "initial_protein_name": p0.name, "initial_protein_serial": p0.serial,
            "initial_ligand_name": l0.name, "initial_ligand_serial": l0.serial,
            "final_protein_name": p1.name, "final_protein_serial": p1.serial,
            "final_ligand_name": l1.name, "final_ligand_serial": l1.serial,
        })
    return rows
