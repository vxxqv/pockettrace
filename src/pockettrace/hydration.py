"""Enumerate geometric protein–water–ligand paths in one periodic structure."""

import numpy as np

from .contacts import in_contact
from .geometry import minimum_image
from .selections import element, finite_positive


FIELDS = (
    "ligand_serial",
    "ligand_name",
    "water_serial",
    "water_resid",
    "protein_serial",
    "protein_name",
    "protein_resname",
    "protein_resid",
    "ligand_water_nm",
    "water_protein_nm",
)


def paths(frame, protein, ligand, solvent, cutoff):
    cutoff = finite_positive(cutoff, "solvent proximity cutoff")
    if 2 * cutoff >= min(frame.box):
        raise ValueError("The solvent cutoff must be below half the shortest box length.")
    water = [
        i
        for i, a in enumerate(frame.atoms)
        if a.resname == solvent["residue_name"] and a.name == solvent["oxygen_atom"]
    ]
    protein = [i for i in protein if element(frame.atoms[i].name) in ("N", "O")]
    ligand = [i for i in ligand if element(frame.atoms[i].name) in ("N", "O")]
    if not water or not ligand or not protein:
        raise ValueError("The registered water oxygens and protein and ligand polar atoms are required.")
    if len(set(water + protein + ligand)) != len(water) + len(protein) + len(ligand):
        raise ValueError("Water, ligand and protein selections must be disjoint with unique atom IDs.")
    wxyz, pxyz = frame.xyz[water], frame.xyz[protein]
    result = []
    for li in ligand:
        lig = frame.atoms[li]
        water_distance = np.linalg.norm(minimum_image(wxyz - frame.xyz[li], frame.box), axis=1)
        for wi in np.flatnonzero(in_contact(water_distance, cutoff)):
            wat = frame.atoms[water[wi]]
            protein_distance = np.linalg.norm(minimum_image(pxyz - wxyz[wi], frame.box), axis=1)
            for pi in np.flatnonzero(in_contact(protein_distance, cutoff)):
                prot = frame.atoms[protein[pi]]
                result.append(
                    dict(
                        zip(
                            FIELDS,
                            (
                                lig.serial,
                                lig.name,
                                wat.serial,
                                wat.resid,
                                prot.serial,
                                prot.name,
                                prot.resname,
                                prot.resid,
                                float(water_distance[wi]),
                                float(protein_distance[pi]),
                            ),
                            strict=True,
                        )
                    )
                )
    return {
        "water_oxygens": len(water),
        "protein_polar_atoms": len(protein),
        "ligand_polar_atoms": len(ligand),
        "paths": sorted(
            result, key=lambda r: (r["ligand_serial"], r["water_serial"], r["protein_serial"])
        ),
    }


def inspect(frames, selection, solvent):
    protein = [i for row in selection.heavy_by_residue for i in row]
    result = {
        "rule": "Both minimum-image heavy-atom distances <= cutoff; oxygen of one named water touches both sides.",
        "units": "nm",
        "maximum_cutoff_nm": solvent["maximum_cutoff_nm"],
        "residue_name": solvent["residue_name"],
        "oxygen_atom": solvent["oxygen_atom"],
    }
    for name, frame in zip(("initial", "final"), frames, strict=True):
        result[name] = paths(frame, protein, selection.ligand, solvent, solvent["maximum_cutoff_nm"])
    return result
