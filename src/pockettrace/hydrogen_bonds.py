"""Endpoint hydrogen-bond geometry for benzamidine donors and typed protein oxygen acceptors."""

import numpy as np

from .contacts import change_class, in_contact
from .geometry import minimum_image


DISTANCE_NM = 0.30
ANGLE_DEG = 150.0
DISPLAY_RADIUS_NM = 0.40
SIDECHAIN_OXYGENS = {
    "ASP": {"OD1", "OD2"}, "GLU": {"OE1", "OE2"},
    "ASN": {"OD1"}, "GLN": {"OE1"},
}


def geometry(donor, hydrogen, acceptor, box):
    """Return donor–acceptor distance and the angle at hydrogen under minimum images."""
    hd = minimum_image(np.subtract(donor, hydrogen), box, require_unique=True)
    ha = minimum_image(np.subtract(acceptor, hydrogen), box, require_unique=True)
    da = minimum_image(np.subtract(acceptor, donor), box, require_unique=True)
    norm = np.linalg.norm(hd) * np.linalg.norm(ha)
    if norm <= np.finfo(float).eps:
        raise ValueError("D–H–A geometry contains coincident atoms")
    cosine = np.clip(np.dot(hd, ha) / norm, -1, 1)
    return float(np.linalg.norm(da)), float(np.degrees(np.arccos(cosine)))


def qualifies(distance, angle, max_distance=DISTANCE_NM, min_angle=ANGLE_DEG):
    return in_contact(distance, max_distance) and angle > min_angle


def identify(universe, selection):
    donors, acceptors = [], []
    for index in selection.ligand:
        atom = universe.atoms[index]
        if atom.name not in {"N1", "N2"}:
            continue
        attached = [int(a.index) for a in atom.bonded_atoms if a.element == "H"]
        if atom.element != "N" or len(attached) != 2:
            raise ValueError("The registered BEN amidinium donor lacks its expected two bonded hydrogens")
        donors.extend((int(index), h) for h in sorted(attached))
    if len(donors) != 4:
        raise ValueError("Expected four donor–hydrogen pairs on the two BEN nitrogens")
    for residue_index, heavy in enumerate(selection.heavy_by_residue):
        for index in heavy:
            atom = universe.atoms[index]
            if atom.name != "O" and atom.name not in SIDECHAIN_OXYGENS.get(atom.resname, set()):
                continue
            bonded = atom.bonded_atoms
            if atom.element == "O" and len(bonded) == 1 and bonded[0].element == "C":
                acceptors.append((int(index), residue_index))
    if not acceptors:
        raise ValueError("No protein carbonyl or carboxylate oxygens match the registered rule")
    return donors, acceptors


def inspect(universe, selection, frames):
    donors, acceptors = identify(universe, selection)
    result = []
    for donor, hydrogen in donors:
        for acceptor, residue_index in acceptors:
            distances = [np.linalg.norm(minimum_image(f.xyz[acceptor] - f.xyz[donor], f.box)) for f in frames]
            if min(distances) > DISPLAY_RADIUS_NM + 1e-12:
                continue
            row = {"residue_index": residue_index}
            for role, i in (("donor", donor), ("hydrogen", hydrogen), ("acceptor", acceptor)):
                row[role] = frames[0].atoms[i].name
                row[role + "_serial"] = frames[0].atoms[i].serial
            states = []
            for side, f in zip(("initial", "final"), frames, strict=True):
                distance, angle = geometry(f.xyz[donor], f.xyz[hydrogen], f.xyz[acceptor], f.box)
                row[side + "_da_nm"] = distance
                row[side + "_dha_deg"] = angle
                states.append(qualifies(distance, angle))
            row["class"] = change_class(*states)
            result.append(row)
    return {"scope": "BEN amidinium N1/N2 with TPR-bonded H to protein backbone carbonyl O and unprotonated Asp/Glu carboxylate or Asn/Gln side-chain carbonyl O",
            "distance_max_nm": DISTANCE_NM, "dha_angle_strictly_above_degrees": ANGLE_DEG,
            "display_radius_nm": DISPLAY_RADIUS_NM, "donor_hydrogens": len(donors),
            "typed_acceptors": len(acceptors), "tested_triples": len(donors) * len(acceptors), "triples": result}
