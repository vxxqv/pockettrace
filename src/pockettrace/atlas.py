"""Compare author-numbered chains from two public PDB coordinate snapshots."""

from collections import defaultdict
from dataclasses import dataclass
import re

import numpy as np

from .geometry import fit_protein, rmsd


AMINO_ACIDS = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split())
DEFAULT_CUTOFF_NM = 0.40
MIN_COVERAGE = 0.90
MIN_RESIDUES = 40


@dataclass(frozen=True)
class Atom:
    name: str
    element: str
    xyz: tuple[float, float, float]
    altloc: str
    occupancy: float


@dataclass(frozen=True)
class Residue:
    name: str
    atoms: dict[str, Atom]


def preferred_atoms(atoms):
    """Keep shared atoms and one alternate conformer for a residue."""
    alternates = defaultdict(list)
    for atom in atoms:
        if atom.altloc:
            alternates[atom.altloc].append(atom.occupancy)
    chosen = min(alternates, key=lambda key: (-np.mean(alternates[key]), key), default="")
    selected = {}
    for atom in atoms:
        if atom.altloc in ("", chosen):
            if atom.name in selected:
                raise ValueError(f"duplicate PDB atom {atom.name} in selected conformer")
            selected[atom.name] = atom
    return selected


@dataclass(frozen=True)
class Structure:
    residues: dict[tuple[int, str], Residue]
    ligand: dict[str, Atom] | None
    metadata: dict


def read_structure(text, chain, ligand=None):
    """Read model one and select one author chain and optionally one heterogen."""
    residues, selected_ligand = defaultdict(list), []
    names = {}
    for line in text.splitlines():
        tag = line[:6].strip()
        if tag == "ENDMDL":
            break
        if tag not in {"ATOM", "HETATM"}:
            continue
        if len(line) < 54:
            raise ValueError("truncated PDB atom record")
        name, author_chain = line[17:20].strip(), line[21].strip()
        if tag == "ATOM":
            if author_chain != chain or name not in AMINO_ACIDS:
                continue
        elif ligand is None or (name, author_chain) != (ligand["code"], ligand.get("chain", chain)):
            continue
        number, insertion = int(line[22:26]), line[26].strip()
        if tag == "HETATM" and f"{number}{insertion}" != ligand["residue"]:
            continue
        xyz = tuple(float(line[start : start + 8]) * 0.1 for start in (30, 38, 46))
        atom_name = line[12:16].strip()
        # Deposits supply an element column; the fallback handles hydrogen names in older exports.
        element = line[76:78].strip().upper() or atom_name.lstrip("0123456789")[:1].upper()
        occupancy = float(line[54:60].strip() or "1")
        if not np.isfinite((*xyz, occupancy)).all() or not 0 <= occupancy <= 1:
            raise ValueError("nonfinite coordinates or invalid PDB occupancy")
        if occupancy == 0 or element in {"H", "D", "T"}:
            continue
        atom = Atom(atom_name, element, xyz, line[16].strip(), occupancy)
        if tag == "HETATM":
            selected_ligand.append(atom)
            continue
        key = (number, insertion)
        if names.setdefault(key, name) != name:
            raise ValueError(f"ambiguous amino acid at {chain}:{number}{insertion}")
        residues[key].append(atom)
    protein = {key: Residue(names[key], preferred_atoms(atoms)) for key, atoms in residues.items()}
    protein = {key: residue for key, residue in protein.items() if "CA" in residue.atoms}
    if not protein:
        raise ValueError(f"chain {chain!r} has no recognized Cα coordinates")
    if ligand is not None and not selected_ligand:
        raise ValueError(f"selected ligand {ligand['code']} {ligand['residue']} is absent")

    lines = text.splitlines()
    title = " ".join(line[10:].strip() for line in lines if line.startswith("TITLE "))
    method = " ".join(line[10:].strip() for line in lines if line.startswith("EXPDTA"))
    doi = next((line[19:].strip() for line in lines if line.startswith("JRNL        DOI")), None)
    resolution = re.search(r"^REMARK   2 RESOLUTION\.\s+(\d+\.\d+)\s+ANGSTROMS", text, re.MULTILINE)
    metadata = {
        "title": title, "method": method, "doi": doi,
        "resolution_angstrom": float(resolution[1]) if resolution else None,
    }
    return Structure(protein, preferred_atoms(selected_ligand) if selected_ligand else None, metadata)


def paired_residues(reference, comparison, *, min_residues=MIN_RESIDUES, min_coverage=MIN_COVERAGE):
    """Pair equal amino acids by author number and insertion code, without sequence guesses."""
    keys = sorted(reference.residues.keys() & comparison.residues.keys())
    mismatched = [key for key in keys if reference.residues[key].name != comparison.residues[key].name]
    if mismatched:
        labels = ", ".join(f"{num}{code}" for num, code in mismatched[:6])
        raise ValueError(f"shared author numbers have conflicting residue identities: {labels}")
    coverage = (len(keys) / len(reference.residues), len(keys) / len(comparison.residues))
    if len(keys) < min_residues or min(coverage) < min_coverage:
        raise ValueError(f"only {len(keys)} matched Cα atoms ({coverage[0]:.1%}, {coverage[1]:.1%} coverage)")
    return keys, coverage


def closest(residue, ligand):
    if ligand is None:
        return None
    protein_atoms = list(residue.atoms.values())
    ligand_atoms = list(ligand.values())
    protein = np.array([atom.xyz for atom in protein_atoms])
    partner = np.array([atom.xyz for atom in ligand_atoms])
    squared = np.sum((protein[:, None, :] - partner[None, :, :]) ** 2, axis=2)
    i, j = np.unravel_index(squared.argmin(), squared.shape)
    return [round(float(np.sqrt(squared[i, j])), 6), protein_atoms[i].name, ligand_atoms[j].name]


def packed_xyz(values):
    """Round for display and normalize negative zeros for stable bundled bytes."""
    return [[round(float(value), 4) or 0.0 for value in xyz] for xyz in values]


def ligand_xyz(ligand, transform, center):
    if ligand is None:
        return []
    xyz = np.array([atom.xyz for atom in ligand.values()])
    return packed_xyz((transform.apply(xyz) if transform else xyz) - center)


def compare(reference, comparison, *, min_residues=MIN_RESIDUES):
    """Fit the comparison backbone; retain original within-structure contact distances."""
    keys, coverage = paired_residues(reference, comparison, min_residues=min_residues)
    initial = np.array([reference.residues[key].atoms["CA"].xyz for key in keys])
    final = np.array([comparison.residues[key].atoms["CA"].xyz for key in keys])
    transform = fit_protein(final, initial)
    aligned = transform.apply(final)
    center = initial.mean(axis=0)
    shifts = np.linalg.norm(aligned - initial, axis=1)
    rows = [
        {
            "residue": f"{key[0]}{key[1]}",
            "name": reference.residues[key].name,
            "shift_nm": round(float(shift), 6),
            "reference_contact": closest(reference.residues[key], reference.ligand),
            "comparison_contact": closest(comparison.residues[key], comparison.ligand),
        }
        for key, shift in zip(keys, shifts, strict=True)
    ]
    return {
        "matched_residues": len(keys),
        "observed_ca": [len(reference.residues), len(comparison.residues)],
        "coverage": [round(value, 6) for value in coverage],
        "rmsd_nm": round(rmsd(aligned, initial), 6),
        "max_shift_nm": round(float(shifts.max()), 6),
        "residues": rows,
        "trace": {
            "reference": packed_xyz(initial - center), "comparison": packed_xyz(aligned - center),
            "reference_ligand": ligand_xyz(reference.ligand, None, center),
            "comparison_ligand": ligand_xyz(comparison.ligand, transform, center),
        },
    }
