"""Resolve the registered atom identities, fit set, measurement set and ligand graph."""

from collections import deque
from dataclasses import dataclass
import re

import numpy as np

from .geometry import minimum_image, unwrap_chain


def element(name):
    """Infer elements only for the registered protein and organic ligand atom names."""
    match = re.fullmatch(r"[0-9]*([CHNOSP])[A-Z0-9'*+-]*", name)
    if not match:
        raise ValueError(f"unrecognized selected atom name {name!r}")
    return match.group(1)


def subset_ids(request, residues, minimum):
    if request == "all":
        return np.arange(len(residues), dtype=int)
    if not isinstance(request, list) or len(request) < minimum:
        raise ValueError("invalid C-alpha residue subset")
    chosen = []
    for item in request:
        matches = [i for i, (number, name) in enumerate(residues)
                   if (type(item) is int and item == number) or item == f"{number}/{name}"]
        if len(matches) != 1 or matches[0] in chosen:
            raise ValueError(f"missing, duplicate or ambiguous C-alpha residue {item!r}; use number/name")
        chosen.append(matches[0])
    return np.asarray(chosen, dtype=int)


def finite_positive(value, label):
    if type(value) not in (int, float) or not np.isfinite(value) or value <= 0:
        raise ValueError(f"{label} must be a finite positive number")
    return float(value)


def ligand_graph(spec):
    atoms = spec["heavy_atoms"]
    names = tuple(atoms)
    if not names or len(names) > 64:
        raise ValueError("expected between 1 and 64 ligand heavy atoms")
    for name, label in atoms.items():
        if (len(label) != 3 or element(name) != label[0] or label[0] == "H" or
                type(label[1]) is not int or not np.isfinite(label[2])):
            raise ValueError(f"invalid topology label for {name}")
    edges = {}
    neighbours = [[] for _ in names]
    for left, right, bond_type in spec["heavy_bonds"]:
        if left not in atoms or right not in atoms or left == right or type(bond_type) is not int:
            raise ValueError("unknown or self-linked ligand heavy bond")
        i, j = names.index(left), names.index(right)
        key = tuple(sorted((i, j)))
        if key in edges:
            raise ValueError("duplicate ligand bond")
        edges[key] = bond_type
        neighbours[i].append(j)
        neighbours[j].append(i)
    identity = tuple(range(len(names)))
    generators = []
    for swaps in spec["equivalent_generators"]:
        mapping, seen = list(identity), set()
        for left, right in swaps:
            if left not in atoms or right not in atoms or left == right or left in seen or right in seen:
                raise ValueError("ambiguous ligand symmetry generator")
            i, j = names.index(left), names.index(right)
            mapping[i], mapping[j] = j, i
            seen.update((left, right))
        permuted = {tuple(sorted((mapping[i], mapping[j]))): t for (i, j), t in edges.items()}
        if permuted != edges or any(atoms[names[i]] != atoms[names[j]] for i, j in enumerate(mapping)):
            raise ValueError("ligand symmetry changes a typed vertex or bond")
        generators.append(mapping)
    group = {identity}
    queue = deque([identity])
    while queue:
        current = queue.popleft()
        for generator in generators:
            composed = tuple(current[j] for j in generator)
            if composed not in group:
                if len(group) >= 256:
                    raise ValueError("declared ligand symmetry group exceeds the implementation limit")
                group.add(composed)
                queue.append(composed)
    return names, neighbours, tuple(sorted(group))


@dataclass
class Selection:
    residues: tuple
    ca: np.ndarray
    fit: np.ndarray
    measure: np.ndarray
    heavy_by_residue: tuple
    ligand: np.ndarray
    ligand_names: tuple
    neighbours: list
    symmetries: tuple
    anchor_row: int
    anchor_atom: int
    ligand_anchor: int
    max_ca_step: float
    max_bond: float
    cutoff: float


def resolve(frame, spec):
    if spec.get("schema_version") != 1 or spec.get("units") != "nm":
        raise ValueError("expected a version 1 selection in nm")
    protein_names = set(spec["protein_resnames"])
    ligand = spec["ligand"]
    names, neighbours, symmetries = ligand_graph(ligand)
    groups, ligand_group = {}, {}
    for i, atom in enumerate(frame.atoms):
        if atom.residue == (ligand["resid"], ligand["resname"]):
            group = ligand_group
        elif atom.resname in protein_names:
            group = groups.setdefault(atom.residue, {})
        else:
            continue
        if atom.name in group:
            raise ValueError(f"ambiguous mapping for {atom.residue} {atom.name}")
        group[atom.name] = i
    residues = tuple(groups)
    numbers = [key[0] for key in residues]
    if (len(residues) < 3 or len(residues) != spec["expected_protein_residues"] or
            numbers != sorted(numbers)):
        raise ValueError("expected one ordered protein chain with the declared number of residues")
    if any("CA" not in group for group in groups.values()):
        raise ValueError("a selected protein residue lacks its C-alpha")
    if {name for name in ligand_group if element(name) != "H"} != set(names):
        raise ValueError("ligand heavy-atom identities differ from the typed topology")
    anchor = spec["pocket_anchor"]
    key = (anchor["resid"], anchor["resname"])
    if (key not in groups or anchor["name"] not in groups[key] or element(anchor["name"]) == "H"
            or ligand["imaging_anchor"] not in names):
        raise ValueError("a required imaging anchor is absent or ambiguous")
    if spec["contacts"].get("comparison") != "inclusive":
        raise ValueError("only inclusive heavy-atom contacts are supported")
    return Selection(
        residues, np.asarray([group["CA"] for group in groups.values()]),
        subset_ids(spec["fit_ca_resids"], residues, 3), subset_ids(spec["measure_ca_resids"], residues, 1),
        tuple(np.asarray(sorted((idx for name, idx in group.items() if element(name) != "H"),
                                key=lambda idx: frame.atoms[idx].serial)) for group in groups.values()),
        np.asarray([ligand_group[name] for name in names]), names, neighbours, symmetries,
        residues.index(key), groups[key][anchor["name"]], names.index(ligand["imaging_anchor"]),
        finite_positive(spec["max_ca_step_nm"], "C-alpha step"),
        finite_positive(ligand["max_bond_nm"], "ligand bond length"),
        finite_positive(spec["contacts"]["cutoff_nm"], "contact cutoff"),
    )


def whole_selection(frame, sel):
    if 2 * max(sel.cutoff, sel.max_ca_step, sel.max_bond) >= min(frame.box):
        raise ValueError("periodic cell too small to resolve the registered local distances")
    ca = unwrap_chain(frame.xyz[sel.ca], frame.box, sel.max_ca_step)
    anchor = ca[sel.anchor_row] + minimum_image(
        frame.xyz[sel.anchor_atom] - frame.xyz[sel.ca[sel.anchor_row]], frame.box, require_unique=True)
    raw = frame.xyz[sel.ligand]
    xyz = np.empty_like(raw)
    root = sel.ligand_anchor
    xyz[root] = anchor + minimum_image(raw[root] - anchor, frame.box, require_unique=True)
    seen, queue = {root}, deque([root])
    while queue:
        i = queue.popleft()
        for j in sel.neighbours[i]:
            step = minimum_image(raw[j] - raw[i], frame.box, require_unique=True)
            length = np.linalg.norm(step)
            if not 0 < length <= sel.max_bond:
                raise ValueError("ligand bond length fails the registered imaging check")
            mapped = xyz[i] + step
            if j in seen:
                if not np.allclose(mapped, xyz[j], atol=1e-9, rtol=0):
                    raise ValueError("inconsistent ligand ring across periodic images")
            else:
                xyz[j] = mapped
                seen.add(j)
                queue.append(j)
    if len(seen) != len(raw):
        raise ValueError("disconnected ligand heavy-atom graph")
    return ca, xyz
