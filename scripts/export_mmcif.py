"""Export the receipt-verified pocket replay as two aligned mmCIF models in angstroms."""

import argparse
from hashlib import sha256
import csv
import io
import json
import math
from pathlib import Path
import re

from export_workbench import archive, read_run


FIELDS = (
    "group_PDB",
    "id",
    "type_symbol",
    "label_atom_id",
    "label_alt_id",
    "label_comp_id",
    "label_asym_id",
    "label_entity_id",
    "label_seq_id",
    "pdbx_PDB_ins_code",
    "Cartn_x",
    "Cartn_y",
    "Cartn_z",
    "occupancy",
    "B_iso_or_equiv",
    "auth_seq_id",
    "auth_comp_id",
    "auth_asym_id",
    "auth_atom_id",
    "pdbx_PDB_model_num",
)


def models(replay):
    if replay["mode"] != "endpoints" or replay["units"] != "nm" or replay["structures"] != 2:
        raise ValueError("Expected two mapped and protein-aligned endpoint models in nm.")
    atoms = replay["atom_map"]["atoms"]
    if not atoms or len({a["serial"] for a in atoms}) != len(atoms):
        raise ValueError("Each exported atom needs a unique original serial.")
    cif = [
        "data_3PTB_prepared_pocket",
        "#",
        "_entry.id PT3PTB",
        "#",
        "loop_",
        *["_atom_site." + field for field in FIELDS],
    ]
    index = io.StringIO(newline="")
    ids = csv.writer(index, delimiter="\t", lineterminator="\n")
    ids.writerow(
        [
            "model",
            "cif_atom_id",
            "source_serial",
            "role",
            "source_residue",
            "source_resname",
            "source_atom",
            "assigned_chain",
        ]
    )
    for model, stage in enumerate(("initial", "final"), start=1):
        for i, a in enumerate(atoms, start=1):
            if a["role"] not in ("protein", "ligand") or any(
                not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_+*'-]*", str(a[k]))
                for k in ("name", "resname", "element")
            ):
                raise ValueError("Unsupported atom identity in the source replay.")
            if len(a[stage]) != 3 or not all(math.isfinite(x) for x in a[stage]):
                raise ValueError(
                    "Each original atom requires a finite three-dimensional aligned coordinate."
                )
            protein = a["role"] == "protein"
            if protein and (
                not isinstance(a["residue_index"], int)
                or not 0 <= a["residue_index"] < len(replay["residues"])
                or replay["residues"][a["residue_index"]]["resid"] != a["resid"]
            ):
                raise ValueError("The polymer site does not match the replay residue index.")
            symbol = a["element"].capitalize()
            chain = "A" if protein else "B"
            atom_id = (model - 1) * len(atoms) + i
            xyz = [f"{value * 10:.7f}" for value in a[stage]]
            row = [
                "ATOM" if protein else "HETATM",
                atom_id,
                symbol,
                a["name"],
                ".",
                a["resname"],
                chain,
                1 if protein else 2,
                a["residue_index"] + 1 if protein else ".",
                "?",
                *xyz,
                "?",
                "?",
                a["resid"],
                a["resname"],
                chain,
                a["name"],
                model,
            ]
            cif.append(" ".join(map(str, row)))
            ids.writerow(
                [model, atom_id, a["serial"], a["role"], a["resid"], a["resname"], a["name"], chain]
            )
    cif.append("#")
    return ("\n".join(cif) + "\n").encode(), index.getvalue().encode()


def build(run, out):
    manifest, files = read_run(run, "endpoints")
    data = json.loads(files["replay.json"])
    coordinates, mapping = models(data)
    notes = (
        "PocketTrace 3PTB endpoint pocket\n\nModel 1 uses the initial reference coordinates. Model 2 uses final coordinates after the registered "
        "protein fit. Coordinates are angstroms. Only the heavy atoms of the registered reference pocket and ligand are included. A and B are "
        "export labels for protein and ligand. The accompanying TSV maps every model atom back to its deposited serial and identity. "
        "Occupancy and B factors are unspecified. The two models are endpoint conformations.\n\n"
        "Source: Vervust et al., trypsin-benzamidine MD, https://doi.org/10.5281/zenodo.17062773 (CC BY 4.0, https://creativecommons.org/licenses/by/4.0/). "
        "Adaptations: pocket selection, rigid alignment, unit conversion and mmCIF serialization. "
        "Format reference: https://mmcif.wwpdb.org/docs/user-guide/guide.html\n"
    )
    receipt = {
        "scientific_fingerprint_sha256": manifest["scientific_fingerprint_sha256"],
        "source_replay_sha256": sha256(files["replay.json"]).hexdigest(),
        "source_units": "nm",
        "output_units": "angstrom",
        "models": 2,
        "atoms_per_model": len(data["atom_map"]["atoms"]),
        "cif_sha256": sha256(coordinates).hexdigest(),
        "mapping_sha256": sha256(mapping).hexdigest(),
    }
    out.mkdir(parents=True, exist_ok=False)
    members = {
        "pocket-endpoints.cif": coordinates,
        "atom-identity.tsv": mapping,
        "README.txt": notes.encode(),
        "coordinate_manifest.json": (json.dumps(receipt, indent=2) + "\n").encode(),
    }
    for name, bytes_ in members.items():
        (out / name).write_bytes(bytes_)
    archive(out / "aligned-pocket-mmcif.zip", members)
    print(json.dumps(receipt))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    try:
        build(args.replay, args.out)
    except (OSError, ValueError, KeyError) as error:
        parser.exit(2, f"Coordinate export blocked: {error}\n")
