"""Read one fixed-precision, single-frame GROMACS GRO coordinate file in nm."""

from dataclasses import dataclass
import re

import numpy as np


@dataclass(frozen=True, slots=True)
class Atom:
    resid: int
    resname: str
    name: str
    serial: int

    @property
    def residue(self):
        return (self.resid, self.resname)


@dataclass(frozen=True)
class Frame:
    atoms: tuple[Atom, ...]
    xyz: np.ndarray
    box: np.ndarray
    title: str = ""


def box_lengths(values):
    raw = np.asarray(values, dtype=float)
    if raw.shape not in {(3,), (9,)} or not np.isfinite(raw).all():
        raise ValueError("expected three or nine finite GRO box fields")
    if raw.shape == (9,) and np.any(raw[3:] != 0):
        raise ValueError("tilted periodic cells require a triclinic geometry adapter")
    if np.any(raw[:3] <= 0):
        raise ValueError("box lengths must be positive in nm")
    return raw[:3].copy()


POSITION = re.compile(r" *[+-]?\d+\.\d{3}")
VELOCITY = re.compile(r" *[+-]?\d+\.\d{4}")
NAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9'+*-]{0,4}")


def read_gro(data):
    if len(data) > 16 * 1024 * 1024:
        raise ValueError("GRO input exceeds the single-frame reader limit")
    lines = data.decode("ascii").splitlines()
    if len(lines) < 4:
        raise ValueError("truncated GRO file")
    try:
        count = int(lines[1].strip())
    except ValueError as error:
        raise ValueError("invalid GRO atom count") from error
    if not 1 <= count <= 99999 or len(lines) != count + 3:
        raise ValueError("atom count differs from the single-frame coordinates or exceeds 99999")
    atoms, serials = [], set()
    xyz = np.empty((count, 3), dtype=float)
    row_length = len(lines[2].rstrip())
    for i, line in enumerate(lines[2:-1]):
        line = line.rstrip()
        if len(line) != row_length or row_length not in (44, 68):
            raise ValueError(f"expected fixed-width 8.3 positions and optional 8.4 velocities at atom {i + 1}")
        try:
            atom = Atom(int(line[:5]), line[5:10].strip(), line[10:15].strip(), int(line[15:20]))
            fields = [line[start:start+8] for start in (20, 28, 36)]
            velocity = [line[start:start+8] for start in range(44, len(line), 8)]
            if not all(POSITION.fullmatch(value) for value in fields) or not all(VELOCITY.fullmatch(v) for v in velocity):
                raise ValueError("invalid numeric precision")
            xyz[i] = [float(value) for value in fields]
        except ValueError as error:
            raise ValueError(f"invalid GRO identifier or coordinate at atom {i + 1}") from error
        if (atom.serial < 1 or atom.resid < 0 or not NAME.fullmatch(atom.name) or
                not NAME.fullmatch(atom.resname) or atom.serial in serials):
            raise ValueError(f"duplicate or invalid atom identifier at row {i + 1}")
        atoms.append(atom)
        serials.add(atom.serial)
    box = box_lengths([float(token) for token in lines[-1].split()])
    if not np.isfinite(xyz).all():
        raise ValueError("nonfinite coordinates")
    xyz.setflags(write=False)
    box.setflags(write=False)
    return Frame(tuple(atoms), xyz, box, lines[0])


def require_same_atoms(reference, frame):
    if len(frame.atoms) != len(reference.atoms):
        raise ValueError("topology atom counts differ")
    if frame.atoms != reference.atoms:
        index = next(i for i, (a, b) in enumerate(zip(reference.atoms, frame.atoms)) if a != b)
        raise ValueError(f"atom order or identity differs at row {index + 1}")
