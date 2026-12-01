"""Angles and signed torsions along the registered heavy-atom bond graph, in degrees."""

from itertools import combinations
import math

import numpy as np


def geometry_degrees(coords):
    xyz = np.asarray(coords, dtype=float)
    if xyz.shape not in ((3, 3), (4, 3)) or not np.isfinite(xyz).all():
        raise ValueError("Expected three or four finite xyz positions.")
    if len(xyz) == 3:
        a, b = xyz[0] - xyz[1], xyz[2] - xyz[1]
        length = np.linalg.norm(a) * np.linalg.norm(b)
        if length < 1e-12:
            return None
        return math.degrees(math.atan2(np.linalg.norm(np.cross(a, b)), np.dot(a, b)))
    first, axis, last = xyz[0] - xyz[1], xyz[2] - xyz[1], xyz[3] - xyz[2]
    norm = np.linalg.norm(axis)
    if norm < 1e-12:
        return None
    unit = axis / norm
    v, w = first - np.dot(first, unit) * unit, last - np.dot(last, unit) * unit
    if np.linalg.norm(v) < 1e-10 or np.linalg.norm(w) < 1e-10:
        return None
    return math.degrees(math.atan2(np.dot(np.cross(unit, v), w), np.dot(v, w)))


def coordinates_by_path(ligand, bonds):
    points = {entry["name"]: entry for entry in ligand}
    if len(points) != len(ligand):
        raise ValueError("Ligand names must uniquely identify the measured atoms.")
    neighbors = {name: set() for name in points}
    for bond in bonds:
        a, b = bond["left"], bond["right"]
        if a == b or a not in points or b not in points or b in neighbors[a]:
            raise ValueError("The registered bond graph has an invalid or repeated edge.")
        neighbors[a].add(b)
        neighbors[b].add(a)
    angles = [(a, center, b) for center in sorted(points) for a, b in combinations(sorted(neighbors[center]), 2)]
    torsions = set()
    for b in sorted(neighbors):
        for c in neighbors[b]:
            for a in neighbors[b] - {c}:
                for d in neighbors[c] - {b, a}:
                    path = (a, b, c, d)
                    torsions.add(min(path, path[::-1]))
    result = []
    for path in angles + sorted(torsions):
        first, last = (geometry_degrees([points[name][state] for name in path]) for state in ("initial", "final"))
        delta = None if first is None or last is None else last - first
        if len(path) == 4 and delta is not None:
            delta = (delta + 180) % 360 - 180
        result.append({"type": "angle" if len(path) == 3 else "torsion", "atoms": list(path),
                       "serials": [points[n]["serial"] for n in path], "initial_deg": first,
                       "final_deg": last, "delta_deg": delta})
    return result
