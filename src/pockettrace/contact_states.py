"""Select representative observed frames by their sets of ligand-contacting residues."""

import numpy as np


def representatives(contact, maximum=3):
    flags = np.asarray(contact)
    if flags.ndim != 2 or len(flags) == 0 or flags.shape[1] == 0 or flags.dtype != np.bool_:
        raise ValueError("A nonempty frame-by-residue Boolean matrix is required.")
    if type(maximum) is not int or maximum < 1:
        raise ValueError("A positive cluster count is required.")
    flags = flags.astype(np.int64)
    intersect = flags @ flags.T
    counts = flags.sum(axis=1)
    union = counts[:, None] + counts[None, :] - intersect
    jaccard = 1.0 - np.divide(intersect, union, out=np.ones_like(union, dtype=float), where=union > 0)
    selected = [int(np.argmin(jaccard.sum(axis=1)))]
    for _ in range(1, min(maximum, len(flags))):
        closest = jaccard[:, selected].min(axis=1)
        if closest.max() <= 0:
            break
        selected.append(int(np.argmax(closest)))
    for _ in range(len(flags)):
        membership = np.argmin(jaccard[:, selected], axis=1)
        # Ties between duplicate frames use the earliest source index.
        updated = []
        for slot in range(len(selected)):
            members = np.flatnonzero(membership == slot)
            distances = jaccard[np.ix_(members, members)].sum(axis=1)
            updated.append(int(members[np.argmin(distances)]))
        if selected == updated:
            break
        selected = updated
    membership = np.argmin(jaccard[:, selected], axis=1)
    return {
        "method": "Jaccard distances between inclusive 0.40 nm residue contact sets; deterministic k-medoids.",
        "representative_offsets": selected,
        "assignments": membership.astype(int).tolist(),
        "members": [int((membership == i).sum()) for i in range(len(selected))],
        "mean_distance_to_representative": float(
            jaccard[np.arange(len(flags)), np.array(selected)[membership]].mean()
        ),
    }
