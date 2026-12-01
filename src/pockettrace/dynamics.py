"""Describe transitions and persistent contacts on an already validated time grid."""

from itertools import combinations
import numpy as np

from .contact_memory import retention


def sample_windows(states, times):
    """Return maximal runs of consecutive observed True values, including edge censoring."""
    if len(states) != len(times):
        raise ValueError("state and time grids differ")
    intervals, first = [], None
    for index, state in enumerate([*states, False]):
        if state and first is None:
            first = index
        if not state and first is not None:
            last = index - 1
            intervals.append({"first": first, "last": last, "observations": last - first + 1,
                              "from_ps": times[first], "to_ps": times[last],
                              "observed_span_ps": times[last] - times[first],
                              "starts_at_window_edge": first == 0, "ends_at_window_edge": last == len(times) - 1})
            first = None
    return intervals


def analyze_states(series):
    times = [r["time_ps"] for r in series.frames]
    if len(times) != series.qc["valid_frames"] or len(times) != len(series.contacts_by_frame):
        raise ValueError("validated contact and metric frame counts differ")
    active = [set(ids) for ids in series.contacts_by_frame]
    ever = sorted(set.union(*active))
    n, split = len(times), len(times) // 2
    residues = []
    for i, r in enumerate(series.residues):
        states = [i in s for s in active]
        windows = sample_windows(states, times)
        transitions = [[0, 0], [0, 0]]
        for before, after in zip(states, states[1:]):
            transitions[int(before)][int(after)] += 1
        residues.append({"resid": r["resid"], "resname": r["resname"], "transitions": transitions,
                         "contact_windows": windows, "retention_by_lag": retention(states, series.qc["stride_ps"]),
                         "first_half_occupancy": sum(states[:split]) / split,
                         "second_half_occupancy": sum(states[split:]) / (n - split),
                         "switch_fraction": (transitions[0][1] + transitions[1][0]) / (n - 1)})
    # Only successive contacts can enter this sparse graph. Absent edges have zero overlap.
    counts = {}
    for contact_set in active:
        for pair in combinations(sorted(contact_set), 2):
            counts[pair] = counts.get(pair, 0) + 1
    edges = []
    for (i, j), together in sorted(counts.items()):
        union = series.residues[i]["contact_frames"] + series.residues[j]["contact_frames"] - together
        edges.append({"a": i, "b": j, "together_frames": together, "either_frames": union,
                      "jaccard": together / union})
    distances = [r["ligand_named_rmsd_nm"] for r in series.frames]
    return {"data_kind": series.qc["data_kind"], "units": {"time": "ps", "length": "nm"},
            "observations": n, "time_ps": times, "split_index": split, "residues": residues,
            "contact_pairs": edges, "ever_contacting_residues": len(ever),
            "pose_quantiles_nm": {str(p): float(np.quantile(distances, p)) for p in (0, .25, .5, .75, 1)},
            "interpretation": "Transition counts and interval spans describe observations on the saved time grid."}
