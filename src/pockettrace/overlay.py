"""Draw the two mapped poses in a common pocket-plane projection."""

import io
import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.lines import Line2D


def projection(overlay):
    names = overlay["ligand_names"]
    coords = np.asarray(overlay["initial_ligand_nm"])
    origin = coords.mean(0)
    if {"C2", "C3", "C5", "C7"} <= set(names):
        axis = coords[names.index("C5")] - coords[names.index("C2")]
        cross = coords[names.index("C3")] - coords[names.index("C7")]
        if np.linalg.norm(axis) <= 1e-10:
            raise ValueError("unusable initial ligand ring axis")
        axis = axis / np.linalg.norm(axis)
        cross = cross - np.dot(cross, axis) * axis
        if np.linalg.norm(cross) <= 1e-10:
            raise ValueError("unusable initial ligand ring plane")
        basis = np.stack((axis, cross / np.linalg.norm(cross)), axis=1)
        note = "Initial benzamidine ring plane. Horizontal points from C2 toward C5."
    else:
        basis = np.eye(3)[:, :2]
        note = "Initial simulation XY plane."
    return origin, basis, note


def create_overlay(data):
    names = data["ligand_names"]
    origin, basis, note = projection(data)

    def project(xyz):
        return (np.asarray(xyz) - origin) @ basis

    fig = Figure(figsize=(7.3, 4.3), dpi=120, facecolor="#fcfaf7", layout="constrained")
    FigureCanvasAgg(fig)
    ax = fig.add_subplot(facecolor="#fcfaf7")
    colours = {"initial": "#93471c", "final": "#086354"}
    styles = {"initial": "--", "final": "-"}
    for state, pos in (("initial", "initial_ligand_nm"), ("final", "aligned_final_ligand_nm")):
        pts = project(data[pos])
        for left, right in data["bonds"]:
            edge = pts[[names.index(left), names.index(right)]]
            ax.plot(*edge.T, color=colours[state], linestyle=styles[state], linewidth=1.9, zorder=2)
        ax.scatter(*pts.T, s=25, edgecolor=colours[state], facecolor="#fcfaf7" if state == "initial" else colours[state],
                   linewidth=1.1, zorder=3)
        for item in data["annotations"][:3]:
            ligand = pts[names.index(item[f"{state}_ligand"])]
            protein = project(item[f"{state}_protein_nm"])
            ax.plot([ligand[0], protein[0]], [ligand[1], protein[1]], color=colours[state],
                    linestyle=":", linewidth=1.4, zorder=1)
            ax.scatter(*protein, marker="D", s=36, color=colours[state], zorder=3)
            if state == "final":
                ax.annotate(item["residue"], protein, xytext=(-7, 8), textcoords="offset points",
                            ha="right", color="#28342d", fontsize=9, weight="bold")
    handles = [Line2D([], [], color=colours[state], linestyle=styles[state], marker="o", label=state.capitalize())
               for state in ("initial", "final")]
    ax.legend(handles=handles, loc="upper right", frameon=False, ncol=2, fontsize=9)
    ax.set_aspect("equal", adjustable="datalim")
    ax.set_xlabel("Projected x (nm)")
    ax.set_ylabel("Projected y (nm)")
    ax.margins(x=.24, y=.32)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(color="#dcded6", linewidth=.55, alpha=.75)
    sink = io.BytesIO()
    fig.savefig(sink, format="png", dpi=120, metadata={"Software": "PocketTrace"})
    fig.clear()
    return sink.getvalue(), note
