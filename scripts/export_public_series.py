"""Create the offline tutorial explorer and a portable, source-verified trajectory report."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

from export_workbench import archive, read_run
from pockettrace.report import document, e, receipt_section

ROOT = Path(__file__).resolve().parents[1]


def frame_plot(frames):
    width, height = 720, 190
    coordinates = [row["named_ligand_rmsd_nm"] for row in frames]
    upper = max(coordinates) or 1
    points = " ".join(
        f"{40 + i * 640 / max(1, len(frames) - 1):.2f},{151 - 125 * y / upper:.2f}"
        for i, y in enumerate(coordinates)
    )
    return (
        f'<svg viewBox="0 0 {width} {height}" role="img" aria-label="Ligand RMSD by saved frame in this segment">'
        f'<path d="M40 25V151H683" stroke="#9baaa0" fill="none"/><polyline points="{points}" '
        f'stroke="#286852" stroke-width="2.8" fill="none"/><g fill="#3a574b" font-size="12">'
        f'<text x="2" y="29">{upper:.2f}</text><text x="10" y="153">0</text>'
        f'<text x="40" y="173">{frames[0]["source_frame"]}</text>'
        f'<text x="670" y="173">{frames[-1]["source_frame"]}</text>'
        f'<text x="295" y="183">Source frame (zero-based)</text></g></svg>'
    )


def build(run, independent, out):
    manifest, files = read_run(run, "trajectory")
    data = json.loads(files["public_series.json"])
    checks = json.loads(independent.read_bytes())
    source = ROOT / "cases/prolif/source.json"
    if (
        data["data_kind"] != "public_tutorial_trajectory"
        or checks["source_output_sha256"] != sha256(files["public_series.json"]).hexdigest()
        or checks["residue_distances"] != len(data["residues"]) * len(data["frames"])
        or manifest["scientific_definition"]["source_lock_sha256"]
        != sha256(source.read_bytes()).hexdigest()
    ):
        raise ValueError("The source, measured trajectory and independent verification must agree.")
    sections = []
    for seg in data["segments"]:
        frames = data["frames"][seg["start"] : seg["stop"]]
        ranked = sorted(enumerate(seg["occupancy_fraction"]), key=lambda row: (-row[1], row[0]))[:8]
        rows = []
        for i, frac in ranked:
            r = data["residues"][i]
            rows.append(
                f'<tr><th scope="row">{e(r["chain"])} · {e(r["name"])} {r["resid"]}</th>'
                f"<td>{round(frac * len(frames))} / {len(frames)}</td><td>{frac:.1%}</td>"
                f"<td>{seg['ca_rmsf_nm'][i]:.4f}</td></tr>"
            )
        sections.append(
            f'<section id="segment-{seg["id"]}"><h2>Segment {seg["id"]} · {len(frames)} saved frames</h2>'
            f'<div class="split"><div class="panel"><h3>Protein-fitted ligand RMSD (nm)</h3>'
            f'{frame_plot(frames)}</div><div class="panel"><h3>Most frequent residue contacts</h3>'
            '<div class="scroll"><table><thead><tr><th>Residue</th><th>Contact frames</th><th>Fraction</th>'
            "<th>Cα RMSF (nm)</th></tr></thead><tbody>"
            + "".join(rows)
            + "</tbody></table></div></div></div></section>"
        )
    files["independent.json"] = independent.read_bytes()
    checks_text = (
        f"<section><h2>Independent calculations</h2><p>MDAnalysis {e(checks['version'])} reproduced "
        f"{checks['residue_distances']:,} periodic distances (maximum difference "
        f"{checks['max_distance_error_nm']:.3g} nm), {checks['aligned_ligand_rmsds']} protein-fitted ligand RMSDs "
        f"and {checks['segment_residue_occupancies']} segment-level occupancy fractions.</p></section>"
    )
    credit = (
        "<section><h2>Data</h2><p>Cédric Bouysset, Sébastien Fiorucci and ProLIF contributors. "
        '<a href="https://pypi.org/project/prolif/2.2.3/">ProLIF 2.2.3 tutorial data</a> · '
        '<a href="https://doi.org/10.1186/s13321-021-00548-6">Software paper</a>.</p></section>'
    )
    summary = (
        "The ProLIF ligand–receptor teaching excerpt has 250 saved coordinate frames. "
        "Two stored-time resets divide the series into 84, 83 and 83 frames. Contact fractions count "
        "observed frames at a minimum heavy-atom distance of 0.40 nm within each segment."
    )
    offers = [
        ("frame_metrics.tsv", "Frame measurements (TSV)", "text/tab-separated-values"),
        ("residue_metrics.tsv", "Residue measurements (TSV)", "text/tab-separated-values"),
        ("independent.json", "Independent verification (JSON)", "application/json"),
    ]
    report = document(
        "Published tutorial trajectory",
        summary,
        [(f"segment-{s['id']}", f"Segment {s['id']}") for s in data["segments"]]
        + [("receipt", "Downloads")],
        "".join(sections) + checks_text + credit + receipt_section(manifest, files, offers),
    )
    out.mkdir(parents=True, exist_ok=False)
    payload = json.dumps(
        {"series": data, "manifest": manifest, "independent": checks},
        allow_nan=False,
        separators=(",", ":"),
    ).replace("<", "\\u003c")
    (out / "tutorial-data.js").write_text(
        "globalThis.POCKET_PUBLIC=" + payload + ";\n", encoding="utf-8", newline="\n"
    )
    (out / "report.html").write_bytes(report)
    (out / "run_manifest.json").write_bytes(files["run_manifest.json"])
    archive(
        out / "public-trajectory.zip",
        {
            **files,
            "source.json": source.read_bytes(),
            "report.html": report,
            "ProLIF-LICENSE.txt": (source.parent / "LICENSE.upstream").read_bytes(),
        },
    )
    print(f"Exported {len(data['frames'])} verified recorded frames across {len(sections)} segments.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("run", "independent", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    try:
        build(args.run, args.independent, args.out)
    except (OSError, ValueError, KeyError) as error:
        parser.exit(2, f"Public trajectory export blocked: {error}\n")
