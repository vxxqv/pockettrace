"""Export the checked adenylate kinase measurements into a standalone report and offline workbench."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

from export_workbench import archive, read_run
from pockettrace.report import document, e, receipt_section

ROOT = Path(__file__).resolve().parents[1]


def plot(rows, series):
    maximum = max(row[key] for row in rows for key, _, _ in series) or 1
    width, height = 660, 200
    plot = ['<path d="M48 16V157H641" stroke="#92a39b" fill="none"/>']
    for key, label, color in series:
        points = " ".join(
            f"{48 + 592 * i / (len(rows) - 1):.2f},{157 - 137 * r[key] / maximum:.2f}"
            for i, r in enumerate(rows)
        )
        plot.append(
            f'<polyline points="{points}" stroke="{color}" stroke-width="2.5" fill="none"><title>{e(label)}</title></polyline>'
        )
    plot.append(
        f'<g fill="#405b50" font-size="12"><text x="4" y="24">{maximum:.2f}</text>'
        '<text x="25" y="161">0</text><text x="48" y="178">0</text>'
        f'<text x="623" y="178">{len(rows) - 1}</text><text x="269" y="191">Recorded frame</text></g>'
    )
    return (
        f'<svg viewBox="0 0 {width} {height}" role="img" aria-label="Domain backbone RMSD in nanometres across all 98 frames">'
        + "".join(plot)
        + "</svg>"
    )


def build(run, out):
    manifest, files = read_run(run, "trajectory")
    source = ROOT / "cases/adk/source.json"
    registry = json.loads(source.read_bytes())
    data = json.loads(files["domain_motion.json"])
    definition = manifest["scientific_definition"]
    rows, checks = data["frames"], data["verification"]
    if (
        definition["source_sha256"] != sha256(source.read_bytes()).hexdigest()
        or definition["input_files"] != registry["files"]
        or data["case_id"] != registry["case_id"]
        or data["data_kind"] != "public_biased_transition"
        or len(rows) != registry["expected"]["frames"]
        or checks["rmsd_values"] != 4 * len(rows)
        or checks["centroid_angles"] != len(rows)
        or checks["centroid_distances"] != len(rows)
    ):
        raise ValueError("Source lock, domain measurements and independent checks must agree.")
    groups = [("core_nm", "CORE", "#366c60"), ("lid_nm", "LID", "#a76231"), ("nmp_nm", "NMP", "#586f9a")]
    table = []
    for key, label, unit in [
        ("opening_deg", "LID–CORE–NMP angle", "°"),
        ("lid_nmp_nm", "LID–NMP distance", "nm"),
        ("closed_reference_nm", "Backbone RMSD to closed reference", "nm"),
        ("open_reference_nm", "Backbone RMSD to open reference", "nm"),
    ]:
        table.append(
            f'<tr><th scope="row">{label}</th><td>{rows[0][key]:.3f} {unit}</td><td>{rows[-1][key]:.3f} {unit}</td></tr>'
        )
    body = (
        '<section id="motion"><h2>How the domains move</h2><div class="split"><div class="panel">'
        "<h3>Backbone RMSD after a common fit (nm)</h3>"
        + plot(rows, groups)
        + "<p>CORE in green · LID in ochre · NMP in blue. All three use the fit of the full backbone to frame 0.</p></div>"
        '<div class="panel"><h3>First and last saved conformations</h3><div class="scroll"><table><thead><tr><th>Measure</th>'
        f"<th>Frame 0</th><th>Frame {len(rows) - 1}</th></tr></thead><tbody>"
        + "".join(table)
        + "</tbody></table></div></div></div></section>"
        '<section id="checks"><h2>What the source supports</h2><p>The DIMS method produced a biased transition between conformations. '
        "Use the coordinates to inspect geometry along this path. Equilibrium populations, transition rates and unbiased residence times require other evidence.</p>"
        f"<p>Independent QCP and vector-geometry calculations checked {checks['rmsd_values']} RMSDs, "
        f"{checks['centroid_angles']} angles and {checks['centroid_distances']} distances. The maximum RMSD difference was {checks['max_rmsd_error_nm']:.3g} nm.</p>"
        "<p>Beckstein, Denning, Perilla and Woolf (2009). "
        '<a href="https://doi.org/10.1016/j.jmb.2009.09.009">Zipping and unzipping of adenylate kinase</a>. '
        '<a href="https://pypi.org/project/MDAnalysisTests/2.11.0/">MDAnalysisTests 2.11.0 source distribution</a>.</p></section>'
    )
    offers = [
        ("domain_metrics.tsv", "Frame geometry (TSV)", "text/tab-separated-values"),
        ("domain_motion.json", "Full measurements and independent checks (JSON)", "application/json"),
    ]
    report = document(
        "Adenylate kinase domain motion",
        "A recorded 98-frame DIMS transition of E. coli adenylate kinase, examined against independently supplied closed and open structures.",
        [("motion", "Domain motion"), ("checks", "Verification"), ("receipt", "Downloads")],
        body + receipt_section(manifest, files, offers),
    )
    out.mkdir(parents=True, exist_ok=False)
    payload = json.dumps(
        {"data": data, "source": registry, "manifest": manifest}, allow_nan=False, separators=(",", ":")
    ).replace("<", "\\u003c")
    (out / "domain-data.js").write_text(
        "globalThis.POCKET_DOMAINS=" + payload + ";\n", encoding="utf-8", newline="\n"
    )
    (out / "run_manifest.json").write_bytes(files["run_manifest.json"])
    (out / "report.html").write_bytes(report)
    archive(
        out / "domain-motion.zip", {**files, "source.json": source.read_bytes(), "report.html": report}
    )
    print(
        f"Exported {len(rows)} deposited DIMS frames and {checks['rmsd_values']} independent RMSD comparisons."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    try:
        build(args.run, args.out)
    except (OSError, KeyError, ValueError) as error:
        parser.exit(2, f"Domain report blocked: {error}\n")
