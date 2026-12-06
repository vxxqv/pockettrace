"""Write offline reports with a visible evidence mode and byte-exact downloadable artifacts."""

from base64 import b64encode
from html import escape
import json

from . import __version__
from .artifacts import json_bytes, make_manifest, tsv_bytes, write_new
from .overlay import create_overlay


STYLE = """
:root{color-scheme:light;--paper:#f6f3ed;--surface:#fffdf8;--ink:#24302e;--muted:#52615a;--line:#d8dcd1;--green:#135c4e}
*{box-sizing:border-box}body{background:var(--paper);color:var(--ink);font:16px/1.55 "Segoe UI",system-ui,sans-serif;margin:0}
.wrap{width:min(1080px,calc(100% - 44px));margin:auto}header{background:#18372f;color:#faf9eb;padding:42px 0 26px}
header p{max-width:70ch;color:#d9e3d7}.mode{font-size:.84rem;font-weight:750;letter-spacing:.08em;text-transform:uppercase;color:#c4dfc7}
h1,h2{font-family:Georgia,serif;font-weight:500;line-height:1.13;letter-spacing:-.035em}h1{font-size:clamp(3.2rem,8vw,5.5rem);margin:4px 0}
h2{font-size:clamp(1.75rem,4vw,2.7rem);margin:0 0 8px}h3{font-size:1.08rem;margin:10px 0}
a{color:var(--green);text-underline-offset:.2em}header a{color:#e0f6df}nav{display:flex;gap:10px 22px;flex-wrap:wrap}
a:focus-visible,summary:focus-visible,.scroll:focus-visible{outline:3px solid #bf6a32;outline-offset:3px}
section{margin:32px 0}.panel{background:var(--surface);border:1px solid var(--line);border-radius:12px;padding:18px;min-width:0}
.numbers{display:flex;flex-wrap:wrap;gap:8px 28px;margin:10px 0 20px}.numbers div{min-width:80px}.numbers dt{color:var(--muted);font-size:.85rem}
.numbers dd{font-weight:700;font-size:1.9rem;margin:0}.lede{max-width:78ch;color:var(--muted)}.scroll{overflow:auto;max-width:100%}
table{border-collapse:collapse;width:100%;font-size:.91rem;font-variant-numeric:tabular-nums}th,td{padding:7px 8px;text-align:left;border-bottom:1px solid var(--line)}
thead th{background:#e8ede2}caption{text-align:left;color:var(--muted);padding:0 0 8px}td.num{text-align:right}
.chip{display:inline-block;border-radius:4px;padding:1px 6px;font-size:.82rem;font-weight:700;background:#e1ebdf;color:#205942}
.chip.lost{background:#f7e9df;color:#8a4125}img{max-width:100%;height:auto;display:block}
figure{margin:0}figcaption{font-size:.87rem;color:var(--muted);margin-top:8px;max-width:86ch}
.split{display:grid;grid-template-columns:minmax(0,1.5fr) minmax(240px,1fr);gap:20px}
details{margin:16px 0}summary{cursor:pointer;font-weight:650}pre{font-size:.8rem;white-space:pre-wrap;overflow-wrap:anywhere;max-height:25rem;overflow-y:auto}
footer{border-top:1px solid var(--line);padding:17px 0 30px;color:var(--muted);font-size:.87rem}
@media(max-width:710px){.split{grid-template-columns:1fr}.wrap{width:calc(100% - 24px)}.panel{padding:12px}header{padding:30px 0 18px}}
@media print{header{background:white;color:var(--ink)}header p,.mode{color:var(--ink)}nav{display:none}.wrap{width:100%}.panel{break-inside:avoid}}
"""


def e(value):
    return escape(str(value), quote=True)


def download(name, label, data, mime):
    return f'<a download="{e(name)}" href="data:{mime};base64,{b64encode(data).decode("ascii")}">{e(label)}</a>'


def document(mode, summary, nav, body):
    links = "".join(f'<a href="#{e(anchor)}">{e(name)}</a>' for anchor, name in nav)
    return (f'<!doctype html>\n<html lang="en"><head><meta charset="utf-8">'
            f'<meta name="viewport" content="width=device-width,initial-scale=1"><title>PocketTrace · {e(mode)}</title>'
            f'<style>{STYLE}</style></head><body><header><div class="wrap"><div class="mode">{e(mode)}</div>'
            f'<h1>PocketTrace</h1><p>{summary}</p><nav aria-label="Report sections">{links}</nav></div></header>'
            f'<main class="wrap">{body}</main><footer><div class="wrap">PocketTrace v{__version__} · Distances in nm</div>'
            f'</footer></body></html>\n').encode("utf-8")


def receipt_section(manifest, files, offerings):
    links = [download("run_manifest.json", "Download run manifest (JSON)", json_bytes(manifest), "application/json")]
    links.extend(download(name, label, files[name], mime) for name, label, mime in offerings)
    return ('<section id="receipt"><h2>Evidence and downloads</h2><div class="panel"><ul>' +
            "".join(f"<li>{link}</li>" for link in links) +
            '</ul><details><summary>Inspect the run manifest</summary>' +
            f'<pre>{e(json.dumps(manifest, ensure_ascii=False, indent=2))}</pre></details></div></section>')


def contact_table(rows, caption):
    data = []
    for row in rows:
        category = row["class"]
        pairs = []
        for state in ("initial", "final"):
            pairs.append(f'{e(row[state + "_protein_name"])}–{e(row[state + "_ligand_name"])}')
        data.append(f'<tr><th scope="row">{e(row["resname"])} {row["resid"]}</th>'
                    f'<td><span class="chip {e(category)}">{e(category)}</span></td>'
                    f'<td class="num">{row["initial_nm"]:.4f}</td><td class="num">{row["final_nm"]:.4f}</td>'
                    f'<td class="num">{row["delta_nm"]:+.4f}</td><td>{pairs[0]} → {pairs[1]}</td></tr>')
    if not data:
        data.append('<tr><td colspan="6">No residue crossed the contact threshold.</td></tr>')
    return ('<div class="scroll" role="region" aria-label="Residue contact distances" tabindex="0"><table>'
            f'<caption>{e(caption)}</caption><thead><tr><th scope="col">Residue</th><th scope="col">State</th>'
            '<th scope="col">Initial (nm)</th><th scope="col">Final (nm)</th><th scope="col">Δ (nm)</th>'
            f'<th scope="col">Closest pair</th></tr></thead><tbody>{"".join(data)}</tbody></table></div>')


def endpoint_report(out, source, metrics, qc, contacts, overlay):
    png, projection_note = create_overlay(overlay)
    files = {"contacts.tsv": tsv_bytes(contacts), "qc.json": json_bytes(qc), "overlay.png": png,
             "overlay.json": json_bytes(overlay)}
    definition = {"source": source, "evidence": "two deposited coordinate states", "distance_units": "nm",
                  "registered_atom_identity_sha256": qc["ordered_atom_identity_sha256"],
                  "fit": "unweighted C-alpha proper rotation mapping final into initial coordinates",
                  "contact": {"distance": "minimum periodic heavy-atom distance", "cutoff_nm": qc["contacts_cutoff_nm"]}}
    manifest = make_manifest("endpoints", definition, metrics, files)
    counts = metrics["contact_counts"]
    changes = [row for row in contacts if row["class"] in ("gained", "lost")]
    first = contact_table(changes, "Residues crossing the inclusive contact cutoff")
    ordered = sorted(contacts, key=lambda x: (min(x["initial_nm"], x["final_nm"]), x["resid"], x["resname"]))
    all_table = contact_table(ordered, "All mapped protein residues, ordered by their nearest approach")
    numbers = "".join(f'<div><dt>{label}</dt><dd>{counts[key]}</dd></div>' for key, label in
                      (("gained", "Gained"), ("lost", "Lost"), ("retained", "Retained"), ("absent", "Absent at both")))
    first_section = (
        '<section id="changes"><h2>Which pocket contacts changed?</h2>'
        f'<p class="lede">A contact is a protein–ligand heavy-atom pair within {qc["contacts_cutoff_nm"]:.2f} nm '
        f'in the periodic cell. The table gives the closest pair at each endpoint.</p>'
        f'<div class="panel"><dl class="numbers">{numbers}</dl>{first}</div>'
        f'<details><summary>Inspect all {len(contacts)} residues</summary>{all_table}</details></section>')
    lengths = (("Protein Cα RMSD", "ca_rmsd_nm"), ("Ligand named-atom RMSD", "ligand_named_rmsd_nm"),
               ("Ligand symmetry-aware RMSD", "ligand_equivalent_rmsd_nm"),
               ("Ligand centroid displacement", "ligand_centroid_displacement_nm"))
    measures = "".join(f'<tr><th scope="row">{e(label)}</th><td class="num">{metrics[key]:.4f} nm</td></tr>'
                       for label, key in lengths)
    body = (first_section + '<section id="pose"><h2>Aligned endpoints</h2><div class="split"><figure class="panel">'
            f'<img alt="Initial and final benzamidine heavy atoms with changed contact partners marked by diamonds" '
            f'src="data:image/png;base64,{b64encode(png).decode("ascii")}"><figcaption>{e(projection_note)} '
            'Dotted lines join closest atoms. Distances in the table use the three-dimensional coordinates.'
            f'</figcaption></figure><div class="panel"><h3>Displacement after protein fitting</h3>'
            f'<table><tbody>{measures}</tbody></table><p class="lede">{len(qc["fit_ca_serials"])} Cα fit atoms, '
            f'{len(qc["measured_ca_serials"])} measured Cα atoms and {qc["ligand_heavy_atoms"]} ligand heavy atoms. '
            f'The ligand comparison checked {qc["symmetry_mappings_checked"]} typed symmetry mappings.</p></div></div>'
            '</section><section id="scope"><h2>What these files establish</h2><p class="lede">The source provides '
            'an initial structure, a final structure and a prepared simulation input. Time-resolved occupancy '
            'and fluctuations require a compatible frame series. This comparison measures endpoint geometry.</p>'
            '<p>Prepared coordinates by Wouter Vervust, An Ghysels, Sina Safaei and Elias Wils (2025), '
            '<a href="https://doi.org/10.5281/zenodo.17062773">Zenodo 17062773</a>, '
            '<a href="https://creativecommons.org/licenses/by/4.0/">CC BY 4.0</a>. Derived distances and diagram '
            'calculated by PocketTrace. <a href="https://www.rcsb.org/structure/3PTB">RCSB 3PTB</a>.</p></section>')
    body += receipt_section(manifest, files, [
        ("contacts.tsv", "Download all contact distances and atom serials (TSV)", "text/tab-separated-values"),
        ("qc.json", "Download atom mapping and alignment QC (JSON)", "application/json"),
        ("overlay.json", "Download aligned diagram coordinates (JSON)", "application/json")])
    result = document("3PTB · Deposited endpoints", "Bovine trypsin and benzamidine · Two structures. "
                      "Both poses share a coordinate frame fitted on the protein.",
                      [("changes", "Contact changes"), ("pose", "Aligned pose"), ("scope", "Interpretation"),
                       ("receipt", "Downloads")], body)
    write_new(out, {**files, "report.html": result, "run_manifest.json": json_bytes(manifest)})
    return manifest


def trajectory_report(out, series):
    from .dynamics import analyze_states
    qc, frames, residues = series.qc, series.frames, series.residues
    files = {"frames.tsv": tsv_bytes(frames), "residues.tsv": tsv_bytes(residues), "qc.json": json_bytes(qc),
             "frame_contacts.json": json_bytes({"residue_order": [[r["resid"], r["resname"]] for r in residues],
                                               "active_zero_based_indexes": series.contacts_by_frame})}
    if series.coordinates["all_requested_frames_present"]:
        files["frame_coordinates.json"] = json_bytes(series.coordinates)
    files["contact_dynamics.json"] = json_bytes(analyze_states(series))
    pose = [row["ligand_named_rmsd_nm"] for row in frames]
    statistics = {"frame_count": len(frames), "registered_cutoff_nm": qc["contacts_cutoff_nm"],
                  "minimum_named_ligand_rmsd_nm": min(pose), "maximum_named_ligand_rmsd_nm": max(pose)}
    manifest = make_manifest("trajectory", series.definition, statistics, files)
    kind = {"synthetic_fixture": "Synthetic fixture", "topology_validation_fixture": "Synthetic topology check",
            "provided_trajectory": "Provided trajectory"}[qc["data_kind"]]
    top = sorted(residues, key=lambda r: (-r["occupancy"], r["resid"], r["resname"]))[:25]
    rows = []
    for r in top:
        fluctuation = "Outside selection" if r["ca_rmsf_nm"] is None else f'{r["ca_rmsf_nm"]:.4f}'
        rows.append(f'<tr><th scope="row">{e(r["resname"])} {r["resid"]}</th><td>{r["contact_frames"]}/{len(frames)}</td>'
                    f'<td>{r["occupancy"]:.1%}</td><td>{fluctuation}</td><td>{r["contact_entries"]}</td>'
                    f'<td>{r["contact_exits"]}</td><td>{r["longest_sampled_run_frames"]}</td></tr>')
    body = (f'<section id="series"><h2>Frame series</h2><div class="panel"><p>{len(frames)} validated frames span '
            f'{qc["start_ps"]:g}–{qc["end_ps"]:g} ps at {qc["stride_ps"]:g} ps intervals. The named-atom '
            f'ligand RMSD ranges from {min(pose):.4f} to {max(pose):.4f} nm in the protein reference frame.</p>'
            f'<p class="lede">{e(qc["order_evidence"])}.</p></div></section>'
            '<section id="residues"><h2>Contact occupancy and Cα fluctuation</h2><div class="panel">'
            '<div class="scroll" tabindex="0" role="region" aria-label="Residue trajectory observations"><table>'
            '<caption>Up to 25 residues ordered by occupancy. Downloads include every mapped residue.</caption>'
            '<thead><tr><th>Residue</th><th>Contact frames</th><th>Occupancy</th><th>RMSF (nm)</th>'
            '<th>Entries</th><th>Exits</th><th>Longest run (frames)</th></tr></thead>'
            f'<tbody>{"".join(rows)}</tbody></table></div><p class="lede">Occupancy uses the selected valid frames '
            'as its denominator. RMSF uses each atom’s mean position after fitting each frame. Contact entries, exits '
            'and consecutive runs describe sampled states. Events outside the saved frames are unobserved.</p></div></section>')
    body += receipt_section(manifest, files, [
        ("frames.tsv", "Download frame-by-frame geometry (TSV)", "text/tab-separated-values"),
        ("residues.tsv", "Download all residue measurements (TSV)", "text/tab-separated-values"),
        ("qc.json", "Download frame and topology checks (JSON)", "application/json"),
          ("frame_contacts.json", "Download contact states by frame (JSON)", "application/json"),
          ("contact_dynamics.json", "Download contact intervals, transitions and co-occurrence (JSON)", "application/json"),
          *([("frame_coordinates.json", "Download synchronized fitted coordinates (JSON)", "application/json")]
            if "frame_coordinates.json" in files else [])])
    page = document(f"{kind} · Validated frame series",
                    f'{e(series.definition["source"])}. Each frame uses the registered topology and reference.',
                    [("series", "Frame series"), ("residues", "Residue results"), ("receipt", "Downloads")], body)
    write_new(out, {**files, "report.html": page, "run_manifest.json": json_bytes(manifest)})
    return manifest
