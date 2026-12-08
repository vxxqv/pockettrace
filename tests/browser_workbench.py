"""Exercise the shipped workbench in Chromium with all network access disabled."""

import argparse
import csv
from itertools import groupby
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from playwright.sync_api import expect, sync_playwright


ROOT = Path(__file__).resolve().parents[1]
SITE = (ROOT / "web/index.html").as_uri()
ATLAS = (ROOT / "web/atlas.html").as_uri()
COMPARE = (ROOT / "web/compare.html").as_uri()


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def open_route(page, name, heading):
    page.goto(SITE + "#" + name, wait_until="load")
    expect(page.get_by_role("heading", level=1)).to_have_text(heading)
    check(page.evaluate("document.documentElement.scrollWidth <= innerWidth + 1"), "Page overflow: " + name)


def file_input(name, body):
    return {"name": name, "mimeType": "application/octet-stream", "buffer": body}


def download(page, selector, destination):
    with page.expect_download() as prompt:
        page.locator(selector).click()
    value = prompt.value
    path = destination / value.suggested_filename
    value.save_as(path)
    return path

ROUTES = {
    "structure": "The binding pocket", "contacts": "Residue contacts", "sensitivity": "Contact sensitivity",
    "alignment": "Protein alignment", "ligand": "Ligand geometry", "ruler": "Atom-pair ruler",
    "network": "Pocket distance map", "polar": "Hydrogen-bond geometry", "series": "Saved frame explorer",
    "conformation": "Internal ligand geometry", "memory": "Contact retention",
    "persistence": "Contact persistence", "fluctuation": "Aligned fluctuations", "cooccurrence": "Shared contacts",
    "windows": "Window and stride", "replicas": "Between replicas", "evidence": "Evidence and downloads",
    "waters": "Water-mediated proximity", "recorded": "Recorded trajectory", "raster": "Contacts across frames",
    "motion": "Ligand pose and protein motion", "representatives": "Contact-state representatives",
    "subsampling": "Window and sampling stability",
    "coupling": "Two-residue contact coupling",
    "episodes": "Recorded contact episodes",
    "domains": "Adenylate kinase domain motion", "reference": "Closed and open reference fits",
    "distancechange": "Domain distance changes", "retention": "Reference contact retention",
}


def exercise(page, tmp):
    open_route(page, "structure", ROUTES["structure"])
    canvas = page.locator("#molecule")
    before = canvas.evaluate("(c) => c.toDataURL()")
    canvas.focus()
    canvas.press("ArrowRight")
    page.wait_for_function("before => document.querySelector('#molecule').toDataURL() !== before", arg=before)
    open_route(page, "contacts", ROUTES["contacts"])
    page.locator('[data-key="category"]').select_option("gained")
    expect(page.locator("#content")).to_contain_text("195")
    open_route(page, "ruler", ROUTES["ruler"])
    expect(page.locator("#content")).to_contain_text("0.48142")
    expect(page.locator("#content")).to_contain_text("0.37910")
    page.locator('[data-key="atomB"]').select_option("3234")
    expect(page.locator("#content")).to_contain_text("0.45692")
    open_route(page, "ligand", ROUTES["ligand"])
    page.locator('[data-key="fit"]').select_option("1")
    expect(page.locator("#content")).to_contain_text("0.0990")
    open_route(page, "polar", ROUTES["polar"])
    expect(page.locator("#content")).to_contain_text("1072")
    page.locator('[data-key="polarAngle"]').select_option("165")
    expect(page.locator('[data-key="polarAngle"]')).to_have_value("165")
    open_route(page, "waters", ROUTES["waters"])
    expect(page.locator("#content")).to_contain_text("5077")
    open_route(page, "domains", ROUTES["domains"])
    expect(page.locator("a.export-top")).to_have_attribute("href", "downloads/domain-motion.zip")
    page.locator('[data-key="domainFrame"]').press("End")
    expect(page.locator("#content")).to_contain_text("Source frame 97 of 97")
    with ZipFile(download(page, '#content a[download][href="downloads/domain-motion.zip"]', tmp)) as packed:
        enzyme = json.loads(packed.read("domain_motion.json"))
    last = enzyme["frames"][-1]
    expect(page.locator("#content")).to_contain_text(f"{last['opening_deg']:.2f}°")
    open_route(page, "reference", ROUTES["reference"])
    expect(page.locator("#content")).to_contain_text(f"{last['open_reference_nm']:.4f} nm")
    open_route(page, "distancechange", ROUTES["distancechange"])
    page.locator('[data-key="domainMapA"]').select_option("LID")
    page.locator('[data-key="domainMapB"]').select_option("NMP")
    expect(page.locator("a.export-top")).to_have_attribute("href", "downloads/domain-contact-map.zip")
    with ZipFile(download(page, '#content a[download][href="downloads/domain-contact-map.zip"]', tmp)) as z:
        pairs = json.loads(z.read("contact_map.json"))
    subset = [row for row in pairs["pairs"] if {pairs["domain_labels"][row[j]-1] for j in (0,1)} == {"LID","NMP"}]
    largest = max(subset,key=lambda row: abs(row[3]-row[2]))
    expect(page.locator("#content")).to_contain_text(f"{largest[0]} ↔ {largest[1]}")
    open_route(page, "retention", ROUTES["retention"])
    page.locator('[data-key="domainFrame"]').press("Home")
    first = pairs["frames"][0]
    expect(page.locator("#content")).to_contain_text(f"{first['first_total']} / {first['first_total']}")
    open_route(page, "recorded", ROUTES["recorded"])
    page.locator('[data-key="publicSegment"]').select_option("1")
    expect(page.locator("#content")).to_contain_text("Source frame 84 of 249")
    page.locator('[data-key="publicFrame"]').press("End")
    expect(page.locator("#content")).to_contain_text("Source frame 166 of 249")
    page.locator('[data-key="publicAngle"]').select_option("90")
    open_route(page, "raster", ROUTES["raster"])
    page.locator('[data-key="publicCut"]').select_option("0.3")
    expect(page.get_by_role("table").first).to_contain_text("/ 83")
    open_route(page, "motion", ROUTES["motion"])
    expect(page.locator("#content")).to_contain_text("Cα RMSF")
    open_route(page, "representatives", ROUTES["representatives"])
    button = page.get_by_role("button", name="View source frame", exact=False).first
    number = button.inner_text().split()[-1]
    button.click()
    expect(page.locator("#content")).to_contain_text("Source frame " + number + " of 249")
    open_route(page, "subsampling", ROUTES["subsampling"])
    page.locator('[data-key="publicWindow"]').select_option("last")
    page.locator('[data-key="sampleStride"]').select_option("4")
    exported = download(page, 'a[download="recorded-window.tsv"]', tmp)
    lines = exported.read_text(encoding="utf-8").splitlines()[1:]
    frames = [int(row.split("\t")[0]) for row in lines]
    check(frames == list(range(125,167,4)), "The exported window crossed a boundary or used the wrong stride")
    with ZipFile(ROOT / "web/downloads/public-trajectory.zip") as packed:
        public = json.loads(packed.read("public_series.json"))
    for row, index in zip(lines, frames, strict=True):
        values = row.split("\t")
        check(float(values[4]) == public["minimum_distances_nm"][index][0], "Exported frame distance differs")
    open_route(page, "episodes", ROUTES["episodes"])
    page.locator('[data-key="publicCut"]').select_option("0.4")
    segment = public["segments"][1]
    indices = range(segment["start"], segment["stop"])
    distances = public["minimum_distances_nm"]
    patterns = [tuple(distances[i][r] <= 0.4 for i in indices) for r in range(len(public["residues"]))]
    choices = [next(i for i,bits in enumerate(patterns) if all(bits)),
               next(i for i,bits in enumerate(patterns) if not any(bits)),
               max(range(len(patterns)), key=lambda i: sum(a!=b for a,b in zip(patterns[i],patterns[i][1:])))]
    for rid in choices:
        page.locator('[data-key="episodeResidue"]').select_option(str(rid))
        with download(page, 'a[download="contact-episodes.tsv"]', tmp).open(encoding="utf-8") as stream:
            actual = list(csv.DictReader(stream, delimiter="\t"))
        expected = [list(group) for on, group in groupby(indices, key=lambda i: distances[i][rid] <= 0.4) if on]
        check(len(actual)==len(expected), "Incorrect number of contiguous contact episodes")
        for event, frames_in_run in zip(actual, expected, strict=True):
            first,last = frames_in_run[0], frames_in_run[-1]
            check((int(event["First source frame"]),int(event["Last source frame"]),int(event["Saved frames"])) ==
                  (first,last,len(frames_in_run)), "Episode boundaries differ from recorded distances")
            check((event["Left censored"]=="true",event["Right censored"]=="true") ==
                  (first==indices.start,last==indices.stop-1), "Incorrect boundary censoring")
    open_route(page, "coupling", ROUTES["coupling"])
    page.locator('[data-key="publicCut"]').select_option("0.3")
    page.locator('[data-key="coupleA"]').select_option("0")
    page.locator('[data-key="coupleB"]').select_option("1")
    page.locator('[data-key="couplingLag"]').select_option("4")
    rows = page.get_by_role("table").locator("tbody tr").all()
    cells = [[int(i.inner_text()) for i in tr.locator("td").all()[1:3]] for tr in rows]
    expected = [[0,0],[0,0]]
    dists = public["minimum_distances_nm"][84:167]
    for i in range(len(dists)-4):
        expected[int(dists[i][0]<=.3)][int(dists[i+4][1]<=.3)] += 1
    check(cells == expected and sum(map(sum,cells))==79,"Lagged contingency counts differ from coordinates")
    open_route(page, "series", ROUTES["series"])
    for variant in ("stationary", "rigid", "boundary", "outside", "threshold", "intermittent"):
        page.locator('[data-key="variant"]').select_option(variant)
        page.locator("#frame").focus()
        page.locator("#frame").press("End")
        expect(page.locator("#content")).to_contain_text("Saved frame 5 of 5")
    open_route(page, "windows", ROUTES["windows"])
    page.locator('[data-key="windowStride"]').select_option("2")
    expect(page.locator('[data-key="windowStride"]')).to_have_value("2")
    open_route(page, "replicas", ROUTES["replicas"])
    expect(page.locator("#content")).to_contain_text("intermittent-41")
    open_route(page, "evidence", ROUTES["evidence"])
    archive = download(page, "a.export-top", tmp)
    check(archive.read_bytes() == (ROOT / "web/downloads/3ptb-endpoints.zip").read_bytes(), "Endpoint ZIP differs")
    with ZipFile(archive) as bundle:
        tsv = bundle.read("endpoints/contacts.tsv")
    page.locator("#verify-file").set_input_files(file_input("contacts.tsv", tsv))
    expect(page.locator("#file-status")).to_contain_text("Verified size and SHA-256")
    damaged = bytes([tsv[0] ^ 1]) + tsv[1:]
    page.locator("#verify-file").set_input_files(file_input("contacts.tsv", damaged))
    expect(page.locator("#file-status")).to_contain_text("SHA-256 differs")
    return ["rotate deposited coordinates with the keyboard", "filter gained contacts", "change named atom pairs",
            "switch protein fit", "adjust hydrogen-bond geometry", "step through six validated generated series",
            "change frame stride", "inspect independent replicas", "verify a download and identify altered bytes",
            "inspect both water-path legs", "replay a contiguous public segment", "rotate the public ligand",
            "change the public occupancy cutoff", "inspect residue RMSF", "open an observed contact-state representative",
            "export and independently verify a strided 11-frame window", "verify all four lagged contact counts",
            "measure the last-frame domain angle", "check the reference RMSD against the native bundle",
            "recover the largest interdomain distance change", "verify the reference-contact denominator",
            "reconstruct every episode for persistent, absent and intermittent recorded contacts"]


def exercise_atlas(page, tmp):
    page.goto(SITE)
    page.get_by_role("link", name="Structure atlas", exact=True).click()
    expect(page.get_by_role("heading", level=1)).to_have_text("Structure atlas")
    expect(page.locator("#atlas-total")).to_have_text("38")
    expect(page.locator("#atlas-systems")).to_have_text("19")
    expect(page.locator("#atlas-count")).to_have_text("38 of 38 comparisons")

    page.locator("#atlas-group").select_option("Oxygen and heme")
    page.locator("#atlas-kind").select_option("matched-pocket")
    page.locator("#atlas-search").fill("2DN2")
    expect(page.locator("#atlas-count")).to_have_text("2 of 38 comparisons")
    page.locator('[data-case="hemoglobin-oxygen"]').click()
    expect(page.locator("#atlas-case-title")).to_contain_text("oxygen-bound hemoglobin")
    expect(page.locator('[data-case="hemoglobin-oxygen"]')).to_have_attribute("aria-current", "true")
    check(page.url.endswith("#case=hemoglobin-oxygen"), "Case selection was not shareable.")
    expect(page.locator("#atlas-contact-summary")).to_contain_text("retained at 0.40 nm")
    canvas = page.locator("#atlas-scene")
    previous = canvas.evaluate("(c) => c.toDataURL()")
    page.get_by_role("button", name="Comparison", exact=True).click()
    check(canvas.evaluate("(c) => c.toDataURL()") != previous, "Atlas layer selector did not redraw.")
    before_rotation = canvas.evaluate("(c) => c.toDataURL()")
    canvas.press("ArrowRight")
    check(canvas.evaluate("(c) => c.toDataURL()") != before_rotation, "Atlas keyboard orbit did not redraw.")

    page.locator("#atlas-cutoff").press("End")
    expect(page.locator("#atlas-contact-summary")).to_contain_text("retained at 0.80 nm")
    first_row = page.locator("[data-atlas-residue]").nth(1)
    label = first_row.inner_text()
    first_row.click()
    expect(page.locator("#atlas-focused")).to_contain_text(label)
    expect(first_row).to_have_attribute("aria-pressed", "true")
    page.locator("#atlas-residue-search").fill(label)
    expect(page.locator("#atlas-row-count")).to_contain_text("of 1 residue")
    path = download(page, "#atlas-export", tmp)
    with path.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    check(len(rows) == 145, "Atlas CSV export was incorrectly filtered.")
    check(all(row["reference_pdb"] == "2DN2" and row["comparison_pdb"] == "2DN1" for row in rows),
          "Atlas CSV omitted the current comparison.")
    check(all(row["cutoff_nm"] == "0.8" and row["reference_distance_nm"] and row["comparison_distance_nm"]
              for row in rows), "Atlas CSV omitted its active cutoff or distances.")
    for row in rows:
        first = float(row["reference_distance_nm"]) <= 0.8
        second = float(row["comparison_distance_nm"]) <= 0.8
        expected = {(True, True): "Retained", (True, False): "Lost",
                    (False, True): "Gained", (False, False): "Outside"}[first, second]
        check(row["contact"] == expected, "Exported atlas contacts disagree with their distances.")

    page.goto(ATLAS + "#case=ubiquitin-nmr")
    expect(page.locator("#atlas-case-title")).to_contain_text("first NMR model")
    expect(page.locator(".atlas-state.comparison")).to_contain_text("NMR model 1")
    expect(page.locator("#atlas-cutoff")).to_have_count(0)
    page.goto(ATLAS + "#case=adk-ap5")
    single = download(page, "#atlas-export", tmp)
    with single.open(encoding="utf-8", newline="") as stream:
        single_rows = list(csv.DictReader(stream))
    check(len(single_rows) == 214 and all(not row["reference_distance_nm"] and row["comparison_distance_nm"]
                                         for row in single_rows),
          "The single-pocket CSV mishandled the unselected reference side.")
    page.set_viewport_size({"width": 390, "height": 860})
    page.locator("#atlas-group").select_option("")
    page.locator("#atlas-kind").select_option("")
    page.locator("#atlas-search").fill("")
    page.locator('[data-case="adk-nucleotides"]').click()
    expect(page.locator("#atlas-case-title")).to_be_focused()
    return ["filter atlas cases by group, analysis and accession", "open saved comparisons by deep link",
            "focus the selected case after mobile navigation",
            "change the overlay and rotate it with a keyboard", "synchronize residue search, plot and table",
            "verify complete CSVs and their cutoff-dependent contact labels",
            "retain unmeasured contacts as empty fields"]


def select_upload_test_pair(page, *, held_script=None):
    positions = [(0.0, 0.0, 0.0), (4.0, 0.0, 0.0), (0.0, 5.0, 0.0), (0.0, 0.0, 6.0), (3.0, 4.0, 5.0)]
    amino_acids = ["ALA", "GLY", "SER", "VAL", "THR"]
    pdb = []
    for i, ((x, y, z), residue) in enumerate(zip(positions, amino_acids), 1):
        pdb.append(f"ATOM  {i:5d}   CA {residue} A{i:4d}    {x:8.3f}{y:8.3f}{z:8.3f}"
                   "  1.00  0.00           C")
    cif = ["data_synthetic", "loop_", "_atom_site.group_PDB", "_atom_site.label_atom_id",
           "_atom_site.label_comp_id", "_atom_site.label_asym_id", "_atom_site.auth_asym_id",
           "_atom_site.auth_seq_id", "_atom_site.Cartn_x", "_atom_site.Cartn_y", "_atom_site.Cartn_z"]
    for i, ((x, y, z), residue) in enumerate(zip(positions, amino_acids), 31):
        cif.append(f"ATOM CA {residue} B Q {i} {20 - y:.3f} {17 + x:.3f} {z - 8:.3f}")
    for i, (x, y, z) in enumerate(positions + [(2, 4, 6)], 1):
        cif.append(f"ATOM CA ALA C X {i} {x:.3f} {y:.3f} {z:.3f}")
    page.locator("#reference-file").set_input_files(file_input("=reference.pdb", "\n".join(pdb).encode()))
    page.locator("#comparison-file").set_input_files(file_input("comparison.cif", "\n".join(cif).encode()))
    if held_script is not None:
        check(len(held_script) == 1, "The file listener script should still be loading when files are selected.")
        held_script[0].continue_()
    expect(page.locator("#comparison-chain")).to_have_value("1")
    page.locator("#comparison-chain").select_option("0")
    expect(page.locator("#compare-structures")).to_be_enabled()


def exercise_upload(page, tmp):
    page.goto(ATLAS)
    expect(page.get_by_role("link", name="Compare files", exact=True)).to_have_attribute("href", "compare.html")
    deferred_script = "**/atlas-upload.js"
    held = []
    page.route(deferred_script, lambda route: held.append(route))
    page.goto(COMPARE, wait_until="commit")
    expect(page.get_by_role("heading", level=1)).to_have_text("Compare structures")
    compare = page.locator("#compare-structures")
    expect(compare).to_be_disabled()
    expect(page.locator('meta[http-equiv="Content-Security-Policy"]')).to_have_attribute(
        "content", "default-src 'none'; script-src 'self' file:; style-src 'self' file:; "
        "font-src 'self' file:; connect-src 'none'; object-src 'none'; base-uri 'none'; form-action 'none'")
    select_upload_test_pair(page, held_script=held)
    page.unroute(deferred_script)
    compare.click()
    expect(page.locator("#atlas-case-title")).to_be_focused()
    expect(page.locator(".atlas-stats dd").first).to_have_text("5")
    expect(page.locator(".atlas-stats dd").nth(1)).to_have_text("0.000 nm")
    expect(page.locator(".atlas-state.comparison")).to_contain_text("Chain Q (label B)")
    expect(page.locator(".atlas-measurements th")).to_have_count(3)
    page.locator("#atlas-residue-search").fill("GLY 32")
    expect(page.locator("#atlas-row-count")).to_have_text("1–1 of 1 residue")
    page.locator("[data-atlas-residue]").click()
    expect(page.locator("#atlas-focused")).to_contain_text("Reference GLY 2 · Comparison GLY 32")

    artifact = download(page, "#atlas-export", tmp)
    with artifact.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    check(len(rows) == 5, "The private CSV should include all matched residues.")
    check(all(row["reference_file"] == "'=reference.pdb" and row["comparison_file"] == "comparison.cif"
              and float(row["ca_shift_nm"]) == 0.0 for row in rows), "Unexpected comparison CSV fields.")
    check({row["comparison_residue"] for row in rows} == set(map(str, range(31, 36))),
          "CSV lost the actual comparison residue IDs.")
    page.locator("#compare-mapping").select_option("residue")
    expect(page.locator("#atlas-analysis")).to_be_hidden()
    compare.click()
    expect(page.locator("#compare-notice")).to_contain_text("three matching Cα")
    page.locator("#comparison-file").set_input_files(file_input("invalid.pdb", b"no coordinate rows"))
    expect(page.locator("#comparison-file")).to_have_attribute("aria-invalid", "true")
    expect(compare).to_be_disabled()
    expect(page.locator("#atlas-analysis")).to_be_hidden()

    page.get_by_role("button", name="Clear files").click()
    expect(page.locator("#reference-chain")).to_be_disabled()
    expect(page.locator("#comparison-status")).to_be_empty()
    expect(page.locator("#reference-file")).to_have_value("")
    return ["retain PDB and mmCIF files selected before page scripts load", "check numerical fit and original residue IDs",
            "download full comparison CSV with safe filename cells", "invalidate stale results and handle bad input"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--browser", help="Optional path to a system Chromium executable")
    parser.add_argument("--out", type=Path, help="Write the observed browser evidence to this new JSON file")
    args = parser.parse_args()
    with TemporaryDirectory() as tmp, sync_playwright() as system:
        browser = system.chromium.launch(executable_path=args.browser, headless=True)
        context = browser.new_context(viewport={"width": 1440, "height": 940}, reduced_motion="reduce",
                                      accept_downloads=True, offline=True)
        page = context.new_page()
        errors, network = [], []
        page.on("pageerror", lambda error: errors.append(str(error)))
        page.on("request", lambda request: network.append(request.url) if request.url.startswith(("http:", "https:")) else None)
        receipt = exercise(page, Path(tmp))
        atlas_receipt = exercise_atlas(page, Path(tmp))
        upload_receipt = exercise_upload(page, Path(tmp))
        for width in (390, 768, 1024, 1440):
            page.set_viewport_size({"width": width, "height": 860})
            for route, heading in ROUTES.items():
                open_route(page, route, heading)
            page.goto(ATLAS + "#case=hemoglobin-oxygen")
            expect(page.get_by_role("heading", level=1)).to_have_text("Structure atlas")
            check(page.evaluate("document.documentElement.scrollWidth <= innerWidth + 1"),
                  "Atlas page overflow at width " + str(width))
            page.goto(COMPARE)
            expect(page.get_by_role("heading", level=1)).to_have_text("Compare structures")
            check(page.evaluate("document.documentElement.scrollWidth <= innerWidth + 1"),
                  "Comparison page overflow at width " + str(width))
        check(not errors, "Browser errors: " + str(errors))
        check(not network, "External requests: " + str(network))
        result = {"browser": browser.version, "routes": len(ROUTES), "viewport_widths": [390, 768, 1024, 1440],
                  "javascript_errors": errors, "external_requests": network, "checks": receipt,
                  "atlas_checks": atlas_receipt, "upload_checks": upload_receipt}
        browser.close()
    if args.out:
        with args.out.open("x", encoding="utf-8", newline="\n") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    print(json.dumps(result))


if __name__ == "__main__":
    main()
