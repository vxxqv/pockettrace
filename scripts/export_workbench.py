"""Create an offline casebook from checked endpoint, frame-series and replica artifacts."""

import argparse
import csv
from hashlib import sha256
import io
import json
from pathlib import Path
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

from pockettrace.artifacts import fingerprint


VARIANTS = ("intermittent", "stationary", "rigid", "boundary", "outside", "threshold")


def read_run(root, mode):
    data = (root / "run_manifest.json").read_bytes()
    manifest = json.loads(data)
    if manifest.get("schema_version") != 1 or manifest.get("mode") != mode:
        raise ValueError(f"Unexpected evidence mode in {root}")
    if mode != "smoke" and fingerprint(manifest["scientific_definition"]) != manifest["scientific_fingerprint_sha256"]:
        raise ValueError("The scientific definition differs from its fingerprint.")
    files = {"run_manifest.json": data}
    for name, record in manifest["outputs"].items():
        if Path(name).name != name or "/" in name or "\\" in name:
            raise ValueError("Unexpected artifact name.")
        content = (root / name).read_bytes()
        if len(content) != record["bytes"] or sha256(content).hexdigest() != record["sha256"]:
            raise ValueError(f"The recorded bytes differ for {name}.")
        files[name] = content
    return manifest, files


def archive(path, bundles):
    with ZipFile(path, "x") as file:
        for name, data in sorted(bundles.items()):
            info = ZipInfo(name)
            info.compress_type = ZIP_DEFLATED
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            file.writestr(info, data)


def rows(data):
    values = list(csv.DictReader(io.StringIO(data.decode("utf8")), delimiter="\t"))
    for row in values:
        for key, value in tuple(row.items()):
            if value == "":
                row[key] = None
            elif key not in ("resname", "class"):
                try:
                    row[key] = float(value)
                except ValueError:
                    pass
    return values


def build(endpoints, replay_root, smoke, series_root, replicas, independent, binary_checks, hydrogen_checks, geometry_checks, water_checks, out):
    ep, ep_files = read_run(endpoints, "endpoints")
    rp, rp_files = read_run(replay_root, "endpoints")
    sm, sm_files = read_run(smoke, "smoke")
    panel, panel_files = read_run(replicas, "replicates")
    for field in ("case_id","inputs","selection_sha256","source_lock_sha256"):
        if ep["scientific_definition"]["source"][field] != rp["scientific_definition"][field]:
            raise ValueError(f"Endpoint and replay sources differ in {field}.")
    replay = json.loads(rp_files["replay.json"])
    qc = json.loads(ep_files["qc.json"])
    if replay["registered_cutoff_nm"] != qc["contacts_cutoff_nm"] or len(replay["residues"]) != qc["protein_residues"]:
        raise ValueError("The endpoint and replay selection disagree.")
    verification = json.loads(independent.read_bytes())
    directional = json.loads(hydrogen_checks.read_bytes())
    internal = json.loads(geometry_checks.read_bytes())
    water = json.loads(water_checks.read_bytes())
    if (water.get("mode") != "endpoints" or water.get("source_replay_sha256") != sha256(rp_files["replay.json"]).hexdigest()
            or any(water["states"][side]["paths"] != len(replay["solvent_paths"][side]["paths"]) for side in ("initial","final"))):
        raise ValueError("Independent hydration receipt did not cover these endpoint paths.")
    if (internal.get("mode") != "endpoints" or internal.get("source_replay_sha256") != sha256(rp_files["replay.json"]).hexdigest()
            or internal.get("observations") != 2 * len(replay["internal_coordinates"])):
        raise ValueError("Independent ligand geometry does not cover both states of this replay.")
    if (directional.get("mode") != "endpoints"
            or directional.get("replay_sha256") != sha256(rp_files["replay.json"]).hexdigest()):
        raise ValueError("Directional geometry verification belongs to another replay.")
    if verification["classes"] != ep["metrics"]["contact_counts"] or verification["nearest_atom_pairs_identical"] != 2*len(replay["residues"]):
        raise ValueError("Independent endpoint confirmations do not cover this result.")
    frames, downloads = {}, {}
    for variant in VARIANTS:
        m, files = read_run(series_root / variant / "analysis", "trajectory")
        if m["scientific_definition"]["data_kind"] != "synthetic_fixture":
            raise ValueError("The example series must retain its generated origin.")
        names = ("qc.json","frame_contacts.json","contact_dynamics.json","frame_coordinates.json")
        compact = {k[:-5]: json.loads(files[k]) for k in names}
        compact["frames"], compact["residues"] = rows(files["frames.tsv"]), rows(files["residues.tsv"])
        if [r["time_ps"] for r in compact["frames"]] != [x["time_ps"] for x in compact["frame_coordinates"]["frame_map"]]:
            raise ValueError("The replay and the measured times differ.")
        compact["manifest"] = m
        frames[variant] = compact
        for name, data in files.items():
            downloads[variant + "/" + name] = data
    payload = {"schema_version": 1, "replay": replay, "endpoint": ep, "qc": qc, "replay_manifest": rp,
               "smoke": {"manifest": sm,"qc": json.loads(sm_files["qc.json"])}, "fixtures": frames,
               "replica": json.loads(panel_files["replicates.json"]), "replica_manifest": panel,
               "independent_distances": verification, "reader_checks": json.loads(binary_checks.read_bytes()),
               "directional_checks": directional, "internal_geometry_checks": internal, "solvent_checks": water}
    out.mkdir(parents=True, exist_ok=False)
    text = json.dumps(payload, ensure_ascii=True, allow_nan=False, separators=(",", ":")).replace("<","\\u003c")
    (out / "casebook.js").write_text("globalThis.POCKET_DATA="+text+";\n",encoding="utf8",newline="\n")
    public = {**{"endpoints/"+k:v for k,v in ep_files.items()},**{"replay/"+k:v for k,v in rp_files.items()},
              "verification/independent-distances.json":independent.read_bytes(),
              "verification/independent-hydrogen-bonds.json":hydrogen_checks.read_bytes(),
              "verification/independent-internal-geometry.json":geometry_checks.read_bytes(),
              "verification/independent-water-paths.json":water_checks.read_bytes()}
    archive(out / "3ptb-endpoints.zip", public)
    archive(out / "fixture-series.zip", {**downloads,**{"replicas/"+k:v for k,v in panel_files.items()}})
    print(f"Exported {len(replay['residues'])} residue mappings, {len(frames)} frame cases and {len(payload['replica']['replicas'])} replicas.")


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("endpoints", "replay", "smoke", "series", "replicas", "independent", "binary-checks", "hydrogen-checks", "geometry-checks", "water-checks", "out"):
        p.add_argument("--"+key,type=Path,required=True)
    a=p.parse_args()
    build(a.endpoints,a.replay,a.smoke,a.series,a.replicas,a.independent,a.binary_checks,a.hydrogen_checks,a.geometry_checks,a.water_checks,a.out)
