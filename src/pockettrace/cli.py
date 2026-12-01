"""Inspect mapped protein–ligand coordinates and identify the available evidence."""

import argparse
from importlib import metadata
import json
from pathlib import Path
import shutil
import sys
import sysconfig

from . import __version__
from .endpoints import public_case
from .gromacs import run_smoke
from .report import endpoint_report, trajectory_report
from .sources import fetch


def default_case():
    checkout = Path(__file__).resolve().parents[2] / "cases/3ptb"
    if (checkout / "source.json").is_file():
        return checkout
    return Path(sysconfig.get_path("data")) / "share/pockettrace/cases/3ptb"


def doctor():
    packages = {}
    for name in ("numpy", "matplotlib", "MDAnalysis"):
        try:
            packages[name] = metadata.version(name)
        except metadata.PackageNotFoundError:
            packages[name] = None
    case = default_case()
    return {"software": __version__, "python": sys.version.split()[0], "packages": packages,
            "case_lock_installed": all((case / f).is_file() for f in ("source.json", "selections.json")),
            "gromacs_executable_on_path": shutil.which("gmx"),
            "endpoints_require_gromacs": False}


def main(argv=None):
    parser = argparse.ArgumentParser(prog="pockettrace", description=__doc__)
    parser.add_argument("--version", action="version", version=f"PocketTrace {__version__}")
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("doctor", help="list runtime versions and available case files")
    fetch_cmd = commands.add_parser("fetch", help="download and verify the public 3PTB endpoints")
    fetch_cmd.add_argument("--case", type=Path, default=default_case())
    fetch_cmd.add_argument("--out", type=Path, required=True)
    fetch_cmd.add_argument("--with-tpr", action="store_true")
    tutorial = commands.add_parser("tutorial", help="fetch and analyze the matched public ProLIF PDB/XTC excerpt")
    tutorial.add_argument("--source", type=Path, default=default_case().parent / "prolif/source.json")
    tutorial.add_argument("--inputs", required=True, type=Path, help="verified tutorial file cache")
    tutorial.add_argument("--out", required=True, type=Path, help="new directory for the measured segments")
    domains = commands.add_parser("domains", help="measure the verified adenylate kinase DIMS domain transition")
    domains.add_argument("--inputs", required=True, type=Path, help="source cache for the matched PSF, DCD and reference structures")
    domains.add_argument("--archive", type=Path, help="optional locally acquired MDAnalysisTests 2.11.0 source archive")
    domains.add_argument("--out", required=True, type=Path, help="new directory for domain metrics")
    endpoint = commands.add_parser("endpoints", help="compare the two deposited coordinate states")
    endpoint.add_argument("--case", type=Path, default=default_case())
    endpoint.add_argument("--inputs", type=Path, required=True)
    endpoint.add_argument("--out", type=Path, required=True)
    inspect = commands.add_parser("inspect", help="export a mapped residue replay and compare pocket and global fits")
    inspect.add_argument("--case", type=Path, default=default_case())
    inspect.add_argument("--inputs", type=Path, required=True)
    inspect.add_argument("--out", type=Path, required=True)
    inspect.add_argument("--cutoffs", nargs="+", type=float, default=[.30, .35, .40, .45, .50])
    inspect.add_argument("--pocket-shell", type=float, default=.60, help="reference heavy-atom shell in nm")
    inspect.add_argument("--with-topology", action="store_true", help="add TPR-verified atom and covalent bond mappings")
    ruler = commands.add_parser("distance", help="measure the minimum-image distance between two pocket atoms")
    ruler.add_argument("--replay", type=Path, required=True, help="replay.json from inspect --with-topology")
    ruler.add_argument("--atoms", nargs=2, type=int, required=True, metavar=("SERIAL_A","SERIAL_B"))
    smoke = commands.add_parser("smoke", help="shorten the registered TPR and check a bounded CPU execution")
    smoke.add_argument("--case", type=Path, default=default_case())
    smoke.add_argument("--inputs", type=Path, required=True)
    smoke.add_argument("--out", type=Path, required=True)
    smoke.add_argument("--gmx", default="gmx")
    smoke.add_argument("--steps", type=int, default=250)
    smoke.add_argument("--timeout", type=int, default=120, help="total adapter wall limit in seconds")
    smoke.add_argument("--threads", type=int, default=2)
    series = commands.add_parser("analyze", help="validate a topology and sampled frames, then measure dynamics")
    series.add_argument("--manifest", type=Path, required=True)
    series.add_argument("--out", type=Path, required=True)
    series.add_argument("--start", type=int, default=0, help="first frame index, starting at zero")
    series.add_argument("--stop", type=int, help="exclusive final frame index")
    series.add_argument("--stride", type=int, default=1)
    replicas = commands.add_parser("replicates", help="compare independently identified series on a common time grid")
    replicas.add_argument("manifests", type=Path, nargs="+")
    replicas.add_argument("--out", type=Path, required=True)
    replicas.add_argument("--start", type=int, default=0)
    replicas.add_argument("--stop", type=int)
    replicas.add_argument("--stride", type=int, default=1)
    register = commands.add_parser("register", help="record hashes and atom-order provenance for a local XTC or TRR")
    for name in ("topology", "reference", "selection", "frames", "out"):
        register.add_argument("--" + name, type=Path, required=True)
    register.add_argument("--source", required=True, help="where the frames came from")
    register.add_argument("--replica-id", required=True)
    register.add_argument("--atom-order", required=True, choices=["same_as_topology"])
    args = parser.parse_args(argv)
    try:
        if args.command == "doctor":
            print(json.dumps(doctor(), indent=2))
        elif args.command == "fetch":
            names = fetch(args.case, args.out, args.with_tpr)
            print(f"Verified {', '.join(names)} in {args.out}")
        elif args.command == "tutorial":
            from .published_series import analyze as analyze_public
            from .tutorial_source import fetch as fetch_tutorial
            if args.out.exists():
                raise ValueError("choose a fresh output directory")
            fetch_tutorial(args.source, args.inputs)
            result = analyze_public(args.source, args.inputs, args.out)
            print(f"{len(result['frames'])} public saved frames, split into {len(result['segments'])} clock segments.")
        elif args.command == "endpoints":
            if args.out.exists():
                raise ValueError("choose a fresh output directory")
            result = endpoint_report(args.out, *public_case(args.case, args.inputs))
            counts = result["metrics"]["contact_counts"]
            print(f"Deposited endpoints: {counts['gained']} gained, {counts['lost']} lost. Open {args.out / 'report.html'}")
        elif args.command == "inspect":
            from .sensitivity import write_replay
            result = write_replay(args.case, args.inputs, args.out, args.cutoffs, args.pocket_shell, args.with_topology)
            print(f"Mapped {len(result['residues'])} residues. Replay: {args.out / 'replay.json'}")
        elif args.command == "domains":
            from .domains import measure as domain_motion
            result = domain_motion(default_case().parent / "adk/source.json", args.inputs, args.out, args.archive)
            print(f"Measured {len(result['frames'])} biased transition frames. Tables: {args.out}")
        elif args.command == "distance":
            from .atom_map import measure
            from .sources import digest
            raw = args.replay.read_bytes()
            receipt = json.loads((args.replay.parent / "run_manifest.json").read_bytes())
            if receipt.get("mode") != "endpoints" or digest(raw) != receipt["outputs"].get("replay.json"):
                raise ValueError("The endpoint replay does not match its run receipt")
            replay = json.loads(raw)
            if "atom_map" not in replay:
                raise ValueError("The replay requires a TPR-backed pocket atom mapping")
            print(json.dumps(measure(replay["atom_map"], replay["boxes_nm"], *args.atoms), indent=2))
        elif args.command == "register":
            from .register import bind
            bind(args.out, args.topology, args.reference, args.selection, args.frames, args.source,
                 args.replica_id, args.atom_order)
            print(f"Registered input identities. Validate the frames with pockettrace analyze --manifest {args.out}")
        elif args.command == "replicates":
            from .replicates import write_panel
            result = write_panel(args.manifests, args.out, args.start, args.stop, args.stride)
            print(f"Compared {len(result['replicas'])} matched replicas. Panel: {args.out / 'replicates.json'}")
        elif args.command == "smoke":
            qc = run_smoke(args.case, args.inputs, args.out, args.gmx, args.steps, args.timeout, args.threads)
            print(f"Smoke checkpoint: step {qc['checkpoint_step']}. Coordinate frames: {qc['coordinate_frames_by_file']}")
        elif args.command == "analyze":
            from .trajectory import analyze
            if args.out.exists():
                raise ValueError("choose a fresh output directory")
            series = analyze(args.manifest, args.start, args.stop, args.stride)
            trajectory_report(args.out, series)
            print(f"{series.qc['data_kind']}: {len(series.frames)} verified frames. Open {args.out / 'report.html'}")
    except (OSError, ValueError, KeyError, TypeError) as error:
        parser.exit(2, f"pockettrace: {error}\n")


if __name__ == "__main__":
    main()
