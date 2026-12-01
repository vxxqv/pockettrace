"""Rebuild the workbench datasets and both archives from verified local inputs in a fresh directory."""

import argparse
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[1]


def build(inputs, destination, gmx):
    destination.mkdir(parents=True, exist_ok=False)
    case = ROOT / "cases/3ptb"

    def run(*args):
        subprocess.run([sys.executable, *map(str, args)], cwd=ROOT, check=True)

    def cli(*args):
        run("-m", "pockettrace.cli", *args)

    def script(name, *args):
        run(ROOT / "scripts" / (name + ".py"), *args)

    ep = destination / "endpoints"
    replay = destination / "replay"
    smoke = destination / "smoke"
    series = destination / "series"
    replicas = destination / "replicas"
    binary = destination / "binary"
    distances = destination / "independent-distances.json"
    directional = destination / "hydrogen-bonds.json"
    internal = destination / "internal-geometry.json"
    water = destination / "water-paths.json"
    cli("endpoints", "--inputs", inputs, "--case", case, "--out", ep)
    cli("inspect", "--inputs", inputs, "--case", case, "--with-topology", "--out", replay)
    script("verify_endpoints", "--inputs", inputs, "--case", case, "--run", ep, "--out", distances, "--gmx", gmx)
    script("verify_hydrogen_bonds", "--inputs", inputs, "--case", case, "--run", replay, "--out", directional)
    script("verify_internal_geometry", "--inputs", inputs, "--case", case, "--run", replay, "--out", internal)
    script("verify_water_paths", "--inputs", inputs, "--case", case, "--run", replay, "--out", water)
    cli("smoke", "--case", case, "--inputs", inputs, "--gmx", gmx, "--steps", 250, "--out", smoke)
    script("verify_binary_readers", "--case", case, "--inputs", inputs, "--out", binary,
           "--smoke-xtc", smoke / "smoke.xtc")
    for variant in ("intermittent", "stationary", "rigid", "boundary", "outside", "threshold"):
        root = series / variant
        root.mkdir(parents=True)
        script("make_series", "--variant", variant, "--with-xtc", "--out", root / "input")
        cli("analyze", "--manifest", root / "input/series.json", "--out", root / "analysis")
    sources = []
    for seed in (41, 42, 43):
        sample = destination / ("replica-" + str(seed))
        script("make_series", "--variant", "intermittent", "--seed", seed, "--out", sample)
        sources.append(sample / "series.json")
    cli("replicates", *sources, "--out", replicas)
    script("export_workbench", "--endpoints", ep, "--replay", replay, "--smoke", smoke, "--series", series,
           "--replicas", replicas, "--independent", distances, "--binary-checks", binary / "verification.json",
           "--hydrogen-checks", directional, "--geometry-checks", internal, "--water-checks", water, "--out", destination / "web-data")
    print(f"Rebuilt casebook and archives in {destination / 'web-data'}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True, help="Verified 3PTB files including probe.tpr")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--gmx", default="gmx", help="GROMACS 2026.3 executable")
    args = parser.parse_args()
    try:
        build(args.inputs.resolve(), args.out.resolve(), args.gmx)
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        parser.exit(1, f"Workbench rebuild failed: {exc}\n")
