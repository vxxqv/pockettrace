"""Inspect the locked 3PTB input, shorten it, and run a bounded CPU-only GROMACS smoke test."""

from hashlib import sha256
import math
import os
import re
import shutil
import subprocess
from time import monotonic

from .artifacts import json_bytes, make_manifest
from .report import document, e, receipt_section
from .sources import source_files, verified_bytes

MAX_STEPS = 1000
MAX_TIMEOUT = 300
SUPPORTED = "2026.3"


def field(text, name, convert=str):
    match = re.search(r"^[ \t]*" + re.escape(name) + r"[ \t]*=[ \t]*([^\s]+)", text, re.MULTILINE)
    if not match:
        raise ValueError(f"GROMACS output is missing {name}")
    return convert(match.group(1))


def inspect_tpr(text):
    fields = {"integrator": str, "nsteps": int, "init-step": int, "dt": float, "natoms": int,
              "pbc": str, "nstxout": int, "nstxout-compressed": int}
    values = {name: field(text, name, cast) for name, cast in fields.items()}
    if values["integrator"] != "md" or values["pbc"] != "xyz" or not math.isfinite(values["dt"]) or values["dt"] <= 0:
        raise ValueError("unsupported prepared run-input settings")
    return values


def check_bounds(steps, timeout, threads):
    if type(steps) is not int or not 1 <= steps <= MAX_STEPS:
        raise ValueError(f"smoke steps must be an integer from 1 to {MAX_STEPS}")
    if type(timeout) is not int or not 1 <= timeout <= MAX_TIMEOUT:
        raise ValueError(f"timeout must be an integer from 1 to {MAX_TIMEOUT} seconds")
    if type(threads) is not int or threads not in (1, 2):
        raise ValueError("the smoke adapter permits one or two CPU threads")


def file_info(path):
    return {"bytes": path.stat().st_size, "sha256": sha256(path.read_bytes()).hexdigest()}


def run_smoke(case, inputs, out, gmx, steps=250, timeout=120, threads=2):
    check_bounds(steps, timeout, threads)
    executable = shutil.which(str(gmx))
    if not executable:
        raise ValueError("GROMACS executable unavailable")
    out = out.resolve()
    lock, records = source_files(case)
    record = records["probe.tpr"]
    original = verified_bytes(inputs / record["filename"], record)
    out.mkdir(parents=True, exist_ok=False)
    # Copy the verified bytes into this fresh work area and keep the deposited input intact.
    (out / "original.tpr").write_bytes(original)
    commands = []
    deadline = monotonic() + timeout
    env = {**os.environ, "OMP_NUM_THREADS": str(threads), "GMX_MAXBACKUP": "-1"}

    def call(label, *arguments):
        remaining = deadline - monotonic()
        if remaining <= 0:
            raise TimeoutError("smoke wall time exhausted")
        with (out / f"{label}.log").open("xb") as logfile:
            result = subprocess.run([executable, *arguments], cwd=out, env=env, stdin=subprocess.DEVNULL,
                                    stdout=logfile, stderr=subprocess.STDOUT, timeout=remaining)
        commands.append({"stage": label, "arguments": list(arguments), "exit": result.returncode})
        log = (out / f"{label}.log").read_text(errors="replace")
        if result.returncode:
            raise RuntimeError(f"GROMACS {label} failed. See {label}.log: {log[-350:]}")
        return log

    try:
        version = call("version", "--version")
        version_match = re.search(r"GROMACS version:\s*(\S+)", version)
        if not version_match or version_match[1] != SUPPORTED:
            raise ValueError(f"this adapter was tested with GROMACS {SUPPORTED}")
        source_settings = inspect_tpr(call("inspect-original", "dump", "-s", "original.tpr"))
        if (source_settings["natoms"] != lock["deposit"]["expected_atom_count"] or
                source_settings["init-step"] != 0 or source_settings["nsteps"] < steps):
            raise ValueError("prepared TPR atom count, starting step or available steps disagree")
        call("shorten", "convert-tpr", "-s", "original.tpr", "-o", "bounded.tpr", "-nsteps", str(steps))
        bounded = inspect_tpr(call("inspect-bounded", "dump", "-s", "bounded.tpr"))
        if bounded != {**source_settings, "nsteps": steps}:
            raise ValueError("shortened TPR has unexpected settings; simulation blocked")
        # Two independent limits: the validated shortened TPR and mdrun's explicit step / time bounds.
        call("execute", "mdrun", "-s", "bounded.tpr", "-deffnm", "smoke", "-cpo", "checkpoint.cpt",
             "-ntmpi", "1", "-ntomp", str(threads), "-pin", "off", "-nb", "cpu", "-pme", "cpu",
             "-bonded", "cpu", "-update", "cpu", "-nsteps", str(steps), "-maxh", f"{timeout * 0.9 / 3600:.6f}")
        if not (out / "checkpoint.cpt").is_file() or not (out / "smoke.log").is_file():
            raise ValueError("GROMACS returned without the required log and checkpoint")
        checkpoint = call("checkpoint", "dump", "-cp", "checkpoint.cpt")
        actual = field(checkpoint, "step", int)
        if actual != steps:
            raise ValueError(f"checkpoint reached step {actual} of {steps}")
        frames = {}
        for name in ("smoke.xtc", "smoke.trr"):
            if (out / name).exists():
                checked = call(f"check-{name}", "check", "-f", name)
                row = re.search(r"^[ \t]*Coords[ \t]+(\d+)", checked, re.MULTILINE)
                if not row:
                    raise ValueError(f"GROMACS failed to report the saved coordinate count in {name}")
                frames[name] = int(row[1])
        qc = {"mode": "smoke", "status": "execution_verified", "gromacs_version": SUPPORTED,
              "original_tpr": source_settings, "shortened_tpr": bounded, "requested_steps": steps,
              "checkpoint_step": actual, "coordinate_frames_by_file": frames, "trajectory_metrics": "unassessed",
              "cpu_threads": threads, "wall_limit_s": timeout, "elapsed_seconds": round(timeout - (deadline-monotonic()), 3),
              "commands": commands, "artifacts": {name: file_info(out / name) for name in
                  ("bounded.tpr", "checkpoint.cpt", "smoke.log", *frames.keys())}}
        qc_bytes = json_bytes(qc)
        files = {"qc.json": qc_bytes}
        manifest = make_manifest("smoke", {"case_id": lock["case_id"], "source_tpr": record,
                                 "purpose": "bounded runtime execution", "steps": steps}, {}, files,
                                 {"gromacs": SUPPORTED, "checkpoint_step": actual, "cpu_threads": threads})
        body = (f'<section id="run"><h2>Bounded execution</h2><div class="panel"><p>The checkpoint reached step '
                f'{actual} of {steps}. The prepared input specifies {source_settings["nsteps"]:,} steps. The adapter '
                f'verified the shortened input before starting the CPU run.</p><p>Saved coordinate frames by file: '
                f'{e(", ".join(f"{k} ({v})" for k,v in frames.items()) or "none")}. '
                'This report records execution and output cadence. The trajectory analysis has a separate topology '
                'and frame-series validation gate.</p></div></section>')
        body += receipt_section(manifest, files, [("qc.json", "Download execution and checkpoint receipt (JSON)", "application/json")])
        (out / "qc.json").write_bytes(qc_bytes)
        (out / "report.html").write_bytes(document("3PTB · Bounded smoke run", "Execution evidence from a shortened run input.",
                                                    [("run", "Execution"), ("receipt", "Downloads")], body))
        (out / "run_manifest.json").write_bytes(json_bytes(manifest))
        return qc
    except (OSError, RuntimeError, ValueError, subprocess.SubprocessError) as error:
        failure = {"mode": "smoke", "status": "failed", "requested_steps": steps,
                   "commands_completed": commands, "error": str(error)}
        (out / "failure.json").write_bytes(json_bytes(failure))
        raise ValueError(f"smoke run incomplete: {error}. Logs are in {out}") from error
