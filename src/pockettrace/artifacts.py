"""Small portable run artifacts, deterministic scientific identity and runtime provenance."""

import csv
from datetime import datetime, timezone
from hashlib import sha256
import io
import json
from pathlib import Path
import platform
import subprocess

import numpy as np

from . import __version__
from .sources import digest


def json_bytes(value):
    return (json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n").encode("utf-8")


def fingerprint(value):
    encoded = json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return sha256(encoded.encode("utf-8")).hexdigest()


def tsv_bytes(rows, fields=None):
    if fields is None:
        if not rows:
            raise ValueError("an empty table requires an explicit schema")
        fields = list(rows[0])
    data = io.StringIO(newline="")
    writer = csv.DictWriter(data, fieldnames=fields, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return data.getvalue().encode("utf-8")


def runtime():
    package = Path(__file__).resolve().parent
    root = package.parents[1]
    revision = None
    if (root / ".git").exists():
        try:
            revision = subprocess.run(["git", "-C", str(root), "rev-parse", "HEAD"], capture_output=True,
                                      text=True, check=True, timeout=4).stdout.strip()
        except (OSError, subprocess.SubprocessError):
            pass
    return {
        "python": platform.python_version(), "numpy": np.__version__, "platform": platform.platform(),
        "git_revision": revision,
        "source_files_sha256": {p.name: sha256(p.read_bytes()).hexdigest() for p in sorted(package.glob("*.py"))},
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
    }


def make_manifest(mode, definition, metrics, files, execution=None):
    environment = runtime()
    if execution:
        environment.update(execution)
    return {
        "schema_version": 1, "software": {"name": "PocketTrace", "version": __version__},
        "mode": mode, "scientific_definition": definition,
        "scientific_fingerprint_sha256": None if mode == "smoke" else fingerprint(definition), "metrics": metrics,
        "outputs": {name: digest(data) for name, data in files.items()}, "execution": environment,
    }


def write_new(out, files):
    out.mkdir(parents=True, exist_ok=False)
    for name, data in files.items():
        with (out / name).open("xb") as sink:
            sink.write(data)
