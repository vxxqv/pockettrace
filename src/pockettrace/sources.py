"""Verify the selected public deposit files before their coordinates enter an analysis."""

from hashlib import md5, sha256
from pathlib import Path
import json
import tempfile
from urllib.request import Request, urlopen


def digest(data):
    return {"bytes": len(data), "sha256": sha256(data).hexdigest()}


def verified_bytes(path, record):
    if path.is_symlink() or not path.is_file() or path.stat().st_size != record["bytes"]:
        raise ValueError(f"missing input or unexpected size for {record['filename']}")
    data = path.read_bytes()
    verify_content(data, record)
    return data


def verify_content(data, record):
    if len(data) != record["bytes"] or sha256(data).hexdigest() != record["sha256"]:
        raise ValueError(f"size or SHA-256 mismatch for {record['filename']}")
    if md5(data, usedforsecurity=False).hexdigest() != record["md5"]:
        raise ValueError(f"deposit MD5 mismatch for {record['filename']}")


def source_files(case):
    lock = json.loads((case / "source.json").read_text(encoding="utf-8"))
    names = [entry["filename"] for entry in lock["files"]]
    if (lock["schema_version"] != 1 or lock["case_id"] != "3ptb" or
            sorted(names) != ["final.gro", "initial.gro", "probe.tpr"]):
        raise ValueError("unknown public case or incomplete source lock")
    return lock, {entry["filename"]: entry for entry in lock["files"]}


def fetch(case, out, include_tpr=False):
    _, files = source_files(case)
    out.mkdir(parents=True, exist_ok=True)
    names = ["initial.gro", "final.gro"]
    if include_tpr:
        names.append("probe.tpr")
    for name in names:
        record = files[name]
        target = out / name
        if target.exists() or target.is_symlink():
            verified_bytes(target, record)
            continue
        request = Request(record["url"], headers={"User-Agent": "PocketTrace/0.1.0"})
        with urlopen(request, timeout=45) as response:
            if not response.geturl().startswith("https://"):
                raise ValueError("the deposit must use HTTPS")
            data = response.read(record["bytes"] + 1)
        verify_content(data, record)
        with tempfile.NamedTemporaryFile(dir=out, prefix=".pockettrace-", delete=False) as tmp:
            path = Path(tmp.name)
            tmp.write(data)
        try:
            path.replace(target)
        finally:
            path.unlink(missing_ok=True)
    return names
