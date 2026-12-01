"""Resolve only the two authors' matched trajectory files in the pinned ProLIF release."""

from hashlib import sha256
from io import BytesIO
import json
import os
from pathlib import Path
import tempfile
from urllib.request import Request, urlopen
from zipfile import ZipFile


def check(data, spec, name):
    if len(data) != spec["bytes"] or sha256(data).hexdigest() != spec["sha256"]:
        raise ValueError("Size or SHA-256 differs for " + name)


def fetch(source, destination):
    record = json.loads(source.read_bytes())
    destination.mkdir(parents=True, exist_ok=True)
    targets = {name: destination / name for name in record["files"]}
    for name, path in targets.items():
        if path.exists():
            check(path.read_bytes(), record["files"][name], name)
    if all(path.is_file() for path in targets.values()):
        return targets
    spec = record["archive"]
    request = Request(spec["url"], headers={"User-Agent": "PocketTrace/0.1.0"})
    with urlopen(request, timeout=45) as response:
        if not response.geturl().startswith("https://"):
            raise ValueError("Expected an HTTPS download.")
        package = response.read(spec["bytes"] + 1)
    check(package, spec, spec["filename"])
    with ZipFile(BytesIO(package)) as archive:
        for name, path in targets.items():
            info = record["files"][name]
            member = archive.getinfo(info["member"])
            if member.file_size != info["bytes"]:
                raise ValueError("Unexpected distribution member size.")
            data = archive.read(member)
            check(data, info, name)
            if not path.exists():
                with tempfile.NamedTemporaryFile(dir=destination, delete=False) as output:
                    staged = Path(output.name)
                    output.write(data)
                try:
                    os.replace(staged, path)
                finally:
                    staged.unlink(missing_ok=True)
    return targets
