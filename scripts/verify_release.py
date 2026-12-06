"""Check a local source checkout or a Git ZIP against the current release inventory."""

import argparse
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path, PurePosixPath
import subprocess
import tomllib
from zipfile import BadZipFile, ZipFile


ROOT = Path(__file__).resolve().parents[1]
INVENTORY = "release/files.json"


def release_version():
    with (ROOT / "pyproject.toml").open("rb") as metadata:
        return tomllib.load(metadata)["project"]["version"]


def fingerprint(data):
    return {"bytes": len(data), "sha256": sha256(data).hexdigest()}


def git(*args):
    return subprocess.run(["git", "-C", str(ROOT), *args], capture_output=True, check=True, timeout=45).stdout


def archived_files(archive):
    inventory = {}
    for entry in archive.infolist():
        if entry.is_dir():
            continue
        if entry.filename in inventory:
            raise ValueError(f"duplicate ZIP entry: {entry.filename}")
        inventory[entry.filename] = fingerprint(archive.read(entry))
    return inventory


def valid_path(name):
    path = PurePosixPath(name)
    return (bool(path.parts) and not path.is_absolute() and ".." not in path.parts
            and "\\" not in name and ":" not in name and path.as_posix() == name)


def verify(archive_path):
    raw = (ROOT / INVENTORY).read_bytes()
    manifest = json.loads(raw)
    if manifest["version"] != release_version():
        raise ValueError("the inventory version and project version disagree")
    recorded = manifest["files"]
    if manifest["schema_version"] != 1 or INVENTORY in recorded or not recorded or not all(map(valid_path, recorded)):
        raise ValueError("invalid release inventory")
    if archive_path:
        with ZipFile(archive_path) as archive:
            actual = archived_files(archive)
        if actual.pop(INVENTORY, None) != fingerprint(raw):
            raise ValueError("the archive's inventory differs from the checkout")
    else:
        if (ROOT / ".git").exists():
            names = {name for name in git("ls-files", "-z").decode("utf-8").split("\x00") if name}
            if names != set(recorded) | {INVENTORY}:
                raise ValueError("the tracked file list differs from the inventory")
        actual = {}
        for name in recorded:
            path = (ROOT / name).resolve()
            if not path.is_relative_to(ROOT) or not path.is_file():
                raise ValueError(f"missing or external inventory file: {name}")
            actual[name] = fingerprint(path.read_bytes())
    if set(actual) != set(recorded):
        raise ValueError("the archive's file list differs from the inventory")
    for name, expected in recorded.items():
        if actual[name] != expected:
            raise ValueError(f"size or SHA-256 differs: {name}")
    print(f"Verified {len(recorded)} files against the {manifest['version']} source inventory.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--archive", type=Path, help="ZIP produced by git archive with paths at its root")
    group.add_argument("--write", action="store_true", help="regenerate the inventory from committed HEAD")
    args = parser.parse_args()
    try:
        if args.write:
            with ZipFile(BytesIO(git("archive", "--format=zip", "HEAD"))) as archive:
                files = archived_files(archive)
            files.pop(INVENTORY, None)
            output = ROOT / INVENTORY
            output.parent.mkdir(exist_ok=True)
            manifest = {"schema_version": 1, "version": release_version(), "files": dict(sorted(files.items()))}
            output.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8", newline="\n")
            print(f"Recorded {len(files)} committed files.")
        else:
            verify(args.archive)
    except (OSError, ValueError, KeyError, BadZipFile, subprocess.SubprocessError) as error:
        parser.exit(1, f"release verification failed: {error}\n")


if __name__ == "__main__":
    main()
