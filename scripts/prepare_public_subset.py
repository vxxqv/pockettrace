"""Verify one complete registered Plattner archive and extract its single named coordinate file."""

import argparse
from hashlib import md5, sha256
import json
from pathlib import Path
import tarfile
from tempfile import TemporaryDirectory

SOURCE = Path(__file__).resolve().parents[1] / "cases/trypsin-trajectories/source.json"
LIMIT = 128 * 1024 * 1024


def extract(archive, out, records):
    spec = records["archives"].get(archive.name)
    if not spec or archive.stat().st_size != spec["bytes"]:
        raise ValueError("Expected one complete archive with the deposited name and size.")
    if out.exists():
        raise ValueError("Choose a new output directory.")
    out.parent.mkdir(parents=True, exist_ok=True)
    with archive.open("rb") as raw:
        digest = md5(usedforsecurity=False)
        archive_sha = sha256()
        for block in iter(lambda: raw.read(1024 * 1024), b""):
            digest.update(block)
            archive_sha.update(block)
        if digest.hexdigest() != spec["md5"]:
            raise ValueError("Archive digest differs from the source record.")
        raw.seek(0)
        with (
            TemporaryDirectory(dir=out.parent) as scratch,
            tarfile.open(fileobj=raw, mode="r|") as stream,
        ):
            work = Path(scratch) / "subset"
            work.mkdir()
            for entry in stream:
                if entry.name != spec["bounded_member"]:
                    continue
                if not entry.isfile() or entry.size <= 0 or entry.size > LIMIT:
                    raise ValueError(
                        "The registered member must be a regular file within the extraction budget."
                    )
                digest = sha256()
                count = 0
                with stream.extractfile(entry) as src, (work / "frames.xtc").open("xb") as dst:
                    for block in iter(lambda: src.read(1024 * 1024), b""):
                        dst.write(block)
                        digest.update(block)
                        count += len(block)
                if count != entry.size:
                    raise ValueError("Coordinate member was truncated.")
                receipt = {
                    "mode": "archive_acquisition",
                    "source": records["doi"],
                    "archive": archive.name,
                    "archive_sha256": archive_sha.hexdigest(),
                    "archive_md5": spec["md5"],
                    "member": entry.name,
                    "member_bytes": count,
                    "member_sha256": digest.hexdigest(),
                    "analysis_status": "Awaiting a matching originating topology and frame-order verification.",
                }
                (work / "source_receipt.json").write_text(
                    json.dumps(receipt, indent=2) + "\n", encoding="utf-8"
                )
                work.rename(out)
                return receipt
    raise ValueError("The registered coordinate member was absent.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    try:
        print(json.dumps(extract(args.archive, args.out, json.loads(SOURCE.read_bytes())), indent=2))
    except (OSError, ValueError, tarfile.TarError) as error:
        p.exit(2, f"Archive acquisition blocked: {error}\n")
