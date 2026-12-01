"""Fetch the verified endpoint coordinates and, optionally, the matching run input."""

import argparse
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from pockettrace.sources import fetch


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=["3ptb"])
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--with-tpr", action="store_true", help="also fetch the input for a bounded smoke run")
    args = parser.parse_args()
    try:
        names = fetch(ROOT / "cases" / args.case, args.out, args.with_tpr)
    except (OSError, ValueError, KeyError) as error:
        parser.exit(2, f"case unavailable: {error}\n")
    print(f"Verified {', '.join(names)} in {args.out}")


if __name__ == "__main__":
    main()
