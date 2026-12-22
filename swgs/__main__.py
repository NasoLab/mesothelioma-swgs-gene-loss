"""Command-line entry points for the standalone sWGS research workflow."""
import argparse
from pathlib import Path

from . import bam


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    run = commands.add_parser("bam", help="measure, normalize and call from indexed BAMs")
    run.add_argument("--manifest", type=Path, required=True)
    run.add_argument("--config", type=Path, required=True)
    run.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    bam.run(args.manifest, args.config, args.output)


if __name__ == "__main__":
    main()
