"""Regenerate the three frozen measurement tables from locally obtained inputs."""
import argparse
from collections import defaultdict
import csv
import gzip
from hashlib import sha256
from io import StringIO
from pathlib import Path
from types import SimpleNamespace

from . import pre

ROOT = Path(__file__).resolve().parents[1] / "reference"
EXPECTED = {name: digest for digest, name in
            (line.split() for line in (ROOT / "SHA256SUMS").read_text().splitlines())}


def check(name, data):
    digest = sha256(data).hexdigest()
    if digest != EXPECTED[name]:
        raise ValueError(f"{name} differs from the frozen table (SHA256 {digest})")


def tables(cytoband, blacklist, prefix):
    """Replay mask order, BWA concatenated offsets and the archived PRE writer."""
    with gzip.open(cytoband, "rt") as handle:
        bands = handle.readlines()
    autosomes = pre.autosomes_for_prefix("chr")
    cyto = "".join(line for line in bands if line.split("\t")[0] in autosomes)
    intervals = defaultdict(list)
    text = StringIO()
    writer = csv.writer(text, delimiter="\t", lineterminator="\n")
    writer.writerow(["chrom", "start_0based", "end", "reason"])
    for line in blacklist.read_text().splitlines():
        if line and not line.startswith("#"):
            chrom, left, right, *_ = line.split()
            intervals[chrom].append((int(left), int(right)))
            writer.writerow([chrom, int(left), int(right), "ENCODE_blacklist"])
    for line in bands:
        chrom, left, right, _, stain = line.rstrip("\n").split("\t")
        if stain in {"acen", "stalk", "gvar"}:
            writer.writerow([chrom, left, right, "cytoband_" + stain])
    ann = Path(str(prefix) + ".ann").read_text().splitlines()[1:]
    seq = []
    for desc, loc in zip(ann[::2], ann[1::2], strict=True):
        offset, length, _ = map(int, loc.split())
        seq.append((offset, offset + length, desc.split()[1]))
    for row in Path(str(prefix) + ".amb").read_text().splitlines()[1:]:
        offset, length, _ = row.split()
        offset, length = int(offset), int(length)
        if length >= 10_000:
            a, b, chrom = next(item for item in seq if item[0] <= offset < item[1])
            writer.writerow([chrom, offset-a, offset-a+length, "assembly_N_run_ge10kb"])
    header = SimpleNamespace(references=[c for a, b, c in seq], lengths=[b-a for a, b, c in seq])
    windows = pre.build_reference_windows(header, "chr", {k: sorted(v) for k, v in intervals.items()},
                                          pre.build_target_regions("hg38", "chr", 50_000), 8, 1_000_000, 20_000)
    table = StringIO()
    writer = csv.writer(table, delimiter="\t")
    writer.writerow(["region_set", "name", "chrom", "start_1based", "end_1based", "length_bp"])
    for w in windows:
        writer.writerow([w.region_set, w.name, w.chrom, w.start+1, w.end, w.length])
    return {"cytobands.tsv": cyto.encode(), "excluded_intervals.tsv": text.getvalue().encode(),
            "pre_windows.tsv": table.getvalue().encode()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for opt in ("cytoband", "blacklist", "index-prefix", "output"):
        parser.add_argument("--"+opt, type=Path, required=True)
    args = parser.parse_args()
    payload = tables(args.cytoband, args.blacklist, args.index_prefix)
    for name, data in payload.items():
        check(name, data)
    args.output.mkdir(parents=True)
    for name, data in payload.items():
        (args.output / name).write_bytes(data)
        print(name, EXPECTED[name])


if __name__ == "__main__":
    main()
