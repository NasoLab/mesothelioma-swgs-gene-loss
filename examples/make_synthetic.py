"""Generate deterministic artificial BAMs and an artificial 46-member bank."""
import argparse
from pathlib import Path
import json
import os

import pandas as pd
import pysam

ROOT = Path(__file__).resolve().parents[1]
REFERENCES = ROOT / "reference-data" / "prepared"


def make_bam(path, sizes, focal):
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": chrom, "LN": size} for chrom, size in sizes.items()]}
    with pysam.AlignmentFile(path, "wb", header=header) as bam:
        for tid, (chrom, size) in enumerate(sizes.items()):
            for number, start in enumerate(range(0, size-10_100, 20_000)):
                broad = ((focal and chrom == "chr9" and 20_000_000 <= start < 24_000_000) or
                         (chrom == "chr3" and 43_000_000 <= start < 50_000_000))
                length = 50 + 10*(number % 11)
                if broad:
                    length = int(.35 * length)
                for position in (2_000, 10_000):
                    read = pysam.AlignedSegment(bam.header)
                    read.query_name = f"synthetic-{tid}-{start}-{position}"
                    read.reference_id = tid
                    read.reference_start = start + position
                    read.mapping_quality = 60
                    read.cigar = [(0, length)]
                    read.query_sequence = "A" * length
                    read.query_qualities = [30] * length
                    bam.write(read)
    pysam.index(str(path))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--references", type=Path, default=REFERENCES)
    args = parser.parse_args()
    out = args.output.resolve()
    out.mkdir(parents=True)
    cyto = pd.read_csv(args.references / "cytobands.tsv", sep="\t", header=None)
    lengths = cyto.groupby(0)[2].max()
    sizes = {f"chr{i}": int(lengths[f"chr{i}"]) for i in range(1, 23)}
    cases = [("synthetic_target", True, True), ("synthetic_donor", False, True),
             ("synthetic_pre_only", True, False)]
    samples = []
    for sample, focal, enable in cases:
        name = f"{sample}.bam"
        make_bam(out / name, sizes, focal)
        samples.append({"sample_id": sample, "cohort": "tumour", "bam": name, "bai": name+".bai",
                        "sw20_target": str(enable).lower(), "sw20_donor": str(enable).lower()})
    genes = pd.read_csv(ROOT / "reference" / "genes.csv").gene
    bank = [{"sample_id": f"synthetic_reference_{i:02d}", "gene": gene,
             "PRE_exact_ratio": 1., "HF_exact_ratio": 1., "PRE_flank": 1.,
             "PRE_arm": 1., "native_gene_bin_PRE_median": 1.}
            for i in range(1, 47) for gene in genes]
    pd.DataFrame(bank).to_csv(out / "normal_bank.csv", index=False)
    pd.DataFrame(samples).to_csv(out / "samples.csv", index=False)
    config = {table: os.path.relpath(args.references / f"{table}.tsv", out)
              for table in ("cytobands", "excluded_intervals", "pre_windows")}
    config["normal_bank"] = "normal_bank.csv"
    (out / "config.json").write_text(json.dumps(config, indent=2)+"\n")


if __name__ == "__main__":
    main()
