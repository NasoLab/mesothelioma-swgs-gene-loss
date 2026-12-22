"""Write a miniature nonhuman reference and artificial paired FASTQ for tool checks."""
import random
from pathlib import Path
import sys


def main():
    out = Path(sys.argv[1])
    out.mkdir(parents=True)
    genome = "".join(random.Random(83).choices("ACGT", k=50000))
    (out / "toy.fa").write_text(">toy\n" + genome + "\n")
    for mate in (1, 2):
        with (out / f"reads_{mate}.fastq").open("w") as fh:
            for i in range(120):
                start = i * 400
                fragment = genome[start:start+350]
                seq = fragment[:150] if mate == 1 else fragment[-150:].translate(str.maketrans("ACGT", "TGCA"))[::-1]
                fh.write(f"@synthetic:1:{i}:1/{mate}\n{seq}\n+\n{'I'*len(seq)}\n")


if __name__ == "__main__":
    main()
