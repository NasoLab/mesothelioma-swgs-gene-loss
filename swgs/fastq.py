"""Portable alignment commands recovered from the configured sequencing workflow."""
import argparse
from contextlib import ExitStack
from pathlib import Path
import re
import subprocess


def align(args):
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", args.sample):
        raise ValueError("Invalid sample identifier")
    if args.sample == "sorted":
        raise ValueError("Reserved output name")
    if args.threads < 1:
        raise ValueError("Thread count must be positive")
    output = args.output.resolve()
    if args.images:
        if not args.workspace:
            raise ValueError("Specify a dedicated --workspace directory for the container bind")
        base = args.workspace.resolve()
        if base == Path("/") or not base.is_dir() or any(c in str(base) for c in ",:"):
            raise ValueError("Invalid container workspace")
        for path in (args.r1, args.r2, args.adapters, args.reference, output):
            if path and not path.resolve().is_relative_to(base):
                raise ValueError("Reads, adapters, reference and output must be in the workspace")

    def tool(image, command):
        if not args.images:
            return [command]
        prefix = ["apptainer", "exec", "--cleanenv", "--containall", "--no-home",
                  "--no-mount", "hostfs,cwd", "--bind", f"{base}:{base}", "--pwd", str(base),
                  str(args.images.resolve() / (image + ".sif"))]
        if command == "picard":
            return prefix + ["java", "-XX:-UsePerfData", f"-Djava.io.tmpdir={output}",
                             "-jar", "/usr/picard/picard.jar"]
        return prefix + [command]

    output.mkdir(parents=True)
    reads = [str(args.r1.resolve())]
    if args.r2:
        reads.append(str(args.r2.resolve()))
    subprocess.run([*tool("fastqc", "fastqc"), "-t", str(args.threads), "-q", "-o", str(output), *reads], check=True)
    mode = "PE" if args.r2 else "SE"
    trim = [str(output / "R1.paired.fastq.gz")]
    if args.r2:
        trim += [str(output / name) for name in ["R1.unpaired.fastq.gz", "R2.paired.fastq.gz", "R2.unpaired.fastq.gz"]]
    options = ["LEADING:3", "TRAILING:3", "SLIDINGWINDOW:4:15", "MINLEN:36", "MAXINFO:100:0.5"]
    if args.crop_50:
        options.append("CROP:50")
    adapters = f"ILLUMINACLIP:{args.adapters.resolve()}:2:30:10:2"
    if args.r2:
        adapters += ":true"
    subprocess.run([*tool("trimmomatic", "trimmomatic"), mode, "-threads", str(args.threads), "-phred33",
                    *reads, *trim, adapters, *options], check=True)
    sorted_bam = output / "sorted.bam"
    group = fr"@RG\tID:{args.sample}_ID\tSM:{args.sample}\tLB:{args.sample}_LB\tPL:ILLUMINA"
    mapper = [*tool("alignment", "bwa-mem2"), "mem", "-M", "-t", str(args.threads), "-R", group,
              str(args.reference.resolve()), *trim[::2]]
    sorter = [*tool("alignment", "samtools"), "sort", "-T", str(output / "sort"), "-o", str(sorted_bam), "-"]
    with subprocess.Popen(mapper, stdout=subprocess.PIPE) as stream:
        with ExitStack() as stack:
            stack.callback(stream.stdout.close)
            subprocess.run(sorter, stdin=stream.stdout, check=True)
        if stream.wait():
            raise subprocess.CalledProcessError(stream.returncode, mapper)
    bam = output / f"{args.sample}.bam"
    subprocess.run([*tool("picard", "picard"), "MarkDuplicates", "--INPUT", str(sorted_bam), "--OUTPUT", str(bam),
                    "--METRICS_FILE", str(output / "duplicate_metrics.txt"), "--CREATE_INDEX", "false",
                    "--TMP_DIR", str(output)], check=True)
    subprocess.run([*tool("samtools", "samtools"), "index", str(bam)], check=True)
    for action, name in [("flagstat", "flagstat.txt"), ("coverage", "coverage.tsv")]:
        with (output / name).open("w") as handle:
            subprocess.run([*tool("samtools", "samtools"), action, str(bam)], stdout=handle, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", required=True)
    for required in ("r1", "reference", "adapters", "output"):
        parser.add_argument("--"+required, type=Path, required=True)
    parser.add_argument("--r2", type=Path)
    parser.add_argument("--crop-50", action="store_true")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--images", type=Path, help="Folder containing five local Apptainer images")
    parser.add_argument("--workspace", type=Path, help="Dedicated run directory to mount")
    align(parser.parse_args())


if __name__ == "__main__":
    main()
