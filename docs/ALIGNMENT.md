# FASTQ processing and sequencing QC

`swgs.fastq` ports the study commands to one sample at a time. Use paired-end files with distinct basenames. The single-end branch is available for workflow testing. Record the crop choice and all input hashes externally. Historical per-sample crop settings, mutable tags and exact FASTA provenance for every alignment are unresolved. The candidate does not claim byte-identical historical BAMs.

## Tested toolchain

Use Apptainer 1.3.1 on Linux amd64 with a dedicated writable workspace containing reads, adapters, reference, indexes and output. A locally installed CLI mode is also available by omitting both container options. In that mode one SAMtools installation handles sorting and QC, and the Picard command is `picard`. Only the split container mode was exercised here.

| Local image | Observed software | OCI SHA-256 or tag |
| --- | --- | --- |
| `fastqc.sif` | FastQC 0.12.1 | `f5d8f72753269e0cee071fe198c89a59a1f8071445739b3398f7818f7cb039ae` |
| `trimmomatic.sif` | Trimmomatic 0.40 | `97a09b4b6e3af6c372629ea79322237e031e9e0d19e9891b48b5423c096c6157` |
| `alignment.sif` | BWA-MEM2 2.2.1 and SAMtools sort 1.12 | `d22cc3f091e2064ae501d4958a2466a2cb60a0e5fe5d340fe38335cdf71b1ad9` |
| `picard.sif` | Picard 3.5.0-1-gc2a483d49-SNAPSHOT | `de4d1f713e6b42ac3cb7b74a68174f00f7fdba8366eedcd13a30b242625a10c5` |
| `samtools.sif` | SAMtools 1.19 for index and QC | `staphb/samtools:1.19`, OCI digest unavailable |

The [tested SIF hashes](../reference/images.sha256) identify local files. A fresh SIF conversion may have a different hash even for the same OCI digest. The Picard jar SHA-256 was `b0f26d219f2cb87ea70486b75a4fdb7454f354f74dc29fe1c4b8da619045fa07`. Verify identities before use. The runner accepts local images without pulling or certifying them.

The public [v0.1.1 image metadata](https://github.com/NasoLab/swgs-relatedness/blob/c88db1bd303ab6ff0af09bf71f371d8d3307c5d0/public_relatedness/environments/runtime_images.json) supplies public OCI locators for the three shared steps. Only that metadata is needed. The following recipe checks the metadata digest before selecting those entries.

```sh
set -e
mkdir -p reference-data/images
(
  cd reference-data/images
  curl -fL https://raw.githubusercontent.com/NasoLab/swgs-relatedness/c88db1bd303ab6ff0af09bf71f371d8d3307c5d0/public_relatedness/environments/runtime_images.json -o runtime_images.json
  echo '8175cea7423578066185f4a6e2370dd0c2f237d0b12b7bd84e9906af1351a827  runtime_images.json' | sha256sum -c -
  python - <<'PY'
import json, subprocess
with open("runtime_images.json") as handle:
    images = {x["role"]: x for x in json.load(handle)["images"]}
for key, name in [("alignment","alignment"), ("trimmomatic","trimmomatic"), ("mark_duplicates","picard")]:
    subprocess.run(["apptainer","pull", name+".sif", images[key]["oci_uri"]], check=True)
PY
  apptainer pull fastqc.sif docker://staphb/fastqc@sha256:f5d8f72753269e0cee071fe198c89a59a1f8071445739b3398f7818f7cb039ae
  apptainer pull samtools.sif docker://staphb/samtools:1.19
)
```

## Smoke test

```sh
set -e
images="$PWD/reference-data/images"
python -B examples/make_reads.py synthetic/reads
work="$PWD/synthetic/reads"
apptainer exec --cleanenv "$images/trimmomatic.sif" cat /usr/local/bin/adapters/TruSeq3-PE-2.fa > "$work/pe.fa"
apptainer exec --cleanenv "$images/trimmomatic.sif" cat /usr/local/bin/adapters/TruSeq3-SE.fa > "$work/se.fa"
apptainer exec --cleanenv --bind "$work:/work" --pwd /work "$images/alignment.sif" bwa-mem2 index toy.fa
python -B -m swgs.fastq --images "$images" --workspace "$work" --sample artificial \
  --r1 "$work/reads_1.fastq" --r2 "$work/reads_2.fastq" --reference "$work/toy.fa" \
  --adapters "$work/pe.fa" --output "$work/paired" --threads 2
python -B -m swgs.fastq --images "$images" --workspace "$work" --sample artificial \
  --r1 "$work/reads_1.fastq" --crop-50 --reference "$work/toy.fa" \
  --adapters "$work/se.fa" --output "$work/single" --threads 2
```

The toy genome is deliberately incompatible with the GRCh38 stages. Expect 240 paired-end records or 120 cropped single-end records. Adapter file SHA-256 values are `8b0a5a11ba57a3d501c37812789d9defc61c7174692001988b916a7d8c37e47c` (PE-2) and `9281691f36895e1b90e86552c9dc080a0fe8dcf8a52ab7dc7ad1825deb9df2e9` (SE).

## Study-style execution

Stage files under an isolated run directory. Use the [verified FASTA and indexes](../reference/README.md), the PE-2 adapter file and your own paired reads. The runner calls FastQC, Trimmomatic with Phred+33, ILLUMINACLIP, LEADING 3, TRAILING 3, SLIDINGWINDOW 4/15, MINLEN 36 and MAXINFO 100/0.5. Append CROP 50 only when required. It aligns surviving pairs with BWA-MEM2 mem -M and an Illumina read group, sorts, marks duplicates with Picard, indexes the final BAM with SAMtools and emits flagstat and default coverage. Temporary files, unmated reads and the sorted precursor remain private in the output. The archived workflow also indexed the intermediate BAM and requested a Picard index.

```sh
work="$PWD/inputs"
python -B -m swgs.fastq --sample example_tumour_1 --images reference-data/images --workspace "$work" \
  --r1 "$work/reads_1.fastq.gz" --r2 "$work/reads_2.fastq.gz" --reference "$work/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna" \
  --adapters "$work/pe.fa" --output "$work/aligned"
python -B -m swgs.qc --coverage "$work/aligned/coverage.tsv" --flagstat "$work/aligned/flagstat.txt" > "$work/depth.json"
```

Supply `aligned/example_tumour_1.bam` and `aligned/example_tumour_1.bam.bai` in the BAM manifest. Repeat for all targets and donors. The stages are connected by files and an explicit manifest. For an existing indexed BAM, supply SAMtools 1.19 `coverage` and optional paired-end `flagstat` text directly to `swgs.qc`.

**Manuscript depth** equals Σ(chromosome length × reported mean depth) / 2,875,001,522 across chr1–chr22, including zero-depth positions. SAMtools rounds chromosome means, so inferred base counts are approximate. Primary mapping uses mapped primary reads / all primary reads across QC-passed and QC-failed columns. The manuscript default coverage metric is distinct from the MAPQ-filtered locus workflow's `autosomal_filtered_mean_depth`.
