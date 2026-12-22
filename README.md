# Mesothelioma gene loss by shallow whole-genome sequencing

Research software for *Detection of Clinically Relevant Gene-Level Copy Number Loss in Mesothelioma by Shallow Whole-Genome Sequencing*. The four primary targets are **MTAP, CDKN2A, NF2 and TP53**. **BAP1 and SETD2** are exploratory. The same frozen policy, `combined_six_gene_research_v2.0.0-experimental`, applies to all six.

**Research workflow. Clinical performance has not been independently validated.** LOSS means the selected relative coverage evidence meets the study rule. NO_LOSS means the rule did not detect loss. It cannot establish intact alleles or exclude a focal event. NA means a decision was unavailable. These calls do not determine absolute copy number, zygosity, protein expression or treatment. No patient data or study calibration bank accompany this source.

## Start with a small example

Use CPython 3.12.2 on Linux x86-64. Run from this directory, with assertions enabled. The examples write into new directories. The following commands need no sequencing inputs or downloaded annotations.

```sh
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python -m pip check
python -B -m unittest discover -s tests -v
python -B -m examples.make_evidence synthetic/tiny
python -B -m swgs.call_six_gene --input synthetic/tiny/measurements.csv \
  --normal-bank synthetic/tiny/normal_bank.csv --output results/tiny/calls.csv
python -B -m swgs.structure --intervals examples/intervals.csv --output results/tiny/overlap.csv
```

The six artificial MTAP measurements give direct LOSS, direct NO_LOSS, rescued LOSS, NO_LOSS with rescue unavailable, fallback LOSS and NA, in that order. The separate interval example demonstrates the two CDKN2A reading frames and unresolved evidence. Never use the synthetic bank for study data.

## Workflow

1. [Align FASTQs and summarize sequencing QC](docs/ALIGNMENT.md), or provide indexed duplicate-marked GRCh38 BAMs. The manuscript autosomal mean uses default SAMtools coverage. The locus calculation uses its own filters.
2. [Prepare fixed references](reference/README.md). Measure raw gene bodies, chromosome-aligned 20-kb bins and native spatial profiles. Compute [PRE, SW20, guarded HF and residual noise](docs/NORMALIZATION.md).
3. [Classify each gene](docs/CLASSIFICATION.md). Valid donor-supported paired depression gives LOSS. A supported initial negative remains NO_LOSS unless all HF rescue conditions pass. Without a supported primary, apply the PRE rule. Missing essential evidence can leave the decision unavailable.
4. For LOSS, assess [genomic context](docs/CONTEXT.md) on the selected route. Evaluate [gene-body and coding overlap](docs/CODING.md) separately. These measurements and the [historical tumour content analysis](docs/TUMOUR_CONTENT.md) never change a call.

## Run from BAMs

Supply a CSV with exactly the [example header](examples/samples.csv). Resolve BAM and BAI paths relative to the manifest, and reference paths relative to the [JSON configuration](examples/config.json).

| Column | Meaning |
| --- | --- |
| `sample_id` | Unique pseudonym starting with a letter recommended. Use letters, digits, periods, underscores or hyphens, avoiding missing-value tokens, numeric-only IDs and profile suffixes. |
| `cohort` | `tumour` or `normal`. This sets the donor pool and bank exclusion policy. |
| `bam`, `bai` | Unique coordinate-sorted indexed BAM and matching index. Use chr1 through chr22 with GRCh38 lengths. Verify the actual assembly independently. |
| `sw20_target`, `sw20_donor` | Independent lowercase `true` or `false` switches. A disabled target still receives PRE assessment. Preserve donor order. |

Supply the fixed 46-normal bank, or derive a new one from 46 eligible normal inputs as described in [reference setup](reference/README.md). Exact study replication requires the original controlled inputs. An independent bank defines a different calibration.

```sh
python -B -m swgs bam --manifest inputs/samples.csv --config inputs/config.json --output results/study
python -B -m swgs.structure --run results/study --output results/study/structural.csv
```

For a synthetic BAM integration run after reference preparation, use the following commands. The generator writes sparse artificial reads at real autosomal coordinates. The full-chromosome scan can take several minutes.

```sh
python -B examples/make_synthetic.py synthetic/bams
python -B -m swgs bam --manifest synthetic/bams/samples.csv \
  --config synthetic/bams/config.json --output results/synthetic
python -B tests/check_example.py results/synthetic
python -B -m swgs.structure --run results/synthetic --output results/synthetic/structural.csv
```

Expect 18 gene rows, seven LOSS contexts and 168 sensitivity rows. The BAM command requires a fresh output directory. It writes `run.json` last to indicate completion of that stage. Keep input manifests and all real outputs in controlled storage.

| Output | Interpretation |
| --- | --- |
| `qc.csv` | BAM counts, filtered depth, scales, donors, fit and HF support |
| `measurements.csv` | Depths, ratios, native spatial summaries and technical evidence for the caller |
| `calls.csv` | Prediction, route, rescue availability, missingness and QC for each key |
| `profiles/*.csv.gz` | Aligned profiles, HF veto reasons, native PRE and arm bins |
| `technical_noise.csv` | Matched residual noise for donor-supported targets |
| `genomic_context.csv`, `context_sensitivity.csv` | Selected-route extents, boundary confidence and 24 settings per LOSS |
| `structural.csv` | Separate annotation command, one row per assessed transcript |

## License

The project software is licensed under the [GNU General Public License version 3 only](LICENSE) (`GPL-3.0-only`) and comes without warranty. See [attribution and upstream notices](docs/RIGHTS.md) for inherited MIT terms, contributor credits and the separate terms for third-party software and reference resources.

## Scope and limitations

Low tumour content, limited depth, short genes, alignment bias, donor composition and shared losses can affect sensitivity. Thresholds were selected in development data. The internal replay checks implementation agreement and provides no independent estimate of clinical performance. The package omits patient sequences, historical donor assignments, curated pathology, extended cancer-gene analyses and the original tumour fitting runtime.

See [provenance](docs/METHODS.md), [verification and reproducibility](docs/REPRODUCIBILITY.md) and [privacy and rights](docs/RIGHTS.md).
