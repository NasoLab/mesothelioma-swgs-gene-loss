# Coordinate provenance and structural overlap

The 22 December coordinate audit confirmed the same six GRCh38/hg38 intervals in the frozen classifier, coverage records and supplementary table. Their **original annotation provider, release, transcript selection and endpoint rationale are undocumented**. No historical patch level is assumed. [genes.csv](../reference/genes.csv) is the 1-based inclusive classifier authority. Strand and Ensembl identities come only from the later structural annotation. All six v49 gene spans differ.

| Gene | Chromosome | Frozen inclusive interval | Aligned / native overlapping bins | v49 inclusive interval |
| --- | --- | --- | --- | --- |
| MTAP | chr9 | 21793028–21941257 | 9 / 8 | 21802636–21937651 |
| CDKN2A | chr9 | 21967752–21994490 | 2 / 2 | 21967752–21995301 |
| NF2 | chr22 | 29603557–29698600 | 5 / 5 | 29603546–29698598 |
| TP53 | chr17 | 7668422–7687490 | 2 / 1 | 7661779–7687546 |
| BAP1 | chr3 | 52401009–52410008 | 1 / 1 | 52401008–52410008 |
| SETD2 | chr3 | 47016437–47164840 | 9 / 8 | 47016428–47164113 |

On either strand convert [a,b] to [a−1,b), length b−a+1. Intersection length is max(0, min(ends) − max(starts)) after conversion. Touching alone contributes zero. The [normalization rules](NORMALIZATION.md) use exact gene depth, whole-bin medians or base-weighted denominators as appropriate. No exon selection enters the classifier.

## Structural reference

The [GENCODE v49 comprehensive GTF](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/gencode.v49.annotation.gtf.gz) for GRCh38.p14, Ensembl 115, has header date 2025-07-08 and compressed SHA-256 `d6e6fe0515c95b2a8cd36a853c1989cee9115c736c60237c56ae92b9daaaf7c4`. The [gene comparison](../reference/structural_genes.tsv) and [77 coding segments](../reference/S8_coding_exons.tsv) record derived coordinates. The latter includes versioned gene and transcript IDs, parent exons, strand, exon number, GTF phase and both interval conventions. Use CDS features in transcript exon order. Do not trim by phase or add UTR or separate stop-codon bases.

| Product | Transcript | Selection | Coding exons | CDS bp |
| --- | --- | --- | ---: | ---: |
| MTAP | ENST00000644715.2 | MANE Select | 8 | 849 |
| CDKN2A p16INK4a | ENST00000304494.10 | MANE Select | 3 | 468 |
| CDKN2A p14ARF | ENST00000579755.2 | MANE Plus Clinical | 2 | 396 |
| NF2 | ENST00000338641.10 | MANE Select | 16 | 1785 |
| TP53 | ENST00000269305.9 | MANE Select | 10 | 1179 |
| BAP1 | ENST00000460680.6 | MANE Select | 17 | 2187 |
| SETD2 | ENST00000409792.4 | MANE Select | 21 | 7692 |

## Run and interpret

`python -m swgs.structure --run results/study --output results/study/structural.csv` reads the context and profile files. Use `--mask` for a custom path to the byte-verified exclusion table. Optionally add `--verify-gtf reference-data/gencode.v49.annotation.gtf.gz` to verify the compressed digest, reparse features and compare gene identities, spans, MANE selections and coding segments.

For a local interval, intersect the chosen span with observed bins. For broad evidence, reconstruct passing tiles using the saved origin, width and absolute cutoff. Count only measured low 20-kb bins inside those tiles. Missing tiles contribute no support. The denominator remains the full feature length. Count each coding exon once if any CDS bases intersect. With bounded evidence, observed bases outside the envelope are known outside. Other unsupported bases remain uncertain. Each transcript has its own CDS and uncertain-base counts. Repeated gene figures on the two CDKN2A rows represent one gene assessment.

For independently supplied measured evidence use `--intervals` with [this CSV](../examples/intervals.csv). Each row refers to the gene's own chromosome. Supply one outer `envelope` and semicolon-separated `observed` and measured low `support` segments, each written `start-end` in **0-based half-open** coordinates. Supply all observations relevant to the features, including observed normal flanks. Use lowercase `true` for bounded evidence, `false` otherwise. Leave envelope and support empty for unresolved intervals. A profile mismatch with the recorded route forces unresolved overlap. Unknown overlap is distinct from zero. Measured overlap with uncertain remainder does not establish complete loss.

The manuscript S8 series also used separately reviewed paired loci. Replaying all 43 assessments needs those selected intervals and their provenance, including unresolved and alternate-profile cases. The generic BAM command does not select those cases or reproduce editorial judgments. Neither coding overlap nor genomic extent changes the frozen prediction.
