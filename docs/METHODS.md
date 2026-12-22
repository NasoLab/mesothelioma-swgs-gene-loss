# Computational methods and authority

The code uses the November 23 data freeze and the November 24 revised genomic-context candidate as the comparison checkpoints. The combined-v2 bundle SHA-256 is `6bbe341a808d2b6dc01941c076a14d8b8ad215a4f0b2b8fe33aa241ab0008cb1`. The final caller and its parameters are byte-identical. Source basenames and hashes describe the development files that supplied the selected routines. [File-level upstream provenance](upstream.tsv)

| Stage | Authoritative implementation and release mapping |
| --- | --- |
| FASTQ and sequencing QC | Trimmomatic, FastQC, BWA-MEM2, SAMtools and Picard Nextflow modules. `swgs.fastq` ports the selected commands to local tools. |
| Exact coverage and PRE | `analysis_cdkn2a_mtap_deletions.py`, the three archived PRE coverage caches and their shared window coordinates. `swgs.pre` and `swgs.bam` apply exact base coverage, replicate the reference-window medians and keep native PRE grids separate from canonical bins. |
| SW20 canonical and exact | `experiment_sw20_uniform_20kb.py`, `experiment_sw20_exact_gene_evidence.py` and restricted normal-only methods in `sw20_manuscript_robustness.py`. The release uses rank-fingerprint matching with rho ≥0.5, squared weights, robust template and affine expectation, with the cohort-specific fit. Exact-gene template weights use the archived eight-significant-digit ledger representation. |
| Guarded HF | The original-template cohort HF evaluator, reference reliability v2, v1 geometry assessor and exact-gene adapter. The release smooths log2 template within supported blocks at 5 Mb, applies the v2 veto and requires all gene-overlapping denominators for the projected whole-gene measurement. |
| Final binary call | Frozen `call_six_gene.py` and `method_parameters.json`. Paired SW20 ratios supply primary evidence. Guarded-HF rescue requires the 0.40 log2 attenuation gate, baseline-relative PRE/HF depletion and agreement, and coherent spatial support ≥0.15. Invalid or unsupported primary evidence uses PRE ≤0.75 with coherent spatial support. |
| Genomic context | The November 24 refinement and extent implementations used for the revised Figure 3 and Supplementary Table S6. The context assessment uses 20-kb input intervals, chromosome arms, a fixed mask, primary broad and local evidence rules and 24 settings on the selected route. Coverage profiles and interval estimates are plotting-ready. |
| Technical summaries | Original cohort HF evaluator and final guarded-noise ledger. Matched native-chromosome residual noise uses the frozen breakpoint guard and complete 11-bin windows passing HF v2. The November 23 builder aggregates the saved technical evaluation. |
| Independent assays | November 23 frozen table builder and corrected publication export. The optional `swgs.validation` runner uses the frozen binary-count function on supplied definitive, matched labels. The manuscript's curated or adjudicated endpoints require their separately controlled source labels and reporting selections. |
| Sequencing summaries | `swgs.qc` extracts chromosome-length-weighted autosomal depth and paired flagstat statistics from the sequencing verification implementation. |
| Structural overlap | `swgs.interval_annotation` retains the December 1 feature arithmetic. `swgs.structure` applies it to selected contexts or measured intervals with the December 22 verified coordinate tables. |
| Tumour content | The December 22 audit supports a historical description only. |

## Portability adaptations

The BAM adapter uses caller-supplied manifests instead of archived specimen names. It reads exact frozen coordinates and counts integer base totals. Its exact read-count reduction uses NumPy to sum the same four base-count arrays. A PRE arm interval aligned to the canonical grid reuses the same integer base totals. Other arm intervals use direct base counting. Low- or zero-depth intervals keep their measured value where a denominator exists. The caller's prediction, route and rescue availability remain determined by the frozen code.

New BAMs provide runtime QC flags for low geometry, exact/canonical disagreement, positive BAP1 baseline-confounded disagreement, insufficient donor and HF support, and incomplete PRE context. Archive-specific run provenance, manual review and other inherited QC text require the original measurements and are present only in a frozen input replay.

The archived tissue cohorts used separate donor pools, two designated normal donor exclusions and a distinct 46-member baseline bank. The input manifest exposes these designations as general input fields. The ordering of equally ranked tumour donors follows manifest order; normal donors use sample ID as their secondary sort, as in the archived normal evaluator.

The normal bank, roster and original QC remain external. The optional assay summary accepts one synthetic or authorized label per sample, gene and assay, coded 1 for loss, 0 for retained and NA for unavailable. After the BAM example run the following command for two definitive synthetic comparisons.

```sh
python -B -m swgs.validation --calls results/synthetic/calls.csv --labels examples/assays.csv --output results/synthetic/assays.csv
```

The file ledger identifies development sources by basename and digest. Repeated Nextflow module basenames refer in order to trimming, alignment, duplicate marking, SAMtools QC and pre-alignment FastQC. The ledger describes derivation, including ported routines and comparisons to externally generated tables. It is distinct from the distribution checksums.
