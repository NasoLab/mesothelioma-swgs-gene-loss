# Verification and reproduction boundaries

Local review on 22 December 2026, Linux x86-64, CPython 3.12.2. The tested isolated environment already had the exact [requirements](../requirements.txt) installed. Dependency checking passed. The tests used local reference artifacts and cached images. Fresh online installation, registry pulls and internet retrieval of references were not tested in this review.

| Component | Reproducibility | Evidence and inputs |
| --- | --- | --- |
| Saved measurement caller | Fully executable | Measurements and fixed 46-normal bank. Synthetic example has six paths. The original protected inputs are required for the study result. |
| FASTQ to marked BAM and QC | Executable with external tools, historical replay partial | Artificial paired and cropped single-end reads through five images. Exact historical run provenance is incomplete. |
| Autosomal sequencing QC | Fully executable from saved SAMtools tables | All 95 archived depth and paired mapping summaries matched across 12 fields. |
| Reference preparation | Fully executable with matching inputs | Three local output tables matched frozen SHA-256 values. Current upstream bytes may differ. |
| Indexed BAM to PRE, SW20, guarded HF, spatial evidence, calls and residual noise | Fully executable with references and bank, historical replay partial | Three artificial BAMs tested. Controlled specimen-level normalization was not rerun. |
| Selected-route genomic context | Fully executable | Synthetic integration and replay using archived profiles. |
| Gene and coding overlap | Fully executable for supplied intervals and standard contexts | GTF checks and measured support verified. Recreating all manuscript selections is partial because paired reviews used separate evidence. |
| Historical QDNAseq/UTANOS tumour content | Documented only | Original estimates retained. No grid search, refit or replacement. |
| Curated endpoints, additional cancer-gene analyses and figure production | Outside package | Require original selections, data, source snapshots and permissions. |

## Checks executed

- 22 automated tests passed. The suite covers primary positives and negatives, one donor, guarded rescue and unavailable rescue, fallback, measured zero, missing context, normal exclusions, malformed evidence, spatial eligibility, reference guardrails, coordinate arithmetic, coding frames, masking, manifests and sequencing QC. The small CSV replay produced five decisions and one unavailable row.
- The FASTQ smoke test aligned 240 paired-end records and 120 cropped single-end records on a 50-kb artificial genome. FASTQC, trimming, alignment, sorting, duplicate marking, indexing and alignment reports completed. The independent BAM example exercises actual GRCh38 coordinate lengths. No continuous human FASTQ-to-classification run was attempted.
- The BAM example yielded 18 decisions, seven LOSS contexts, 168 setting rows and nine transcript rows. Against original routines, 18 exact depth/PRE records, 1,500 sampled aligned bins, 287,516 SW20 ratios and affine expectations and 18 caller routes and decisions agreed. The optional synthetic assay summary agreed on both definitive comparisons.
- In a separate controlled replay, **570/570 predictions and routes matched** the manuscript freeze for 95 specimens × six genes. The complete original 57-column caller CSV matched byte for byte at the frozen serialization precision. The keyed manuscript comparison also checked availability, rescue, unassessed rescue, spatial corroboration and method version. No missing or duplicate keys and zero discrepancies.
- Archived residual-noise masks, counts and sigma matched across 234 method records for 78 specimens. The 29 selected-route context assessments matched on labels, measured extents, boundaries, figure treatments and summaries of 696 setting rows. Their profile-to-overlap replay matched 31 resolved transcript assessments and retained four unresolved transcript assessments.
- The compressed GTF matched the archived hash. Parsing confirmed the seven selected transcripts and all 77 CDS segments. Across 43 structural assessments, saved measured support reproduced both gene-body overlaps, coding bases and involved-exon counts for 33 eligible assessments (39 transcript results). Eight lacked a qualifying interval and two had alternate-profile evidence. All ten remained unresolved. This check did not reconstruct manual interval selection.

| Route | LOSS | NO_LOSS | Total |
| --- | ---: | ---: | ---: |
| SW20 primary | 55 | 399 | 454 |
| Attenuation rescue | 14 | 0 | 14 |
| PRE fallback | 13 | 89 | 102 |
| Total | 82 | 488 | 570 |

Reproduction of decisions from frozen inputs addresses software fidelity. Independent accuracy, generalizability and calibration with new donors require separate evaluation.
