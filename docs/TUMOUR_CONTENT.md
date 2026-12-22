# Historical tumour content estimation

This account follows the 22 December historical audit. The archived estimates were retained. This package does not run the estimator. Purity and ploidy never enter gene-loss classification.

## Relative profiles

The paired-end hg38 500-kb PE150 annotation contained 6,188 bins. Archived use masks retained 4,871 finite bins on chromosomes 1–22 per tumour. The maintained reference was GRCh38 no-alt GCA_000001405.15. Saved objects support the coordinate system, but cannot certify each FASTA or command line. The PE150 annotation digest is `1d62a94b9a88845978c7bf709d00b35b0f3b1243ef894b442c3ac2861a23337c`. It is an external historical resource.

The archived QDNAseq order was `binReadCounts`, `applyFilters` excluding X/Y with residual and blacklist filtering, `estimateCorrection`, `correctBins`, `normalizeBins`, `smoothOutlierBins`, `segmentBins` with square-root transformation, then `normalizeSegmentedBins`. Saved fits show symmetric LOESS with span 0.65. Reconstructed 1.42.0 defaults include MAPQ ≥37, exclusion of unmapped, duplicate and QC-failed reads, GC/mappability ratio correction, median normalization, outlier smoothing and DNAcopy circular binary segmentation (alpha 10⁻¹⁰, sdundo, undo.SD 1, smoothBy FALSE). The post-segmentation normalization interval was −0.1 to 0.1. These defaults have less direct evidence than the saved filter masks and explicit transform.

## UTANOS Rascal fit

1. Export usable segmented bins rounded to three decimals. Omit missing values, divide by the specimen median, then collapse consecutive equal values within chromosome in retained-bin order. For each segment, weight w is the sum of usable bin lengths divided by their within-segment median length.
2. Evaluate tumour fraction f from 0.20 through 1.00 and ploidy P from 1.50 through 5.50, both in 0.01 increments. A centred segment ratio r gives C = P + (P + 2/f − 2)(r − 1). Minimize Σ w |C − round(C)| / Σ w.
3. Keep local minima no greater than any of up to eight neighbours. With multiple minima, require distance strictly below 1.25 times the minimum. At most 5% of weight may round to a nonpositive state. At least 50% must lie **strictly within 0.15 copies** of an integer. This is a segment-level tolerance. The provisional sensitivity analysis changed only that tolerance to **0.20**, with the same weight thresholds.
4. Prune nearby candidates in increasing distance order using the historical proximity cutoff ≤5 on 100f and ploidy rescaled to 0–100 across survivors. Return retained candidates only (`keep_all = FALSE`). The `CalculateACNs` mad rule minimizes distance rounded to seven decimal places, favouring higher cellularity on ties. Recorded retries used the same preprocessing and direct `FindBestFitSolutions` calls because the wrapper does not forward the tolerance and distance-scale arguments.

## Version evidence and limits

| Stage | R | QDNAseq | Other evidence |
| --- | --- | --- | --- |
| Original relative objects | 4.4.3 | 1.42.0 | Biobase 2.66.0, DNAcopy 1.80.0 in cached image |
| Original absolute objects | 4.3.1 | 1.38.0 | Biobase 2.62.0, cached UTANOS 0.1.0.9000 at `385ef167f1ce1543a4485fad6d55e621648385f8` |
| October and November retries | 4.5.3 | 1.46.0 | UTANOS 0.1.0.9000 at `ae8edc6464ab7bac0939a886dd7f8beae7a7410b`, pre-existing relative profiles |

Object metadata and cached installations establish different levels of provenance. Ten relevant UTANOS functions agreed across the cached and retry environments. Mutable tags and missing run logs prevent exact certification of historical builds or default settings. The retry runtime cannot be assigned retrospectively to the original fits.

The audit used the retained historical series for 19 tumours and two other archived series for 24 and six. A later processing series changed nine of the 19 point estimates. Of 49 tumours, 46 had standard results, two were provisional and one remained missing. Of 48 available fits, 39 admitted more than one solution, including an exact tie. A model estimate at 100% does not prove absence of normal cells. Candidate ranges are not confidence intervals. The audit evaluated saved points without a new grid search. Exact historical reproduction is unsupported.
