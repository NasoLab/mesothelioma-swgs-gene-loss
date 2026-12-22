# Depth, normalization and noise

## Locus measurements and PRE

Use [the historical panel](../reference/genes.csv) on GRCh38. Sum A, C, G and T counts from `pysam.AlignmentFile.count_coverage` and divide by interval length including uncovered bases. Use MAPQ ≥20, base quality ≥0 and exclude unmapped, secondary, supplementary, duplicate-marked and vendor-QC-failed records. Count the exact unpadded genomic interval, including introns. The filtered autosomal mean in `qc.csv` weights bins by width. See [alignment QC](ALIGNMENT.md) for the separate manuscript sequencing-depth calculation.

PRE divides each raw exact mean by the median from its own dispersed, length-matched reference set. MTAP, NF2 and SETD2 have 175 windows each, the other genes 176. The historical table also contains 175 combined-region controls and 176 20-kb controls. Generate up to eight per autosome with 1-Mb end margins and the archived blacklist and combined-region exclusions. A zero or nonfinite denominator leaves a ratio unavailable.

The 20-kb control median scales the bin profiles, including the native arm profile. Use the native gene grid from 5 Mb before each gene start, retaining the full bins intersecting the gene. Pool the remaining bins intersecting the ±1-Mb flanks. The native genome grid uses 1-Mb steps with end margins, blacklist and target-query exclusions. The arm median includes retained intervals wholly inside the assigned arm. Only the [classifier](CLASSIFICATION.md) converts those measurements to depletion relative to bank medians. The canonical PRE projection has blacklist gaps on chromosomes 3, 9, 17 and 22.

## SW20

- The chromosome grid starts at 1 + 20,000k and retains 143,736 complete bins and 22 terminal partial bins. Any positive overlap counts. Remove the six target footprints, blacklist, acen, gvar, stalk and assembly ambiguity runs ≥10 kb from matching. This leaves 130,511 controls.
- Scale target and donor coverage by their respective control medians. Rank positive log₂ control ratios after chromosome-wise median centring. Compute Pearson correlation of these ranks on shared finite entries with at least four and nonzero spread. Select eligible same-cohort donors with ρ ≥0.50, excluding self. A missing or nonpositive control scale prevents donor use. Preserve manifest order for tumour ties and use sample ID for normal ties.
- For each bin clip donor values around the median by ±2.5 × max(1.4826 × MAD, 0.02). Average finite clipped values with weights ρ². Fit the target to this template by least squares on controls, trim absolute residuals above the 90th percentile and refit. The archived tumour and restricted-normal fitting functions are retained separately. Replace a negative slope by zero with the target control median as intercept.
- Divide scaled target depths by **positive finite affine expectations**. The canonical gene summary is the unweighted median of available ratios of whole intersecting bins. For exact SW20, aggregate scaled exact donor measurements with the same robust rule and the archived eight-significant-digit weights, then apply the same slope and intercept. No donor means no supported primary, even if a pass-through ratio is present.

## Guarded HF

Smooth log₂ of the original donor template within contiguous same-arm blocks with unmasked, positive finite PRE, scaled depth, template and expectation. Use the centred ±2.5-Mb median of bin midpoints, truncated at block edges, with ≥5 observations and ≥80 kb centre span. Divide scaled target depth by R = 2^(log₂(template) − local median).

Reference reliability v2 independently counts contiguous unmasked full 20-kb same-arm bins with positive finite template. Require ≥126 of 251 nominal bins, at least one donor, ≥50% of original weight from donors with positive finite depth before clipping, positive finite template and R, and 0.25 ≤ R ≤ 4. Vetoed values become unavailable. No denominator clipping or alternative smoothing is applied.

Exact HF uses the scaled exact numerator and the mean of R weighted by intersecting bases / gene length. All overlapping bins must pass on one arm and cover the gene completely. No extrapolation across failed bins. Zero numerator is measurable, though HF rescue requires a positive ratio.

## Residual noise

Compare PRE, SW20 and guarded HF on identical control centres within chromosomes 3, 9, 17 and 22 for targets with donors. Within contiguous support, compare log₂ medians on disjoint 200-kb flanks in PRE and SW20 with ≥5 observations on each side, excluding the centre. Mask ±200 kb around any absolute difference >0.35. Subtract the centred 11-bin rolling median of log₂ coverage from the central log₂ value. Require all 11 bins to be usable and v2-passing, with finite residuals for every method. Passing HF values retain the original measurement.

Report 1.4826 × median absolute deviation about the residual median, matched counts and mask digest. Noise reduction is 1 − method sigma / PRE sigma when the PRE sigma is positive. A missing estimate stays unavailable. Noise has no vote in the decision tree.
