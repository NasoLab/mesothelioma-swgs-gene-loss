# Genomic context of a LOSS

This post-classification analysis selects SW20 for a primary LOSS, guarded HF for attenuation rescue and projected PRE for fallback. It never chooses the profile with the deepest trough. Work in 0-based half-open coordinates with full, unmasked chromosome-aligned 20-kb bins. Use the fixed arm boundaries and exclusion mask from [reference preparation](../reference/README.md). Retain missing coverage as missing.

## Select a coverage interval

1. **Broad evidence takes priority.** Start with unshifted 1-Mb tiles entirely within an arm. A tile needs ≥60% observed bins and a positive median. Normalize to the genome-wide median across usable tiles. Low tiles have relative coverage ≤2⁻⁰·²⁰. Select the run spanning the gene midpoint, allowing one missing tile but never crossing a measured non-low tile. Require ≥2 Mb of measured low tiles and ≥60% of the arm observed. Report measured width separately from outer span.
2. **Local evidence.** If broad evidence fails, take the smaller of the two medians from 0.5–2 Mb on each side, excluding panel genes with 20-kb padding. Require ≥25 eligible bins per flank, positive baseline and ≥10 adjacent positive log₂ differences. Estimate noise as 1.4826 × MAD of those differences / √2. Require a drop of at least max(0.25, 1.5 × noise) log₂ units. Within ±3 Mb select a contiguous low run with the greatest gene overlap, then most bins. Require ≥2 bins, ≥40 kb, ≥25% gene overlap and recovery above cutoff on both sides in adjacent 200-kb windows with ≥5 observations each.
3. **Describe extent.** Arm-level means measured width ≥50% of arm length. Otherwise focal means ≤1 Mb, regional means >1 Mb. Indeterminate means no qualifying interval. The classification persists.

## Sensitivity and boundaries

Cross 1-Mb and 500-kb tiles with zero and half-tile offsets rounded down to a 20-kb boundary, gaps of zero or one missing tile, and paired broad/local log₂ drops of (0.15, 0.20), (0.20, 0.25) and (0.25, 0.30). This produces 24 settings per selected route. An endpoint without adjacent recovery yields open-ended evidence. Bounded evidence requires both sides bracketed, no missing width, overlap at the same scale in every setting and endpoint spreads within one resolution unit. Other estimable intervals are approximate. The figure treatment further distinguishes compatible ranges, minimum measured widths, broad evidence only and unresolved extents.

`gene_fraction_in_low_bins` uses the frozen footprint and observed low fine bins in the chosen span. [Structural annotation](CODING.md) restricts broad support to passing tiles and also measures a different gene footprint. Neither calculation locates sequence-level breakpoints. Curated paired-locus exceptions and additional cancer-gene grouping require separate archived evidence.
