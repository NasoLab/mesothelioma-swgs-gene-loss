# From evidence to a binary decision

The frozen [caller](../swgs/call_six_gene.py) and [parameters](../swgs/method_parameters.json) implement `combined_six_gene_research_v2.0.0-experimental`. Use the supplied parameters unchanged. The caller operates on saved measurements. Upstream code determines donor support, HF validity and the paired evidence category.

## Saved evidence

Run the command in the [quick start](../README.md) with your own measurement and normal-bank CSVs. The complete column contracts are `INPUT_FIELDS` and `REFERENCE_FIELDS`. Generate the sample inputs with `python -m examples.make_evidence synthetic/tiny`. Supply one row per unique sample and gene, a stable nonnumeric sample ID, a consistent cohort and all columns, even if a measurement is unavailable. Use NA for absent numbers, JSON objects for `PRE_QC` and the emitted status strings. Extra columns are discarded. Assay data play no part. Nonfinite, negative or fractional donor counts other than missing values, unknown strengths, duplicate keys and invalid required baselines cause errors.

The caller trusts the recorded SW20 strength and HF availability. Prepare these from the same upstream steps. Changing a ratio alone in a saved table leaves the recorded category unchanged. QC warnings flag technical concerns without overriding a result.

## Decision tree

1. **Is SW20 supported?** Require one or more donors, valid reference, assessable paired category, finite nonnegative exact and canonical ratios, recognized geometry and concordance. If supplied, raw depth must be finite and nonnegative. One donor remains eligible with a warning. Absent, invalid, zero-donor or unknown-donor primary evidence goes to step 4.
2. **Are both ratios ≤0.85?** The upstream bands are strong at ≤0.70, intermediate above 0.70 through 0.85 and baseline above 0.85. Strong/strong and all other pairs of depressed bands give LOSS on `SW20_primary`, including low-geometry or discordant cases. Mixed or baseline/baseline pairs initially give NO_LOSS.
3. **Does guarded HF rescue the negative?** Require available HF, positive finite HF and positive SW20 exact ratios, finite δ = log₂(SW20 exact / HF exact) ≥0.40, p = log₂(PRE exact / gene PRE normal median) ≤−0.5, h = log₂(HF exact / gene HF normal median) ≤−0.5, |p−h| ≤0.5 and spatial corroboration. All comparisons are inclusive. Passing changes the call to LOSS on `attenuation_rescue`. Otherwise retain NO_LOSS on `SW20_primary`. Missing rescue inputs set `rescue_unassessed`. They cannot erase an available primary or trigger fallback.
4. **PRE fallback.** Require available PRE, finite nonnegative raw depth and PRE ratio, and no explicit JSON `measurement_valid: false`. Invalid PRE gives NA. The uncentred PRE ratio must be ≤0.75 with spatial corroboration for LOSS. Above 0.75 gives NO_LOSS even if context is missing. At or below 0.75, missing context gives NA and measured insufficient corroboration gives NO_LOSS. All carry `PRE_fallback`.

## Spatial corroboration and exceptional values

Use gene-specific component medians from the [bank](../reference/README.md). For the pooled flank, arm and eligible native gene median, compute 1 − observed / corresponding bank median. Take the maximum. It must be ≥0.15. Include the native term only with more than one gene-overlapping native bin. BAP1 and TP53 have one such bin and must rely on flanks or arm. BAP1 has no identity-based veto.

Complete context requires finite positive flank median, finite arm and native medians, and positive left and right flank counts. Missing context leaves spatial support unknown. Bank medians ignore missing observations and must be finite and positive. No pseudocount is used. Measured zero depth is valid for PRE fallback. Zero PRE produces negative infinity in p, which cannot agree with finite h. Rescue availability follows the frozen numerical and context checks, independently of the PRE fallback QC gate. `attenuation_assessed` records input availability even for ineligible rows. `decision_available` and `decision_missing_reason` distinguish missing calls from biological negatives.
