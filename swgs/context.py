"""Route-specific archived genomic-context measurement."""
from itertools import product

import numpy as np
import pandas as pd

from . import context_core as v1

PID = v1.PID
MS = v1.MS


BIN = 20_000


PROFILES = ("SW20", "HF", "PRE")


ROUTE = {"SW20_primary": "SW20", "attenuation_rescue": "HF", "PRE_fallback": "PRE"}


DROP = [(0.15, 0.20), (0.20, 0.25), (0.25, 0.30)]


TILES = tuple((width, offset) for width in (MS, MS//2) for offset in (0, width//2//BIN*BIN))


GAPS = (0, 1)


SIZE = (1*MS, 0.50)


PRIMARY = (MS, 0, 1, 0.20, 0.25)


def prepare_profile(frame, arms, masks, chromosomes):
    frame = frame[frame.end.sub(frame.start).eq(BIN)].copy()
    assert not frame.duplicated(["chrom", "start"]).any() and frame.start.mod(BIN).eq(0).all()
    frame["eligible"] = False
    for chrom, group in frame.groupby("chrom"):
        frame.loc[group.index, "eligible"] = v1.eligible(chrom, group.start, group.end, masks)
    frame[list(PROFILES)] = frame[list(PROFILES)].where(np.isfinite(frame[list(PROFILES)]))
    by_origin = {}
    measured = frame[frame.eligible].copy()
    for width, origin in TILES:
        measured["tile"] = (measured.start-origin)//width*width+origin
        g = measured.groupby(["chrom", "tile"])[list(PROFILES)]
        summary = g.median().join(g.count().add_suffix("_n")).reset_index().rename(columns={"tile":"start"})
        summary["end"] = summary.start+width
        summary["arm"] = ""
        for (chrom, side), (a, b) in arms.items():
            inside = summary.chrom.eq(chrom) & summary.start.ge(a) & summary.end.le(b)
            summary.loc[inside, "arm"] = side
        by_origin[width, origin] = summary[summary.arm.ne("")].reset_index(drop=True)
    return frame[frame.chrom.isin(chromosomes)].copy(), by_origin


def broad_measure(tiles, field, chrom, arm, a, b, bounds, cutoff, gap, tile_bp):
    valid_genome = tiles[f"{field}_n"].ge(0.60*tile_bp/BIN) & tiles[field].gt(0)
    baseline = tiles.loc[valid_genome, field].median()
    frame = tiles.loc[tiles.chrom.eq(chrom) & tiles.arm.eq(arm)].sort_values("start").copy()
    frame["ratio"] = (frame[field]/baseline).where(valid_genome)
    midpoint = (a+b)//2
    observed = frame.ratio.notna()
    value = float(2 ** -cutoff)
    low = frame.ratio.le(value)
    runs = v1.interval_runs(frame, low, gap=gap*tile_bp)
    # A usable tile above the cutoff splits a run even if one-tile gaps are allowed.
    anchor = next((r for r in runs if r.start.iloc[0] <= midpoint < r.end.iloc[-1]), frame.iloc[:0])
    anchor = anchor.loc[
        anchor.start.ge(frame.loc[observed & ~low & frame.start.le(midpoint), "end"].max())
        if (observed & ~low & frame.start.le(midpoint)).any() else slice(None)
    ]
    right = frame.loc[observed & ~low & frame.end.gt(midpoint), "start"].min()
    if pd.notna(right):
        anchor = anchor[anchor.end.le(right)]
    assert anchor.empty or anchor.start.iloc[0] <= midpoint < anchor.end.iloc[-1]
    start, end = (anchor.start.iloc[0], anchor.end.iloc[-1]) if len(anchor) else (np.nan, np.nan)
    observed_fraction = observed.sum()*tile_bp/(bounds[1]-bounds[0])
    width = len(anchor)*tile_bp
    positive = observed & ~low
    return {
        "qualifies": bool(width >= 2*MS and observed_fraction >= 0.60),
        "start": start, "end": end, "measured_bp": width, "span_bp": end-start,
        "observed_fraction": observed_fraction, "total_depleted_fraction": low.sum()*tile_bp/(bounds[1]-bounds[0]),
        "baseline": baseline, "cutoff_ratio": baseline*value,
        "target_tile_ratio": frame.loc[frame.start.le(midpoint) & frame.end.gt(midpoint), "ratio"].median(),
        "low_median_ratio": anchor.ratio.median(),
        "left_bracketed": bool((positive & frame.end.eq(start)).any()),
        "right_bracketed": bool((positive & frame.start.eq(end)).any()),
        "anchor_measured": bool((low & frame.start.le(midpoint) & frame.end.gt(midpoint)).any()),
        "tile_starts": tuple(anchor.start),
    }


def size_category(bp, fraction, focal, arm):
    if pd.isna(bp):
        return "Indeterminate"
    if fraction >= arm:
        return "Arm-level"
    return "Focal" if bp <= focal else "Regional"


def assess(row, fine_bins, tiles, coords, field, setting):
    tile_bp, origin, gap, coarse_drop, fine_drop = setting
    a, b, bounds = row["gene_start_1based"]-1, row["gene_end_1based"], (
        row["arm_start_0based"], row["arm_end_0based_exclusive"])
    chrom = row["chromosome"]
    arm_bp = bounds[1]-bounds[0]
    fine = fine_bins[fine_bins.chrom.eq(chrom)]
    coarse = broad_measure(tiles[tile_bp, origin], field, chrom, row["arm"][-1], a, b, bounds,
                           coarse_drop, gap, tile_bp)
    local = v1.fine_evidence(fine, field, a, b, coords[chrom], fine_drop, MS)
    common = {
        PID: row[PID], "gene": row["gene"], "profile": field, "tile_bp": tile_bp, "origin_bp": origin,
        "allowed_missing_tiles": gap, "broad_drop_log2": coarse_drop, "local_drop_floor_log2": fine_drop,
        "observed_arm_fraction": coarse["observed_fraction"], "all_low_arm_fraction": coarse["total_depleted_fraction"],
        "target_tile_ratio": coarse["target_tile_ratio"], "broad_baseline": coarse["baseline"],
        "broad_candidate_bp": coarse["measured_bp"], "nested_local_bp": local.get("gene_run_bp", 0),
        "local_candidate_qualified": bool(local["category"]), "local_flank_baseline": local.get("local_baseline"),
        "local_threshold_log2": local.get("contrast_cutoff_log2"), "local_gene_bins": local["gene_bins"],
    }
    if coarse["qualifies"]:
        chosen = coarse | {"scale": "Broad"}
    elif local["category"]:
        chosen = {
            "scale": "20 kb", "start": local["start"], "end": local["end"],
            "measured_bp": local["gene_run_bp"], "span_bp": local["gene_run_bp"],
            "cutoff_ratio": local["local_baseline"]*2**-local["contrast_cutoff_log2"],
            "left_bracketed": True, "right_bracketed": True, "anchor_measured": True,
            "tile_starts": (),
        }
    else:
        chosen = dict(scale="", start=np.nan, end=np.nan, measured_bp=np.nan, span_bp=np.nan,
                      cutoff_ratio=np.nan, left_bracketed=False, right_bracketed=False,
                      anchor_measured=False, tile_starts=())
    width, left, right = (chosen[k] for k in ("measured_bp", "start", "end"))
    frac = width/arm_bp
    # Project actual fine-bin observations onto the frozen gene body. Outside or masked bases are not imputed.
    hit = v1.overlap(fine.start, fine.end, a, b)
    usable = fine.eligible & fine[field].ge(0)
    gene_overlap = v1.overlap(fine.start, fine.end, max(a, left), min(b, right)) if pd.notna(width) else None
    support = (float(gene_overlap[usable & fine[field].le(chosen["cutoff_ratio"])].sum()/(b-a))
               if pd.notna(width) else np.nan)
    return common | {k: chosen[k] for k in ("scale", "start", "end", "measured_bp", "span_bp",
                                            "left_bracketed", "right_bracketed", "anchor_measured",
                                            "cutoff_ratio", "tile_starts")} | {
        "arm_fraction": frac, "gene_fraction_in_low_bins": support,
        "gene_fraction_observed": hit[usable].sum()/(b-a),
        "category": size_category(width, frac, *SIZE),
    }


def boundary_summary(row, same):
    if row["category"] == "Indeterminate":
        return "Unresolved", np.nan, np.nan, "No qualifying gene-linked interval"
    matching = same[same.scale.eq(row["scale"]) & same.start.lt(row["end"]) & same.end.gt(row["start"])]
    left_spread = matching.start.max()-matching.start.min()
    right_spread = matching.end.max()-matching.end.min()
    resolution = row["tile_bp"] if row["scale"] == "Broad" else BIN
    if not (row["left_bracketed"] and row["right_bracketed"]):
        return "Open-ended at bin resolution", left_spread, right_spread, "At least one endpoint has no adjacent recovery tile"
    if (len(matching) == len(same) and max(left_spread, right_spread) <= resolution and
            row["measured_bp"] == row["span_bp"]):
        return "Bounded at bin resolution", left_spread, right_spread, "Both sides recover and endpoints are stable"
    return "Approximate", left_spread, right_spread, "Grid, cutoff or missing-tile handling affects extent"


def measure_calls(calls, profile_dir, arms, masks, gene_regions):
    """Assess the selected route for every LOSS using all 24 settings."""
    coords = {}
    for chrom, start, end in gene_regions.values():
        coords.setdefault(chrom, []).append((start-1, end))
    primary_rows, setting_rows = [], []
    for sample, rows in calls.loc[calls.prediction.eq("LOSS")].groupby("sample_id", sort=False):
        profile = pd.read_csv(profile_dir / f"{sample}.csv.gz", float_precision="round_trip")
        profile = profile.rename(columns={"chromosome": "chrom", "start_1based": "start", "end_1based": "end"})
        profile["start"] -= 1
        fine, tiles = prepare_profile(profile, arms, masks, coords)
        for r in rows.itertuples():
            chrom, a, b = gene_regions[r.gene]
            side, (left, right) = next((side, bounds) for (c, side), bounds in arms.items()
                                       if c == chrom and bounds[0] <= a-1 and b <= bounds[1])
            row = {PID: sample, "gene": r.gene, "chromosome": chrom, "arm": chrom[3:]+side,
                   "gene_start_1based": a, "gene_end_1based": b,
                   "arm_start_0based": left, "arm_end_0based_exclusive": right}
            field = ROUTE[r.route]
            settings = [(*tile, gap, *drops) for tile, gap, drops in product(TILES, GAPS, DROP)]
            results = [assess(row, fine, tiles, coords, field, setting) for setting in settings]
            primary = results[settings.index(PRIMARY)]
            same = pd.DataFrame(results)
            bound, l_spread, r_spread, note = boundary_summary(primary, same)
            compatible = (same.scale.eq(primary["scale"]) & same.start.lt(primary["end"]) &
                          same.end.gt(primary["start"]))
            min_bp, max_bp = same.measured_bp.min(), same.measured_bp.max()
            lowest_arm = same.all_low_arm_fraction.min()
            compact = compatible.all() and pd.notna(min_bp) and max_bp / min_bp <= 2
            if bound == "Bounded at bin resolution":
                treatment = "Bounded estimate"
            elif compact and primary["left_bracketed"] and primary["right_bracketed"]:
                treatment = "Sensitivity range only"
            elif compact and bound == "Open-ended at bin resolution":
                treatment = "Minimum measured"
            elif lowest_arm >= .5:
                treatment = "Broad context only"
            else:
                treatment = "Extent unresolved"
            primary_rows.append(row | primary | {
                "route": r.route, "boundary_confidence": bound, "boundary_note": note,
                "left_endpoint_range_bp": l_spread, "right_endpoint_range_bp": r_spread,
                "settings": len(same), "settings_category_agreement": int(same.category.eq(primary["category"]).sum()),
                "settings_estimable": int(same.measured_bp.notna().sum()),
                "settings_compatible": int(compatible.sum()), "sensitivity_min_bp": min_bp,
                "sensitivity_max_bp": max_bp, "min_all_low_arm_fraction": lowest_arm, "figure_treatment": treatment,
            })
            setting_rows.extend(results)
    if not primary_rows:
        return (pd.DataFrame(columns=[PID, "gene", "route", "profile", "category", "measured_bp",
                                      "boundary_confidence", "figure_treatment"]),
                pd.DataFrame(columns=[PID, "gene", "profile", "tile_bp", "category", "measured_bp"]))
    return pd.DataFrame(primary_rows), pd.DataFrame(setting_rows)
