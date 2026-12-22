"""Manifest-based reconstruction of the frozen six-gene measurement inputs."""
from collections import defaultdict
import hashlib
import json
import statistics

import numpy as np
import pandas as pd
import pysam

from . import context, hf, pre, sw20, prepare
from .call_six_gene import call, REFERENCE_FIELDS

AUTOSOMES = tuple(f"chr{i}" for i in range(1, 23))
NATIVE = {"chr3", "chr9", "chr17", "chr22"}
TABLES = ("cytobands", "excluded_intervals", "pre_windows")


def read_csv(path):
    return pd.read_csv(path, keep_default_na=False, dtype=str)


def manifest(path):
    frame = read_csv(path)
    fields = ["sample_id", "cohort", "bam", "bai", "sw20_target", "sw20_donor"]
    if set(frame) != set(fields) or frame.empty:
        raise ValueError(f"Manifest must have one or more rows and columns {fields}")
    valid_ids = frame.sample_id.str.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*")
    if not valid_ids.all() or frame.sample_id.duplicated().any():
        raise ValueError("Sample IDs must be unique and use letters, digits, periods, underscores or hyphens")
    if frame.sample_id.str.lower().isin(["nan", "na", "null", "none"]).any():
        raise ValueError("Do not use missing-value tokens as IDs")
    names = [key + suffix for key in frame.sample_id for suffix in ("", ".pre-arm", ".pre-native")]
    if len(set(names)) != len(names):
        raise ValueError("Sample IDs would overwrite another profile")
    if not frame.cohort.isin(["normal", "tumour"]).all():
        raise ValueError("Cohort must be normal or tumour")
    for field in ("sw20_target", "sw20_donor"):
        if not frame[field].isin(["true", "false"]).all():
            raise ValueError(f"{field} must be true or false")
        frame[field] = frame[field].eq("true")
    for field in ("bam", "bai"):
        paths = [(path.parent / name).resolve() for name in frame[field]]
        if any(not p.is_file() for p in paths) or len(set(paths)) != len(paths):
            raise ValueError(f"Manifest {field} files must exist and be unique")
        frame[field] = paths
    return frame


def references(config_path):
    config = json.loads(config_path.read_text())
    if set(config) != {*TABLES, "normal_bank"}:
        raise ValueError(f"Configuration requires exactly {[*TABLES, 'normal_bank']}")
    paths = {k: (config_path.parent / v).resolve() if v is not None else None
             for k, v in config.items()}
    # Permit independently staged copies of the frozen coordinate tables.
    for key in TABLES:
        if paths[key] is None:
            raise ValueError(f"Missing path for {key}")
        prepare.check(f"{key}.tsv", paths[key].read_bytes())
    cyto = pd.read_csv(paths["cytobands"], sep="\t", header=None,
                       names=["chrom", "start", "end", "band", "stain"])
    excluded = pd.read_csv(paths["excluded_intervals"], sep="\t")
    windows = pd.read_csv(paths["pre_windows"], sep="\t")
    return paths, cyto, excluded, windows


def read_depth(bam, regions):
    return np.array([pre.region_mean_coverage(bam, r, 20) for r in regions])


def divide(values, denominator):
    return values / denominator if np.isfinite(denominator) and denominator > 0 else np.full_like(values, np.nan)


def extract(sample, grid, lengths, blacklist, windows, regions):
    with pysam.AlignmentFile(sample.bam, "rb", index_filename=str(sample.bai), require_index=True) as bam:
        if not bam.is_bam or bam.header.to_dict().get("HD", {}).get("SO") != "coordinate":
            raise ValueError(f"{sample.sample_id}: expected a coordinate-sorted BAM")
        observed = dict(zip(bam.references, bam.lengths))
        if any(observed.get(chrom) != size for chrom, size in lengths.items()):
            raise ValueError(f"{sample.sample_id}: expected chr1–chr22 at GRCh38 lengths")
        raw = np.zeros(len(grid))
        index_stats = {r.contig: r for r in bam.get_index_statistics()}
        for chrom, bins in grid.groupby("chromosome", sort=False):
            # A BAI contig with no mapped records has depth zero throughout.
            if index_stats[chrom].mapped:
                raw[bins.index] = sw20.coverage_for_chromosome(
                    bam, chrom, bins.start_1based.to_numpy()-1, bins.end_1based.to_numpy())
        ref = defaultdict(list)
        for region, value in zip(windows, read_depth(bam, windows), strict=True):
            ref[region.region_set].append(value)
        scales = {key: statistics.median(vals) for key, vals in ref.items()}
        scale = scales["target_bin_like"]
        gene_regions = [regions[gene.lower()] for gene in sw20.GENES]
        exact_raw = read_depth(bam, gene_regions)
        exact_pre = np.array([sw20.safe_ratio(depth, scales[pre.region_set_for_target(gene.name, set(scales))])
                              for depth, gene in zip(exact_raw, gene_regions, strict=True)])
        query = pre.build_query_regions_by_chrom(regions, 50_000)
        genome = pre.build_genomewide_bins(bam, "chr", 1_000_000, blacklist, list(query.values()), 1_000_000)
        arm_profile = pd.DataFrame([(r.chrom, r.start+1, r.end) for r in genome],
                                   columns=["chrom", "start_1based", "end_1based"])
        index = {(r.chromosome, r.start_1based-1): r.Index for r in grid.itertuples()}
        counted_bases = np.rint(raw * grid.width.to_numpy()).astype(np.int64)
        arm_depth = np.array([
            counted_bases[index[r.chrom, r.start]:index[r.chrom, r.start]+r.length//20_000].sum() / r.length
            if r.start % 20_000 == r.end % 20_000 == 0 else pre.region_mean_coverage(bam, r, 20)
            for r in genome
        ])
        arm_profile["PRE"] = divide(arm_depth, scale)
        native = {}
        for gene, region in zip(sw20.GENES, gene_regions, strict=True):
            local = pre.build_gene_profile_bins(bam, region, 20_000, 5_000_000)
            native[gene] = pd.DataFrame({
                "start_1based": [r.start+1 for r in local], "end_1based": [r.end for r in local],
                "PRE": divide(read_depth(bam, local), scale),
            })
        mapped = sum(row.mapped for row in index_stats.values())
        unmapped = sum(row.unmapped for row in index_stats.values()) + bam.nocoordinate
    return raw, exact_raw, exact_pre, scale, arm_profile, native, mapped, unmapped


def normalize(index, samples, similarities, scaled, control_mask, valid_control):
    sample = samples.iloc[index]
    permitted = samples.cohort.eq(sample.cohort) & samples.sw20_donor & valid_control
    if sample.cohort == "normal":
        order = sorted(range(len(samples)), key=lambda j: (
            -similarities[index, j] if np.isfinite(similarities[index, j]) else np.inf,
            samples.sample_id.iloc[j],
        ))
        fit = sw20.normal_linear_fit
    else:
        order = np.argsort(-similarities[index], kind="stable")
        fit = sw20.robust_linear_fit
    donors = np.asarray([j for j in order if j != index and permitted[j] and
                         np.isfinite(similarities[index, j]) and similarities[index, j] >= .5
                         and sample.sw20_target], dtype=int)
    weights = np.maximum(similarities[index, donors], 0.0)**2
    template = sw20.weighted_template(scaled, donors, weights)
    slope, offset = fit(template[control_mask], scaled[index, control_mask]) if len(donors) else (0., 1.)
    if slope < 0:
        slope, offset = 0., float(np.nanmedian(scaled[index, control_mask]))
    _, expected = sw20.apply_positive_expectation(template, slope, offset)
    return donors, weights, slope, offset, template, expected, scaled[index] / expected


def guarded_profile(grid, arms, arm_indices, excluded, previous, scaled, template, expected, donor_names, weights, donor_depths):
    start, end = grid.start_1based.to_numpy(), grid.end_1based.to_numpy()
    support = ~excluded & np.isin(arms, ["p", "q"])
    for x in (previous, scaled, template, expected):
        support &= np.isfinite(x) & (x > 0)
    low = np.full(len(grid), np.nan)
    for indices in arm_indices.values():
        ok = support[indices]
        z = np.full(len(indices), np.nan)
        z[ok] = np.log2(template[indices][ok])
        low[indices] = hf.rolling(z, ok, start[indices], end[indices], 5_000_000)[0]
    high = np.full(len(grid), np.nan)
    high[support] = np.log2(template[support]) - low[support]
    denominator = np.exp2(high)
    unguarded = scaled / denominator if donor_names else scaled.copy()
    bins = [hf.ReferenceBin(chrom, int(lo), int(hi), arm, bool(masked), t, r)
            for chrom, lo, hi, arm, masked, t, r in zip(
                grid.chromosome, start, end, arms, excluded, template, denominator, strict=True)]
    guarded = hf.guard_values(unguarded, bins, donor_ids=donor_names, donor_weights=weights,
                              donor_scaled_coverage=donor_depths)
    return guarded, denominator, support


def spatial(gene, chrom, start, end, native, arm_profile, bounds):
    a, b = bounds
    local = native[gene]
    overlap = local.end_1based.ge(start) & local.start_1based.le(end)
    near = local.end_1based.ge(start-1_000_000) & local.start_1based.le(end+1_000_000)
    flank = local[near & ~overlap]
    arm = arm_profile.loc[arm_profile.chrom.eq(chrom) & arm_profile.start_1based.gt(a) &
                          arm_profile.end_1based.le(b), "PRE"]
    return {
        "PRE_flank": flank.PRE.median(), "PRE_arm": arm.median(),
        "flank_left_n": int(flank.loc[flank.end_1based.lt(start), "PRE"].notna().sum()),
        "flank_right_n": int(flank.loc[flank.start_1based.gt(end), "PRE"].notna().sum()),
        "native_gene_bin_PRE_median": local.loc[overlap, "PRE"].median(),
        "native_gene_bin_n": int(overlap.sum()),
    }


def gene_measurements(sample, grid, model, exact, target_exact, exact_pre, exact_raw, arms, bounds, native, arm_profile,
                      guarded, denominator):
    donors, weights, slope, offset, _, _, sw_ratio = model
    count = len(donors)
    # The archived tumour and normal exact-gene adapters read the 8-significant-digit donor ledger.
    saved_weights = np.array([float(f"{weight:.8g}") for weight in weights])
    for i, (gene, (chrom, start, end)) in enumerate(sw20.GENES.items()):
        hits = grid.chromosome.eq(chrom) & grid.start_1based.le(end) & grid.end_1based.ge(start)
        length = end-start+1
        expected = slope*sw20.exact_template(exact[donors, i], saved_weights)[0]+offset
        status = ("invalid_nonfinite_expectation" if not np.isfinite(expected) else
                  "invalid_nonpositive_expectation" if expected <= 0 else "valid")
        exact_sw = sw20.safe_ratio(target_exact[i], expected)
        canonical = sw20.finite_median(pd.Series(sw_ratio[hits]))
        strength = sw20.gene_evidence_strength(sw20.paired_band_pattern(
            sw20.evidence_band(exact_sw), sw20.evidence_band(canonical)))
        geometry = sw20.measurement_geometry_support({
            "reference_status": status, "gene_length": length, "canonical_n_bins": int(hits.sum()),
        })
        concordance = sw20.measurement_concordance(exact_sw-canonical)
        local_arms = set(arms[hits])
        if len(local_arms) != 1 or not local_arms <= {"p", "q"}:
            raise ValueError(f"Invalid frozen arm geometry for {gene}")
        side = next(iter(local_arms))
        arm_bounds = bounds[chrom, side]
        spans = np.minimum(grid.end_1based[hits], end) - np.maximum(grid.start_1based[hits], start) + 1
        _, exact_hf, hf_status = hf.project(target_exact[i], spans, denominator[hits],
                                            guarded["reference_reliable"][hits], length)
        if not count:
            hf_status = "no_selected_donors"
        warning = []
        if not count:
            warning.append("SW20_no_eligible_donors" if sample.sw20_target else "SW20_not_requested")
        if count == 1:
            warning.append("SW20_one_donor")
        if geometry == "low_geometry_support":
            warning.append("SW20_low_geometry_support")
        if concordance in {"moderate_difference", "discordant"}:
            warning.append("SW20_exact_canonical_" + concordance)
        if gene == "BAP1" and 0 < exact_hf < exact_sw:
            warning.append("BAP1_positive_disagreement_baseline_confounded")
        if not np.isfinite(exact_pre[i]):
            warning.append("PRE_unavailable")
        if hf_status != "complete":
            warning.append("HF_unavailable")
        data = {
            "sample_id": sample.sample_id, "gene": gene, "cohort": sample.cohort,
            "PRE_exact_ratio": exact_pre[i], "raw_mean_coverage": exact_raw[i],
            "PRE_measurement_status": "available" if np.isfinite(exact_pre[i]) else "unavailable",
            "PRE_QC": json.dumps({"measurement_valid": bool(np.isfinite(exact_pre[i]))}),
            "HF_exact_ratio": exact_hf, "HF_measurement_status": "available" if hf_status == "complete" else "unavailable",
            "HF_guardrail_status": hf_status,
            "SW20_exact_ratio": exact_sw if sample.sw20_target else np.nan,
            "SW20_canonical_ratio": canonical if sample.sw20_target else np.nan,
            "SW20_gene_evidence_strength": strength if sample.sw20_target else "not_assessable",
            "SW20_reference_status": status if sample.sw20_target else "unavailable",
            "SW20_measurement_geometry_support": geometry, "SW20_measurement_concordance": concordance,
            "donor_count": count if sample.sw20_target else np.nan,
            "technical_QC_status": "warning" if warning else "pass", "QC_warnings": ";".join(warning),
            "analysis_group_id": "", "analysis_group_type": "", "bam_prefix_run_counts": "",
        }
        local = spatial(gene, chrom, start, end, native, arm_profile, arm_bounds)
        if not (np.isfinite(local["PRE_arm"]) and local["flank_left_n"] and local["flank_right_n"]):
            warning.append("incomplete_regional_context")
            data.update(technical_QC_status="warning", QC_warnings=";".join(warning))
        yield data | local


def write(frame, target):
    compression = {"method": "gzip", "compresslevel": 1, "mtime": 0} if target.suffix == ".gz" else None
    frame.to_csv(target, index=False, na_rep="NA", float_format="%.17g", compression=compression)


def get_annotations(cyto, excluded):
    bounds, masks = {}, {}
    for chrom, bands in cyto.groupby("chrom"):
        cent = bands[bands.stain.eq("acen")].sort_values("start")
        bounds[chrom, "p"] = (0, int(cent.start.iloc[0]))
        bounds[chrom, "q"] = (int(cent.end.iloc[-1]), int(bands.end.max()))
        blocks = excluded[excluded.chrom.eq(chrom)].sort_values("start_0based")
        masks[chrom] = (blocks.start_0based.to_numpy(), np.maximum.accumulate(blocks.end.to_numpy()))
    return bounds, masks


def run(manifest_path, config_path, output):
    samples = manifest(manifest_path)
    paths, cyto, fixed, reference_windows = references(config_path)
    output = output.resolve()
    output.mkdir(parents=True)
    profile_dir = output / "profiles"
    profile_dir.mkdir()
    lengths = cyto.groupby("chrom").end.max().reindex(AUTOSOMES).astype(int).to_dict()
    grid = sw20.build_canonical_grid(lengths)
    controls = sw20.build_control_mask(grid, fixed)
    masked = controls[["blacklist", "acen", "gvar", "stalk", "n_run"]].any(axis=1).to_numpy()
    match = controls.retained_for_matching.to_numpy()
    blacklist = {chrom: list(zip(g.start_0based, g.end)) for chrom, g in
                 fixed[fixed.reason.eq("ENCODE_blacklist")].sort_values("start_0based").groupby("chrom")}
    windows = [pre.Region(r.name, r.chrom, r.start_1based-1, r.end_1based, r.region_set)
               for r in reference_windows.itertuples()]
    regions = pre.build_target_regions("hg38", "chr", 50_000)
    bounds, masks = get_annotations(cyto, fixed)
    arms, arm_indices = hf.arm_indices(grid, cyto)
    extracted = [extract(s, grid, lengths, blacklist, windows, regions) for s in samples.itertuples()]
    raw = np.stack([item[0] for item in extracted])
    scales = np.median(raw[:, match], axis=1)
    valid = np.isfinite(scales) & (scales > 0)
    scaled = np.stack([divide(x, scale) for x, scale in zip(raw, scales, strict=True)])
    exact_scaled = np.stack([divide(item[1], scale) for item, scale in zip(extracted, scales, strict=True)])
    with np.errstate(invalid="ignore", divide="ignore"):
        similarities = np.full((len(samples), len(samples)), np.nan)
        if valid.any():
            fingerprints = sw20.fingerprint(scaled[valid][:, match], grid.loc[match, "chromosome"].to_numpy())
            similarities[np.ix_(valid, valid)] = sw20.corrcoef_pairwise_ranked(fingerprints)
    measurements, qc, technical = [], [], []
    native_scope = grid.chromosome.isin(NATIVE).to_numpy()
    pre_gaps = native_scope & controls.blacklist.to_numpy()
    for i, sample in enumerate(samples.itertuples()):
        model = normalize(i, samples, similarities, scaled, match, valid)
        donors, weights, slope, offset, template, expected, sw_ratio = model
        _, raw_gene, pre_exact, pre_scale, arm_profile, native, mapped, unmapped = extracted[i]
        previous = divide(raw[i], pre_scale)
        previous[pre_gaps] = np.nan
        donor_names = samples.sample_id.iloc[donors].tolist()
        guarded, denominator, support = guarded_profile(grid, arms, arm_indices, masked, previous, scaled[i], template,
                                               expected, donor_names, weights, scaled[donors])
        measurements.extend(gene_measurements(
            sample, grid, model, exact_scaled, exact_scaled[i], pre_exact, raw_gene, arms,
            bounds, native, arm_profile, guarded, denominator))
        qc.append({"sample_id": sample.sample_id, "mapped_records": mapped, "unmapped_records": unmapped,
                   "autosomal_filtered_mean_depth": np.average(raw[i], weights=grid.width),
                   "PRE_bin_reference_median": pre_scale, "SW20_control_median": scales[i],
                   "donor_count": len(donors) if sample.sw20_target else np.nan,
                   "donors": ";".join(donor_names), "donor_weights": ";".join(map(repr, weights.tolist())),
                   "SW20_slope": slope, "SW20_offset": offset, "HF_passing_bins": guarded["reference_reliable"].sum()})
        profiles = grid.assign(
            arm=arms, raw_mean_coverage=raw[i], PRE=previous,
            SW20=sw_ratio if sample.sw20_target else np.nan, HF=guarded["SW20_HF_v2"],
            SW20_expected_coverage=expected if sample.sw20_target else np.nan,
            HF_denominator=denominator, HF_reference_pass=guarded["reference_reliable"],
            HF_failure_reasons=guarded["failure_reasons"])
        write(profiles, profile_dir / f"{sample.sample_id}.csv.gz")
        write(arm_profile, profile_dir / f"{sample.sample_id}.pre-arm.csv.gz")
        write(pd.concat([p.assign(gene=g) for g, p in native.items()], ignore_index=True),
              profile_dir / f"{sample.sample_id}.pre-native.csv.gz")
        if donor_names:
            technical.extend(hf.matched_noise(sample.sample_id, grid, arm_indices, match, native_scope, support, previous, sw_ratio,
                                               guarded["SW20_HF_unguarded"], guarded["SW20_HF_v2"]))
    measurements = pd.DataFrame(measurements)
    write(measurements, output / "measurements.csv")
    write(pd.DataFrame(qc), output / "qc.csv")
    write(pd.DataFrame(technical, columns=hf.NOISE_COLUMNS), output / "technical_noise.csv")
    if paths["normal_bank"] is None:
        bank = measurements.loc[measurements.cohort.eq("normal"), REFERENCE_FIELDS]
    else:
        bank = pd.read_csv(paths["normal_bank"], float_precision="round_trip", dtype={"sample_id": str})
    calls = call(measurements, bank)
    write(calls, output / "calls.csv")
    loci, sensitivity = context.measure_calls(calls, profile_dir, bounds, masks, sw20.GENES)
    write(loci, output / "genomic_context.csv")
    write(sensitivity, output / "context_sensitivity.csv")
    payload = {"workflow": "BAM to six-gene combined v2", "samples": len(samples), "decisions": int(calls.decision_available.sum()),
               "outputs_complete": True, "reference_sha256": {
                   k: hashlib.sha256(path.read_bytes()).hexdigest() for k, path in paths.items() if path is not None}}
    (output / "run.json").write_text(json.dumps(payload, indent=2) + "\n")
