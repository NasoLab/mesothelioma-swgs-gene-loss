"""Canonical coverage, donor fingerprints, and SW20 reference primitives."""
import math

import numpy as np
import pandas as pd
import pysam

from .pre import robust_linear_fit as prod_fit


EXPECTED_TOTAL_BINS = 143_758


EXPECTED_FULL_BINS = 143_736


EXPECTED_PARTIAL_BINS = 22


EXPECTED_TOTAL_BP = 2_875_001_522


EXPECTED_CONTROL_REMOVED = 13_247


EXPECTED_CONTROL_RETAINED = 130_511


GENES = {
    "BAP1": ("chr3", 52_401_009, 52_410_008),
    "CDKN2A": ("chr9", 21_967_752, 21_994_490),
    "MTAP": ("chr9", 21_793_028, 21_941_257),
    "NF2": ("chr22", 29_603_557, 29_698_600),
    "SETD2": ("chr3", 47_016_437, 47_164_840),
    "TP53": ("chr17", 7_668_422, 7_687_490),
}


EXPECTED_GENE_BINS = {"BAP1": 1, "CDKN2A": 2, "MTAP": 9, "NF2": 5, "SETD2": 9, "TP53": 2}


def build_canonical_grid(lengths: dict[str, int]) -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    for chrom in [f"chr{i}" for i in range(1, 23)]:
        chrom_len = int(lengths[chrom])
        for start0 in range(0, chrom_len, 20_000):
            end = min(chrom_len, start0 + 20_000)
            rows.append(
                {
                    "chromosome": chrom,
                    "start_1based": start0 + 1,
                    "end_1based": end,
                    "width": end - start0,
                    "bin_id": f"{chrom}:{start0 + 1}-{end}",
                }
            )
    grid = pd.DataFrame(rows)
    validate_canonical_grid(grid)
    return grid


def validate_canonical_grid(grid: pd.DataFrame) -> None:
    if len(grid) != EXPECTED_TOTAL_BINS:
        raise RuntimeError(f"Canonical grid has {len(grid)} bins, expected {EXPECTED_TOTAL_BINS}.")
    if int((grid["width"] == 20_000).sum()) != EXPECTED_FULL_BINS:
        raise RuntimeError("Unexpected full-bin count in canonical grid.")
    if int((grid["width"] < 20_000).sum()) != EXPECTED_PARTIAL_BINS:
        raise RuntimeError("Unexpected terminal partial-bin count in canonical grid.")
    if int(grid["width"].sum()) != EXPECTED_TOTAL_BP:
        raise RuntimeError("Unexpected represented autosomal bp in canonical grid.")
    if grid["bin_id"].duplicated().any():
        raise RuntimeError("Canonical grid contains duplicate bin IDs.")
    for chrom, sub in grid.groupby("chromosome", sort=False):
        if int(sub.iloc[0]["start_1based"]) != 1:
            raise RuntimeError(f"{chrom} does not start at 1.")
        if not (sub["start_1based"].to_numpy()[1:] == sub["end_1based"].to_numpy()[:-1] + 1).all():
            raise RuntimeError(f"{chrom} bins are not contiguous.")


def intervals_to_mask(grid: pd.DataFrame, intervals: pd.DataFrame) -> np.ndarray:
    mask = np.zeros(len(grid), dtype=bool)
    starts = grid["start_1based"].to_numpy()
    ends = grid["end_1based"].to_numpy()
    chroms = grid["chromosome"].to_numpy()
    for row in intervals.itertuples(index=False):
        chrom = str(getattr(row, "chromosome", getattr(row, "chrom", "")))
        start = int(getattr(row, "start_1based"))
        end = int(getattr(row, "end_1based"))
        mask |= (chroms == chrom) & (starts <= end) & (ends >= start)
    return mask


def build_control_mask(grid: pd.DataFrame, fixed: pd.DataFrame) -> pd.DataFrame:
    fixed = fixed[fixed["chrom"].isin([f"chr{i}" for i in range(1, 23)])].copy()
    fixed["start_1based"] = fixed["start_0based"].astype(int) + 1
    fixed["end_1based"] = fixed["end"].astype(int)

    out = grid.copy()
    out["blacklist"] = intervals_to_mask(out, fixed[fixed["reason"] == "ENCODE_blacklist"])
    out["acen"] = intervals_to_mask(out, fixed[fixed["reason"] == "cytoband_acen"])
    out["gvar"] = intervals_to_mask(out, fixed[fixed["reason"] == "cytoband_gvar"])
    out["stalk"] = intervals_to_mask(out, fixed[fixed["reason"] == "cytoband_stalk"])
    out["n_run"] = intervals_to_mask(out, fixed[fixed["reason"] == "assembly_N_run_ge10kb"])

    gene_rows = []
    for gene, (chrom, start, end) in GENES.items():
        gene_rows.append({"gene": gene, "chromosome": chrom, "start_1based": start, "end_1based": end})
    genes = pd.DataFrame(gene_rows)
    out["target_gene"] = intervals_to_mask(out, genes)
    out["retained_for_matching"] = ~out[["blacklist", "acen", "gvar", "stalk", "n_run", "target_gene"]].any(axis=1)

    removed = int((~out["retained_for_matching"]).sum())
    retained = int(out["retained_for_matching"].sum())
    if removed != EXPECTED_CONTROL_REMOVED or retained != EXPECTED_CONTROL_RETAINED:
        counts = out[["blacklist", "acen", "gvar", "stalk", "n_run", "target_gene"]].sum().to_dict()
        raise RuntimeError(
            "Control-mask counts differ from approved design: "
            f"removed={removed}, retained={retained}, category_counts={counts}"
        )
    return out


def read_passes_basic_filters(read: pysam.AlignedSegment, mapq_min: int = 20) -> bool:
    if read.is_unmapped or read.is_secondary or read.is_duplicate or read.is_qcfail:
        return False
    if read.is_supplementary:
        return False
    return read.mapping_quality >= mapq_min


def coverage_for_chromosome(bam: pysam.AlignmentFile, chrom: str, starts0: np.ndarray, ends0: np.ndarray) -> np.ndarray:
    values = np.empty(len(starts0), dtype=float)

    def callback(read: pysam.AlignedSegment) -> bool:
        return read_passes_basic_filters(read, 20)

    chunk_size = 5_000_000
    offset = 0
    for chunk_start in range(int(starts0[0]), int(ends0[-1]), chunk_size):
        chunk_end = min(int(ends0[-1]), chunk_start + chunk_size)
        cov = bam.count_coverage(chrom, chunk_start, chunk_end, read_callback=callback, quality_threshold=0)
        depth = np.asarray(cov[0], dtype=np.uint64)
        for arr in cov[1:]:
            depth += np.asarray(arr, dtype=np.uint64)
        while offset < len(starts0) and int(ends0[offset]) <= chunk_end:
            s = int(starts0[offset]) - chunk_start
            e = int(ends0[offset]) - chunk_start
            values[offset] = float(depth[s:e].sum()) / float(e - s)
            offset += 1
    if offset != len(starts0):
        raise RuntimeError(f"{chrom} coverage ended early: {offset}/{len(starts0)} bins.")
    return values


def robust_linear_fit(x: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    ok = np.isfinite(x) & np.isfinite(y)
    x = x[ok]
    y = y[ok]
    if len(x) < 3:
        return 0.0, float(np.nanmedian(y)) if len(y) else 1.0
    try:
        slope, intercept, _ = prod_fit(x.tolist(), y.tolist())
        return float(slope), float(intercept)
    except Exception:
        slope, intercept = np.polyfit(x, y, 1)
        residual = y - (slope * x + intercept)
        keep = np.abs(residual - np.median(residual)) <= np.quantile(np.abs(residual - np.median(residual)), 0.9)
        slope, intercept = np.polyfit(x[keep], y[keep], 1)
        return float(slope), float(intercept)


def fingerprint(depth_scaled: np.ndarray, chroms: np.ndarray) -> np.ndarray:
    z = np.log2(depth_scaled, where=depth_scaled > 0, out=np.full_like(depth_scaled, np.nan))
    out = z.copy()
    for chrom in np.unique(chroms):
        m = chroms == chrom
        centers = np.nanmedian(out[:, m], axis=1)
        out[:, m] -= centers[:, None]
    return out


def corrcoef_pairwise_ranked(fp: np.ndarray) -> np.ndarray:
    ranked = pd.DataFrame(fp.T).rank(axis=0, na_option="keep").T.to_numpy(dtype=float)
    n = ranked.shape[0]
    sim = np.eye(n, dtype=float)
    for i in range(n):
        for j in range(i + 1, n):
            ok = np.isfinite(ranked[i]) & np.isfinite(ranked[j])
            if ok.sum() < 4 or np.nanstd(ranked[i, ok]) == 0 or np.nanstd(ranked[j, ok]) == 0:
                rho = np.nan
            else:
                rho = float(np.corrcoef(ranked[i, ok], ranked[j, ok])[0, 1])
            sim[i, j] = sim[j, i] = rho
    return np.clip(sim, -1, 1)


def weighted_template(values: np.ndarray, donor_idx: np.ndarray, weights: np.ndarray) -> np.ndarray:
    if len(donor_idx) == 0:
        return np.ones(values.shape[1], dtype=float)
    donor = values[donor_idx].copy()
    center = np.nanmedian(donor, axis=0)
    spread = np.nanmedian(np.abs(donor - center), axis=0)
    limit = 2.5 * np.maximum(1.4826 * spread, 0.02)
    donor = np.clip(donor, center - limit, center + limit)
    w = weights[:, None] * np.isfinite(donor)
    denom = w.sum(axis=0)
    return np.divide(np.nansum(donor * w, axis=0), denom, out=np.full(values.shape[1], np.nan), where=denom > 0)


def apply_positive_expectation(template: np.ndarray, slope: float, intercept: float) -> tuple[np.ndarray, np.ndarray]:
    affine = slope * template + intercept
    expected = affine.copy()
    expected[~np.isfinite(expected) | (expected <= 0)] = np.nan
    return affine, expected


def normal_linear_fit(x: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    ok = np.isfinite(x) & np.isfinite(y)
    x = x[ok]
    y = y[ok]
    if len(x) < 3:
        return 0.0, float(np.nanmedian(y)) if len(y) else 1.0
    x_mean = float(np.mean(x))
    y_mean = float(np.mean(y))
    denom = float(np.sum((x - x_mean) ** 2))
    slope = float(np.sum((x - x_mean) * (y - y_mean)) / denom) if denom else 1.0
    intercept = y_mean - slope * x_mean
    residual = y - (intercept + slope * x)
    cutoff = float(np.quantile(np.abs(residual), 0.9))
    keep = np.abs(residual) <= cutoff
    if int(keep.sum()) >= 3:
        xt = x[keep]
        yt = y[keep]
        x_mean = float(np.mean(xt))
        y_mean = float(np.mean(yt))
        denom = float(np.sum((xt - x_mean) ** 2))
        if denom:
            slope = float(np.sum((xt - x_mean) * (yt - y_mean)) / denom)
            intercept = y_mean - slope * x_mean
    return slope, intercept


def exact_template(values: np.ndarray, weights: np.ndarray) -> tuple[float, float, float, float, np.ndarray]:
    """Match SW20 donor aggregation for one locus.

    Returns template, robust center, robust spread, clipping limit, clipped donor
    values. Empty donor sets follow the SW20 convention of template = 1.
    """
    if len(values) == 0:
        return 1.0, math.nan, math.nan, math.nan, np.asarray([], dtype=float)
    donor = values.astype(float).copy()
    center = float(np.nanmedian(donor))
    spread = float(np.nanmedian(np.abs(donor - center)))
    limit = float(2.5 * max(1.4826 * spread, 0.02))
    clipped = np.clip(donor, center - limit, center + limit)
    finite = np.isfinite(clipped)
    denom = float(np.sum(weights[finite]))
    if denom <= 0:
        return math.nan, center, spread, limit, clipped
    template = float(np.sum(clipped[finite] * weights[finite]) / denom)
    return template, center, spread, limit, clipped


def finite_median(values: pd.Series) -> float:
    vals = pd.to_numeric(values, errors="coerce").to_numpy(dtype=float)
    vals = vals[np.isfinite(vals)]
    return float(np.median(vals)) if len(vals) else math.nan


def safe_ratio(numerator: float, denominator: float) -> float:
    if not np.isfinite(numerator) or not np.isfinite(denominator) or denominator <= 0:
        return math.nan
    return float(numerator / denominator)


def finite(value: object) -> bool:
    try:
        return math.isfinite(float(value))
    except Exception:
        return False


def evidence_band(value: float) -> str:
    if not finite(value):
        return "invalid"
    value = float(value)
    if value <= 0.70:
        return "strong"
    if value <= 0.85:
        return "intermediate"
    return "baseline"


def paired_band_pattern(exact_band: str, canonical_band: str) -> str:
    if "invalid" in {exact_band, canonical_band}:
        return "not_assessable"
    return f"{exact_band}__{canonical_band}"


def gene_evidence_strength(pattern: str) -> str:
    mapping = {
        "strong__strong": "strong_concordant_depression",
        "strong__intermediate": "concordant_depression",
        "intermediate__strong": "concordant_depression",
        "intermediate__intermediate": "concordant_depression",
        "strong__baseline": "mixed_gene_evidence",
        "intermediate__baseline": "mixed_gene_evidence",
        "baseline__strong": "mixed_gene_evidence",
        "baseline__intermediate": "mixed_gene_evidence",
        "baseline__baseline": "no_paired_depression",
        "not_assessable": "not_assessable",
    }
    if pattern not in mapping:
        raise ValueError(f"Unexpected paired band pattern: {pattern}")
    return mapping[pattern]


def measurement_geometry_support(row: pd.Series) -> str:
    if row["reference_status"] != "valid":
        return "invalid_reference"
    if int(row["gene_length"]) < 20_000 or int(row["canonical_n_bins"]) <= 1:
        return "low_geometry_support"
    if int(row["canonical_n_bins"]) <= 2 or int(row["gene_length"]) < 50_000:
        return "moderate_geometry_support"
    return "high_geometry_support"


def measurement_concordance(delta: float) -> str:
    if not finite(delta):
        return "not_assessable"
    delta = abs(float(delta))
    if delta <= 0.10:
        return "concordant"
    if delta <= 0.25:
        return "moderate_difference"
    return "discordant"
