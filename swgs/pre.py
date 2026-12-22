"""Historical PRE coverage and linear-fit primitives."""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
import math
import statistics

import numpy as np
import pysam


DEFAULT_REGIONS = {
    "hg38": {
        "mtap": ("9", 21793027, 21941257),
        "cdkn2a": ("9", 21967751, 21994490),
        "bap1": ("3", 52401008, 52410008),
        "nf2": ("22", 29603556, 29698600),
        "tp53": ("17", 7668421, 7687490),
        "setd2": ("3", 47016436, 47164840),
    },
}


GENE_ORDER = ("mtap", "cdkn2a", "bap1", "nf2", "tp53", "setd2")


@dataclass(frozen=True)
class Region:
    name: str
    chrom: str
    start: int
    end: int
    region_set: str = ""

    @property
    def length(self) -> int:
        return self.end - self.start

    def overlaps(self, other: "Region") -> bool:
        return self.chrom == other.chrom and self.start < other.end and other.start < self.end


def target_gene_names() -> tuple[str, ...]:
    return GENE_ORDER


def render_chrom(chrom: str, chrom_prefix: str) -> str:
    if chrom_prefix == "chr":
        return chrom if chrom.startswith("chr") else f"chr{chrom}"
    return chrom.removeprefix("chr")


def build_target_regions(reference_build: str, chrom_prefix: str, locus_padding: int) -> dict[str, Region]:
    defaults = DEFAULT_REGIONS[reference_build]
    regions: dict[str, Region] = {}
    for gene_name in GENE_ORDER:
        chrom, start, end = defaults[gene_name]
        regions[gene_name] = Region(gene_name, render_chrom(chrom, chrom_prefix), start, end, "target")
    start = max(0, min(regions["mtap"].start, regions["cdkn2a"].start) - locus_padding)
    end = max(regions["mtap"].end, regions["cdkn2a"].end) + locus_padding
    regions["combined"] = Region("combined", regions["mtap"].chrom, start, end, "target")
    core_start = min(regions["mtap"].start, regions["cdkn2a"].start)
    core_end = max(regions["mtap"].end, regions["cdkn2a"].end)
    regions["combined_core"] = Region("combined_core", regions["mtap"].chrom, core_start, core_end, "target")
    return regions


def target_genes_by_chrom(regions: dict[str, Region]) -> dict[str, list[str]]:
    grouped: dict[str, list[str]] = defaultdict(list)
    for gene_name in target_gene_names():
        grouped[regions[gene_name].chrom].append(gene_name)
    return {chrom: sorted(gene_names, key=lambda name: regions[name].start) for chrom, gene_names in grouped.items()}


def build_query_regions_by_chrom(regions: dict[str, Region], locus_padding: int) -> dict[str, Region]:
    grouped = target_genes_by_chrom(regions)
    out: dict[str, Region] = {}
    for chrom, gene_names in grouped.items():
        start = max(0, min(regions[gene_name].start for gene_name in gene_names) - locus_padding)
        end = max(regions[gene_name].end for gene_name in gene_names) + locus_padding
        out[chrom] = Region(f"{chrom}_query_window", chrom, start, end, "target")
    return out


def overlaps_any(intervals: list[tuple[int, int]], start: int, end: int) -> bool:
    for left, right in intervals:
        if right <= start:
            continue
        if left >= end:
            break
        return True
    return False


def autosomes_for_prefix(chrom_prefix: str) -> list[str]:
    return [render_chrom(str(index), chrom_prefix) for index in range(1, 23)]


def build_reference_windows(
    bam: pysam.AlignmentFile,
    chrom_prefix: str,
    blacklist: dict[str, list[tuple[int, int]]],
    regions: dict[str, Region],
    windows_per_autosome: int,
    end_margin: int,
    coverage_bin_size: int,
) -> list[Region]:
    specs = [(f"{gene_name}_like", regions[gene_name].length) for gene_name in GENE_ORDER]
    specs.append(("combined_like", regions["combined_core"].length))
    specs.append(("target_bin_like", coverage_bin_size))
    ref_lengths = {name: length for name, length in zip(bam.references, bam.lengths)}
    out: list[Region] = []
    target_interval = regions["combined"]
    for set_name, window_length in specs:
        for chrom in autosomes_for_prefix(chrom_prefix):
            chrom_len = ref_lengths.get(chrom)
            if chrom_len is None:
                continue
            usable_start = end_margin
            usable_end = chrom_len - end_margin
            if usable_end - usable_start < window_length * 2:
                continue
            stride = max(1, (usable_end - usable_start - window_length) // (windows_per_autosome + 1))
            added = 0
            attempts = 0
            cursor = usable_start + stride
            while added < windows_per_autosome and attempts < windows_per_autosome * 20:
                start = min(cursor, usable_end - window_length)
                end = start + window_length
                attempts += 1
                cursor += stride
                if chrom == target_interval.chrom and start < target_interval.end and target_interval.start < end:
                    continue
                if overlaps_any(blacklist.get(chrom, []), start, end):
                    continue
                out.append(Region(f"{set_name}_{chrom}_{start + 1}_{end}", chrom, start, end, set_name))
                added += 1
    return out


def build_genomewide_bins(
    bam: pysam.AlignmentFile,
    chrom_prefix: str,
    bin_size: int,
    blacklist: dict[str, list[tuple[int, int]]],
    excluded_regions: list[Region],
    end_margin: int,
) -> list[Region]:
    bins: list[Region] = []
    idx = 0
    for chrom in autosomes_for_prefix(chrom_prefix):
        chrom_len = bam.get_reference_length(chrom)
        start = max(0, end_margin)
        end = max(start, chrom_len - end_margin)
        for bin_start in range(start, end, bin_size):
            bin_end = min(end, bin_start + bin_size)
            if bin_end - bin_start < max(1, bin_size // 2):
                continue
            if overlaps_any(blacklist.get(chrom, []), bin_start, bin_end):
                continue
            bin_region = Region(f"genome_bin_{idx:05d}", chrom, bin_start, bin_end, "genome_fit_bin")
            if any(bin_region.overlaps(region) for region in excluded_regions):
                continue
            bins.append(bin_region)
            idx += 1
    return bins


def build_gene_profile_bins(
    bam: pysam.AlignmentFile,
    target_region: Region,
    bin_size: int,
    padding: int,
) -> list[Region]:
    chrom_len = bam.get_reference_length(target_region.chrom)
    start = max(0, target_region.start - padding)
    end = min(chrom_len, target_region.end + padding)
    bins: list[Region] = []
    idx = 0
    for bin_start in range(start, end, bin_size):
        bin_end = min(end, bin_start + bin_size)
        bins.append(Region(f"{target_region.name}_bin_{idx:05d}", target_region.chrom, bin_start, bin_end, "gene_profile_bin"))
        idx += 1
    return bins


def read_passes_basic_filters(read: pysam.AlignedSegment, mapq_min: int, include_supplementary: bool) -> bool:
    """Apply the common analysis filter for coverage and read-pair evidence.

    `count_coverage` does not inherit the explicit filters used by the
    read-pair loop, so its callback must use this predicate as well.
    """
    if read.is_unmapped or read.is_secondary or read.is_duplicate or read.is_qcfail:
        return False
    if not include_supplementary and read.is_supplementary:
        return False
    return read.mapping_quality >= mapq_min


def region_mean_coverage(
    bam: pysam.AlignmentFile,
    region: Region,
    mapq_min: int,
    coverage_caches=None,
) -> float:
    if coverage_caches:
        for cache in coverage_caches:
            if cache.contains(region):
                return cache.mean_coverage(region)

    def callback(read: pysam.AlignedSegment) -> bool:
        return read_passes_basic_filters(read, mapq_min, include_supplementary=False)

    cov = bam.count_coverage(region.chrom, region.start, region.end, read_callback=callback, quality_threshold=0)
    total = sum(int(np.asarray(base_counts).sum(dtype=np.uint64)) for base_counts in cov)
    return total / float(region.length) if region.length else math.nan


def quantile(values: list[float], q: float) -> float:
    finite = sorted(value for value in values if not math.isnan(value))
    if not finite:
        return math.nan
    if len(finite) == 1:
        return finite[0]
    rank = max(0.0, min(q, 1.0)) * (len(finite) - 1)
    lower = int(math.floor(rank))
    upper = int(math.ceil(rank))
    if lower == upper:
        return finite[lower]
    weight = rank - lower
    return finite[lower] * (1.0 - weight) + finite[upper] * weight


def region_set_for_target(target_name: str, available_sets: set[str]) -> str:
    preferred = f"{target_name.lower()}_like"
    if preferred in available_sets:
        return preferred
    if target_name.lower() in GENE_ORDER and "combined_like" in available_sets:
        return "combined_like"
    if target_name == "combined_core" and "combined_like" in available_sets:
        return "combined_like"
    if "target_bin_like" in available_sets:
        return "target_bin_like"
    return sorted(available_sets)[0]


def robust_linear_fit(xs: list[float], ys: list[float]) -> tuple[float, float, float]:
    pairs = [(x, y) for x, y in zip(xs, ys) if math.isfinite(x) and math.isfinite(y)]
    if len(pairs) < 3:
        return 1.0, 0.0, math.nan
    x_vals = [item[0] for item in pairs]
    y_vals = [item[1] for item in pairs]
    x_mean = statistics.mean(x_vals)
    y_mean = statistics.mean(y_vals)
    denom = sum((x - x_mean) ** 2 for x in x_vals)
    slope = sum((x - x_mean) * (y - y_mean) for x, y in pairs) / denom if denom else 1.0
    intercept = y_mean - slope * x_mean
    residuals = [y - (intercept + slope * x) for x, y in pairs]
    cutoff = quantile([abs(residual) for residual in residuals], 0.9)
    trimmed = [(x, y) for (x, y), residual in zip(pairs, residuals) if abs(residual) <= cutoff]
    if len(trimmed) >= 3:
        x_vals = [item[0] for item in trimmed]
        y_vals = [item[1] for item in trimmed]
        x_mean = statistics.mean(x_vals)
        y_mean = statistics.mean(y_vals)
        denom = sum((x - x_mean) ** 2 for x in x_vals)
        slope = sum((x - x_mean) * (y - y_mean) for x, y in trimmed) / denom if denom else slope
        intercept = y_mean - slope * x_mean
        residuals = [y - (intercept + slope * x) for x, y in trimmed]
    residual_mad = statistics.median(abs(residual) for residual in residuals) if residuals else math.nan
    return slope, intercept, residual_mad
