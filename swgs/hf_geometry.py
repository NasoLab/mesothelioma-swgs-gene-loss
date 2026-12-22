"""Frozen v1 reference-window geometry used by the v2 guardrail."""
from __future__ import annotations

from bisect import bisect_left, bisect_right
from dataclasses import dataclass
import math
from typing import Sequence


BIN_BP = 20_000


WINDOW_BP = 5_000_000


FLANK_BINS = WINDOW_BP // (2 * BIN_BP)


COMPLETE_WINDOW_BINS = 2 * FLANK_BINS + 1


@dataclass(frozen=True)
class ReferenceBin:
    """hg38, 1-based inclusive coordinates; fixed mask is NOT a target QC mask.

    fixed_excluded is the OR of frozen blacklist/acen/gvar/stalk/n_run.
    weighted_template and HF_denominator are the original saved T and R. In
    particular, R is not recomputed using the separate support assessment below.
    """

    chromosome: str
    start_1based: int
    end_1based: int
    arm: str
    fixed_excluded: bool
    weighted_template: float
    HF_denominator: float


@dataclass(frozen=True)
class ReferenceWindow:
    reference_bin_supported: bool
    observed_bins: int
    left_bins: int
    right_bins: int
    center_span_bp: float
    complete: bool


def _positive_finite(value: float) -> bool:
    return math.isfinite(value) and value > 0


def assess_reference_windows(bins: Sequence[ReferenceBin]) -> tuple[ReferenceWindow, ...]:
    """Assess reference support only; do not smooth, interpolate or recompute L/R.

    A block ends at an unsupported bin, coordinate gap, arm or chromosome change.
    Midpoints are represented in doubled base-pair units to avoid rounding.
    Saved initial_support/common_support/QC_mask/counts are deliberately absent.
    """
    seen_chromosomes: set[str] = set()
    previous = None
    for b in bins:
        if not b.chromosome or b.start_1based < 1 or b.end_1based < b.start_1based:
            raise ValueError("Invalid genomic coordinates")
        if type(b.start_1based) is not int or type(b.end_1based) is not int:
            raise ValueError("Coordinates must be integer base pairs")
        if b.arm not in ("p", "q", "centromeric"):
            raise ValueError("Arm must come from the frozen p/q/centromeric assignment")
        if type(b.fixed_excluded) is not bool:
            raise ValueError("Fixed annotation availability must be an explicit boolean")
        if previous is None or b.chromosome != previous.chromosome:
            if b.chromosome in seen_chromosomes:
                raise ValueError("Chromosome groups must be contiguous")
            seen_chromosomes.add(b.chromosome)
        elif b.start_1based <= previous.end_1based:
            raise ValueError("Bins must be sorted and non-overlapping")
        previous = b

    supported = [not b.fixed_excluded and b.arm in ("p", "q")
                 and b.end_1based - b.start_1based + 1 == BIN_BP
                 and _positive_finite(b.weighted_template) for b in bins]
    result = [ReferenceWindow(False, 0, 0, 0, 0.0, False) for _ in bins]

    def finish(indices: list[int]) -> None:
        mids2 = [bins[i].start_1based + bins[i].end_1based for i in indices]
        for j, i in enumerate(indices):
            lo = bisect_left(mids2, mids2[j] - WINDOW_BP)
            hi = bisect_right(mids2, mids2[j] + WINDOW_BP)
            n, left, right = hi - lo, j - lo, hi - j - 1
            span = (mids2[hi - 1] - mids2[lo]) / 2
            complete = (n == COMPLETE_WINDOW_BINS and left == FLANK_BINS
                        and right == FLANK_BINS and span == WINDOW_BP)
            result[i] = ReferenceWindow(True, n, left, right, span, complete)

    block: list[int] = []
    for i, b in enumerate(bins):
        adjacent = bool(block) and (
            b.chromosome == bins[block[-1]].chromosome
            and b.arm == bins[block[-1]].arm
            and b.start_1based == bins[block[-1]].end_1based + 1)
        if block and (not supported[i] or not adjacent):
            finish(block)
            block = []
        if supported[i]:
            block.append(i)
    if block:
        finish(block)
    return tuple(result)
