"""Original-template HF smoothing, frozen v2 veto and exact projection."""
from __future__ import annotations

from bisect import bisect_right
from typing import Sequence

import numpy as np
import pandas as pd
from pandas.api.indexers import BaseIndexer

from .hf_geometry import ReferenceBin, assess_reference_windows


def median(x):
    x = np.asarray(x); x = x[np.isfinite(x)]
    return float(np.median(x)) if len(x) else np.nan


def mad(x):
    x = np.asarray(x); x = x[np.isfinite(x)]
    return median(abs(x-median(x)))


class Bounds(BaseIndexer):
    def __init__(self, left, right):
        super().__init__(); self.left=left; self.right=right

    def get_window_bounds(self, num_values=0, min_periods=None, center=None, closed=None, step=None):
        return self.left, self.right


def blocks(mask, start, end):
    ix=np.flatnonzero(mask)
    if not len(ix): return []
    cuts=np.flatnonzero((np.diff(ix)!=1)|(start[ix[1:]]!=end[ix[:-1]]+1))+1
    return np.split(ix,cuts)


def rolling(z, support, start, end, width):
    mid=(start+end)/2
    low=np.full(len(z),np.nan); count=np.zeros(len(z),int)
    span=np.zeros(len(z)); edge=np.zeros(len(z),bool); bid=np.full(len(z),-1,int)
    for k,ix in enumerate(blocks(support,start,end)):
        x=mid[ix]; left=np.searchsorted(x,x-width/2,side='left'); right=np.searchsorted(x,x+width/2,side='right')
        n=right-left; extent=x[right-1]-x[left]
        low[ix]=pd.Series(z[ix]).rolling(Bounds(left,right),min_periods=5).median().to_numpy()
        low[ix[(n<5)|(extent<80000)]]=np.nan
        count[ix]=n;span[ix]=extent;bid[ix]=k
        edge[ix]=(x-width/2<x[0])|(x+width/2>x[-1])
    return low,count,span,edge,bid


def guards(pre, sw, support, start, end):
    mid=(start+end)/2; candidate=np.zeros(len(mid),bool)
    for ix in blocks(support,start,end):
        x=mid[ix]
        ll=np.searchsorted(x,x-200000,side='left');lr=np.searchsorted(x,x-20000,side='right')
        rl=np.searchsorted(x,x+20000,side='left');rr=np.searchsorted(x,x+200000,side='right')
        for y in (pre,sw):
            z=pd.Series(np.log2(y[ix]))
            l=z.rolling(Bounds(ll,lr),min_periods=5).median().to_numpy()
            r=z.rolling(Bounds(rl,rr),min_periods=5).median().to_numpy()
            candidate[ix] |= abs(r-l)>.35
    # Same union of +/-200-kb coordinate guards as the frozen implementation.
    delta=np.zeros(len(mid)+1,int)
    ix=np.flatnonzero(candidate)
    np.add.at(delta,np.searchsorted(mid,mid[ix]-200000,side='left'),1)
    np.add.at(delta,np.searchsorted(mid,mid[ix]+200000,side='right'),-1)
    return candidate,np.cumsum(delta[:-1])>0


def arm_indices(grid, bands):
    start=grid.start_1based.to_numpy();end=grid.end_1based.to_numpy();mid=(start+end)/2
    arms=np.full(len(grid),'centromeric',dtype=object)
    for chrom,group in bands[bands.stain.eq('acen')].groupby('chrom'):
        q=grid.chromosome.eq(chrom).to_numpy()
        arms[q&(mid<=group.start.min())]='p'
        arms[q&(mid>group.end.max())]='q'
    keys=grid.chromosome.to_numpy()+arms
    result={k:np.flatnonzero(keys==k) for k in dict.fromkeys(keys) if not k.endswith('centromeric')}
    return arms,result


VERSION = "2.0.0"


MIN_DONOR_WEIGHT_FRACTION = 0.50


MIN_WINDOW_BINS = 126


NOMINAL_WINDOW_BINS = 251


MAX_ABS_LOG2_CORRECTION = 2.0


MIN_DENOMINATOR, MAX_DENOMINATOR = 0.25, 4.0


FAILURE_REASONS = (
    "nonfinite_HF_denominator", "nonpositive_HF_denominator",
    "nonfinite_weighted_template", "nonpositive_weighted_template",
    "no_selected_donors", "insufficient_valid_donor_weight",
    "fixed_reference_annotation_excluded", "outside_assigned_chromosome_arm",
    "partial_or_noncanonical_bin", "insufficient_reference_window_support",
    "reference_correction_outside_budget",
)


def unsupported_distances(bins: Sequence[ReferenceBin], support: np.ndarray) -> np.ndarray:
    """Distance to nearest unsupported inclusive interval on the same chromosome.

    Include unrepresented coordinate gaps as well as unsupported listed bins.
    No observed unsupported interval -> infinity, not invented neutral coverage.
    Geometry is already validated by the v1 assessor before this function runs.
    """
    result = np.full(len(bins), np.inf)
    grouped = {}
    for i, b in enumerate(bins):
        grouped.setdefault(b.chromosome, []).append(i)
    for ix in grouped.values():
        intervals = []
        previous = None
        for i in ix:
            b = bins[i]
            if previous is not None and b.start_1based > previous.end_1based+1:
                intervals.append((previous.end_1based+1, b.start_1based-1))
            if not support[i]:
                intervals.append((b.start_1based, b.end_1based))
            previous = b
        merged = []
        for lo, hi in intervals:
            if merged and lo <= merged[-1][1]+1:
                merged[-1] = (merged[-1][0], max(hi, merged[-1][1]))
            else:
                merged.append((lo, hi))
        starts = [lo for lo, _ in merged]
        for i in ix:
            mid = (bins[i].start_1based+bins[i].end_1based)/2
            j = bisect_right(starts, mid)
            left = max(0., mid-merged[j-1][1]) if j else np.inf
            right = merged[j][0]-mid if j < len(merged) else np.inf
            result[i] = min(left, right)
    return result


def guard_values(unguarded_hf, reference_bins: Sequence[ReferenceBin], *,
                 donor_ids: Sequence[str], donor_weights, donor_scaled_coverage) -> dict[str, np.ndarray]:
    """Mask saved HF values using only the specified frozen reference criteria.

    HF must be float64 (or Python floats); NaN represents missing values. The
    donor matrix is donor-major, aligned by canonical bin ID by the caller.
    Invalid donor metadata raises instead of guessing donors, weights or masks.
    """
    n, nd = len(reference_bins), len(donor_ids)
    original = np.asarray(unguarded_hf)
    if original.ndim != 1 or len(original) != n or original.dtype != np.dtype("float64"):
        raise ValueError("HF must be an aligned one-dimensional float64 sequence; use NaN for missing")
    weights = np.asarray(donor_weights, dtype="float64")
    if weights.shape != (nd,) or not np.all(np.isfinite(weights) & (weights > 0) & (weights <= 1)):
        raise ValueError("Expected unchanged positive finite rho-squared weights <= 1")
    if len(set(donor_ids)) != nd or any(not isinstance(d, str) or not d for d in donor_ids):
        raise ValueError("Selected donor IDs must be unique nonempty strings")
    matrix = np.asarray(donor_scaled_coverage, dtype="float64")
    if nd == 0 and matrix.size == 0:
        matrix = np.empty((0, n))
    if matrix.shape != (nd, n):
        raise ValueError("Donor-major coverage must match IDs and canonical bin grid")
    # Reuse geometry only. No v1 guard_values call, smoothing, log-median,
    # template aggregation or donor selection occurs here.
    windows = assess_reference_windows(reference_bins)
    count = np.fromiter((w.observed_bins for w in windows), dtype=np.int64, count=n)
    left = np.fromiter((w.left_bins for w in windows), dtype=np.int64, count=n)
    right = np.fromiter((w.right_bins for w in windows), dtype=np.int64, count=n)
    support = np.fromiter((w.reference_bin_supported for w in windows), dtype=bool, count=n)
    span = np.fromiter((w.center_span_bp for w in windows), dtype=float, count=n)
    complete = np.fromiter((w.complete for w in windows), dtype=bool, count=n)
    T = np.array([b.weighted_template for b in reference_bins], dtype=float)
    R = np.array([b.HF_denominator for b in reference_bins], dtype=float)
    finite_donors = np.isfinite(matrix)
    valid = finite_donors & (matrix > 0)
    n_positive = valid.sum(axis=0)
    if nd:
        mass = np.sum(weights[:, None]*valid, axis=0)
        mass_squared = np.sum(weights[:, None]**2*valid, axis=0)
        fraction = mass/np.sum(weights)
        fraction[n_positive == nd] = 1.
        fraction[n_positive == 0] = 0.
        local_effective = np.divide(mass**2, mass_squared, out=np.zeros(n), where=mass_squared > 0)
        effective = np.sum(weights)**2/np.sum(weights**2)
    else:
        fraction, local_effective, effective = np.full(n, np.nan), np.zeros(n), 0.
    finite_R, finite_T = np.isfinite(R), np.isfinite(T)
    positive_R = finite_R & (R > 0)
    log2_correction = np.full(n, np.nan)
    multiplier = np.full(n, np.nan)
    log2_correction[positive_R] = -np.log2(R[positive_R])
    with np.errstate(over="ignore"):
        multiplier[positive_R] = 1/R[positive_R]
    # Direct power-of-two bounds reject even adjacent floats outside the budget
    # where a rounded log2 could equal +/-2. No correction is clipped.
    outside_budget = positive_R & ((R < MIN_DENOMINATOR) | (R > MAX_DENOMINATOR))
    conditions = (
        ~finite_R, finite_R & (R <= 0), ~finite_T, finite_T & (T <= 0),
        np.full(n, nd == 0), (fraction < MIN_DONOR_WEIGHT_FRACTION) if nd else np.zeros(n, dtype=bool),
        np.array([b.fixed_excluded for b in reference_bins]),
        np.array([b.arm not in ("p", "q") for b in reference_bins]),
        np.array([b.end_1based-b.start_1based+1 != 20000 for b in reference_bins]),
        count < MIN_WINDOW_BINS, outside_budget,
    )
    codes = np.zeros(n, dtype=np.uint16)
    for bit, condition in enumerate(conditions):
        codes[condition] |= np.uint16(1 << bit)
    passed = codes == 0
    reasons = {code: ";".join(reason for bit, reason in enumerate(FAILURE_REASONS) if int(code) & (1 << bit))
               for code in np.unique(codes)}
    guarded = original.copy()
    guarded[~passed] = np.nan
    signed_asymmetry = np.divide(right-left, right+left, out=np.full(n, np.nan), where=(right+left) > 0)
    state = "zero_donor_fallback" if not nd else "one_donor_limited" if nd == 1 else "multiple_donors"
    return {
        "guardrail_version": np.full(n, VERSION),
        "SW20_HF_unguarded": original.copy(), "SW20_HF_v2": guarded,
        "reference_reliable": passed, "reference_status": np.where(passed, "pass", "veto"),
        "failure_reasons": np.array([reasons[code] for code in codes], dtype=object),
        "input_hf_status": np.where(np.isnan(original), "missing", np.where(np.isfinite(original), "finite", "nonfinite")),
        "measurement_available": passed & np.isfinite(original),
        "donor_state": np.full(n, state), "n_selected_donors": np.full(n, nd),
        "n_finite_donors": finite_donors.sum(axis=0), "n_positive_finite_donors": n_positive,
        "valid_donor_weight_fraction": fraction, "effective_selected_donors": np.full(n, effective),
        "effective_contributing_donors": local_effective,
        "weighted_template": T, "HF_denominator": R,
        "reference_log2_correction": log2_correction, "reference_multiplier": multiplier,
        "reference_bin_supported": support, "reference_window_bins": count,
        "reference_window_support_fraction": count/NOMINAL_WINDOW_BINS,
        "reference_window_left_bins": left, "reference_window_right_bins": right,
        "reference_window_signed_asymmetry": signed_asymmetry,
        "reference_window_absolute_asymmetry": np.abs(signed_asymmetry),
        "reference_window_center_span_bp": span, "reference_window_complete": complete,
        "distance_to_reference_unsupported_bp": unsupported_distances(reference_bins, support),
    }


def project(scaled_gene,overlap_bp,denominators,reference_pass,gene_length):
    """Return (R_gene, exact_ratio, status). Zero observed gene depth is valid."""
    lengths=np.asarray(overlap_bp,dtype=np.int64)
    R=np.asarray(denominators,dtype=np.float64)
    accepted=np.asarray(reference_pass,dtype=bool)
    if lengths.ndim!=1 or not len(lengths) or R.shape!=lengths.shape or accepted.shape!=lengths.shape:
        raise ValueError('Aligned nonempty gene/bin intersections are required')
    if (lengths<=0).any() or lengths.sum()!=gene_length:
        raise ValueError('Intersections must cover the complete gene exactly')
    if not np.isfinite(scaled_gene) or scaled_gene<0:
        return np.nan,np.nan,'invalid_exact_gene_numerator'
    if not accepted.all():
        return np.nan,np.nan,'incomplete_v2_reference'
    if not (np.isfinite(R)&(R>0)).all():
        return np.nan,np.nan,'invalid_saved_reference_denominator'
    projected=float(np.dot(lengths.astype(float),R)/gene_length)
    return projected,float(scaled_gene/projected),'complete'


NOISE_COLUMNS = ["sample_id", "method", "scope", "n_original_noise_bins", "n_noise_bins",
                 "noise_mask_sha256", "local_residual_sigma_log2", "noise_reduction_vs_PRE"]


def matched_noise(sample_id, grid, arm_indices, control, native_scope, support, pre, sw, original, guarded):
    """Replay the original guard and compare only complete v2-passing native windows."""
    import hashlib

    start, end = grid.start_1based.to_numpy(), grid.end_1based.to_numpy()
    series = {"PRE": pre, "SW20": sw, "SW20+HF": original}
    common = support & np.isfinite(original) & (original > 0)
    accepted = np.isfinite(guarded) & (guarded > 0)
    residuals = {key: np.full(len(grid), np.nan) for key in series}
    complete = np.zeros(len(grid), dtype=bool)
    for arm in arm_indices.values():
        indices = arm[native_scope[arm]]
        a, b = start[indices], end[indices]
        if not len(indices):
            continue
        core = common[indices]
        _, edge_guard = guards(pre[indices], sw[indices], core, a, b)
        for block in blocks(np.ones(len(indices), dtype=bool), a, b):
            j = indices[block]
            valid = core[block] & ~edge_guard[block]
            complete[j] = pd.Series(valid & accepted[j]).rolling(11, center=True, min_periods=11).sum().eq(11)
            for key, values in series.items():
                z = pd.Series(np.log2(np.where(valid, values[j], np.nan)))
                residuals[key][j] = (z - z.rolling(11, center=True, min_periods=11).median()).to_numpy()
    old_mask = control & np.logical_and.reduce([np.isfinite(v) for v in residuals.values()])
    mask = old_mask & complete
    mask_hash = hashlib.sha256("\n".join(grid.bin_id[mask]).encode()).hexdigest()
    sigma = {key: 1.4826*mad(residual[mask]) for key, residual in residuals.items()}
    baseline = sigma["PRE"]
    return [{"sample_id": sample_id, "method": key,
             "scope": "native_PRE_chr3_9_17_22_fixed_guards_complete_v2_windows",
             "n_original_noise_bins": int(old_mask.sum()), "n_noise_bins": int(mask.sum()),
             "noise_mask_sha256": mask_hash, "local_residual_sigma_log2": value,
             "noise_reduction_vs_PRE": 1-value/baseline if baseline > 0 else np.nan}
            for key, value in sigma.items()]
