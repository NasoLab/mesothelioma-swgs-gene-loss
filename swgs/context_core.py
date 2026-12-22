"""Interval and local evidence definitions used by genomic-context refinement."""

import numpy as np
import pandas as pd

PID = "sample_id"
MS = 1_000_000


def eligible(chrom, start, end, masks):
    left, right = masks[chrom]
    if not len(left):
        return np.ones(len(start), dtype=bool)
    idx = np.searchsorted(left, end, side="left") - 1
    return (idx < 0) | (right[np.maximum(idx, 0)] <= start)


def interval_runs(frame, support, gap=0):
    """Return groups of directly supported bins with bounded gaps."""
    sub = frame.loc[support].copy()
    block = sub.start.sub(sub.end.shift()).gt(gap).cumsum()
    return [run for _, run in sub.groupby(block)]


def overlap(start, end, a, b):
    return np.maximum(0, np.minimum(end, b) - np.maximum(start, a))


def fine_evidence(frame, field, a, b, nearby_genes, cutoff, focal_max):
    if frame.empty:
        return {}
    frame = frame.sort_values("start")
    valid = frame.eligible & frame[field].ge(0)
    near = frame.end.gt(a-3*MS) & frame.start.lt(b+3*MS)
    no_gene = np.asarray(valid.copy())
    for x, y in nearby_genes:
        no_gene &= overlap(frame.start.to_numpy(), frame.end.to_numpy(), x-20000, y+20000) == 0
    left = frame.loc[no_gene & frame.start.ge(a-2*MS) & frame.end.le(a-500000), field]
    right = frame.loc[no_gene & frame.start.ge(b+500000) & frame.end.le(b+2*MS), field]
    hits = overlap(frame.start, frame.end, a, b)
    gene = pd.Series(hits > 0, index=frame.index)
    gene_bp = int(hits[valid].sum())
    summary = dict(gene_bin_median=frame.loc[valid & gene, field].median(),
                   gene_bins=int((valid & gene).sum()), gene_covered_fraction=gene_bp/(b-a),
                   left_flank_median=left.median(), right_flank_median=right.median(),
                   gene_run_bp=0, category="")
    if min(len(left), len(right)) < 25 or gene_bp == 0:
        return summary
    baseline = min(left.median(), right.median())
    if baseline <= 0 or not np.isfinite(baseline):
        return summary
    # Within-flank adjacent-bin differences estimate typical fine-scale variation.
    lo = no_gene & frame.start.ge(a-2*MS) & frame.end.le(a-500000)
    hi = no_gene & frame.start.ge(b+500000) & frame.end.le(b+2*MS)
    diff = []
    for side in (lo, hi):
        v = frame.loc[side & frame[field].gt(0)]
        d = np.log2(v[field]).diff()[v.start.eq(v.end.shift())]
        diff.extend(d.dropna())
    if len(diff) < 10:
        return summary
    differences = np.asarray(diff)
    noise = 1.4826 * np.median(np.abs(differences - np.median(differences))) / np.sqrt(2)
    contrast = max(cutoff, 1.5 * noise)
    level = baseline * 2 ** -contrast
    local_low = valid & near & frame[field].le(level)
    runs = [run for run in interval_runs(frame, local_low)
            if overlap(run.start.iloc[0], run.end.iloc[-1], a, b) > 0]
    summary.update(local_baseline=baseline, flank_noise_log2=noise, contrast_cutoff_log2=contrast)
    if not runs:
        return summary
    run = max(runs, key=lambda r: (overlap(r.start.iloc[0], r.end.iloc[-1], a, b), len(r)))
    start, end = int(run.start.iloc[0]), int(run.end.iloc[-1])
    support = int(overlap(start, end, a, b))
    recovered = []
    for edge, side in [(start, "left"), (end, "right")]:
        other = frame.end.le(edge) & frame.start.ge(edge-200000) if side == "left" else (
            frame.start.ge(edge) & frame.end.le(edge+200000))
        pts = frame.loc[valid & other, field]
        recovered.append(len(pts) >= 5 and pts.median() > level)
    cat = ""
    if len(run) >= 2 and end-start >= 40_000 and support >= 0.25 * (b-a) and all(recovered):
        cat = "Focal" if end-start <= focal_max else "Regional"
    summary.update(start=start, end=end, gene_run_bp=end-start,
                   gene_overlap_fraction=support/(b-a), run_bins=len(run), local_recovery_both=all(recovered),
                   level_ratio=run[field].median()/baseline, category=cat,
                   transition=bool((a < start < b) or (a < end < b)
                                   or min(abs(a-start), abs(end-b)) <= 20000))
    return summary
