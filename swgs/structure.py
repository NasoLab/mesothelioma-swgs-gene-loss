"""Assess route-matched measured intervals against frozen footprints and S8 features."""
import argparse
from collections import defaultdict
import csv
import hashlib
from pathlib import Path
from statistics import median

import numpy as np
import pandas as pd

from .context import BIN, ROUTE
from .context_core import eligible
from .interval_annotation import Evidence, bases, intersect, union, read_gtf, fmt
from .prepare import ROOT, check

GTF = "d6e6fe0515c95b2a8cd36a853c1989cee9115c736c60237c56ae92b9daaaf7c4"


def select_transcripts(annotations):
    main, appris, clinical = {}, {}, {}
    for gene, txs in annotations.items():
        defaults = [t for t in txs if "MANE_Select" in t.tags]
        assert len(defaults) == 1
        main[gene] = defaults[0]
        appris[gene] = [t for t in txs if any(tag.startswith("appris_principal_") for tag in t.tags)]
        clinical[gene] = [t for t in txs if "MANE_Plus_Clinical" in t.tags]
    assert main["CDKN2A"].name == "CDKN2A-201"
    assert [t.name for t in clinical["CDKN2A"]] == ["CDKN2A-214"]
    return main, appris, clinical


def covered_bins(rows):
    return union((s, e) for s, e, _ in rows)


def focal(name, span, rows, profile):
    observed = covered_bins(rows)
    return Evidence(name, span, observed, intersect((span,), observed), profile, "bounded geometry")


def broad(name, span, rows, profile, cutoff, measured_bp, assess_outside, tile_bp=1_000_000, origin=0):
    # Use the archived absolute cutoff and bounds. Project observed low fine bins
    # only within directly supported archived-scale tiles. The profile is unchanged.
    tiles = defaultdict(list)
    for start, end, ratio in rows:
        if span[0] <= start and end <= span[1]:
            tile_start = (start-origin) // tile_bp * tile_bp + origin
            tiles[tile_start].append((start, end, ratio))
    kept = {tile for tile, fine in tiles.items()
            if len(fine) >= .60 * tile_bp/BIN and 0 < median(r for _, _, r in fine) <= cutoff}
    assert len(kept) * tile_bp == measured_bp, (name, span, len(kept), measured_bp)
    low = covered_bins([r for tile in kept for r in tiles[tile] if r[2] <= cutoff])
    return Evidence(name, span, covered_bins(rows), low, profile, "regional measured low bins", assess_outside)


def closed(first, last):
    """Convert a 1-based closed interval into a half-open interval."""
    if first < 1 or last < first:
        raise ValueError("Invalid closed interval")
    return first - 1, last


def records(name):
    path = ROOT / name
    check(name, path.read_bytes())
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t" if name.endswith(".tsv") else ","))


def models(gtf=None):
    frozen = {r["gene"]: closed(int(r["start_1based"]), int(r["end_1based"])) for r in records("genes.csv")}
    genes = {r["gene"]: r for r in records("structural_genes.tsv")}
    coding = defaultdict(dict)
    for row in records("S8_coding_exons.tsv"):
        key = (row["gene"], row["transcript_id"], row["product_or_gene"], row["selection"])
        segment = closed(int(row["CDS_start_1based"]), int(row["CDS_end_inclusive"]))
        assert segment == (int(row["CDS_start_0based"]), int(row["CDS_end_exclusive"]))
        coding[key][int(row["gtf_exon_number"])] = (segment,)
    if gtf:
        with gtf.open("rb") as handle:
            if hashlib.file_digest(handle, "sha256").hexdigest() != GTF:
                raise ValueError("Expected the compressed GENCODE v49 GTF")
        annotation, txs = read_gtf(gtf, genes)
        principal, _, clinical = select_transcripts(txs)
        for (gene, tid, product, selection), parts in coding.items():
            tx = principal[gene] if selection == "MANE Select" else clinical[gene][0]
            assert tx.transcript_id == tid and tx.coding_exons == parts
            assert fmt(annotation[gene].span) == genes[gene]["v49_1based_inclusive"]
            assert annotation[gene].gene_id == genes[gene]["gene_id"]
    return frozen, genes, coding


def annotate(model, sample, gene, route, evidence):
    frozen, genes, coding = model
    v49 = closed(*map(int, genes[gene]["v49_1based_inclusive"].split("-")))
    if evidence.profile != ROUTE[route]:
        evidence = Evidence("unresolved", (), (), (), evidence.profile, "profile mismatch", False)
    base = dict(sample_id=sample, gene=gene, route=route, profile=evidence.profile, mode=evidence.mode)
    for name, span in [("frozen", frozen[gene]), ("v49", v49)]:
        base.update({name+"_"+k: v for k, v in evidence.measure((span,)).items()})
    for (symbol, tid, product, selection), parts in coding.items():
        if symbol != gene:
            continue
        cds = union(s for exon in parts.values() for s in exon)
        states = [evidence.measure(exon)["state"] for exon in parts.values()]
        yield base | dict(transcript_id=tid, product=product, selection=selection,
                          coding_exons_involved=states.count("INVOLVED"),
                          coding_exons_uncertain=states.count("UNCERTAIN"),
                          coding_exons_total=len(states)) | {
                              "CDS_"+k: v for k, v in evidence.measure(cds).items()}


def parse_intervals(text):
    if not text:
        return ()
    spans = []
    for token in text.split(";"):
        start, end = map(int, token.split("-"))
        if start < 0 or end <= start:
            raise ValueError("Expected nonempty 0-based half-open intervals")
        spans.append((start, end))
    return union(spans)


def from_intervals(path):
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            span = parse_intervals(row["envelope"])
            seen = parse_intervals(row["observed"])
            low = parse_intervals(row["support"])
            if (len(span) > 1 or intersect(span, low) != low or intersect(seen, low) != low
                    or row["bounded"] not in {"true", "false"}):
                raise ValueError("Support must lie within observed bases and one envelope")
            yield row["sample_id"], row["gene"], row["route"], Evidence(
                "supplied", span[0] if span else (), seen, low, row["profile"],
                "measured" if span else "unresolved", row["bounded"] == "true")


def from_run(folder, mask):
    check("excluded_intervals.tsv", mask.read_bytes())
    fixed = pd.read_csv(mask, sep="\t")
    masks = {c: (rows.start_0based.to_numpy(), np.maximum.accumulate(rows.end.to_numpy()))
             for c, rows in fixed.sort_values("start_0based").groupby("chrom")}
    contexts = pd.read_csv(folder / "genomic_context.csv", float_precision="round_trip", dtype={"sample_id":str})
    for sample, group in contexts.groupby("sample_id", sort=False):
        if not sample or any(c in sample for c in "/\\"):
            raise ValueError("Invalid sample ID")
        data = pd.read_csv(folder / "profiles" / (sample+".csv.gz"), float_precision="round_trip")
        data["start"] = data.start_1based - 1
        data["end"] = data.end_1based
        for r in group.itertuples():
            field = r.profile
            if r.category == "Indeterminate":
                ev = Evidence("primary", (), (), (), field, "unresolved", False)
            else:
                fine = data[data.chromosome.eq(r.chromosome) & data.end.sub(data.start).eq(BIN)]
                ok = eligible(r.chromosome, fine.start, fine.end, masks)
                valid = ok & np.isfinite(fine[field]) & fine[field].ge(0)
                bins = list(fine.loc[valid, ["start", "end", field]].itertuples(index=False, name=None))
                span = int(r.start), int(r.end)
                bounded = r.boundary_confidence == "Bounded at bin resolution"
                if r.scale == "Broad":
                    ev = broad("primary", span, bins, field, r.cutoff_ratio, int(r.measured_bp),
                               bounded, int(r.tile_bp), int(r.origin_bp))
                elif r.scale == "20 kb":
                    ev = focal("primary", span, bins, field)
                else:
                    raise ValueError("Unknown context scale")
            yield sample, r.gene, r.route, ev


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--run", type=Path)
    inputs.add_argument("--intervals", type=Path)
    parser.add_argument("--mask", type=Path, default=Path("reference-data/prepared/excluded_intervals.tsv"))
    parser.add_argument("--verify-gtf", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    model = models(args.verify_gtf)
    items = from_run(args.run, args.mask) if args.run else from_intervals(args.intervals)
    output = [result for item in items for result in annotate(model, *item)]
    columns = list(next(annotate(model, "", "MTAP", "SW20_primary", Evidence("", (), (), (), "SW20", ""))))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(output, columns=columns).to_csv(args.output, mode="x", index=False, na_rep="NA")


if __name__ == "__main__":
    main()
