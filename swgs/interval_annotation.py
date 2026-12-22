"""GENCODE v49 feature geometry. All internal intervals are 0-based, end-exclusive."""

from collections import defaultdict
from dataclasses import dataclass
from functools import cached_property
import gzip
import re


def union(intervals):
    result = []
    for start, end in sorted(intervals):
        if start >= end:
            continue
        if result and start <= result[-1][1]:
            start, previous_end = result.pop()
            end = max(end, previous_end)
        result.append((start, end))
    return tuple(result)


def intersect(a, b):
    result = []
    i = j = 0
    while i < len(a) and j < len(b):
        start = max(a[i][0], b[j][0])
        end = min(a[i][1], b[j][1])
        if start < end:
            result.append((start, end))
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return tuple(result)


def bases(intervals):
    return sum(end-start for start, end in intervals)


def fmt(span):
    return f"{span[0]+1}-{span[1]}"


def intervals_text(spans):
    return ";".join(f"{start}-{end}" for start, end in spans)


def percent(numerator, denominator):
    return round(numerator * 100 / denominator, 6) if numerator is not None and denominator else None


@dataclass(frozen=True)
class Gene:
    name: str
    gene_id: str
    chrom: str
    span: tuple
    strand: str


@dataclass
class Transcript:
    gene: str
    name: str
    transcript_id: str
    span: tuple
    strand: str
    biotype: str
    tags: tuple
    records: dict

    @cached_property
    def cds(self):
        return union(span for _, span in self.records["CDS"])

    @cached_property
    def exons(self):
        return dict(sorted(self.records["exon"]))

    @cached_property
    def coding_exons(self):
        return {n: union(s for k, s in self.records["CDS"] if n == k)
                for n in sorted({n for n, _ in self.records["CDS"]})}

    @cached_property
    def ends(self):
        lo, hi = self.span
        return (lo, hi-1) if self.strand == "+" else (hi-1, lo)

    @cached_property
    def window(self):
        tss = self.ends[0]
        return (tss-2000, tss+501) if self.strand == "+" else (tss-500, tss+2001)

    @cached_property
    def utrs(self):
        if not self.cds:
            return (), ()
        stops = union(span for _, span in self.records["stop_codon"])
        coding = union(self.cds + stops)
        raw = union(span for _, span in self.records["UTR"])
        low = intersect(raw, ((self.span[0], coding[0][0]),))
        high = intersect(raw, ((coding[-1][1], self.span[1]),))
        assert bases(low + high) + bases(intersect(raw, stops)) == bases(raw), self.name
        return (low, high) if self.strand == "+" else (high, low)

    @cached_property
    def features(self):
        tss, tes = self.ends
        first, last = (list(self.coding_exons)[i] for i in (0, -1)) if self.cds else (None, None)
        return {
            "transcript_span": (self.span,), "CDS": self.cds,
            "UTR5": self.utrs[0], "UTR3": self.utrs[1],
            "first_coding_exon": (self.exons[first],) if self.cds else (),
            "last_coding_exon": (self.exons[last],) if self.cds else (),
            "TSS": ((tss, tss+1),), "TSS_window": (self.window,), "end_3prime": ((tes, tes+1),),
            "start_codon": union(span for _, span in self.records["start_codon"]),
            "stop_codon": union(span for _, span in self.records["stop_codon"]),
        }


def read_gtf(path, names):
    genes, transcripts = {}, {}
    attrs = re.compile(r'(\S+) (?:"([^"]*)"|([^;]+));')
    symbols = re.compile(rb'gene_name "(' + b'|'.join(n.encode() for n in names) + rb')";')
    with gzip.open(path, "rb") as handle:
        header = handle.readline()
        assert b"GRCh38" in header and b"version 49" in header
        for line in handle:
            if not symbols.search(line):
                continue
            chrom, _, feature, a, b, _, strand, _, info = line.decode().rstrip().split("\t")
            if chrom not in {"chr3", "chr9", "chr17", "chr22"}:
                continue
            m = defaultdict(list)
            for key, quoted, plain in attrs.findall(info):
                m[key].append(quoted or plain)
            gene, gene_id = m["gene_name"][0], m["gene_id"][0]
            span = int(a)-1, int(b)
            if feature == "gene":
                assert gene not in genes
                genes[gene] = Gene(gene, gene_id, chrom, span, strand)
                continue
            tid = m["transcript_id"][0]
            if feature == "transcript":
                assert tid not in transcripts
                transcripts[tid] = Transcript(gene, m["transcript_name"][0], tid, span, strand,
                                              m["transcript_type"][0], tuple(m["tag"]), defaultdict(list))
            else:
                exon_n = int(m["exon_number"][0]) if m["exon_number"] else 0
                transcripts[tid].records[feature].append((exon_n, span))
    assert set(genes) == set(names)
    grouped = {gene: [] for gene in genes}
    for tx in transcripts.values():
        gene = genes[tx.gene]
        assert gene.span[0] <= tx.span[0] < tx.span[1] <= gene.span[1] and gene.strand == tx.strand
        assert all(intersect((tx.exons[n],), parts) == parts for n, parts in tx.coding_exons.items())
        grouped[tx.gene].append(tx)
    return genes, {gene: sorted(items, key=lambda tx: tx.name) for gene, items in grouped.items()}


@dataclass(frozen=True)
class Evidence:
    name: str
    envelope: tuple
    observed: tuple
    support: tuple
    profile: str
    mode: str
    # An open or approximate broad span leaves coverage outside its bounds unclassified.
    assess_outside: bool = True

    def measure(self, spans):
        total = bases(spans)
        if not total:
            return dict(total_bp=0, overlap_bp=None, overlap_pct=None, uncertain_bp=None,
                        state="NOT ANNOTATED", extent="not annotated")
        if not self.envelope:
            return dict(total_bp=total, overlap_bp=None, overlap_pct=None, uncertain_bp=total,
                        state="UNCERTAIN", extent="uncertain")
        hit = bases(intersect(spans, self.support))
        observed = intersect(spans, self.observed)
        known_out = bases(observed) - bases(intersect(observed, (self.envelope,))) if self.assess_outside else 0
        unknown = total - hit - known_out
        assert unknown >= 0
        return dict(
            total_bp=total, overlap_bp=hit, overlap_pct=percent(hit, total), uncertain_bp=unknown,
            state="INVOLVED" if hit else "UNCERTAIN" if unknown else "NOT INVOLVED",
            extent="complete" if hit == total else "uncertain" if unknown else "partial" if hit else "none",
        )


def transcript_result(tx, evidence):
    features = {name: evidence.measure(spans) for name, spans in tx.features.items()}
    exons = {n: evidence.measure(spans) for n, spans in tx.coding_exons.items()}
    return features, exons


def gene_cds_exons(transcripts):
    exons = defaultdict(list)
    for tx in transcripts:
        for n, parts in tx.coding_exons.items():
            exons[tx.exons[n]].extend(parts)
    return {coords: union(parts) for coords, parts in exons.items()}
