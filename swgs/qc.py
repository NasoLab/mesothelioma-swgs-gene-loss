"""Manuscript alignment QC from default SAMtools coverage and paired-end flagstat."""
import argparse
import csv
import json
import re
from pathlib import Path

AUTOSOMES = {f'chr{i}' for i in range(1, 23)}
GRCH38_AUTOSOMAL_BP = 2_875_001_522


def rows(path, delimiter=','):
    with path.open(newline='') as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def coverage(path):
    if not path.is_file():
        return {}
    autosomes = [r for r in rows(path, '\t') if r['#rname'] in AUTOSOMES]
    if {r['#rname'] for r in autosomes} != AUTOSOMES or len(autosomes) != 22:
        return {}
    lengths = [int(r['endpos']) - int(r['startpos']) + 1 for r in autosomes]
    assert all(int(r['startpos']) == 1 for r in autosomes)
    assert sum(lengths) == GRCH38_AUTOSOMAL_BP
    depth_sum = sum(int_len * float(r['meandepth'])
                    for int_len, r in zip(lengths, autosomes, strict=True))
    covered = sum(int(r['covbases']) for r in autosomes)
    return {
        'mean_autosomal_depth_x': depth_sum / sum(lengths),
        'autosomal_depth_counted_bases_approx': round(depth_sum),
        'autosomal_reference_bases_covered_ge_1x': covered,
        'autosomal_reference_pct_covered_ge_1x': 100 * covered / sum(lengths),
    }


def flagstat(path):
    if not path.is_file():
        return {}
    counts = {}
    for line in path.read_text().splitlines():
        passed, failed, label = re.fullmatch(r'(\d+) \+ (\d+) (.+)', line).groups()
        counts[label.split(' (', 1)[0]] = int(passed) + int(failed)
    assert counts['primary'] + counts['secondary'] + counts['supplementary'] == counts['in total']
    assert counts['read1'] + counts['read2'] == counts['paired in sequencing']
    assert counts['read1'] == counts['read2']
    return {
        'bam_alignment_records_including_nonprimary': counts['in total'],
        'bam_primary_reads': counts['primary'],
        'bam_pairs_represented': counts['read1'],
        'bam_primary_mapped_reads': counts['primary mapped'],
        'bam_primary_mapped_pct': 100 * counts['primary mapped'] / counts['primary'],
        'bam_all_mapped_pct': 100 * counts['mapped'] / counts['in total'],
        'bam_primary_duplicate_pct': 100 * counts['primary duplicates'] / counts['primary'],
        'bam_properly_paired_read_pct': 100 * counts['properly paired'] / counts['paired in sequencing'],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--coverage", type=Path, required=True)
    parser.add_argument("--flagstat", type=Path, help="paired-end data only")
    args = parser.parse_args()
    depth = coverage(args.coverage)
    if not depth:
        parser.error("Expected exactly one entry per GRCh38 autosome")
    if args.flagstat:
        alignment = flagstat(args.flagstat)
        if not alignment:
            parser.error("No flagstat file")
        depth.update(alignment)
    print(json.dumps(depth, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
