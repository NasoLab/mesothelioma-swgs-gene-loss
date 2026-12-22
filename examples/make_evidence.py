"""Generate artificial normalized inputs to exercise the caller without alignments."""
import argparse
from pathlib import Path
import pandas as pd
from swgs.call_six_gene import INPUT_FIELDS, parameters


def generate(folder):
    folder.mkdir(parents=True)
    bank = [dict(sample_id=f"synthetic_ref_{i}", gene=g, PRE_exact_ratio=1., HF_exact_ratio=1.,
                 PRE_flank=1., PRE_arm=1., native_gene_bin_PRE_median=1.)
            for i in range(46) for g in parameters()["genes"]]
    base = dict.fromkeys(INPUT_FIELDS, "")
    base.update(gene="MTAP", cohort="tumour", PRE_exact_ratio=.65, SW20_exact_ratio=.95,
                HF_exact_ratio=.65, raw_mean_coverage=2., PRE_measurement_status="available",
                PRE_QC="{}", PRE_flank=.8, PRE_arm=1., flank_left_n=50, flank_right_n=50,
                native_gene_bin_PRE_median=.8, native_gene_bin_n=8, HF_measurement_status="available",
                HF_guardrail_status="complete", SW20_canonical_ratio=.91,
                SW20_gene_evidence_strength="no_paired_depression", SW20_reference_status="valid",
                SW20_measurement_geometry_support="high_geometry_support",
                SW20_measurement_concordance="concordant", donor_count=2, technical_QC_status="pass")
    fallback = dict(donor_count=0, SW20_exact_ratio=None, SW20_canonical_ratio=None,
                    SW20_gene_evidence_strength="not_assessable", SW20_reference_status="unavailable",
                    HF_exact_ratio=None, HF_measurement_status="unavailable", HF_guardrail_status="no_selected_donors")
    cases = {
        "paired": dict(SW20_exact_ratio=.85, SW20_canonical_ratio=.85,
                       SW20_gene_evidence_strength="concordant_depression"),
        "negative": dict(HF_exact_ratio=.9),
        "rescue": {},
        "unassessed": dict(HF_exact_ratio=None, HF_measurement_status="unavailable",
                           HF_guardrail_status="incomplete_v2_reference"),
        "fallback": fallback,
        "missing": fallback | dict(raw_mean_coverage=None, PRE_exact_ratio=None,
                                   PRE_measurement_status="unavailable"),
    }
    rows = [base | changes | dict(sample_id="synthetic_"+key) for key, changes in cases.items()]
    pd.DataFrame(rows).to_csv(folder/"measurements.csv", index=False, na_rep="NA")
    pd.DataFrame(bank).to_csv(folder/"normal_bank.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    generate(parser.parse_args().output)
