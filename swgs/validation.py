"""Definitive binary agreement counts from the frozen reporting code."""


def fraction(numerator, denominator):
    return f"{numerator}/{denominator}" if denominator else "NA"


def diagnostic_counts(available, field):
    tp = sum(r["assay_binary_label"] == "1" and r[field] == "LOSS" for r in available)
    fn = sum(r["assay_binary_label"] == "1" and r[field] == "NO_LOSS" for r in available)
    tn = sum(r["assay_binary_label"] == "0" and r[field] == "NO_LOSS" for r in available)
    fp = sum(r["assay_binary_label"] == "0" and r[field] == "LOSS" for r in available)
    assert tp + tn + fp + fn == len(available)
    both_classes = tp + fn > 0 and tn + fp > 0
    return {
        "TP": tp, "FN": fn, "TN": tn, "FP": fp, "decided_assay_positive": tp + fn, "decided_assay_negative": tn + fp,
        "sensitivity": fraction(tp, tp + fn) if both_classes else "NA",
        "specificity": fraction(tn, tn + fp) if both_classes else "NA",
        "agreement": fraction(tp + tn, len(available)),
    }


def summarize(calls, labels):
    """Report decided, definitive binary comparisons by gene and assay."""
    import pandas as pd

    fields = ["sample_id", "gene", "assay", "assay_binary_label"]
    if set(labels.columns) != set(fields) or labels.duplicated(fields[:3]).any():
        raise ValueError(f"Expected unique columns and rows keyed by {fields}")
    if not labels.assay_binary_label.isin(["0", "1", "", "NA"]).all():
        raise ValueError("Assay labels must be 0, 1 or unavailable")
    merged = labels.merge(calls[["sample_id", "gene", "prediction"]], on=fields[:2], how="left",
                          validate="many_to_one")
    result = []
    for (gene, assay), group in merged.groupby(["gene", "assay"], sort=False):
        definitive = group[group.assay_binary_label.isin(["0", "1"])]
        decided = definitive[definitive.prediction.isin(["LOSS", "NO_LOSS"])]
        result.append({"gene": gene, "assay": assay, "n_total": len(group), "n_definitive": len(definitive),
                       "n_decided": len(decided), **diagnostic_counts(decided.to_dict("records"), "prediction")})
    return pd.DataFrame(result)


def main():
    import argparse
    from pathlib import Path
    import pandas as pd

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--calls", type=Path, required=True)
    parser.add_argument("--labels", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    calls = pd.read_csv(args.calls, dtype=str)
    labels = pd.read_csv(args.labels, dtype=str, keep_default_na=False)
    summarize(calls, labels).to_csv(args.output, index=False, na_rep="NA")


if __name__ == "__main__":
    main()
