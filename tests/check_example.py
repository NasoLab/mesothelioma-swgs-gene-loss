"""Check the outputs of the full synthetic BAM example."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    out = args.output
    calls = pd.read_csv(out / "calls.csv").set_index(["sample_id", "gene"])
    context = pd.read_csv(out / "genomic_context.csv").set_index(["sample_id", "gene"])
    settings = pd.read_csv(out / "context_sensitivity.csv")
    qc = pd.read_csv(out / "qc.csv").set_index("sample_id")
    metadata = json.loads((out / "run.json").read_text())
    assert metadata["outputs_complete"] and len(calls) == 18
    assert set(calls.prediction.dropna()) == {"LOSS", "NO_LOSS"}
    assert len(context) == 7
    assert context.index.equals(calls[calls.prediction.eq("LOSS")].index)
    assert settings.groupby(["sample_id", "gene"]).size().eq(24).all()
    assert qc.loc["synthetic_target", "donor_count"] == 1
    assert qc.loc["synthetic_donor", "donor_count"] == 1
    assert np.isnan(qc.loc["synthetic_pre_only", "donor_count"])
    assert qc.loc["synthetic_target", "HF_passing_bins"] > 0
    assert qc.loc["synthetic_pre_only", "HF_passing_bins"] == 0
    expected = {
        ("synthetic_target", "MTAP"): ("LOSS", "SW20_primary"),
        ("synthetic_donor", "MTAP"): ("NO_LOSS", "SW20_primary"),
        ("synthetic_pre_only", "MTAP"): ("LOSS", "PRE_fallback"),
        ("synthetic_target", "SETD2"): ("LOSS", "attenuation_rescue"),
        ("synthetic_donor", "SETD2"): ("LOSS", "attenuation_rescue"),
    }
    for key, result in expected.items():
        assert tuple(calls.loc[key, ["prediction", "route"]]) == result, (key, calls.loc[key, "route"])
    assert calls.loc["synthetic_pre_only", "route"].eq("PRE_fallback").all()
    assert calls.at[("synthetic_target", "SETD2"), "attenuation_rescue_flag"]
    assert context.loc[("synthetic_target", "MTAP"), "measured_bp"] == 4_000_000
    assert context.loc[("synthetic_target", "SETD2"), "profile"] == "HF"
    assert context.loc[("synthetic_pre_only", "MTAP"), "profile"] == "PRE"
    print(f"PASS {len(calls)} gene rows, {len(context)} LOSS context rows, {len(settings)} context settings")


if __name__ == "__main__":
    main()
