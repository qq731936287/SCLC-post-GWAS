"""Re-rank variants using DIFFERENTIAL scorers only.

The default ranking from script 16 is dominated by ACTIVE_SUM scorers, which
measure max(|REF|,|ALT|) baseline activity and saturate at quantile=0.99999 for
most variants (they don't measure allelic difference).

Per AlphaGenome paper, differential scorers (12 of 19) quantify ALT vs REF.
For variant effect prioritization, we rank by max |quantile_score| over the
12 DIFFERENTIAL scorers only, and report ACTIVE as a secondary filter to
exclude false positives at low-activity regions.
"""
from __future__ import annotations
from pathlib import Path
import pandas as pd
import numpy as np
import re

HERE = Path(__file__).resolve().parent
FU   = HERE.parent
TIDY = FU / "results/alphagenome_official/all_variant_scores_tidy.tsv"
OUT  = FU / "results/alphagenome_official"

def classify_scorer(scorer_str: str) -> str:
    """Return 'ACTIVE' or 'DIFF' based on scorer repr (case-insensitive)."""
    # Active: 'ACTIVE_SUM', 'ACTIVE_MEAN' enum values OR 'GeneMaskActiveScorer'
    if re.search(r"active", scorer_str, re.IGNORECASE):
        return "ACTIVE"
    return "DIFF"

def main() -> int:
    print(f"Loading {TIDY} ...")
    df = pd.read_csv(TIDY, sep="\t", low_memory=False)
    df["scorer_kind"] = df["variant_scorer"].astype(str).apply(classify_scorer)
    df["abs_q"] = df["quantile_score"].abs()

    n_diff = (df["scorer_kind"] == "DIFF").sum()
    n_act  = (df["scorer_kind"] == "ACTIVE").sum()
    print(f"Rows: {len(df):,}  (DIFF: {n_diff:,}, ACTIVE: {n_act:,})")

    # Per-variant max |quantile| over DIFF scorers
    diff = df[df["scorer_kind"] == "DIFF"].copy()
    rank = (diff.groupby("rsid")
                .agg(
                    max_abs_quantile_diff=("abs_q", "max"),
                    max_abs_raw_diff=("raw_score", lambda x: x.abs().max()),
                    n_sig95_diff=("abs_q", lambda x: (x >= 0.95).sum()),
                    n_sig99_diff=("abs_q", lambda x: (x >= 0.99).sum()),
                )
                .reset_index())

    # Attach the top scorer / biosample / output_type per variant (DIFF only)
    idx = diff.groupby("rsid")["abs_q"].idxmax()
    top = diff.loc[idx, ["rsid", "variant_scorer", "output_type",
                         "biosample_name", "raw_score", "quantile_score"]]
    top = top.rename(columns={
        "variant_scorer":  "top_diff_scorer",
        "output_type":     "top_diff_output",
        "biosample_name":  "top_diff_biosample",
        "raw_score":       "top_diff_raw",
        "quantile_score":  "top_diff_quantile",
    })
    rank = rank.merge(top, on="rsid", how="left")

    # Also attach ACTIVE: max |q| (as secondary filter: low ACTIVE = low-activity region → likely FP)
    act = df[df["scorer_kind"] == "ACTIVE"].groupby("rsid")["abs_q"].max().rename("max_abs_quantile_active")
    rank = rank.merge(act, left_on="rsid", right_index=True, how="left")

    # Sort by max |q|, tiebreak by number of q≥0.99 hits (more widespread effect wins)
    rank = rank.sort_values(["max_abs_quantile_diff", "n_sig99_diff", "max_abs_raw_diff"],
                             ascending=[False, False, False])
    outp = OUT / "ranking_by_max_quantile_DIFF.tsv"
    rank.to_csv(outp, sep="\t", index=False)
    print(f"Saved DIFF-only ranking: {outp}")
    print("\nTop 20 variants by max |quantile_score| over DIFFERENTIAL scorers:")
    cols_show = ["rsid", "max_abs_quantile_diff", "max_abs_raw_diff",
                 "n_sig95_diff", "n_sig99_diff", "top_diff_scorer",
                 "top_diff_output", "top_diff_biosample"]
    print(rank.head(20)[cols_show].to_string(index=False))

    # Also replace ranking_by_max_quantile.tsv content with DIFF-ranked version
    # (keep original as .ACTIVE_INCL.tsv for reference)
    src = OUT / "ranking_by_max_quantile.tsv"
    bak = OUT / "ranking_by_max_quantile.ACTIVE_INCL.tsv"
    if src.exists() and not bak.exists():
        src.rename(bak)
        print(f"Backup of original (ACTIVE-included) ranking → {bak.name}")
    rank.to_csv(src, sep="\t", index=False)
    print(f"Updated primary ranking → {src.name}")
    return 0

if __name__ == "__main__":
    import sys
    sys.exit(main())
