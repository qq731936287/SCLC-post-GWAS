"""Regenerate visualization figures restricted to DIFFERENTIAL scorers only.

The default script_18 figures are dominated by ACTIVE_SUM / ACTIVE_MEAN scorers,
which saturate at |quantile|=0.99999 for almost every variant (they measure
baseline activity, not variant effect). Restricting to the 12 differential
scorers gives biologically meaningful rankings.
"""
from __future__ import annotations
import re
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl

mpl.rcParams['font.family'] = ['Arial', 'DejaVu Sans']
mpl.rcParams['pdf.fonttype'] = 42

HERE = Path(__file__).resolve().parent
FU   = HERE.parent
TIDY = FU / "results/alphagenome_official/all_variant_scores_tidy.tsv"
FIGS = FU / "results/alphagenome_official/figures_diff_only"
FIGS.mkdir(parents=True, exist_ok=True)
PER_VAR_FIG = FIGS / "per_variant_dual_panel"; PER_VAR_FIG.mkdir(exist_ok=True)

RED  = "#B2182B"; BLUE = "#2166AC"


def is_diff(scorer_str: str) -> bool:
    return not re.search(r"active", str(scorer_str), re.IGNORECASE)


def per_variant_dual_panel(df: pd.DataFrame, rsid: str, top_n: int = 15) -> None:
    sub = df[df["rsid"] == rsid].copy()
    if sub.empty: return
    sub["abs_q"] = sub["quantile_score"].abs()
    sub = sub.sort_values("abs_q", ascending=False).head(top_n)
    if sub.empty: return

    fig, axes = plt.subplots(1, 2, figsize=(13, 0.36*len(sub) + 1.5))

    # Short scorer label: strip "Scorer(...)" verbose args → keep class + output
    def short_scorer(s: str) -> str:
        m = re.match(r"(\w+Scorer)\(.*?requested_output=(\w+)", str(s))
        if m: return f"{m.group(1).replace('Scorer','')}|{m.group(2)}"
        return str(s)[:40]
    labels = sub.apply(
        lambda r: f"{short_scorer(r['variant_scorer'])} | {str(r['biosample_name'])[:28]}",
        axis=1,
    )

    colors_raw = [RED if v > 0 else BLUE for v in sub["raw_score"]]
    y = np.arange(len(sub))
    axes[0].barh(y, sub["raw_score"].values, color=colors_raw,
                  edgecolor='black', linewidth=0.3)
    axes[0].set_yticks(y); axes[0].set_yticklabels(labels, fontsize=7)
    axes[0].invert_yaxis()
    axes[0].set_xlabel("raw_score (DIFF — effect size & direction)")
    axes[0].set_title(f"{rsid} — Raw score (differential scorers)")
    axes[0].axvline(0, color='black', linewidth=0.5)

    colors_q = [RED if v > 0 else BLUE for v in sub["quantile_score"]]
    axes[1].barh(y, sub["quantile_score"].values, color=colors_q,
                  edgecolor='black', linewidth=0.3)
    axes[1].set_yticks(y); axes[1].set_yticklabels([])
    axes[1].invert_yaxis()
    axes[1].set_xlabel("quantile_score (rank vs gnomAD common variants)")
    axes[1].set_title(f"{rsid} — Quantile score")
    axes[1].axvline(0, color='black', linewidth=0.5)
    for ref, ls in [(0.95, '--'), (0.99, ':')]:
        axes[1].axvline(ref, color=RED, linewidth=0.7, linestyle=ls, alpha=0.6)
        axes[1].axvline(-ref, color=BLUE, linewidth=0.7, linestyle=ls, alpha=0.6)
    axes[1].set_xlim(-1, 1)

    plt.tight_layout()
    fig.savefig(PER_VAR_FIG / f"{rsid}_dual_panel_diff.pdf", bbox_inches='tight')
    fig.savefig(PER_VAR_FIG / f"{rsid}_dual_panel_diff.png", dpi=150, bbox_inches='tight')
    plt.close(fig)


def cross_variant_heatmap(df: pd.DataFrame, top_variants: int = 30,
                          mode: str = "max_abs_q") -> None:
    df = df.copy()
    df["abs_q"] = df["quantile_score"].abs()

    # Use short output_type × scorer-class as column (one col per scorer category)
    def scorer_key(s: str) -> str:
        m = re.match(r"(\w+Scorer)\(.*?requested_output=(\w+)", str(s))
        return f"{m.group(2)}|{m.group(1).replace('Scorer','')}" if m else str(s)[:40]
    df["scorer_key"] = df["variant_scorer"].apply(scorer_key)

    if mode == "max_abs_q":
        pivot = (df.groupby(["rsid", "scorer_key"])["abs_q"].max()
                    .unstack(fill_value=0))
    elif mode == "n_sig95":
        df["sig95"] = (df["abs_q"] >= 0.95).astype(int)
        pivot = (df.groupby(["rsid", "scorer_key"])["sig95"].sum()
                    .unstack(fill_value=0))
    else:
        raise ValueError(mode)

    rank_var = pivot.max(axis=1).sort_values(ascending=False) \
        if mode == "max_abs_q" else pivot.sum(axis=1).sort_values(ascending=False)
    pivot = pivot.loc[rank_var.head(top_variants).index]
    pivot = pivot[pivot.max(axis=0).sort_values(ascending=False).index] \
        if mode == "max_abs_q" else pivot[pivot.sum(axis=0).sort_values(ascending=False).index]

    fig, ax = plt.subplots(figsize=(0.42*pivot.shape[1] + 2.5, 0.30*pivot.shape[0] + 2))
    if mode == "max_abs_q":
        im = ax.imshow(pivot.values, cmap='YlOrRd', aspect='auto', vmin=0, vmax=1)
        cbar_label = "max |quantile_score| (DIFF only)"
    else:
        im = ax.imshow(np.log1p(pivot.values), cmap='Reds', aspect='auto')
        cbar_label = "log1p(N tracks with |q|≥0.95) (DIFF only)"

    ax.set_xticks(range(pivot.shape[1]))
    ax.set_xticklabels(pivot.columns, rotation=60, ha='right', fontsize=7)
    ax.set_yticks(range(pivot.shape[0])); ax.set_yticklabels(pivot.index, fontsize=7)

    if mode == "max_abs_q":
        for i in range(pivot.shape[0]):
            for j in range(pivot.shape[1]):
                v = pivot.values[i, j]
                if v >= 0.99:
                    ax.text(j, i, "\u2605\u2605", ha='center', va='center',
                            fontsize=8, color='white')
                elif v >= 0.95:
                    ax.text(j, i, "\u2605", ha='center', va='center',
                            fontsize=8, color='black')
    else:
        vmax = pivot.values.max()
        for i in range(pivot.shape[0]):
            for j in range(pivot.shape[1]):
                v = pivot.values[i, j]
                if v > 0:
                    ax.text(j, i, str(int(v)), ha='center', va='center',
                            fontsize=6, color='white' if v > vmax/3 else 'black')

    cbar = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.015)
    cbar.set_label(cbar_label)
    ax.set_title(f"Top {len(pivot)} variants × DIFF scorer  "
                  f"({'★=q≥0.95, ★★=q≥0.99' if mode=='max_abs_q' else 'DIFF only'})",
                  fontsize=10)
    plt.tight_layout()
    suffix = mode
    fig.savefig(FIGS / f"heatmap_diff_{suffix}.pdf", bbox_inches='tight')
    fig.savefig(FIGS / f"heatmap_diff_{suffix}.png", dpi=150, bbox_inches='tight')
    plt.close(fig)


def main() -> int:
    print(f"Loading {TIDY} ...")
    df = pd.read_csv(TIDY, sep="\t", low_memory=False)
    print(f"Total rows: {len(df):,}")
    mask = df["variant_scorer"].apply(is_diff)
    df = df[mask].copy()
    print(f"After DIFF-only filter: {len(df):,}  ({df['variant_scorer'].nunique()} scorers)")

    df["abs_q"] = df["quantile_score"].abs()
    rank = (df.groupby("rsid")["abs_q"].max()
               .sort_values(ascending=False))
    print("\nTop 15 variants by max |q| (DIFF only):")
    print(rank.head(15))

    print("\nPer-variant dual panels (top 30) ...")
    for rsid in rank.head(30).index:
        per_variant_dual_panel(df, rsid)
    print(f"Saved: {PER_VAR_FIG}")

    print("\nHeatmaps (DIFF only) ...")
    cross_variant_heatmap(df, top_variants=30, mode="max_abs_q")
    cross_variant_heatmap(df, top_variants=30, mode="n_sig95")
    print(f"Saved: {FIGS}")
    return 0


if __name__ == "__main__":
    import sys
    sys.exit(main())
