"""Visualize official AG variant scoring results.

Two figure families:
  A. Per-variant dual-panel bar plots (raw_score | quantile_score)
     for the top biosample tracks of each output type
  B. Cross-variant ranking heatmaps:
     - max |quantile_score| per variant × scorer
     - n_significant_q95 per variant × scorer

Inputs : results/alphagenome_official/all_variant_scores_tidy.tsv
Outputs: results/alphagenome_official/figures/
"""
from __future__ import annotations
import sys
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
FIGS = FU / "results/alphagenome_official/figures"
FIGS.mkdir(parents=True, exist_ok=True)
PER_VAR_FIG = FIGS / "per_variant_dual_panel"; PER_VAR_FIG.mkdir(exist_ok=True)

CMAP_DIV = plt.cm.RdBu_r
RED  = "#B2182B"; BLUE = "#2166AC"

def per_variant_dual_panel(df: pd.DataFrame, rsid: str, top_n: int = 15) -> None:
    sub = df[df["rsid"] == rsid].copy()
    if sub.empty: return
    sub["abs_q"] = sub["quantile_score"].abs()
    sub = sub.sort_values("abs_q", ascending=False).head(top_n)
    if sub.empty: return

    fig, axes = plt.subplots(1, 2, figsize=(13, 0.36*len(sub) + 1.5))

    # Build the y-tick label: scorer | output_type | biosample
    labels = sub.apply(lambda r: f"{r['variant_scorer']} | {r['output_type']} | {str(r['biosample_name'])[:30]}", axis=1)

    # Left: raw_score
    colors_raw = [RED if v > 0 else BLUE for v in sub["raw_score"]]
    y = np.arange(len(sub))
    axes[0].barh(y, sub["raw_score"].values, color=colors_raw, edgecolor='black', linewidth=0.3)
    axes[0].set_yticks(y); axes[0].set_yticklabels(labels, fontsize=7)
    axes[0].invert_yaxis()
    axes[0].set_xlabel("raw_score (effect direction & magnitude)")
    axes[0].set_title(f"{rsid} — Raw score")
    axes[0].axvline(0, color='black', linewidth=0.5)

    # Right: quantile_score (with reference lines at ±0.95, ±0.99)
    colors_q = [RED if v > 0 else BLUE for v in sub["quantile_score"]]
    axes[1].barh(y, sub["quantile_score"].values, color=colors_q, edgecolor='black', linewidth=0.3)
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
    fig.savefig(PER_VAR_FIG / f"{rsid}_dual_panel.pdf", bbox_inches='tight')
    fig.savefig(PER_VAR_FIG / f"{rsid}_dual_panel.png", dpi=150, bbox_inches='tight')
    plt.close(fig)


def cross_variant_heatmap(df: pd.DataFrame, top_variants: int = 30) -> None:
    """Heatmap of max |quantile_score| per (variant, scorer)."""
    df["abs_q"] = df["quantile_score"].abs()
    pivot = (df.groupby(["rsid", "variant_scorer"])["abs_q"].max()
               .unstack(fill_value=0))
    rank_var = pivot.max(axis=1).sort_values(ascending=False)
    pivot = pivot.loc[rank_var.head(top_variants).index]
    pivot = pivot[pivot.max(axis=0).sort_values(ascending=False).index]

    fig, ax = plt.subplots(figsize=(0.32*pivot.shape[1] + 2.5, 0.30*pivot.shape[0] + 2))
    im = ax.imshow(pivot.values, cmap='YlOrRd', aspect='auto', vmin=0, vmax=1)
    ax.set_xticks(range(pivot.shape[1])); ax.set_xticklabels(pivot.columns, rotation=60, ha='right', fontsize=7)
    ax.set_yticks(range(pivot.shape[0])); ax.set_yticklabels(pivot.index, fontsize=7)

    # Annotate values >= 0.95
    for i in range(pivot.shape[0]):
        for j in range(pivot.shape[1]):
            v = pivot.values[i, j]
            if v >= 0.99:
                ax.text(j, i, "★★", ha='center', va='center', fontsize=8, color='white')
            elif v >= 0.95:
                ax.text(j, i, "★", ha='center', va='center', fontsize=8, color='black')

    cbar = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.015)
    cbar.set_label("max |quantile_score|")
    ax.set_title(f"Top {len(pivot)} variants × scorer (★=q≥0.95, ★★=q≥0.99)", fontsize=10)
    plt.tight_layout()
    fig.savefig(FIGS / "heatmap_max_abs_quantile.pdf", bbox_inches='tight')
    fig.savefig(FIGS / "heatmap_max_abs_quantile.png", dpi=150, bbox_inches='tight')
    plt.close(fig)


def cross_variant_n_sig(df: pd.DataFrame, top_variants: int = 30) -> None:
    """Heatmap of count of biosamples with |q|>=0.95 per (variant, scorer)."""
    df["abs_q"] = df["quantile_score"].abs()
    df["sig95"] = (df["abs_q"] >= 0.95).astype(int)
    pivot = (df.groupby(["rsid", "variant_scorer"])["sig95"].sum()
               .unstack(fill_value=0))
    rank_var = pivot.sum(axis=1).sort_values(ascending=False)
    pivot = pivot.loc[rank_var.head(top_variants).index]
    pivot = pivot[pivot.sum(axis=0).sort_values(ascending=False).index]

    fig, ax = plt.subplots(figsize=(0.32*pivot.shape[1] + 2.5, 0.30*pivot.shape[0] + 2))
    im = ax.imshow(np.log1p(pivot.values), cmap='Reds', aspect='auto')
    ax.set_xticks(range(pivot.shape[1])); ax.set_xticklabels(pivot.columns, rotation=60, ha='right', fontsize=7)
    ax.set_yticks(range(pivot.shape[0])); ax.set_yticklabels(pivot.index, fontsize=7)
    for i in range(pivot.shape[0]):
        for j in range(pivot.shape[1]):
            v = pivot.values[i, j]
            if v > 0:
                ax.text(j, i, str(int(v)), ha='center', va='center', fontsize=6,
                        color='white' if v > pivot.values.max()/3 else 'black')
    cbar = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.015)
    cbar.set_label("log1p(N tracks with |q|≥0.95)")
    ax.set_title(f"Top {len(pivot)} variants × scorer: count of significant biosamples", fontsize=10)
    plt.tight_layout()
    fig.savefig(FIGS / "heatmap_n_significant_q95.pdf", bbox_inches='tight')
    fig.savefig(FIGS / "heatmap_n_significant_q95.png", dpi=150, bbox_inches='tight')
    plt.close(fig)


def main() -> int:
    print(f"Loading {TIDY} ...")
    df = pd.read_csv(TIDY, sep="\t")
    print(f"Total scored rows: {len(df):,}")
    print(f"Variants: {df['rsid'].nunique()} | Scorers: {df['variant_scorer'].nunique()} | Biosamples: {df['biosample_name'].nunique()}")

    # Top variants by max |quantile_score|
    df["abs_q"] = df["quantile_score"].abs()
    rank = (df.groupby("rsid")["abs_q"].max()
              .sort_values(ascending=False))
    print(f"\nTop 15 variants by max |quantile_score|:\n{rank.head(15)}")

    # Per-variant dual-panel for top 30
    print("\nGenerating per-variant dual-panel plots (top 30) ...")
    for rsid in rank.head(30).index:
        per_variant_dual_panel(df, rsid)
    print(f"Saved per-variant figures to: {PER_VAR_FIG}")

    print("\nGenerating cross-variant heatmaps ...")
    cross_variant_heatmap(df, top_variants=30)
    cross_variant_n_sig(df, top_variants=30)
    print(f"Saved heatmaps to: {FIGS}")
    return 0

if __name__ == "__main__":
    sys.exit(main())
