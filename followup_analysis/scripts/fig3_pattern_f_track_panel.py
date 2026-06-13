"""Figure 3 — Per-variant Pattern-F regulatory track panel (CNS-quality).

Visual language follows AlphaGenome official panel (11_official_track_panel.py):
  - Header: single minimal line (rsid + chrom:pos + ref>alt) - left; gene + pip/z - right
  - Track rows: REF (gray filled, alpha 0.30) + ALT (orange line) + Δ twin-axis (red/blue fill)
  - Variant line: dashed gold (#f1b700)
  - Left-margin label box: rounded FancyBboxPatch #d9d4c7, assay + compact biosample
  - Right-top per-track: max|Δ| annotation
  - Bottom axis: genomic coordinate (Mb)

No in-figure title / subtitle / long sentences.
Output: figures_final/track_panels/{rsid}_tracks.pdf (one per top variant)
"""
from __future__ import annotations
import sys, io, re
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import matplotlib as mpl
from scipy.ndimage import uniform_filter1d

mpl.rcParams["font.family"]  = ["Arial", "Helvetica", "DejaVu Sans"]
mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["ps.fonttype"]  = 42

HERE     = Path(__file__).resolve().parent
FU       = HERE.parent
NPZ_DIR  = FU / "results/alphagenome_official/tracks_npz"
OUT_DIR  = FU / "figures_final/track_panels"
OUT_DIR.mkdir(parents=True, exist_ok=True)

WINDOW_BP = 32_768
SMOOTH    = 128   # bp smoothing (lighter for sharper peaks)

ASSAYS_ORDER = ["RNA_SEQ", "DNASE", "ATAC", "CHIP_TF", "CHIP_HISTONE",
                "CAGE", "PROCAP", "SPLICE_SITES", "SPLICE_SITE_USAGE"]

COLORS = {
    "REF":        "#262626",
    "ALT":        "#C46E2F",
    "delta_up":   "#B2182B",
    "delta_down": "#2166AC",
    "variant":    "#f1b700",
    "label_box":  "#d9d4c7",
    "header":     "#1a1a1a",
    "header_sub": "#6b6b6b",
    "axis":       "#444444",
}


def load_npz(p: Path) -> dict:
    d = np.load(p, allow_pickle=True)
    return {k: d[k] for k in d.files}


def smooth(x: np.ndarray, w: int = SMOOTH) -> np.ndarray:
    if w <= 1 or x.size < w:
        return x.astype(float)
    return uniform_filter1d(x.astype(float), size=w)


def select_best_track(payload: dict, assay: str) -> int | None:
    """Track idx 0 is already max|Δ| within NPZ (pre-sorted); confirm non-empty."""
    ref_key = f"REF_{assay}"
    alt_key = f"ALT_{assay}"
    if ref_key not in payload or alt_key not in payload:
        return None
    ref = np.asarray(payload[ref_key])
    alt = np.asarray(payload[alt_key])
    if ref.ndim != 2 or ref.shape[1] == 0:
        return None
    return 0  # NPZ is pre-sorted by maxdelta


def biosample_short(payload: dict, assay: str, idx: int) -> str:
    """Extract biosample/track label from metadata CSV."""
    key = f"metadata_{assay.lower()}"
    if key not in payload:
        return f"track {idx}"
    try:
        meta = pd.read_csv(io.StringIO(str(payload[key])))
        if idx >= len(meta):
            return f"track {idx}"
        row = meta.iloc[idx]
        # Priority order of label sources
        for col in ("biosample_name", "name", "track_name", "label"):
            if col in meta.columns and pd.notna(row.get(col)):
                val = str(row[col]).strip()
                # Strip common boilerplate
                val = re.sub(r"\s*\([^)]*\)\s*$", "", val)  # drop trailing "(stimulated)"
                return val[:38]
    except Exception:
        pass
    return f"track {idx}"


def assay_display_name(assay: str) -> str:
    return {
        "RNA_SEQ":           "RNA-seq",
        "DNASE":             "DNase",
        "ATAC":              "ATAC",
        "CHIP_TF":           "ChIP-TF",
        "CHIP_HISTONE":      "ChIP-histone",
        "CAGE":              "CAGE",
        "PROCAP":            "PRO-cap",
        "SPLICE_SITES":      "Splice sites",
        "SPLICE_SITE_USAGE": "Splice usage",
    }.get(assay, assay)


def nice_ymax(v: float) -> float:
    """Round ymax to a readable tick value."""
    if v <= 0: return 1.0
    import math
    exp = math.floor(math.log10(v))
    base = v / (10 ** exp)
    if base <= 1.2:  nice = 1.2
    elif base <= 2:  nice = 2.0
    elif base <= 3:  nice = 3.0
    elif base <= 5:  nice = 5.0
    elif base <= 8:  nice = 8.0
    else:            nice = 10.0
    return nice * (10 ** exp)


def render_panel(npz_path: Path) -> None:
    payload = load_npz(npz_path)
    rsid   = str(payload["rsid"])
    chrom  = str(payload["chrom"])
    var_pos= int(payload["variant_position"])
    ref_a  = str(payload["ref"])
    alt_a  = str(payload["alt"])
    gene   = str(payload.get("gene_symbol", "?"))
    gene_pip = float(payload.get("gene_pip", np.nan)) if "gene_pip" in payload else np.nan
    gwas_z   = float(payload.get("gwas_z", np.nan))   if "gwas_z"   in payload else np.nan

    inter_start = int(payload["interval_start"])
    inter_end   = int(payload["interval_end"])
    xmin = max(inter_start, var_pos - WINDOW_BP // 2)
    xmax = min(inter_end,   var_pos + WINDOW_BP // 2)
    win_s = xmin - inter_start
    win_e = xmax - inter_start
    x_bp  = np.arange(xmin, xmax)

    # Which assays exist
    avail = [a for a in ASSAYS_ORDER if f"REF_{a}" in payload and f"ALT_{a}" in payload
             and np.asarray(payload[f"REF_{a}"]).shape[1] > 0]
    if not avail:
        print(f"  skipped (no assays): {rsid}")
        return

    n = len(avail)
    # Figure geometry (CNS style)
    fig_w = 8.2
    row_h = 0.62
    header_h = 0.28
    axis_h = 0.42
    fig_h = header_h + n * row_h + axis_h + 0.25
    fig = plt.figure(figsize=(fig_w, fig_h))

    # Gridspec
    gs = fig.add_gridspec(
        n + 2, 1,
        height_ratios=[header_h] + [row_h] * n + [axis_h],
        hspace=0.12, left=0.22, right=0.93, top=0.95, bottom=0.08
    )
    ax_header = fig.add_subplot(gs[0, 0])
    track_axes = [fig.add_subplot(gs[i+1, 0]) for i in range(n)]
    ax_axis   = fig.add_subplot(gs[n+1, 0])

    # Header: LEFT = rsid + coord + ref>alt; RIGHT = gene + PIP/z
    ax_header.axis("off")
    header_left  = f"{rsid}   {chrom}:{var_pos:,}   {ref_a} > {alt_a}"
    gene_bits = []
    if gene and gene != "?": gene_bits.append(gene)
    if not np.isnan(gene_pip): gene_bits.append(f"cTWAS PIP {gene_pip:.2f}")
    if not np.isnan(gwas_z):   gene_bits.append(f"GWAS z {gwas_z:+.2f}")
    header_right = "   ".join(gene_bits)
    ax_header.text(0.0, 0.5, header_left, ha="left", va="center",
                   fontsize=10, fontweight="semibold", color=COLORS["header"],
                   transform=ax_header.transAxes)
    ax_header.text(1.0, 0.5, header_right, ha="right", va="center",
                   fontsize=9, color=COLORS["header_sub"],
                   transform=ax_header.transAxes)

    for ax_i, (ax, assay) in enumerate(zip(track_axes, avail)):
        idx = select_best_track(payload, assay)
        if idx is None:
            ax.set_axis_off(); continue

        ref = np.asarray(payload[f"REF_{assay}"])[win_s:win_e, idx]
        alt = np.asarray(payload[f"ALT_{assay}"])[win_s:win_e, idx]
        delta = alt - ref
        ref_s   = smooth(ref)
        alt_s   = smooth(alt)
        delta_s = smooth(delta, max(16, SMOOTH // 8))

        # Y limits
        ymax = nice_ymax(max(np.abs(ref_s).max(), np.abs(alt_s).max(), 1e-6))
        ax.set_ylim(0, ymax)

        # REF fill
        ax.fill_between(x_bp, 0, ref_s, color=COLORS["REF"], alpha=0.30,
                        linewidth=0, zorder=1)
        # ALT line
        ax.plot(x_bp, alt_s, color=COLORS["ALT"], linewidth=0.95, zorder=2)

        # Δ on twin axis (subtle)
        ax2 = ax.twinx()
        pos_d = np.where(delta_s > 0, delta_s, 0)
        neg_d = np.where(delta_s < 0, delta_s, 0)
        ax2.fill_between(x_bp, 0, pos_d, color=COLORS["delta_up"],   alpha=0.45, linewidth=0, zorder=3)
        ax2.fill_between(x_bp, 0, neg_d, color=COLORS["delta_down"], alpha=0.45, linewidth=0, zorder=3)
        dmax = max(abs(delta_s.min()), abs(delta_s.max()), 1e-9)
        ax2.set_ylim(-dmax * 1.4, dmax * 1.4)
        ax2.set_yticks([])
        for sp in ("top", "right", "left"): ax2.spines[sp].set_visible(False)

        # Variant vertical line
        ax.axvline(var_pos, color=COLORS["variant"], linestyle="--", linewidth=0.9,
                   alpha=0.9, zorder=4)

        # Left-margin label box (rounded)
        assay_lab = assay_display_name(assay)
        bio_lab   = biosample_short(payload, assay, idx)
        # Place text as plain transform-axes annotation (box via bbox)
        ax.text(-0.015, 0.5, f"{assay_lab}\n{bio_lab}", transform=ax.transAxes,
                ha="right", va="center", fontsize=8.5,
                bbox=dict(boxstyle="round,pad=0.35",
                          facecolor=COLORS["label_box"], edgecolor="none"))

        # Right-top max|Δ| annotation (compact)
        raw_max_d = float(np.abs(alt - ref).max())
        dir_col   = COLORS["delta_up"] if delta_s.max() > abs(delta_s.min()) else COLORS["delta_down"]
        ax.text(0.996, 0.93, f"max|Δ| {raw_max_d:.2f}",
                transform=ax.transAxes, ha="right", va="top",
                fontsize=8, color=dir_col, fontweight="semibold")

        ax.set_xlim(xmin, xmax)
        ax.set_xticks([])
        ax.tick_params(axis="y", labelsize=8, pad=1.5, length=2)
        for sp in ("top", "right"): ax.spines[sp].set_visible(False)
        ax.spines["left"].set_linewidth(0.7)
        ax.spines["bottom"].set_linewidth(0.7)
        ax.spines["bottom"].set_color(COLORS["axis"])
        ax.spines["left"].set_color(COLORS["axis"])

    # Bottom axis
    ax_axis.set_xlim(xmin, xmax); ax_axis.set_ylim(0, 1)
    ax_axis.set_yticks([])
    ticks = np.linspace(xmin, xmax, 5).astype(int)
    ax_axis.set_xticks(ticks)
    ax_axis.set_xticklabels([f"{t/1e6:.3f}" for t in ticks], fontsize=8.5)
    ax_axis.set_xlabel(f"{chrom}  (Mb)", fontsize=9, labelpad=3)
    for sp in ("top", "right", "left"): ax_axis.spines[sp].set_visible(False)
    ax_axis.spines["bottom"].set_linewidth(0.7)
    ax_axis.spines["bottom"].set_color(COLORS["axis"])
    ax_axis.tick_params(axis="x", length=3, pad=2)
    ax_axis.axvline(var_pos, color=COLORS["variant"], linestyle="--",
                     linewidth=0.9, alpha=0.9)

    out_pdf = OUT_DIR / f"{rsid}_tracks.pdf"
    fig.savefig(out_pdf, bbox_inches="tight")
    plt.close(fig)
    print(f"  saved: {out_pdf.name}")


def main() -> int:
    npzs = sorted(p for p in NPZ_DIR.glob("*_predictions.npz") if not p.name.startswith("._"))
    print(f"NPZ files: {len(npzs)}")
    # Only render top 5 DIFF + rs12591983 (6 panels) for main Figure 3
    # Use ranking table to identify top 5
    rank_tsv = FU / "results/alphagenome_official/ranking_by_max_quantile.tsv"
    import pandas as pd
    rank = pd.read_csv(rank_tsv, sep="\t")
    rank = rank.sort_values("max_abs_quantile_diff", ascending=False)
    top5_rsid = rank["rsid"].head(5).tolist()
    targets = set(top5_rsid + ["rs12591983"])

    for p in npzs:
        rsid = p.name.replace("_predictions.npz", "")
        if rsid not in targets: continue
        try:
            print(f"Rendering {p.name}")
            render_panel(p)
        except Exception as e:
            print(f"  !! {p.name}: {e}")
            import traceback; traceback.print_exc()
    return 0

if __name__ == "__main__":
    sys.exit(main())
