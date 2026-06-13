"""Per-variant track panel figure (Pattern F-style, single-biosample).

For each top variant NPZ in tracks_npz/, render a stacked-track figure showing:
  * Reference signal track per assay
  * ALT signal track per assay
  * Δ (ALT−REF) track per assay
  * Variant marked at center
  * Smart smoothing for visualization

Inputs : results/alphagenome_official/tracks_npz/{rsid}_predictions.npz
Outputs: results/alphagenome_official/figures/track_panels/{rsid}_tracks.{pdf,png}
"""
from __future__ import annotations
import sys, io
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import matplotlib as mpl
from scipy.ndimage import uniform_filter1d

mpl.rcParams["font.family"] = ["Arial", "DejaVu Sans"]
mpl.rcParams["pdf.fonttype"] = 42

HERE = Path(__file__).resolve().parent
FU   = HERE.parent
NPZ_DIR = FU / "results/alphagenome_official/tracks_npz"
FIGS    = FU / "results/alphagenome_official/figures/track_panels"
FIGS.mkdir(parents=True, exist_ok=True)

WINDOW_BP = 32_768   # display window (centered on variant)
SMOOTH_WINDOW = 512  # bp moving-average

ASSAYS = ["RNA_SEQ", "DNASE", "ATAC", "CHIP_TF", "CAGE", "CHIP_HISTONE",
          "SPLICE_SITES", "SPLICE_SITE_USAGE", "PROCAP"]
COLORS = {"REF": "#262626", "ALT": "#C46E2F",
          "delta_up": "#B2182B", "delta_down": "#2166AC"}


def load_npz(p: Path) -> dict:
    d = np.load(p, allow_pickle=True)
    return {k: d[k] for k in d.files}


def select_track_per_assay(payload: dict, assay: str) -> int | None:
    """Pick the track index whose ALT-REF max|delta| in the display window is largest."""
    ref_key = f"REF_{assay}"; alt_key = f"ALT_{assay}"
    if ref_key not in payload or alt_key not in payload:
        return None
    ref = np.asarray(payload[ref_key]); alt = np.asarray(payload[alt_key])
    if ref.ndim != 2 or ref.size == 0 or ref.shape[1] == 0:
        return None
    # Window center
    inter_start = int(payload["interval_start"]); inter_end = int(payload["interval_end"])
    var_pos = int(payload["variant_position"])
    half = WINDOW_BP // 2
    win_s = max(0, var_pos - half - inter_start)
    win_e = min(inter_end - inter_start, var_pos + half - inter_start)
    diff = np.abs(alt[win_s:win_e, :] - ref[win_s:win_e, :]).max(axis=0)
    return int(np.argmax(diff))


def smooth_window(x: np.ndarray, win: int = SMOOTH_WINDOW) -> np.ndarray:
    if win <= 1: return x
    return uniform_filter1d(x.astype(float), size=win)


def get_metadata_label(payload: dict, assay: str, idx: int) -> str:
    key = f"metadata_{assay.lower()}"
    if key not in payload: return f"track {idx}"
    try:
        meta = pd.read_csv(io.StringIO(str(payload[key])))
        if 0 <= idx < len(meta):
            for col in ("biosample_name", "name", "track_name", "label"):
                if col in meta.columns: return str(meta.iloc[idx][col])[:40]
    except Exception: pass
    return f"track {idx}"


def render_track_panel(npz_path: Path) -> None:
    payload = load_npz(npz_path)
    rsid = str(payload["rsid"])
    chrom = str(payload["chrom"]); var_pos = int(payload["variant_position"])
    ref_a = str(payload["ref"]); alt_a = str(payload["alt"])
    gene = str(payload.get("gene_symbol", "?"))
    gene_pip = float(payload.get("gene_pip", np.nan))
    gwas_z = float(payload.get("gwas_z", np.nan))

    inter_start = int(payload["interval_start"])
    half = WINDOW_BP // 2
    xmin, xmax = var_pos - half, var_pos + half
    win_s = max(0, xmin - inter_start)
    win_e = win_s + (xmax - xmin)
    x_genomic = np.arange(xmin, xmax)

    # Find which assays are available
    avail = [a for a in ASSAYS if f"REF_{a}" in payload and f"ALT_{a}" in payload]
    if not avail:
        print(f"  no assays for {rsid}"); return

    n = len(avail)
    fig, axes = plt.subplots(n + 1, 1, figsize=(11, 0.9 * n + 1.2),
                              gridspec_kw={"height_ratios": [0.35] + [1]*n,
                                            "hspace": 0.20})
    title_ax = axes[0]; track_axes = axes[1:]

    # Title bar
    title_ax.axis("off")
    title = (f"{rsid}  {chrom}:{var_pos:,}  {ref_a}>{alt_a}    "
             f"gene={gene}  cTWAS PIP={gene_pip:.3f}  GWAS z={gwas_z:.2f}  "
             f"({WINDOW_BP/1000:.0f} kb window)")
    title_ax.text(0.5, 0.5, title, ha="center", va="center", fontsize=11,
                  fontweight="bold", color="#1a1a1a", transform=title_ax.transAxes)

    for ax_i, (ax, assay) in enumerate(zip(track_axes, avail)):
        idx = select_track_per_assay(payload, assay)
        if idx is None:
            ax.text(0.5, 0.5, f"[no data: {assay}]", ha="center", va="center",
                     transform=ax.transAxes, color="#888888")
            ax.set_axis_off(); continue
        ref = np.asarray(payload[f"REF_{assay}"])[win_s:win_e, idx]
        alt = np.asarray(payload[f"ALT_{assay}"])[win_s:win_e, idx]
        delta = alt - ref
        # Smooth for display
        ref_s = smooth_window(ref); alt_s = smooth_window(alt); delta_s = smooth_window(delta, 64)

        # Plot REF as fill, ALT as line, Δ as filled twin axis
        ax.fill_between(x_genomic, 0, ref_s, color=COLORS["REF"], alpha=0.30, linewidth=0, zorder=1)
        ax.plot(x_genomic, alt_s, color=COLORS["ALT"], linewidth=0.9, zorder=2)

        # Δ on twin axis (small)
        ax2 = ax.twinx()
        pos_delta = np.where(delta_s > 0, delta_s, 0)
        neg_delta = np.where(delta_s < 0, delta_s, 0)
        ax2.fill_between(x_genomic, 0, pos_delta, color=COLORS["delta_up"], alpha=0.45, linewidth=0)
        ax2.fill_between(x_genomic, 0, neg_delta, color=COLORS["delta_down"], alpha=0.45, linewidth=0)
        max_d = max(abs(delta_s.min()), abs(delta_s.max()), 1e-9)
        ax2.set_ylim(-max_d * 1.2, max_d * 1.2)
        ax2.set_yticks([])
        ax2.spines[["top","left","right"]].set_visible(False)

        # Variant line
        ax.axvline(var_pos, color="#f1b700", linestyle="--", linewidth=0.9, alpha=0.85)

        # Label
        label = get_metadata_label(payload, assay, idx)
        ax.text(-0.005, 0.5, f"{assay}\n{label}", transform=ax.transAxes,
                ha="right", va="center", fontsize=7, fontfamily="monospace",
                bbox=dict(boxstyle="round,pad=0.3", facecolor="#d9d4c7", edgecolor="none"))

        # Annotate raw max|Δ|
        max_d_raw = np.abs(alt - ref).max()
        col = COLORS["delta_up"] if (delta_s.max() > abs(delta_s.min())) else COLORS["delta_down"]
        ax.text(0.997, 0.92, f"max|Δ| = {max_d_raw:.3f}",
                transform=ax.transAxes, ha="right", va="top",
                fontsize=7, color=col, fontweight="semibold")

        ax.set_xlim(xmin, xmax)
        if ax_i < n - 1:
            ax.set_xticks([])
        else:
            # Bottom track: show genomic coordinates
            ticks = np.linspace(xmin, xmax, 5).astype(int)
            ax.set_xticks(ticks)
            ax.set_xticklabels([f"{t/1e6:.3f}" for t in ticks], fontsize=7)
            ax.set_xlabel(f"Position on {chrom}  (×10^6)", fontsize=8)
        ax.spines[["top","right"]].set_visible(False)
        ax.tick_params(axis='y', labelsize=6)

    plt.subplots_adjust(left=0.13, right=0.97, top=0.95, bottom=0.07)
    out_pdf = FIGS / f"{rsid}_tracks.pdf"
    out_png = FIGS / f"{rsid}_tracks.png"
    fig.savefig(out_pdf, bbox_inches="tight")
    fig.savefig(out_png, dpi=180, bbox_inches="tight")
    plt.close(fig)
    print(f"  saved: {out_pdf.name}")


def main() -> int:
    # Skip macOS metadata (._ prefix)
    npzs = sorted(p for p in NPZ_DIR.glob("*_predictions.npz") if not p.name.startswith("._"))
    print(f"NPZ files found: {len(npzs)}")
    for p in npzs:
        try:
            print(f"Rendering {p.name}")
            render_track_panel(p)
        except Exception as e:
            print(f"  !! {p.name}: {e}")
    return 0

if __name__ == "__main__":
    sys.exit(main())
