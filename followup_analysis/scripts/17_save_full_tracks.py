"""Save full track NPZ files for top variants — for downstream track plotting.

For each top variant: fetches REF and ALT predictions across all output types
and saves to {rsid}_predictions.npz so that Pattern F / Pattern G plotting
scripts can render official track panels.
"""
from __future__ import annotations
import os, sys, time
from pathlib import Path
import pandas as pd
import numpy as np

HERE = Path(__file__).resolve().parent
FU   = HERE.parent
RANK = FU / "results/alphagenome_official/ranking_by_max_quantile.tsv"
INPUT_TSV = FU / "results/integration/FINAL_master_gene_SNP_core.tsv"
OUT  = FU / "results/alphagenome_official/tracks_npz"
OUT.mkdir(parents=True, exist_ok=True)

INTERVAL_BP = 131_072  # 128 KB prediction window (enough for ±64kb around variant)
DISPLAY_BP  = 32_768   # save only this window (centered on variant) for plotting
TOP_TRACKS  = 20       # keep only top-K biosample tracks per output type (by max|Δ|)

def main() -> int:
    api_key = os.environ.get("ALPHAGENOME_API_KEY")
    if not api_key:
        print("[ERROR] ALPHAGENOME_API_KEY not set."); return 1
    n_top = int(os.environ.get("AG_TOP_N", "15"))

    from alphagenome.data import genome
    from alphagenome.models import dna_client

    client = dna_client.create(api_key)
    print("AG client ready.")

    # Get top variants (accept either old 'max_abs_quantile' or new DIFF-only 'max_abs_quantile_diff')
    rank = pd.read_csv(RANK, sep="\t")
    rank_col = "max_abs_quantile_diff" if "max_abs_quantile_diff" in rank.columns else "max_abs_quantile"
    rank = rank.sort_values(rank_col, ascending=False).head(n_top)
    meta = pd.read_csv(INPUT_TSV, sep="\t")
    meta = meta.dropna(subset=["rsid", "varID"]).drop_duplicates("rsid")
    rank = rank.merge(meta[["rsid", "varID", "ref", "alt", "gene_symbol", "gene_pip", "gwas_z"]], on="rsid", how="left")

    parts = rank["varID"].str.split("_", expand=True)
    rank["chrom"] = parts[0]
    rank["pos"]   = pd.to_numeric(parts[1], errors="coerce").astype("Int64")
    rank["ref_a"] = parts[2]
    rank["alt_a"] = parts[3]
    print(f"Top {len(rank)} variants:")
    print(rank[["rsid", "chrom", "pos", "ref_a", "alt_a", "gene_symbol",
                rank_col]].to_string(index=False))

    from alphagenome.models.dna_client import OutputType
    # All non-CONTACT_MAPS outputs that work without ontology terms
    output_types = [
        OutputType.RNA_SEQ,
        OutputType.DNASE,
        OutputType.ATAC,
        OutputType.CAGE,
        OutputType.CHIP_TF,
        OutputType.CHIP_HISTONE,
        OutputType.SPLICE_SITES,
        OutputType.SPLICE_SITE_USAGE,
        OutputType.PROCAP,
    ]

    for i, v in rank.iterrows():
        rsid = v["rsid"]; chrom = v["chrom"]; pos = int(v["pos"])
        ref = v["ref_a"].upper(); alt = v["alt_a"].upper()
        out_path = OUT / f"{rsid}_predictions.npz"
        if out_path.exists():
            print(f"  cached: {rsid}"); continue

        half = INTERVAL_BP // 2
        interval = genome.Interval(chromosome=chrom,
                                   start=max(1, pos - half),
                                   end=pos + half)
        variant = genome.Variant(chromosome=chrom, position=pos,
                                 reference_bases=ref, alternate_bases=alt)
        t0 = time.time()
        try:
            out = client.predict_variant(
                interval=interval, variant=variant,
                requested_outputs=output_types,
                ontology_terms=[],
            )
            # Display window: ±DISPLAY_BP//2 around variant (clipped to interval)
            half_disp = DISPLAY_BP // 2
            win_s_abs = max(interval.start, pos - half_disp)
            win_e_abs = min(interval.end,   pos + half_disp)
            win_s = win_s_abs - interval.start
            win_e = win_e_abs - interval.start
            payload = {
                "rsid": rsid, "chrom": chrom, "pos": pos, "ref": ref, "alt": alt,
                "gene_symbol": str(v.get("gene_symbol", "")),
                "gene_pip": float(v.get("gene_pip") or np.nan),
                "gwas_z": float(v.get("gwas_z") or np.nan),
                "interval_start": win_s_abs, "interval_end": win_e_abs,
                "variant_position": pos,
                "model_interval_start": interval.start,
                "model_interval_end":   interval.end,
                "display_window_bp":    DISPLAY_BP,
                "top_tracks_kept":      TOP_TRACKS,
            }
            for ot in output_types:
                key = ot.name
                ref_t = getattr(out.reference, ot.name.lower(), None)
                alt_t = getattr(out.alternate, ot.name.lower(), None)
                if ref_t is None or alt_t is None:
                    continue
                ref_full = np.asarray(ref_t.values)  # (L_model, n_tracks)
                alt_full = np.asarray(alt_t.values)
                if ref_full.ndim != 2 or ref_full.size == 0 or ref_full.shape[1] == 0:
                    continue
                # Crop to display window
                ref_win = ref_full[win_s:win_e, :]
                alt_win = alt_full[win_s:win_e, :]
                if ref_win.shape[0] == 0 or ref_win.shape[1] == 0:
                    continue
                # Pick top-K tracks by max|ALT-REF| in display window
                delta_max = np.abs(alt_win - ref_win).max(axis=0)
                if delta_max.size == 0:
                    continue
                if delta_max.size > TOP_TRACKS:
                    top_idx = np.argpartition(-delta_max, TOP_TRACKS)[:TOP_TRACKS]
                    top_idx = top_idx[np.argsort(-delta_max[top_idx])]
                else:
                    top_idx = np.argsort(-delta_max)
                payload[f"REF_{key}"] = ref_win[:, top_idx].astype(np.float32)
                payload[f"ALT_{key}"] = alt_win[:, top_idx].astype(np.float32)
                payload[f"track_idx_{key}"] = top_idx.astype(np.int32)
                payload[f"maxdelta_{key}"]  = delta_max[top_idx].astype(np.float32)
                # Per-track metadata subset
                try:
                    meta_df = ref_t.metadata.iloc[top_idx].reset_index(drop=True)
                    payload[f"metadata_{key.lower()}"] = meta_df.to_csv(index=False)
                except Exception:
                    payload[f"metadata_{key.lower()}"] = ref_t.metadata.to_csv(index=False)
            np.savez_compressed(out_path, **payload)
            elapsed = time.time() - t0
            size_mb = out_path.stat().st_size / 1e6
            print(f"[{i+1}/{len(rank)}] {rsid} → saved {size_mb:.1f} MB ({elapsed:.1f}s)")
        except Exception as e:
            import traceback
            print(f"[{i+1}/{len(rank)}] {rsid} !! {type(e).__name__}: {e}")
            traceback.print_exc()

    print(f"\nDone. NPZ files in: {OUT}")
    return 0

if __name__ == "__main__":
    sys.exit(main())
