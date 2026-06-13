"""Fetch NPZ for rs12591983 (the strict-causal SNP) for track panel.

rs12591983 is not in the top-15 by AG differential scores, but it's the
cTWAS top fine-mapped SNP (PIP=0.65 at 15q21 ALDH1A2). We still want its
track panel to compare with the AG top hits.
"""
from __future__ import annotations
import os, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
FU   = HERE.parent
OUT  = FU / "results/alphagenome_official/tracks_npz"
OUT.mkdir(parents=True, exist_ok=True)

INTERVAL_BP = 131_072  # 128 KB (match script 17)
DISPLAY_BP  = 32_768
TOP_TRACKS  = 20


def main() -> int:
    api_key = os.environ.get("ALPHAGENOME_API_KEY")
    if not api_key:
        print("[ERROR] set ALPHAGENOME_API_KEY"); return 1

    from alphagenome.data import genome
    from alphagenome.models import dna_client
    from alphagenome.models.dna_client import OutputType

    client = dna_client.create(api_key)
    print("AG client ready.")

    output_types = [
        OutputType.RNA_SEQ, OutputType.DNASE, OutputType.ATAC,
        OutputType.CAGE, OutputType.CHIP_TF, OutputType.CHIP_HISTONE,
        OutputType.SPLICE_SITES, OutputType.SPLICE_SITE_USAGE, OutputType.PROCAP,
    ]

    rsid, chrom, pos, ref, alt = "rs12591983", "chr15", 58249220, "C", "T"
    out_path = OUT / f"{rsid}_predictions.npz"
    if out_path.exists():
        print(f"cached: {rsid}"); return 0

    half = INTERVAL_BP // 2
    interval = genome.Interval(chromosome=chrom, start=max(1, pos - half),
                               end=pos + half)
    variant = genome.Variant(chromosome=chrom, position=pos,
                             reference_bases=ref, alternate_bases=alt)
    t0 = time.time()
    out = client.predict_variant(interval=interval, variant=variant,
                                  requested_outputs=output_types,
                                  ontology_terms=[])

    half_disp = DISPLAY_BP // 2
    win_s_abs = max(interval.start, pos - half_disp)
    win_e_abs = min(interval.end,   pos + half_disp)
    win_s = win_s_abs - interval.start
    win_e = win_e_abs - interval.start

    payload = {
        "rsid": rsid, "chrom": chrom, "pos": pos, "ref": ref, "alt": alt,
        "gene_symbol": "ALDH1A2",
        "gene_pip": 0.65,
        "gwas_z": 5.573,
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
        ref_full = np.asarray(ref_t.values)
        alt_full = np.asarray(alt_t.values)
        if ref_full.ndim != 2 or ref_full.size == 0 or ref_full.shape[1] == 0:
            continue
        ref_win = ref_full[win_s:win_e, :]
        alt_win = alt_full[win_s:win_e, :]
        if ref_win.shape[0] == 0 or ref_win.shape[1] == 0:
            continue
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
        try:
            meta_df = ref_t.metadata.iloc[top_idx].reset_index(drop=True)
            payload[f"metadata_{key.lower()}"] = meta_df.to_csv(index=False)
        except Exception:
            payload[f"metadata_{key.lower()}"] = ref_t.metadata.to_csv(index=False)
    np.savez_compressed(out_path, **payload)
    elapsed = time.time() - t0
    print(f"{rsid} → saved {out_path.stat().st_size/1e6:.1f} MB ({elapsed:.1f}s)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
