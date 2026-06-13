#!/usr/bin/env python3
"""Extract mean REF/ALT track signals from AG NPZs for nested circos figure.

Outputs:
  - fig5C_track_long.tsv  : long format (rsid, assay, rel_pos, ref, alt)
  - fig5C_sector_meta.tsv : per-SNP metadata (rsid, chr, pos, gene, interval_start, interval_end)
"""
import os
import numpy as np
import pandas as pd
from pathlib import Path

NPZ_DIR = Path("/Volumes/Lenovo K122/SCLC/followup_analysis/results/alphagenome_official/tracks_npz")
OUT_DIR = Path("/Volumes/Lenovo K122/SCLC/followup_analysis/results/alphagenome_official")

ASSAYS = ["ATAC", "DNASE", "RNA_SEQ", "CAGE"]  # 4 main tracks that have top-k arrays
N_SAMPLES = 400  # downsample 32768bp → 400 points per track per SNP

files = sorted([f for f in NPZ_DIR.glob("*_predictions.npz") if not f.name.startswith("._")])
print(f"Found {len(files)} NPZ files")

long_rows = []
meta_rows = []
for f in files:
    d = np.load(f, allow_pickle=True)
    rsid = str(d["rsid"])
    chrom = str(d["chrom"])
    pos = int(d["pos"])
    gene = str(d["gene_symbol"])
    i0 = int(d["interval_start"])
    i1 = int(d["interval_end"])
    Lbp = i1 - i0
    meta_rows.append({"rsid": rsid, "chr": chrom, "pos": pos, "gene": gene,
                      "interval_start": i0, "interval_end": i1})

    # downsample indices
    idx = np.linspace(0, Lbp - 1, N_SAMPLES).astype(int)

    for assay in ASSAYS:
        ref_key = f"REF_{assay}"
        alt_key = f"ALT_{assay}"
        if ref_key not in d:
            continue
        ref_arr = d[ref_key]   # (Lbp, K)
        alt_arr = d[alt_key]
        # average across top-k tracks (axis 1)
        ref_mean = ref_arr.mean(axis=1)
        alt_mean = alt_arr.mean(axis=1)
        ref_ds = ref_mean[idx]
        alt_ds = alt_mean[idx]
        for j, bp_idx in enumerate(idx):
            long_rows.append({
                "rsid": rsid, "assay": assay,
                "rel_pos": j / (N_SAMPLES - 1),   # 0..1
                "ref": float(ref_ds[j]),
                "alt": float(alt_ds[j]),
            })
    print(f"  {rsid} [{gene}] {chrom}:{pos:,}  done")

long_df = pd.DataFrame(long_rows)
meta_df = pd.DataFrame(meta_rows).drop_duplicates("rsid")
long_df.to_csv(OUT_DIR / "fig5C_track_long.tsv", sep="\t", index=False)
meta_df.to_csv(OUT_DIR / "fig5C_sector_meta.tsv", sep="\t", index=False)
print(f"\nLong rows: {len(long_df)}  Meta rows: {len(meta_df)}")
print(f"Saved to {OUT_DIR}")
