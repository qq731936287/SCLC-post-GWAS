"""Fetch AG predictions in the EXACT format expected by
`/Volumes/Lenovo K122/GWAS/美图参考/02_专题案例/AlphaGenome/alphagenome/11_official_track_panel.py`.

For each variant in TARGET_RSIDS, writes:
  - `{rsid}_predictions.npz`  : RNA_SEQ, DNASE (main signals) + metadata as JSON
  - `{rsid}_chip_histone.npz` : CHIP_HISTONE signals + metadata as JSON
  - `{rsid}_hic.npz`          : CONTACT_MAPS + metadata as JSON (best-effort)

Keys use the official naming:
  variant_id, gene, chrom, variant_pos, ref, alt, interval_start, interval_end,
  REF_RNA_SEQ, ALT_RNA_SEQ, REF_DNASE, ALT_DNASE,
  metadata_rna_seq (JSON), metadata_dnase (JSON),
  REF_CHIP_HISTONE, ALT_CHIP_HISTONE, metadata_chip_histone (JSON),
  REF_CONTACT_MAP, ALT_CONTACT_MAP (3D)
"""
from __future__ import annotations
import os, sys, time, json
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
FU   = HERE.parent
RANK = FU / "results/alphagenome_official/ranking_by_max_quantile.tsv"
META = FU / "results/integration/FINAL_master_gene_SNP_core.tsv"
OUT  = FU / "results/alphagenome_official/tracks_npz_official"
OUT.mkdir(parents=True, exist_ok=True)

INTERVAL_BP = 131_072  # 128 kb model window

# Top 5 DIFF + rs12591983
TARGET_RSIDS_EXTRA = ["rs12591983"]
TOP_N = 5


def main() -> int:
    api_key = os.environ.get("ALPHAGENOME_API_KEY")
    if not api_key:
        print("[ERROR] set ALPHAGENOME_API_KEY"); return 1

    from alphagenome.data import genome
    from alphagenome.models import dna_client
    from alphagenome.models.dna_client import OutputType

    client = dna_client.create(api_key)
    print("AG client ready.")

    # Resolve targets
    rank = pd.read_csv(RANK, sep="\t").sort_values("max_abs_quantile_diff", ascending=False)
    mm   = pd.read_csv(META, sep="\t")[["rsid", "varID", "ref", "alt", "gene_symbol", "gene_pip", "gwas_z"]]
    mm   = mm.dropna(subset=["rsid"]).drop_duplicates("rsid")
    rank = rank.merge(mm, on="rsid", how="left")
    # Parse chrom/pos from varID
    parts = rank["varID"].fillna("").str.split("_", expand=True)
    rank["chrom"] = parts[0]
    rank["pos"]   = pd.to_numeric(parts[1], errors="coerce")
    rank["ref_a"] = parts[2].fillna(rank["ref"])
    rank["alt_a"] = parts[3].fillna(rank["alt"])
    # rs12591983 patch
    rank.loc[rank["rsid"] == "rs12591983", ["chrom", "pos", "ref_a", "alt_a", "gene_symbol"]] = \
        ["chr15", 58249220, "C", "T", "ALDH1A2"]

    top = rank.head(TOP_N)["rsid"].tolist()
    targets = sorted(set(top + TARGET_RSIDS_EXTRA))
    sel = rank[rank["rsid"].isin(targets)].copy()
    print(f"Targets ({len(sel)}): {', '.join(sel['rsid'])}")

    for _, v in sel.iterrows():
        rsid = str(v["rsid"])
        chrom = str(v["chrom"])
        pos   = int(v["pos"])
        ref   = str(v["ref_a"]).upper()
        alt   = str(v["alt_a"]).upper()
        gene  = str(v.get("gene_symbol") or "")
        half  = INTERVAL_BP // 2

        interval = genome.Interval(chromosome=chrom, start=max(1, pos - half), end=pos + half)
        variant  = genome.Variant(chromosome=chrom, position=pos,
                                   reference_bases=ref, alternate_bases=alt)

        # Predictions split into 3 NPZ per variant
        pred_path = OUT / f"{rsid}_predictions.npz"
        chip_path = OUT / f"{rsid}_chip_histone.npz"
        hic_path  = OUT / f"{rsid}_hic.npz"

        if pred_path.exists() and chip_path.exists():
            print(f"cached: {rsid}")
            continue

        t0 = time.time()

        # Main: RNA_SEQ + DNASE + others
        print(f"[{rsid}] fetching main tracks...")
        out_main = client.predict_variant(
            interval=interval, variant=variant,
            requested_outputs=[OutputType.RNA_SEQ, OutputType.DNASE,
                               OutputType.ATAC, OutputType.CAGE,
                               OutputType.CHIP_TF, OutputType.PROCAP,
                               OutputType.SPLICE_SITES, OutputType.SPLICE_SITE_USAGE],
            ontology_terms=[],
        )

        # Separate: CHIP_HISTONE
        print(f"[{rsid}] fetching histone tracks...")
        out_hist = client.predict_variant(
            interval=interval, variant=variant,
            requested_outputs=[OutputType.CHIP_HISTONE],
            ontology_terms=[],
        )

        # Separate: CONTACT_MAPS
        print(f"[{rsid}] fetching Hi-C...")
        try:
            out_hic = client.predict_variant(
                interval=interval, variant=variant,
                requested_outputs=[OutputType.CONTACT_MAPS],
                ontology_terms=[],
            )
            has_hic = True
        except Exception as e:
            print(f"  Hi-C failed: {e}")
            has_hic = False

        def meta_to_json(meta_df) -> str:
            """Convert metadata DataFrame to JSON (records orient) for official script."""
            if meta_df is None:
                return json.dumps([])
            # Keep compact: records orient
            df = meta_df.reset_index(drop=True).copy()
            df["track_index"] = df.index
            # Ensure 'name' column exists (for pick_track_row)
            if "name" not in df.columns and "biosample_name" in df.columns:
                df["name"] = df["biosample_name"]
            return df.to_json(orient="records")

        # ===== Main predictions =====
        payload = {
            "variant_id": rsid, "rsid": rsid,
            "gene": gene, "gene_symbol": gene,
            "chrom": chrom,
            "variant_pos": pos, "pos": pos,
            "nea": ref, "ref": ref,
            "ea":  alt, "alt": alt,
            "interval_start": interval.start,
            "interval_end":   interval.end,
            "gene_pip":       float(v.get("gene_pip") or np.nan),
            "gwas_z":         float(v.get("gwas_z") or np.nan),
        }
        for ot in [OutputType.RNA_SEQ, OutputType.DNASE, OutputType.ATAC,
                   OutputType.CAGE, OutputType.CHIP_TF, OutputType.PROCAP,
                   OutputType.SPLICE_SITES, OutputType.SPLICE_SITE_USAGE]:
            key = ot.name
            ref_t = getattr(out_main.reference, ot.name.lower(), None)
            alt_t = getattr(out_main.alternate, ot.name.lower(), None)
            if ref_t is None or alt_t is None: continue
            if ref_t.values.ndim != 2 or ref_t.values.shape[1] == 0: continue
            payload[f"REF_{key}"] = ref_t.values.astype(np.float32)
            payload[f"ALT_{key}"] = alt_t.values.astype(np.float32)
            payload[f"metadata_{key.lower()}"] = meta_to_json(ref_t.metadata)
        np.savez_compressed(pred_path, **payload)

        # ===== Histone =====
        hpay = {
            "variant_id": rsid, "chrom": chrom, "variant_pos": pos,
            "interval_start": interval.start, "interval_end": interval.end,
        }
        ref_t = getattr(out_hist.reference, "chip_histone", None)
        alt_t = getattr(out_hist.alternate, "chip_histone", None)
        if ref_t is not None and alt_t is not None and ref_t.values.ndim == 2:
            hpay["REF_CHIP_HISTONE"] = ref_t.values.astype(np.float32)
            hpay["ALT_CHIP_HISTONE"] = alt_t.values.astype(np.float32)
            hpay["metadata_chip_histone"] = meta_to_json(ref_t.metadata)
            np.savez_compressed(chip_path, **hpay)

        # ===== Hi-C =====
        if has_hic:
            cpay = {
                "variant_id": rsid, "chrom": chrom, "variant_pos": pos,
                "interval_start": interval.start, "interval_end": interval.end,
            }
            ref_t = getattr(out_hic.reference, "contact_maps", None)
            alt_t = getattr(out_hic.alternate, "contact_maps", None)
            if ref_t is not None and alt_t is not None:
                cpay["REF_CONTACT_MAP"] = np.asarray(ref_t.values, dtype=np.float32)
                cpay["ALT_CONTACT_MAP"] = np.asarray(alt_t.values, dtype=np.float32)
                cpay["metadata_contact_maps"] = meta_to_json(ref_t.metadata)
                np.savez_compressed(hic_path, **cpay)

        size_mb = (pred_path.stat().st_size + chip_path.stat().st_size) / 1e6
        print(f"  [{rsid}] saved {size_mb:.1f} MB  ({time.time()-t0:.1f}s)")

    print("Done.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
