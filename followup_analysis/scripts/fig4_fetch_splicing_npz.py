"""Fetch NPZ for splicing-dominant SNPs (for fig4 splicing panel).

Targets (from ranking_by_max_quantile.tsv top splicing scorers):
  - rs77060839 : GeneMaskSplicingScorer(SPLICE_SITE_USAGE), max|q|=0.99996 (Purkinje cell)
  - rs62128457 : SpliceJunctionScorer(), max|q|=0.99987
  - rs677344   : SpliceJunctionScorer(), max|q|=0.99986

Outputs TWO NPZ per variant (matching 13_figure2b_splicing_panel.py expectations):
  - {rsid}_predictions.npz : RNA_SEQ, SPLICE_SITES, SPLICE_SITE_USAGE (+ metadata JSON)
  - {rsid}_splice.npz      : SPLICE_JUNCTIONS (+ metadata)
"""
from __future__ import annotations
import os, sys, time, json
from pathlib import Path
import numpy as np
import pandas as pd

FU   = Path("/Volumes/Lenovo K122/SCLC/followup_analysis")
RANK = FU / "results/alphagenome_official/ranking_by_max_quantile.tsv"
META = FU / "results/integration/FINAL_master_gene_SNP_core.tsv"
OUT  = FU / "results/alphagenome_official/tracks_npz_splice"
OUT.mkdir(parents=True, exist_ok=True)

INTERVAL_BP = 131_072

TARGETS = ["rs77060839", "rs62128457", "rs677344"]


def meta_to_json(meta_df) -> str:
    if meta_df is None: return json.dumps([])
    df = meta_df.reset_index(drop=True).copy()
    df["track_index"] = df.index
    if "name" not in df.columns and "biosample_name" in df.columns:
        df["name"] = df["biosample_name"]
    return df.to_json(orient="records")


def main() -> int:
    api_key = os.environ.get("ALPHAGENOME_API_KEY")
    if not api_key:
        print("[ERROR] set ALPHAGENOME_API_KEY"); return 1

    from alphagenome.data import genome
    from alphagenome.models import dna_client
    from alphagenome.models.dna_client import OutputType

    client = dna_client.create(api_key)
    print("AG client ready.")

    mm = pd.read_csv(META, sep="\t")[["rsid","varID","ref","alt","gene_symbol","gene_pip","gwas_z"]]
    mm = mm.dropna(subset=["rsid"]).drop_duplicates("rsid")
    parts = mm["varID"].fillna("").str.split("_", expand=True)
    mm["chrom"] = parts[0]; mm["pos"] = pd.to_numeric(parts[1], errors="coerce")
    mm["ref_a"] = parts[2].fillna(mm["ref"]); mm["alt_a"] = parts[3].fillna(mm["alt"])
    mm = mm[mm["rsid"].isin(TARGETS)]
    print(f"Targets resolved: {len(mm)}")
    print(mm[["rsid","chrom","pos","ref_a","alt_a","gene_symbol"]].to_string(index=False))

    for _, v in mm.iterrows():
        rsid  = str(v["rsid"]); chrom = str(v["chrom"])
        pos   = int(v["pos"]);  ref   = str(v["ref_a"]).upper(); alt = str(v["alt_a"]).upper()
        gene  = str(v.get("gene_symbol") or "")
        half  = INTERVAL_BP // 2
        interval = genome.Interval(chromosome=chrom, start=max(1, pos-half), end=pos+half)
        variant  = genome.Variant(chromosome=chrom, position=pos, reference_bases=ref, alternate_bases=alt)

        pred_path   = OUT / f"{rsid}_predictions.npz"
        splice_path = OUT / f"{rsid}_splice.npz"
        if pred_path.exists() and splice_path.exists():
            print(f"cached: {rsid}"); continue

        t0 = time.time()
        # Main: RNA + splice sites + splice usage (not junctions — need strand handling)
        print(f"[{rsid}] fetching rna_seq + splice_sites + splice_usage...")
        out_main = client.predict_variant(
            interval=interval, variant=variant,
            requested_outputs=[OutputType.RNA_SEQ, OutputType.SPLICE_SITES,
                               OutputType.SPLICE_SITE_USAGE],
            ontology_terms=[])

        print(f"[{rsid}] fetching splice_junctions...")
        try:
            out_junc = client.predict_variant(
                interval=interval, variant=variant,
                requested_outputs=[OutputType.SPLICE_JUNCTIONS],
                ontology_terms=[])
            has_junc = True
        except Exception as e:
            print(f"  splice_junctions failed: {e}")
            has_junc = False

        # ---- predictions.npz ----
        payload = {
            "variant_id": rsid, "rsid": rsid,
            "gene": gene, "gene_symbol": gene,
            "chrom": chrom,
            "variant_pos": pos, "pos": pos,
            "nea": ref, "ref": ref, "ea": alt, "alt": alt,
            "interval_start": interval.start, "interval_end": interval.end,
            "gene_pip": float(v.get("gene_pip") or np.nan),
            "gwas_z":   float(v.get("gwas_z") or np.nan),
        }
        for ot in [OutputType.RNA_SEQ, OutputType.SPLICE_SITES, OutputType.SPLICE_SITE_USAGE]:
            key = ot.name
            ref_t = getattr(out_main.reference, ot.name.lower(), None)
            alt_t = getattr(out_main.alternate, ot.name.lower(), None)
            if ref_t is None or alt_t is None: continue
            if ref_t.values.ndim != 2 or ref_t.values.shape[1] == 0: continue
            payload[f"REF_{key}"] = ref_t.values.astype(np.float32)
            payload[f"ALT_{key}"] = alt_t.values.astype(np.float32)
            payload[f"metadata_{key.lower()}"] = meta_to_json(ref_t.metadata)
        np.savez_compressed(pred_path, **payload)

        # ---- splice.npz ----
        if has_junc:
            spay = {"variant_id": rsid, "chrom": chrom, "variant_pos": pos,
                    "interval_start": interval.start, "interval_end": interval.end}
            ref_t = getattr(out_junc.reference, "splice_junctions", None)
            alt_t = getattr(out_junc.alternate, "splice_junctions", None)
            # SPLICE_JUNCTIONS metadata has junction_Start/End columns
            if ref_t is not None and alt_t is not None:
                spay["REF_SPLICE_JUNCTIONS"] = np.asarray(ref_t.values, dtype=np.float32)
                spay["ALT_SPLICE_JUNCTIONS"] = np.asarray(alt_t.values, dtype=np.float32)
                spay["metadata_splice_junctions"] = meta_to_json(ref_t.metadata)
                np.savez_compressed(splice_path, **spay)

        size_mb = pred_path.stat().st_size / 1e6
        size_mb += splice_path.stat().st_size / 1e6 if splice_path.exists() else 0
        print(f"  [{rsid}] saved {size_mb:.1f} MB ({time.time()-t0:.1f}s)")

    print("Done.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
