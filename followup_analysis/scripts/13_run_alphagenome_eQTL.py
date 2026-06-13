"""Run AlphaGenome on the 162 eQTL-weight SNPs from causal genes.
Input: handoff_windows/alphagenome/alphagenome_variants_eQTL.tsv
Output: results/alphagenome/eqtl_summary.tsv + raw/<rsid>.<scorer>.tsv
"""
from __future__ import annotations
import argparse, os, sys
from pathlib import Path
import pandas as pd

HERE = Path(__file__).resolve().parent
FU = HERE.parent
VARS = FU / "handoff_windows/alphagenome/alphagenome_variants_eQTL.tsv"
OUT  = FU / "results/alphagenome"
RAW  = OUT / "raw"
OUT.mkdir(parents=True, exist_ok=True); RAW.mkdir(parents=True, exist_ok=True)

def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--interval", type=int, default=524288)
    args = ap.parse_args()

    api_key = os.environ.get("ALPHAGENOME_API_KEY")
    if not api_key:
        print("[ERROR] set ALPHAGENOME_API_KEY env var first.", file=sys.stderr); return 1

    from alphagenome.data import genome
    from alphagenome.models import dna_client, variant_scorers
    client = dna_client.create(api_key)
    print("AG client ready.")

    df = pd.read_csv(VARS, sep="\t")
    df = df.dropna(subset=["chrom", "pos", "ref", "alt", "id"])
    df["pos"] = df["pos"].astype(int)
    if args.limit > 0: df = df.head(args.limit)
    print(f"Variants: {len(df)}")

    scorer_names = ["DNASE", "ATAC", "CHIP_TF", "CAGE", "RNA_SEQ",
                    "SPLICE_SITES", "SPLICE_SITE_USAGE", "POLYADENYLATION"]
    scorers = [variant_scorers.RECOMMENDED_VARIANT_SCORERS[n] for n in scorer_names]

    import numpy as np
    rows = []
    for i, v in df.iterrows():
        rsid, chrom, pos = v["id"], v["chrom"], int(v["pos"])
        ref, alt = str(v["ref"]).upper(), str(v["alt"]).upper()
        half = args.interval // 2
        try:
            results = client.score_variant(
                interval=genome.Interval(chromosome=chrom, start=max(1, pos-half), end=pos+half),
                variant=genome.Variant(chromosome=chrom, position=pos,
                                       reference_bases=ref, alternate_bases=alt),
                variant_scorers=scorers)
        except Exception as e:
            print(f"[{i+1}/{len(df)}] {rsid} !! {e}"); continue

        row = {"id": rsid, "chrom": chrom, "pos": pos, "ref": ref, "alt": alt,
               "gene": v.get("nearest_gene"), "gene_pip": v.get("gene_pip"),
               "gwas_z": v.get("gwas_z")}
        for name, ad in zip(scorer_names, results):
            try:
                tbl = ad.to_df() if hasattr(ad, "to_df") else pd.DataFrame(ad.X, index=ad.obs_names, columns=ad.var_names)
                tbl.to_csv(RAW / f"{rsid}.{name}.tsv", sep="\t")
            except Exception: pass
            X = ad.X
            if X is None or X.size == 0:
                row[f"{name}_max_abs"] = None; continue
            row[f"{name}_max_abs"] = float(np.abs(np.asarray(X)).max())
        rows.append(row)
        if (i+1) % 20 == 0 or i == len(df)-1:
            print(f"  {i+1}/{len(df)} done")

    sm = pd.DataFrame(rows)
    sm.to_csv(OUT / "eqtl_summary.tsv", sep="\t", index=False)
    print(f"\nDone. {OUT/'eqtl_summary.tsv'}  ({len(sm)} rows)")
    return 0

if __name__ == "__main__":
    sys.exit(main())
