"""Run AlphaGenome on SCLC cTWAS high-PIP SNPs + GWAS leads.

Input : handoff_windows/alphagenome/alphagenome_variants.tsv  (with REF/ALT)
Output: results/alphagenome/
        summary.tsv                 — per-variant one-line summary
        raw/<rsid>.<scorer>.tsv     — per-scorer AnnData table flattened

Usage :
    export ALPHAGENOME_API_KEY=...    # DO NOT commit this key
    python3 scripts/08_run_alphagenome.py [--limit N] [--interval 524288]

Coords: GRCh38. Interval centered on variant, default 524,288 bp
(AlphaGenome SEQUENCE_LENGTH_500KB).
"""
from __future__ import annotations
import argparse
import os
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
FU   = HERE.parent
VARS = FU / "handoff_windows/alphagenome/alphagenome_variants.tsv"
OUT  = FU / "results/alphagenome"
RAW  = OUT / "raw"
OUT.mkdir(parents=True, exist_ok=True)
RAW.mkdir(parents=True, exist_ok=True)

def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=0, help="Only run first N variants (0 = all)")
    ap.add_argument("--interval", type=int, default=524288,
                    help="AlphaGenome interval length around variant")
    ap.add_argument("--tissue", default="UBERON:0002048",
                    help="Ontology filter for tissues (default: UBERON:0002048 = lung)")
    args = ap.parse_args()

    api_key = os.environ.get("ALPHAGENOME_API_KEY")
    if not api_key:
        print("[ERROR] set ALPHAGENOME_API_KEY env var first.", file=sys.stderr); return 1

    from alphagenome.data import genome
    from alphagenome.models import dna_client, variant_scorers

    client = dna_client.create(api_key)
    print("AlphaGenome client ready.")

    df = pd.read_csv(VARS, sep="\t")
    df = df.dropna(subset=["chrom", "pos", "ref", "alt", "id"])
    df = df[df["pos"].apply(lambda x: str(x).lower() not in ("nan", "na", "none", ""))]
    df["pos"] = df["pos"].astype(int)
    if args.limit > 0:
        df = df.head(args.limit)
    print(f"Variants to score: {len(df)}")

    # Pick scorers we want: regulatory + RNA + splice
    scorer_names = ["DNASE", "ATAC", "CHIP_TF", "CAGE", "RNA_SEQ",
                    "SPLICE_SITES", "SPLICE_SITE_USAGE", "POLYADENYLATION"]
    scorers = [variant_scorers.RECOMMENDED_VARIANT_SCORERS[n] for n in scorer_names]
    print("Scorers:", ", ".join(scorer_names))

    rows = []
    for i, v in df.iterrows():
        rsid, chrom = v["id"], v["chrom"]
        pos = int(v["pos"])
        ref = str(v["ref"]).upper() if pd.notna(v["ref"]) else None
        alt = str(v["alt"]).upper() if pd.notna(v["alt"]) else None
        if not ref or not alt or ref == "N" or alt == "N":
            print(f"  [skip] {rsid}: missing REF/ALT"); continue
        half = args.interval // 2
        interval = genome.Interval(chromosome=chrom,
                                   start=max(1, pos - half),
                                   end=pos + half)
        variant = genome.Variant(chromosome=chrom, position=pos,
                                 reference_bases=ref, alternate_bases=alt)
        print(f"[{i+1}/{len(df)}] {rsid} {chrom}:{pos} {ref}>{alt}  nearest={v.get('nearest_gene')}")
        try:
            results = client.score_variant(
                interval=interval, variant=variant, variant_scorers=scorers)
        except Exception as e:
            print(f"    !! failed: {e}"); continue

        # Each result is an AnnData with genes x tracks. Summarize the max |score|
        # across any lung track per scorer.
        summary = {"id": rsid, "chrom": chrom, "pos": pos, "ref": ref, "alt": alt,
                   "gwas_z": v.get("gwas_z"),
                   "ctwas_pip": v.get("ctwas_pip"),
                   "nearest_gene": v.get("nearest_gene"),
                   "source": v.get("source")}
        for name, ad in zip(scorer_names, results):
            # Save raw
            try:
                tbl = ad.to_df() if hasattr(ad, "to_df") else pd.DataFrame(ad.X, index=ad.obs_names, columns=ad.var_names)
                tbl.to_csv(RAW / f"{rsid}.{name}.tsv", sep="\t")
            except Exception:
                pass
            # Extract lung-relevant max |effect| (across genes × tracks)
            X = ad.X
            if X is None or X.size == 0:
                summary[f"{name}_max_abs"] = None
                summary[f"{name}_n_tracks"] = 0
                continue
            import numpy as np
            abs_X = np.abs(np.asarray(X))
            # Filter tracks by tissue ontology if present
            if "ontology_curie" in ad.var.columns:
                mask = ad.var["ontology_curie"].astype(str).str.contains(
                    args.tissue.split(":")[1], na=False, regex=False)
                if mask.any():
                    abs_X = abs_X[:, mask.values]
                    summary[f"{name}_n_tracks"] = int(mask.sum())
                else:
                    summary[f"{name}_n_tracks"] = int(ad.n_vars)
            else:
                summary[f"{name}_n_tracks"] = int(ad.n_vars)
            summary[f"{name}_max_abs"] = float(abs_X.max()) if abs_X.size else None
        rows.append(summary)
        print(f"    ok → max |effect| per scorer:", {k.split('_max')[0]: f"{summary.get(k):.3f}" if summary.get(k) else "—"
                                                     for k in summary if k.endswith("_max_abs")})

    sm = pd.DataFrame(rows)
    sm.to_csv(OUT / "summary.tsv", sep="\t", index=False)
    print(f"\nDone. Summary: {OUT/'summary.tsv'}  ({len(sm)} rows)")
    return 0

if __name__ == "__main__":
    sys.exit(main())
