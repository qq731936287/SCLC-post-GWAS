"""Score rs12591983 (the strict-causal SNP missed by script 16).

rs12591983 has empty varID in FINAL_master_gene_SNP_core.tsv (because it has
no eQTL model), so `load_variants` in script 16 dropped it. Per the old AG
run summary, rs12591983 = chr15:58249220 C>T (ALDH1A2).

This patch scores just that one variant using the same 19 recommended scorers
and concatenates into the master tidy + ranking tables.
"""
from __future__ import annotations
import os, sys, time
from pathlib import Path
import pandas as pd
import numpy as np

HERE = Path(__file__).resolve().parent
FU   = HERE.parent
OUT  = FU / "results/alphagenome_official"
PER_VAR = OUT / "per_variant"

INTERVAL_BP = 524288


def main() -> int:
    api_key = os.environ.get("ALPHAGENOME_API_KEY")
    if not api_key:
        print("[ERROR] set ALPHAGENOME_API_KEY env var.", file=sys.stderr); return 1

    from alphagenome.data import genome
    from alphagenome.models import dna_client, variant_scorers

    client = dna_client.create(api_key)
    print("AG client ready.")

    recommended = variant_scorers.get_recommended_scorers(organism="human")

    rsid, chrom, pos, ref, alt = "rs12591983", "chr15", 58249220, "C", "T"
    out_path = PER_VAR / f"{rsid}.tsv"
    if out_path.exists():
        print(f"Already scored: {out_path}"); return 0

    half = INTERVAL_BP // 2
    interval = genome.Interval(chromosome=chrom,
                               start=max(1, pos - half),
                               end=pos + half)
    variant = genome.Variant(chromosome=chrom, position=pos,
                             reference_bases=ref, alternate_bases=alt)
    t0 = time.time()
    scores = client.score_variant(interval=interval, variant=variant,
                                  variant_scorers=recommended)
    tidy = variant_scorers.tidy_scores(scores)
    tidy["rsid"] = rsid
    tidy["chrom"] = chrom
    tidy["pos"] = pos
    tidy["ref"] = ref
    tidy["alt"] = alt
    tidy.to_csv(out_path, sep="\t", index=False)
    print(f"{rsid} → {len(tidy)} rows ({time.time()-t0:.1f}s)  saved: {out_path}")

    # Rebuild master tidy table
    print("Rebuilding master tidy table ...")
    master = OUT / "all_variant_scores_tidy.tsv"
    existing = pd.read_csv(master, sep="\t", low_memory=False)
    combined = pd.concat([existing, tidy], ignore_index=True)
    combined.to_csv(master, sep="\t", index=False)
    print(f"Master: {len(combined):,} rows ({combined['rsid'].nunique()} variants)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
