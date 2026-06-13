"""Official AlphaGenome variant scoring using all 19 recommended scorers.

Saves both raw_score AND quantile_score (per the AlphaGenome paper / skill spec)
for every variant × scorer × biosample combination.

Input  : results/integration/FINAL_master_gene_SNP_core.tsv  (146 unique SNPs)
Output : results/alphagenome_official/
         ├── all_variant_scores_tidy.tsv      ← every (variant × scorer × track)
         ├── per_variant/{rsid}.tsv           ← per-variant tidy table
         └── ranking_by_max_quantile.tsv      ← variants ranked by max |quantile|
"""
from __future__ import annotations
import os, sys, time, traceback
from pathlib import Path
import pandas as pd
import numpy as np

HERE = Path(__file__).resolve().parent
FU   = HERE.parent
INPUT_TSV = FU / "results/integration/FINAL_master_gene_SNP_core.tsv"
OUT  = FU / "results/alphagenome_official"
PER_VAR = OUT / "per_variant"
OUT.mkdir(parents=True, exist_ok=True)
PER_VAR.mkdir(parents=True, exist_ok=True)

INTERVAL_BP = 524288   # AlphaGenome 500KB receptive field

def load_variants() -> pd.DataFrame:
    df = pd.read_csv(INPUT_TSV, sep="\t")
    df = df.dropna(subset=["rsid", "varID", "ref", "alt"])
    df = df[df["rsid"].astype(str).str.startswith("rs")]
    # Parse chrom and pos from varID like "chr8_66465182_T_C_b38"
    parts = df["varID"].str.split("_", expand=True)
    df["chrom"] = parts[0]
    df["pos"]   = pd.to_numeric(parts[1], errors="coerce").astype("Int64")
    df["ref_a"] = parts[2]
    df["alt_a"] = parts[3]
    # Single-base SNVs only
    df = df[(df["ref_a"].str.len() == 1) & (df["alt_a"].str.len() == 1)]
    df = df.drop_duplicates(subset="rsid")
    return df.reset_index(drop=True)

def main() -> int:
    api_key = os.environ.get("ALPHAGENOME_API_KEY")
    if not api_key:
        print("[ERROR] set ALPHAGENOME_API_KEY env var.", file=sys.stderr); return 1

    from alphagenome.data import genome
    from alphagenome.models import dna_client, variant_scorers

    client = dna_client.create(api_key)
    print("AG client ready.")

    # Get the 19 official recommended scorers
    recommended = variant_scorers.get_recommended_scorers(organism="human")
    print(f"Loaded {len(recommended)} recommended scorers.")

    df = load_variants()
    print(f"Variants to score: {len(df)}")

    all_tidy = []
    failed = []
    for i, v in df.iterrows():
        rsid  = v["rsid"]
        chrom = v["chrom"]
        pos   = int(v["pos"])
        ref   = v["ref_a"].upper()
        alt   = v["alt_a"].upper()
        out_path = PER_VAR / f"{rsid}.tsv"
        if out_path.exists():
            try:
                tdf = pd.read_csv(out_path, sep="\t")
                if "raw_score" in tdf.columns and "quantile_score" in tdf.columns and len(tdf) > 0:
                    all_tidy.append(tdf)
                    if (i+1) % 20 == 0: print(f"  cached {i+1}/{len(df)}: {rsid}")
                    continue
            except Exception:
                pass

        half = INTERVAL_BP // 2
        interval = genome.Interval(chromosome=chrom,
                                   start=max(1, pos - half),
                                   end=pos + half)
        variant = genome.Variant(chromosome=chrom, position=pos,
                                 reference_bases=ref, alternate_bases=alt)
        t0 = time.time()
        try:
            scores = client.score_variant(
                interval=interval, variant=variant,
                variant_scorers=recommended,
            )
            tidy = variant_scorers.tidy_scores(scores)
            tidy["rsid"] = rsid
            tidy["chrom"] = chrom
            tidy["pos"] = pos
            tidy["ref"] = ref
            tidy["alt"] = alt
            tidy.to_csv(out_path, sep="\t", index=False)
            all_tidy.append(tidy)
            elapsed = time.time() - t0
            print(f"[{i+1}/{len(df)}] {rsid} {chrom}:{pos} → {len(tidy)} rows  ({elapsed:.1f}s)")
        except Exception as e:
            print(f"[{i+1}/{len(df)}] {rsid} !! {type(e).__name__}: {e}")
            failed.append({"rsid": rsid, "error": str(e)})

    if failed:
        pd.DataFrame(failed).to_csv(OUT / "failed_variants.tsv", sep="\t", index=False)

    if not all_tidy:
        print("No results."); return 1

    tidy = pd.concat(all_tidy, ignore_index=True)
    tidy.to_csv(OUT / "all_variant_scores_tidy.tsv", sep="\t", index=False)
    print(f"\nMaster tidy table saved: {OUT/'all_variant_scores_tidy.tsv'}")
    print(f"  rows: {len(tidy):,}")
    print(f"  variants: {tidy['rsid'].nunique()}")
    print(f"  scorers: {tidy['variant_scorer'].nunique()}")
    print(f"  biosamples: {tidy['biosample_name'].nunique()}")

    # Build ranking table: per-variant max |quantile_score| across all scorers/tracks
    tidy["abs_q"] = tidy["quantile_score"].abs()
    rank_per_variant = tidy.groupby("rsid").agg(
        max_abs_quantile=("abs_q", "max"),
        max_abs_raw=("raw_score", lambda x: x.abs().max()),
        n_significant_q95=("abs_q", lambda x: (x >= 0.95).sum()),
        n_significant_q99=("abs_q", lambda x: (x >= 0.99).sum()),
        top_scorer=("variant_scorer", lambda x: x.iloc[tidy.loc[x.index, "abs_q"].idxmax() - x.index[0]] if len(x) else None),
    ).reset_index()
    rank_per_variant = rank_per_variant.sort_values("max_abs_quantile", ascending=False)
    rank_per_variant.to_csv(OUT / "ranking_by_max_quantile.tsv", sep="\t", index=False)
    print(f"\nRanking table: {OUT/'ranking_by_max_quantile.tsv'}")
    print(rank_per_variant.head(15).to_string(index=False))

    return 0

if __name__ == "__main__":
    sys.exit(main())
