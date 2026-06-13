"""Build wide-format input for Fig 5 Circos plot.

Output: wide TSV with columns
  rsid, chr, pos, phenotype,
  ATAC, DNASE, RNA_SEQ, CAGE, PROCAP, CHIP_HISTONE, CHIP_TF,
  SPLICE_SITE_USAGE, SPLICE_JUNCTIONS, SPLICE_SITES, CONTACT_MAPS

Score per (rsid × assay) = max |quantile_score| across scorers × biosamples
restricted to the 12 DIFF scorers.
"""
from __future__ import annotations
import re
from pathlib import Path
import pandas as pd

FU   = Path("/Volumes/Lenovo K122/SCLC/followup_analysis")
TIDY = FU / "results/alphagenome_official/all_variant_scores_tidy.tsv"
META = FU / "results/integration/FINAL_master_gene_SNP_core.tsv"
OUT  = FU / "results/alphagenome_official/circos_input_139.tsv"

ASSAYS = ["ATAC","DNASE","RNA_SEQ","CAGE","PROCAP","CHIP_HISTONE","CHIP_TF",
          "SPLICE_SITE_USAGE","SPLICE_JUNCTIONS","SPLICE_SITES","CONTACT_MAPS"]


def out_type_from_scorer(s: str) -> str:
    m = re.search(r"requested_output=(\w+)", s)
    if m: return m.group(1)
    if "SpliceJunctionScorer" in s: return "SPLICE_JUNCTIONS"
    if "PolyadenylationScorer" in s: return "POLYADENYLATION"
    if "ContactMapScorer" in s: return "CONTACT_MAPS"
    return "UNKNOWN"


def is_diff(s: str) -> bool:
    return not re.search(r"active", s, re.IGNORECASE)


def main():
    print(f"loading {TIDY}...")
    d = pd.read_csv(TIDY, sep="\t", low_memory=False)
    d["abs_q"]   = d["quantile_score"].abs()
    d["is_diff"] = d["variant_scorer"].apply(is_diff)
    d["out"]     = d["variant_scorer"].apply(out_type_from_scorer)
    d = d[d["is_diff"]]
    print(f"rows after DIFF filter: {len(d):,}")

    # aggregate max |q| per (rsid, out)
    agg = d.groupby(["rsid","out"])["abs_q"].max().unstack(fill_value=0)
    # keep only canonical 11 assays
    for a in ASSAYS:
        if a not in agg.columns: agg[a] = 0.0
    agg = agg[ASSAYS]
    agg = agg.reset_index()

    # attach chr/pos
    m = pd.read_csv(META, sep="\t")[["rsid","varID"]]
    m = m.dropna(subset=["rsid","varID"]).drop_duplicates("rsid")
    parts = m["varID"].str.split("_", expand=True)
    m["chr"] = parts[0]
    m["pos"] = pd.to_numeric(parts[1], errors="coerce")
    m = m[["rsid","chr","pos"]]

    # rs12591983 patch (missing varID)
    if "rs12591983" not in m["rsid"].values:
        m = pd.concat([m, pd.DataFrame({"rsid":["rs12591983"], "chr":["chr15"], "pos":[58249220]})], ignore_index=True)

    out = agg.merge(m, on="rsid", how="left")
    out = out.dropna(subset=["chr","pos"])
    out["pos"] = out["pos"].astype(int)
    out["phenotype"] = "SCLC"  # single phenotype

    cols = ["rsid","chr","pos","phenotype"] + ASSAYS
    out = out[cols].sort_values(["chr","pos"])
    out.to_csv(OUT, sep="\t", index=False)
    print(f"saved: {OUT}")
    print(f"  {len(out)} variants across {out['chr'].nunique()} chromosomes")
    print(f"  assay coverage (non-zero):")
    for a in ASSAYS:
        n = (out[a] > 0).sum()
        print(f"    {a:<20} {n:3d} / {len(out)}")


if __name__ == "__main__":
    main()
