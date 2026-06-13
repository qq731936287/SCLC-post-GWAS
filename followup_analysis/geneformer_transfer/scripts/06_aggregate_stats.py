#!/usr/bin/env python3
"""
Step 06 — Aggregate Geneformer perturbation cosine shifts into a tidy CSV.

Reads all .pickle from perturbation_output/**/, derives per-gene per-celltype
cosine-shift summary statistics, and writes:
  - results/perturbation_summary.csv      tidy long format
  - results/shift_pivot.csv               gene x cell_type mean cosine shift
  - results/ncells_pivot.csv              gene x cell_type N_cells
  - results/effect_tier.csv               4-tier classification
"""
import os, glob, pickle, re, numpy as np, pandas as pd
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PERT_DIR = ROOT / "perturbation_output"
OUT = ROOT / "results"
OUT.mkdir(exist_ok=True)

KO_TSV = ROOT / "data" / "ko_in_vocab.tsv"
ko = pd.read_csv(KO_TSV, sep="\t")
ensg_to_name = dict(zip(ko["ensg"], ko["feature_name"]))

TIER_BREAKS = [(1.5e-4, "Strong"),
               (5e-5,   "Moderate"),
               (1e-5,   "Weak"),
               (-1,     "Minimal")]


def tier_of(x):
    for t, lbl in TIER_BREAKS:
        if x >= t:
            return lbl
    return "Minimal"


rows = []
for pkl in sorted(PERT_DIR.glob("**/*.pickle")):
    rel = pkl.relative_to(PERT_DIR)
    parts = rel.parts
    ct_label = parts[0]
    m = re.match(r"in_silico_delete_ko_(.+?)_(?:cell_embs_dict|cls).*\.pickle", parts[-1])
    if not m:
        continue
    gene_name = m.group(1)
    with open(pkl, "rb") as f:
        data = pickle.load(f)
    for key, vals in data.items():
        cos_sims = np.asarray(vals, dtype=float)
        cos_shifts = 1.0 - cos_sims
        rows.append({
            "Cell_type": ct_label,
            "Gene_name": gene_name,
            "N_cells":   len(cos_sims),
            "Cosine_shift_mean":   float(cos_shifts.mean()),
            "Cosine_shift_std":    float(cos_shifts.std(ddof=1)) if len(cos_shifts) > 1 else 0.0,
            "Cosine_shift_median": float(np.median(cos_shifts)),
            "Cosine_shift_max":    float(cos_shifts.max()),
            "Cosine_shift_min":    float(cos_shifts.min()),
            "Cosine_shift_q25":    float(np.percentile(cos_shifts, 25)),
            "Cosine_shift_q75":    float(np.percentile(cos_shifts, 75)),
        })

df = pd.DataFrame(rows)
if df.empty:
    print("[warn] no pickles found in", PERT_DIR)
    raise SystemExit(0)

df["Tier"] = df["Cosine_shift_mean"].apply(tier_of)
df["SEM"]  = df["Cosine_shift_std"] / np.sqrt(df["N_cells"].clip(lower=1))
df["IQR"]  = df["Cosine_shift_q75"] - df["Cosine_shift_q25"]
df["CI95_lo"] = df["Cosine_shift_mean"] - 1.96 * df["SEM"]
df["CI95_hi"] = df["Cosine_shift_mean"] + 1.96 * df["SEM"]
df["Ensembl_ID"] = df["Gene_name"].map({v: k for k, v in ensg_to_name.items()}).fillna("")

df.to_csv(OUT / "perturbation_summary.csv", index=False)
print(f"[ok] {OUT/'perturbation_summary.csv'}  rows={len(df)}")

shift_pv = df.pivot_table(values="Cosine_shift_mean", index="Gene_name",
                          columns="Cell_type", aggfunc="mean")
nc_pv    = df.pivot_table(values="N_cells", index="Gene_name",
                          columns="Cell_type", aggfunc="first")
shift_pv.to_csv(OUT / "shift_pivot.csv")
nc_pv.to_csv(OUT / "ncells_pivot.csv")
print(f"[ok] {OUT/'shift_pivot.csv'}     shape={shift_pv.shape}")

tier_summary = (
    df.groupby(["Gene_name","Cell_type","Tier"])["Cosine_shift_mean"].mean().reset_index()
)
tier_summary.to_csv(OUT / "effect_tier.csv", index=False)
print(f"[ok] {OUT/'effect_tier.csv'}     rows={len(tier_summary)}")

print("\nTier counts:")
print(df["Tier"].value_counts())
print("\nTop 10 rows by shift:")
print(df.sort_values("Cosine_shift_mean", ascending=False).head(10).to_string(index=False))
