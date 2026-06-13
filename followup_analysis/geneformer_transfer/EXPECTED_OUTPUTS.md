# Expected outputs spec — for reproducibility & receiver-side parsing

After `bash scripts/run_all.sh` finishes, these files must exist and follow
the schemas below.

## 1. `results/perturbation_summary.csv`

Tidy long format, **one row per (KO gene, cell-type scope)**.

| column | type | description |
|---|---|---|
| Cell_type | str | "all" or the cell_type label (e.g. "SCLC-N") |
| Gene_name | str | HGNC gene symbol |
| Ensembl_ID | str | unversioned ENSG id |
| N_cells | int | cells used in this perturbation |
| Cosine_shift_mean | float | mean of (1 - cos(WT, KO)) |
| Cosine_shift_std | float | sample std (ddof=1) |
| Cosine_shift_median | float | |
| Cosine_shift_q25 | float | |
| Cosine_shift_q75 | float | |
| Cosine_shift_max | float | |
| Cosine_shift_min | float | |
| Tier | str | Strong / Moderate / Weak / Minimal |
| SEM | float | std / sqrt(N_cells) |
| IQR | float | q75 - q25 |
| CI95_lo | float | mean - 1.96*SEM |
| CI95_hi | float | mean + 1.96*SEM |

Expected size: 36 KO × 3 scopes (all + 2 cell types) ≈ 108 rows (some rows
may be missing if a cell type has too few expressing cells; `06_aggregate_stats.py`
will simply skip those).

## 2. `results/shift_pivot.csv`

Matrix form, **rows = Gene_name, cols = Cell_type (incl. "all"), values = Cosine_shift_mean**.

Expected dim: ~36 × 3.

## 3. `results/ncells_pivot.csv`

Same dim as above, values = N_cells (int).

## 4. `results/effect_tier.csv`

| column | type |
|---|---|
| Gene_name | str |
| Cell_type | str |
| Tier | str |
| Cosine_shift_mean | float |

## 5. `perturbation_output/`

Raw pickle outputs from Geneformer's `InSilicoPerturber`. Path pattern:

```
perturbation_output/
├── all/
│   └── ko_<GENE>/in_silico_delete_ko_<GENE>_cell_embs_dict_*.pickle
├── SCLC-N/
│   └── ko_<GENE>/in_silico_delete_ko_<GENE>_<CT>_cell_embs_dict_*.pickle
└── SCLC-A/
    └── ko_<GENE>/...
```

Each pickle is `dict[(gene_tokens_key, emb_type)] -> list[float]` where
`emb_type == "cls"` and the list contains `cos(WT, KO)` per cell.

## 6. `embeddings/sclc_embs.csv` (optional)

WT CLS embeddings for downstream UMAP / sanity check.

| col | type |
|---|---|
| 0..255 | float | 256-d Geneformer CLS embedding |
| cell_type | str | preserved from h5ad obs |

## Sanity checks the receiver should run

```python
import pandas as pd
df = pd.read_csv("results/perturbation_summary.csv")

assert df["Cosine_shift_mean"].between(0, 0.5).all(), "shift out of range"
assert df["N_cells"].min() > 0
assert df["Cosine_shift_mean"].max() > 1e-5, "no detectable perturbation -> setup bug"

# top 10 strongest
print(df.sort_values("Cosine_shift_mean", ascending=False).head(10))
```

## Failure modes -> diagnostics

| symptom | likely cause |
|---|---|
| All shifts < 1e-6 | wrong V2 token dict (V1 used by accident) |
| `N_cells` always 0 in cell-type scopes | `cell_type` was categorical, not str |
| OOM mid-loop | reduce `FORWARD_BATCH_SIZE` |
| `Gene not in vocab` for all KOs | ENSG version suffix not stripped (re-run step 02) |
| Empty pickles in some scopes | gene not expressed in that cell_type — expected, ignore |
