"""Convert a cellxgene SCLC h5ad (Chan 2021 curated atlas) into a sparse
gene x cell count matrix suitable for scTenifoldKnk.

Input:  data/scrna_sclc/sclc_RU1215_epithelial.h5ad  (or larger atlas)
Output: data/scrna_sclc/sclc_<id>_counts.rds         (dgCMatrix, gene_symbol x cell)
        data/scrna_sclc/sclc_<id>_metadata.tsv       (cell metadata)

Cellxgene h5ad layout:
  adata.X        normalized log-counts (sometimes raw)
  adata.raw.X    raw counts (preferred when present)
  adata.var.feature_name  -> gene symbol
  adata.obs      cell metadata (cell_type, donor_id, disease, etc.)
"""
from __future__ import annotations
import argparse
import subprocess
import sys
from pathlib import Path

import numpy as np
import scanpy as sc
import anndata as ad
from scipy import sparse

DATA = Path("/Volumes/Lenovo K122/SCLC/followup_analysis/data/scrna_sclc")

def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--input",     default=DATA / "sclc_RU1215_epithelial.h5ad", type=Path)
    ap.add_argument("--out_rds",   default=None, type=Path)
    ap.add_argument("--out_h5ad",  default=None, type=Path)
    ap.add_argument("--max_cells", type=int, default=60000)
    ap.add_argument("--min_cells_per_gene", type=int, default=10)
    args = ap.parse_args()

    if not args.input.exists():
        print("[ERROR] input not found:", args.input); return 1
    stem = args.input.stem
    if args.out_rds  is None: args.out_rds  = DATA / f"{stem}_counts.rds"
    if args.out_h5ad is None: args.out_h5ad = DATA / f"{stem}_processed.h5ad"

    print("Reading", args.input)
    A = sc.read_h5ad(args.input)
    print("  obs:", A.n_obs, "  var:", A.n_vars)
    print("  obs cols:", list(A.obs.columns)[:20])
    print("  var cols:", list(A.var.columns)[:10])

    # 1) Use raw counts if present
    if A.raw is not None and hasattr(A.raw, "X"):
        print("Using adata.raw.X (raw counts)")
        X = A.raw.X
        var_names_raw = A.raw.var_names
    else:
        print("No .raw — using adata.X (may be normalized)")
        X = A.X
        var_names_raw = A.var_names

    # 2) Map ENSG ids -> symbol via adata.var.feature_name
    if "feature_name" in A.var.columns:
        ensg_to_sym = dict(zip(A.var.index, A.var["feature_name"]))
        if A.raw is not None and hasattr(A.raw, "var"):
            ensg_to_sym.update(dict(zip(A.raw.var.index, A.raw.var.get(
                "feature_name", A.raw.var.index))))
        symbols = np.array([ensg_to_sym.get(v, v) for v in var_names_raw])
    else:
        symbols = np.array(var_names_raw)
    A.var_names_make_unique()

    # 3) Subset to tumor cells if disease/cell_type metadata present
    keep = np.ones(A.n_obs, dtype=bool)
    for col in ("cell_type", "celltype", "Cell_type"):
        if col in A.obs.columns:
            ct = A.obs[col].astype(str)
            mask = ct.str.contains("epitheli|tumor|cancer|carcin|neuroend", case=False, regex=True, na=False)
            if mask.any():
                keep = mask.values
                print(f"  keeping {keep.sum()} cells matching tumor/epithelial in `{col}`")
            break

    # 4) Build new AnnData with raw counts, symbol-named genes
    if not isinstance(X, sparse.spmatrix):
        X = sparse.csr_matrix(X)
    Xc = X[keep, :]
    B = ad.AnnData(X=Xc, obs=A.obs.iloc[keep].copy(),
                   var=ad.utils.pd.DataFrame(index=symbols))
    B.var_names_make_unique()
    print("After tumor filter :", B.n_obs, "x", B.n_vars)

    # 5) QC: min cells per gene
    sc.pp.filter_genes(B, min_cells=args.min_cells_per_gene)
    sc.pp.filter_cells(B, min_genes=200)
    B.var["mt"] = B.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(B, qc_vars=["mt"], inplace=True, log1p=False)
    B = B[B.obs["pct_counts_mt"] < 25].copy()
    print("After QC          :", B.n_obs, "x", B.n_vars)

    # 6) Subsample if needed
    if B.n_obs > args.max_cells:
        rng = np.random.default_rng(42)
        idx = rng.choice(B.n_obs, args.max_cells, replace=False)
        B = B[idx].copy()
        print("Subsampled        :", B.n_obs)

    # 7) Save
    B.write_h5ad(args.out_h5ad)
    print("Wrote", args.out_h5ad)
    B.obs.to_csv(DATA / f"{stem}_metadata.tsv", sep="\t")

    # 8) Convert to dgCMatrix RDS
    R_SCRIPT = f'''
        suppressPackageStartupMessages({{ library(anndata); library(Matrix) }})
        a <- read_h5ad("{args.out_h5ad}")
        m <- t(a$X)                       # genes x cells
        rownames(m) <- a$var_names
        colnames(m) <- a$obs_names
        m <- as(m, "CsparseMatrix")
        saveRDS(m, "{args.out_rds}")
        cat("RDS:", "{args.out_rds}", "; dim:", dim(m), "\\n")
    '''
    subprocess.run(["Rscript", "-e", R_SCRIPT], check=True)
    return 0

if __name__ == "__main__":
    sys.exit(main())
