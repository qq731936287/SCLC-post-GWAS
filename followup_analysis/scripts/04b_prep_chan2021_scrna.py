"""Convert Chan 2021 SCLC scRNA-seq (GSE164019_RAW.tar) into a sparse
gene x cell count matrix suitable for scTenifoldKnk.

Pipeline:
  1. Untar GSE164019_RAW.tar  (per-sample 10x bundles)
  2. Read each sample with scanpy.read_10x_mtx -> AnnData
  3. Concatenate all samples; harmonize gene symbols (keep symbols, not IDs)
  4. Optional QC filter (min_genes=200, min_cells=3, max_mt%=20)
  5. Subset to tumor-enriched cells when annotation is available; otherwise
     use the full matrix (scTenifoldKnk will subsample 500-cell sub-networks
     internally).
  6. Save as sparse dgCMatrix in a .rds for the R pipeline (via anndata2ri)

Usage:
    python 04b_prep_chan2021_scrna.py [--max_cells 60000]
"""
from __future__ import annotations
import argparse
import gzip
import os
import shutil
import subprocess
import sys
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad

DATA = Path("/Volumes/Lenovo K122/SCLC/followup_analysis/data/scrna_sclc")
TAR  = DATA / "GSE164019_RAW.tar"
RAW  = DATA / "raw"
OUT  = DATA / "sclc_chan2021_processed.h5ad"
RDS  = DATA / "sclc_chan2021_counts.rds"

def untar() -> None:
    RAW.mkdir(parents=True, exist_ok=True)
    if any(RAW.iterdir()):
        print("Already extracted -> skipping tar"); return
    print("Extracting", TAR, "...")
    with tarfile.open(TAR) as t:
        t.extractall(RAW)
    print("Extracted to", RAW)

def stage_10x_per_sample() -> dict[str, Path]:
    """Group GEO files by sample id (GSM#######) into 10x-style folders."""
    sample_map: dict[str, Path] = {}
    for f in sorted(RAW.iterdir()):
        if not f.is_file(): continue
        name = f.name
        # Each Chan 2021 file is e.g. GSM5009358_RU581_matrix.mtx.gz
        if not name.startswith("GSM"): continue
        gsm = name.split("_")[0]
        sub = RAW / gsm
        sub.mkdir(exist_ok=True)
        # Re-name to canonical 10x trio
        if "matrix.mtx" in name:
            target = sub / "matrix.mtx.gz" if name.endswith(".gz") else sub / "matrix.mtx"
        elif "barcodes" in name:
            target = sub / "barcodes.tsv.gz" if name.endswith(".gz") else sub / "barcodes.tsv"
        elif "features" in name or "genes" in name:
            target = sub / "features.tsv.gz" if name.endswith(".gz") else sub / "genes.tsv"
        else:
            continue
        if not target.exists():
            shutil.copy(f, target)
        sample_map[gsm] = sub
    return sample_map

def load_concat(samples: dict[str, Path]) -> ad.AnnData:
    objs = []
    for gsm, folder in samples.items():
        try:
            a = sc.read_10x_mtx(folder, var_names="gene_symbols", cache=False)
        except Exception as e:
            print(f"  [skip] {gsm}: {e}"); continue
        a.var_names_make_unique()
        a.obs["sample"] = gsm
        a.obs_names = [f"{gsm}_{b}" for b in a.obs_names]
        objs.append(a)
        print(f"  loaded {gsm}: {a.n_obs} cells x {a.n_vars} genes")
    if not objs:
        raise RuntimeError("No 10x bundles successfully loaded.")
    A = ad.concat(objs, join="inner", merge="same")
    A.var_names_make_unique()
    print(f"Concat: {A.n_obs} cells x {A.n_vars} genes")
    return A

def qc(A: ad.AnnData) -> ad.AnnData:
    A.var["mt"] = A.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(A, qc_vars=["mt"], inplace=True, log1p=False)
    keep = (A.obs["n_genes_by_counts"] > 200) & (A.obs["pct_counts_mt"] < 20)
    A = A[keep].copy()
    sc.pp.filter_genes(A, min_cells=3)
    print(f"After QC : {A.n_obs} cells x {A.n_vars} genes")
    return A

def maybe_subsample(A: ad.AnnData, n: int) -> ad.AnnData:
    if A.n_obs <= n: return A
    rng = np.random.default_rng(42)
    idx = rng.choice(A.n_obs, size=n, replace=False)
    A = A[idx].copy()
    print(f"Subsampled to {A.n_obs} cells")
    return A

def write_outputs(A: ad.AnnData):
    A.write_h5ad(OUT)
    print("Wrote", OUT)
    # Convert to dgCMatrix RDS via R+anndata2ri to avoid Python -> R glue.
    R_SCRIPT = f'''
        suppressPackageStartupMessages({{ library(anndata); library(Matrix) }})
        a <- read_h5ad("{OUT}")
        m <- t(a$X)                       # genes x cells
        rownames(m) <- a$var_names
        colnames(m) <- a$obs_names
        m <- as(m, "CsparseMatrix")
        saveRDS(m, "{RDS}")
        cat("RDS:", "{RDS}", "; dim:", dim(m), "\\n")
    '''
    subprocess.run(["Rscript", "-e", R_SCRIPT], check=True)

def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--max_cells", type=int, default=60000)
    args = ap.parse_args()
    untar()
    samples = stage_10x_per_sample()
    if not samples:
        print("No GSM samples found in", RAW); return 1
    A = load_concat(samples)
    A = qc(A)
    A = maybe_subsample(A, args.max_cells)
    write_outputs(A)
    return 0

if __name__ == "__main__":
    sys.exit(main())
