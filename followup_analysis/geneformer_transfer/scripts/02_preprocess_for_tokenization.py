#!/usr/bin/env python3
"""
Step 02 — Preprocess SCLC scRNA h5ad for Geneformer V2 tokenization.

Verifies raw counts, Ensembl IDs, cell_type as string, and n_counts.
Subsamples to <=5000 cells per cell_type to keep tokenizer memory bounded.

Inputs : data/sclc_scrna_for_geneformer.h5ad
Outputs: data/sclc_subsampled.h5ad
         data/for_tokenize/sclc_subsampled.h5ad  (symlink for tokenizer dir)
"""
import os, sys, numpy as np, scanpy as sc
from pathlib import Path
from scipy.sparse import issparse

ROOT = Path(__file__).resolve().parent.parent
SRC  = ROOT / "data" / "sclc_scrna_for_geneformer.h5ad"
SUB  = ROOT / "data" / "sclc_subsampled.h5ad"
TOK_DIR = ROOT / "data" / "for_tokenize"
TOK_DIR.mkdir(parents=True, exist_ok=True)

MAX_PER_CT = int(os.environ.get("MAX_PER_CT", 5000))
MIN_COUNTS_PER_CELL = 200
MIN_CELLS_PER_GENE  = 3
SEED = 42

print(f"[1] read {SRC}")
a = sc.read_h5ad(SRC)
print("  shape:", a.shape)

print(f"[2] sanity: raw counts in .X")
sample = a.X[:20, :100].toarray() if issparse(a.X) else a.X[:20, :100]
assert np.allclose(sample, np.round(sample), atol=1e-6), "X is not raw counts!"
assert (sample >= 0).all(), "Negative values found!"

print(f"[3] sanity: Ensembl IDs unversioned")
assert all(not v.startswith("ENSG") or "." not in v for v in a.var_names[:50])

print(f"[4] cell_type as string")
a.obs["cell_type"] = a.obs["cell_type"].astype(str)

print(f"[5] QC filter: min_counts>={MIN_COUNTS_PER_CELL}, min_cells>={MIN_CELLS_PER_GENE}")
sc.pp.filter_cells(a, min_counts=MIN_COUNTS_PER_CELL)
sc.pp.filter_genes(a, min_cells=MIN_CELLS_PER_GENE)
if issparse(a.X):
    a.obs["n_counts"] = np.asarray(a.X.sum(axis=1)).flatten().astype(np.float32)
else:
    a.obs["n_counts"] = a.X.sum(axis=1).astype(np.float32)
print("  after QC:", a.shape)

print(f"[6] subsample to <={MAX_PER_CT} cells per cell_type")
rng = np.random.default_rng(SEED)
keep = []
for ct, n in a.obs["cell_type"].value_counts().items():
    idx = np.where(a.obs["cell_type"].values == ct)[0]
    if len(idx) > MAX_PER_CT:
        idx = rng.choice(idx, MAX_PER_CT, replace=False)
    keep.extend(idx.tolist())
keep = sorted(keep)
a = a[keep].copy()
print("  subsampled:", a.shape)
print("  cell_type:", a.obs["cell_type"].value_counts().to_dict())

print(f"[7] write {SUB}")
a.write_h5ad(SUB, compression="gzip")

link = TOK_DIR / "sclc_subsampled.h5ad"
if link.exists() or link.is_symlink():
    link.unlink()
os.symlink(os.path.abspath(SUB), link)
print(f"[8] symlinked tokenizer dir: {link} -> {SUB}")

print("\nDone.")
