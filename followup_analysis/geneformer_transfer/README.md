# Geneformer V2 in-silico KO — SCLC transfer package

This package runs **Geneformer V2-104M zero-shot in-silico knockout** for 36
cTWAS-prioritized SCLC causal genes on a single-cell RNA-seq reference of
SCLC epithelium (RU1215, n=3,923 cells). It is the GPU-side replacement for the
scTenifoldKnk layer of the post-GWAS pipeline.

## Why Geneformer instead of scTenifoldKnk

| | scTenifoldKnk | Geneformer V2 |
|---|---|---|
| Foundation | per-project co-expression network | 95M-cell pretrained transformer |
| Output | manifold distance + Z + p | cosine shift between WT and KO CLS embeddings |
| Hardware | CPU (R) | NVIDIA GPU strongly recommended |
| Sample-size sensitivity | high (<5k cells unstable) | robust |
| Per-gene context | population-level | per-cell, then aggregated |

Geneformer's CLS-embedding shift is widely accepted in 2024–25 literature as a
proxy for transcriptomic perturbation magnitude, but should be reported as a
hypothesis-generating prediction (Huang et al. 2025).

## Hardware requirements

- NVIDIA GPU with >= 24 GB VRAM (V100/A100/RTX 3090 ok; T4 16GB borderline,
  reduce `FORWARD_BATCH_SIZE` to 4)
- CUDA 11.8+
- 50 GB disk for Geneformer repo + intermediate outputs
- ~6–10 GB RAM during tokenization

## Software requirements

- conda or miniconda
- git + git-lfs (for cloning Geneformer-V2-104M weights from HuggingFace)
- Linux strongly preferred; macOS works but no GPU acceleration

---

## Quick start (3 commands)

```bash
# 0. unpack and enter
tar xzf geneformer_transfer.tar.gz && cd geneformer_transfer

# 1. install Geneformer + create conda env (one-time, ~10 min)
bash scripts/01_setup_environment.sh

# 2. run the full pipeline
bash scripts/run_all.sh
```

---

## Step-by-step

### Step 1 — environment

```bash
bash scripts/01_setup_environment.sh
# clones https://huggingface.co/ctheodoris/Geneformer to ~/Geneformer
# creates conda env `geneformer` (python 3.10)
# installs torch + transformers + datasets + scanpy + Geneformer pkg
# verifies CUDA
```

### Step 2 — preprocess (CPU, ~1 min)

```bash
conda activate geneformer
python scripts/02_preprocess_for_tokenization.py
# QC filters cells/genes, ensures cell_type is string,
# subsamples to <=5000 per cell_type, writes data/sclc_subsampled.h5ad
```

### Step 3 — tokenize (CPU, ~2 min)

```bash
python scripts/03_tokenize.py
# rank-encodes each cell with V2 vocabulary
# writes tokenized/sclc.dataset/
```

### Step 4 — verify KO list (CPU, instant)

```bash
python scripts/04_verify_genes_in_vocab.py
# 36 KO candidates from data/ko_candidates.tsv -> data/ko_in_vocab.tsv
# any gene not in V2 vocab is moved to data/ko_missing.tsv
```

### Step 5 — perturbation (GPU, ~30–90 min depending on GPU)

```bash
python scripts/05_run_perturbation.py
# Two phases per gene:
#   A) all cells (filter_data=None)
#   B) per cell_type filter (SCLC-A, SCLC-N)
# Output: perturbation_output/<scope>/ko_<GENE>/*.pickle
```

Knobs (env vars):
- `MAX_NCELLS=2000` — max cells per perturbation
- `FORWARD_BATCH_SIZE=10` — reduce if GPU OOM (try 4)
- `RUN_PER_CELLTYPE=1` — set 0 to skip per-celltype phase
- `NPROC=4` — workers

### Step 6 — aggregate (CPU, ~30 sec)

```bash
python scripts/06_aggregate_stats.py
# results/perturbation_summary.csv  (tidy long)
# results/shift_pivot.csv            (gene x cell_type mean cosine shift)
# results/ncells_pivot.csv           (gene x cell_type N_cells)
# results/effect_tier.csv            (Strong/Moderate/Weak/Minimal)
```

### Step 7 — embeddings (optional, GPU, ~2 min)

```bash
python scripts/07_extract_embeddings.py
# embeddings/sclc_embs.csv  (5000 x 256 + cell_type)
```

---

## What to send back

After `run_all.sh` finishes, send these directories back (compress):

```
geneformer_transfer/
├── results/                               <-- always
│   ├── perturbation_summary.csv
│   ├── shift_pivot.csv
│   ├── ncells_pivot.csv
│   └── effect_tier.csv
├── perturbation_output/                    <-- ~10 MB, send if disk allows
│   └── <scope>/ko_<GENE>/*.pickle
├── embeddings/                             <-- optional
│   └── sclc_embs.csv
└── logs/                                   <-- if you redirected stdout
```

`results/` alone is sufficient for downstream figures and manuscript.

---

## Effect-tier thresholds (Huang et al. 2025 convention)

| Tier | Cosine shift |
|---|---|
| Strong | >= 1.5e-4 |
| Moderate | 5e-5 to 1.5e-4 |
| Weak | 1e-5 to 5e-5 |
| Minimal | < 1e-5 |

---

## Package contents

```
geneformer_transfer/
├── README.md                                    # this file
├── data/
│   ├── sclc_scrna_for_geneformer.h5ad           # 33 MB, raw counts, ENSG ids
│   └── ko_candidates.tsv                        # 36 cTWAS PIP>0.5 expressed genes
├── scripts/
│   ├── 01_setup_environment.sh                  # one-time env install
│   ├── 02_preprocess_for_tokenization.py        # QC + subsample
│   ├── 03_tokenize.py                           # V2 tokenizer
│   ├── 04_verify_genes_in_vocab.py              # ENSG vs V2 dict
│   ├── 05_run_perturbation.py                   # main GPU loop
│   ├── 06_aggregate_stats.py                    # tidy + pivots
│   ├── 07_extract_embeddings.py                 # optional UMAP source
│   └── run_all.sh                               # one-click runner
└── EXPECTED_OUTPUTS.md                          # column spec for the CSVs
```

---

## Key gotchas (preempt)

1. **GPU memory** — V2-104M needs ~14–18 GB at batch_size=10. If OOM, set
   `FORWARD_BATCH_SIZE=4`.
2. **Single-gene perturbation** — Each KO must be passed as a 1-element list.
   `05_run_perturbation.py` already loops; do not pass multiple genes.
3. **`cell_type` must be string, not categorical** — already handled in `02`.
4. **V2 dictionary suffix `_gc104M`** — `04_verify_genes_in_vocab.py` uses
   the correct file. Do not switch to V1 dictionary.
5. **Only 36 of 61 cTWAS PIP>0.5 genes are expressed in this scRNA reference**
   (>=5% of cells). The other 25 (e.g. olfactory, brain-restricted) cannot
   be meaningfully perturbed in lung epithelium.
6. **Reporting language** — frame results as "predicted transcriptomic shifts"
   (zero-shot prediction), not phenotypic outcomes.

---

## Time + cost budget

| Phase | Time on A100 | Time on RTX 3090 | Time on T4 |
|---|---|---|---|
| Tokenize 3.9 K cells | 1 min (CPU) | 1 min (CPU) | 1 min (CPU) |
| Perturbation 36 KO × 3 scopes | 25 min | 50 min | 90 min |
| Aggregate | 30 s | 30 s | 30 s |
| Embeddings 5K cells | 1 min | 2 min | 4 min |

Total wall-clock: **30–95 min** depending on GPU.

---

## Citations

- Theodoris CV et al. (2023, 2024) Transfer learning enables predictions in
  network biology. *Nature*.
- Geneformer V2-104M model card: <https://huggingface.co/ctheodoris/Geneformer>
- Huang Y et al. (2025) Caveats on Geneformer perturbation predictions.
- Chan JM et al. (2021) Signatures of plasticity, metastasis, and immunosuppression
  in an atlas of human SCLC. *Cancer Cell*. (RU1215 sample is from this atlas.)

---

Built on macOS 25 (Apr 2026) for transfer to a separate GPU host.
