#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/.." && pwd)"

ENV_NAME="${ENV_NAME:-geneformer}"
GENEFORMER_DIR="${GENEFORMER_DIR:-$HOME/Geneformer}"
RUN_PER_CELLTYPE="${RUN_PER_CELLTYPE:-1}"
MAX_NCELLS="${MAX_NCELLS:-2000}"
FORWARD_BATCH_SIZE="${FORWARD_BATCH_SIZE:-10}"
NPROC="${NPROC:-4}"

export GENEFORMER_DIR ENV_NAME RUN_PER_CELLTYPE MAX_NCELLS FORWARD_BATCH_SIZE NPROC

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "$ENV_NAME"

cd "$ROOT"

echo "==[1/5] preprocess (CPU)=="
python scripts/02_preprocess_for_tokenization.py

echo "==[2/5] tokenize (CPU)=="
python scripts/03_tokenize.py

echo "==[3/5] verify genes in V2 vocab (CPU)=="
python scripts/04_verify_genes_in_vocab.py

echo "==[4/5] perturbation (GPU REQUIRED)=="
python scripts/05_run_perturbation.py

echo "==[5/5] aggregate (CPU)=="
python scripts/06_aggregate_stats.py

echo "==[opt] WT embeddings (GPU recommended)=="
python scripts/07_extract_embeddings.py || echo "(embeddings skipped)"

echo
echo "================================================================="
echo "Done."
echo "Send back: results/, perturbation_output/, embeddings/, logs"
echo "================================================================="
