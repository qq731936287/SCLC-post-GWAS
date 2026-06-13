#!/usr/bin/env bash
set -euo pipefail

# ============================================================================
# Geneformer V2 environment setup for SCLC in-silico KO
# Run once on the GPU machine before any other script.
# Requirements: NVIDIA GPU + CUDA 11.8+ + git + miniconda/anaconda
# ============================================================================

ENV_NAME="${ENV_NAME:-geneformer}"
GENEFORMER_DIR="${GENEFORMER_DIR:-$HOME/Geneformer}"

echo "[1/4] Cloning Geneformer V2 from HuggingFace..."
if [ ! -d "$GENEFORMER_DIR" ]; then
  git lfs install
  git clone https://huggingface.co/ctheodoris/Geneformer "$GENEFORMER_DIR"
fi

echo "[2/4] Creating conda env $ENV_NAME with python 3.10..."
if ! conda env list | grep -q "^${ENV_NAME} "; then
  conda create -y -n "$ENV_NAME" python=3.10
fi

echo "[3/4] Installing Geneformer + deps..."
source activate "$ENV_NAME" 2>/dev/null || conda activate "$ENV_NAME"
pip install -e "$GENEFORMER_DIR"
pip install \
  "torch>=2.0" \
  "transformers<4.45" \
  "datasets<3" \
  "scanpy" \
  "anndata" \
  "loompy" \
  "pyarrow" \
  "tqdm" \
  "pandas" \
  "numpy<2"

echo "[4/4] Verifying GPU access..."
python -c "import torch; print('CUDA available:', torch.cuda.is_available()); print('device:', torch.cuda.get_device_name(0) if torch.cuda.is_available() else 'CPU only — perturbation will be very slow')"

echo
echo "======================================================================"
echo "Setup done."
echo "Env name      : $ENV_NAME"
echo "Geneformer    : $GENEFORMER_DIR"
echo "Activate next : conda activate $ENV_NAME"
echo "======================================================================"
