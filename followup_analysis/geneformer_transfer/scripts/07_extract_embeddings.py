#!/usr/bin/env python3
"""
Step 07 (optional) — Extract WT CLS embeddings for all cells, for UMAP and
sanity check that Geneformer's representation separates cell types.

Output: embeddings/sclc_embs.csv  (N_cells x 256 + cell_type)
"""
import os
from pathlib import Path
from geneformer import EmbExtractor

ROOT = Path(__file__).resolve().parent.parent
GENEFORMER_DIR = Path(os.environ.get("GENEFORMER_DIR", str(Path.home() / "Geneformer")))
MODEL_DIR = GENEFORMER_DIR / "Geneformer-V2-104M"
DATA = ROOT / "tokenized" / "sclc.dataset"
OUT  = ROOT / "embeddings"; OUT.mkdir(exist_ok=True)

embex = EmbExtractor(
    model_type="Pretrained",
    num_classes=0,
    emb_mode="cls",
    emb_layer=-1,
    emb_label=["cell_type"],
    max_ncells=int(os.environ.get("MAX_NCELLS_EMB", 5000)),
    forward_batch_size=int(os.environ.get("FORWARD_BATCH_SIZE", 10)),
    nproc=int(os.environ.get("NPROC", 4)),
    model_version="V2",
)
df = embex.extract_embs(
    model_directory=str(MODEL_DIR),
    input_data_file=str(DATA),
    output_directory=str(OUT),
    output_prefix="sclc_embs",
)
print("embeddings:", df.shape)
print(df.head())
