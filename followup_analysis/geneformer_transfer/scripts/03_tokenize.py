#!/usr/bin/env python3
"""
Step 03 — Tokenize SCLC scRNA into Geneformer V2 rank-value encoding.

Input : data/for_tokenize/sclc_subsampled.h5ad
Output: tokenized/sclc.dataset/   (HuggingFace Dataset)
"""
import os, sys
from pathlib import Path
from geneformer import TranscriptomeTokenizer
from datasets import load_from_disk

ROOT = Path(__file__).resolve().parent.parent
TOK_IN  = ROOT / "data" / "for_tokenize"
TOK_OUT = ROOT / "tokenized"
TOK_OUT.mkdir(exist_ok=True)

print("[1] tokenize SCLC h5ad ...")
tk = TranscriptomeTokenizer(
    custom_attr_name_dict={"cell_type": "cell_type"},
    nproc=int(os.environ.get("NPROC", 4)),
    model_input_size=4096,
    special_token=True,
    model_version="V2",
)
tk.tokenize_data(
    data_directory=str(TOK_IN),
    output_directory=str(TOK_OUT),
    output_prefix="sclc",
    file_format="h5ad",
)

ds_path = TOK_OUT / "sclc.dataset"
print(f"[2] verify {ds_path}")
ds = load_from_disk(str(ds_path))
print("  N cells:", len(ds))
print("  columns:", ds.column_names)
print("  example input_ids length:", len(ds[0]["input_ids"]))
print("  example cell_type:", ds[0].get("cell_type", "N/A"))
print("\nDone.")
