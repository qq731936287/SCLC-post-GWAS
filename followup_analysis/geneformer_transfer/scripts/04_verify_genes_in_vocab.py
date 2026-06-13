#!/usr/bin/env python3
"""
Step 04 — Verify that KO candidate Ensembl IDs are in the Geneformer V2 vocab.

Input : data/ko_candidates.tsv
        $GENEFORMER_DIR/geneformer/token_dictionary_gc104M.pkl
Output: data/ko_in_vocab.tsv      (subset that will be perturbed)
        data/ko_missing.tsv       (genes not in vocab — log-only)
"""
import os, pickle, pandas as pd
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
GENEFORMER_DIR = Path(os.environ.get("GENEFORMER_DIR", str(Path.home() / "Geneformer")))
TOKEN_DICT = GENEFORMER_DIR / "geneformer" / "token_dictionary_gc104M.pkl"
KO_TSV = ROOT / "data" / "ko_candidates.tsv"
OUT_OK = ROOT / "data" / "ko_in_vocab.tsv"
OUT_NO = ROOT / "data" / "ko_missing.tsv"

print(f"[1] load token dict {TOKEN_DICT}")
with open(TOKEN_DICT, "rb") as f:
    tdict = pickle.load(f)
print(f"  V2 vocab size: {len(tdict)}")

print(f"[2] load KO candidates {KO_TSV}")
ko = pd.read_csv(KO_TSV, sep="\t")
ko["in_vocab"] = ko["ensg"].isin(tdict.keys())
ko["token_id"] = ko["ensg"].map(tdict)

n_ok = ko["in_vocab"].sum()
print(f"[3] {n_ok} / {len(ko)} KO candidates in V2 vocab")
print(ko[["feature_name","ensg","combined_pip","frac","in_vocab"]].to_string(index=False))

ko[ko["in_vocab"]].to_csv(OUT_OK, sep="\t", index=False)
ko[~ko["in_vocab"]].to_csv(OUT_NO, sep="\t", index=False)
print(f"\nWrote: {OUT_OK} ({n_ok} rows)")
print(f"Wrote: {OUT_NO} ({len(ko)-n_ok} rows)")
