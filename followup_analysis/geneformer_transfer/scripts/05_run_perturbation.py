#!/usr/bin/env python3
"""
Step 05 — In-silico KO perturbation with Geneformer V2.

For each KO gene in `data/ko_in_vocab.tsv`:
  - Phase A: perturb across ALL cells (filter_data=None)
  - Phase B: per cell_type filter (uses cell_type column written into dataset)

Input : tokenized/sclc.dataset/, data/ko_in_vocab.tsv
Output: perturbation_output/all/ko_<GENE>/...pickle
        perturbation_output/<celltype>/ko_<GENE>/...pickle
"""
import os, sys, pandas as pd, traceback
from pathlib import Path
from datasets import load_from_disk
from geneformer import InSilicoPerturber

ROOT = Path(__file__).resolve().parent.parent
GENEFORMER_DIR = Path(os.environ.get("GENEFORMER_DIR", str(Path.home() / "Geneformer")))
MODEL_DIR = GENEFORMER_DIR / "Geneformer-V2-104M"
DATA = ROOT / "tokenized" / "sclc.dataset"
KO_TSV = ROOT / "data" / "ko_in_vocab.tsv"
OUT = ROOT / "perturbation_output"
OUT.mkdir(exist_ok=True)

MAX_NCELLS = int(os.environ.get("MAX_NCELLS", 2000))
BATCH = int(os.environ.get("FORWARD_BATCH_SIZE", 10))
NPROC = int(os.environ.get("NPROC", 4))
RUN_PER_CT = int(os.environ.get("RUN_PER_CELLTYPE", 1))

assert MODEL_DIR.exists(), f"Model not found: {MODEL_DIR}"
assert DATA.exists(), f"Tokenized dataset not found: {DATA}"

ko = pd.read_csv(KO_TSV, sep="\t")
print(f"[setup] {len(ko)} KO genes to perturb")

ds = load_from_disk(str(DATA))
cts = sorted(set(ds["cell_type"])) if "cell_type" in ds.column_names else []
print(f"[setup] cell_types in tokenized: {cts}")


def perturb_one(gene_name, ensg, output_dir, filter_data=None):
    output_dir = Path(output_dir); output_dir.mkdir(parents=True, exist_ok=True)
    isp = InSilicoPerturber(
        perturb_type="delete",
        perturb_rank_shift=None,
        genes_to_perturb=[ensg],
        combos=0,
        anchor_gene=None,
        model_type="Pretrained",
        num_classes=0,
        emb_mode="cls",
        cell_emb_style="mean_pool",
        filter_data=filter_data,
        cell_states_to_model=None,
        state_embs_dict=None,
        max_ncells=MAX_NCELLS,
        emb_layer=-1,
        forward_batch_size=BATCH,
        nproc=NPROC,
        model_version="V2",
    )
    isp.perturb_data(
        model_directory=str(MODEL_DIR),
        input_data_file=str(DATA),
        output_directory=str(output_dir),
        output_prefix=f"ko_{gene_name}",
    )


def safe_run(gene_name, ensg, output_dir, filter_data=None):
    try:
        perturb_one(gene_name, ensg, output_dir, filter_data)
    except Exception as e:
        msg = str(e)
        if "No cells" in msg or "no cells" in msg:
            print(f"  [skip-no-cells] {gene_name} | {filter_data}: {msg.splitlines()[0]}")
        else:
            print(f"  [ERROR] {gene_name} | {filter_data}: {msg.splitlines()[0]}")
            traceback.print_exc()


for _, row in ko.iterrows():
    g = row["feature_name"]
    e = row["ensg"]
    print(f"\n[KO {g} ({e})]  PIP={row['combined_pip']:.3f}  frac={row['frac']:.2f}")

    print(f"  -> all cells")
    safe_run(g, e, OUT / "all" / f"ko_{g}", filter_data=None)

    if RUN_PER_CT and cts:
        for ct in cts:
            ct_safe = ct.replace(" ", "_").replace("/", "_")
            print(f"  -> {ct}")
            safe_run(g, e, OUT / ct_safe / f"ko_{g}",
                     filter_data={"cell_type": [ct]})

print("\n[done]")
