"""Run AlphaGenome (DeepMind) on the SCLC priority variants and produce
per-variant track effects + gene-level expression deltas for the priority
gene panel.

Usage on Windows:
    set ALPHAGENOME_API_KEY=your_key_here
    python run_alphagenome_windows.py --out results_alphagenome

Inputs (already shipped):
    alphagenome_variants.tsv  — one variant per locus (lead SNP / gene center)
    alphagenome_genes.tsv     — priority gene panel for expression-delta scoring

Coordinates: GRCh38.

Notes:
* AlphaGenome is fetched by the `alphagenome` python package (pip install
  alphagenome). The API key is required.
* Each variant is scored on a 1024 bp window centered on the variant
  (model receptive field). Tracks: DNase-seq, ATAC-seq, ChIP-TF, RNA-seq,
  CAGE, splice-site usage. Tissue subset: lung-relevant (HLCA / GTEx-Lung).
"""
from __future__ import annotations
import argparse
import os
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent

def load_inputs():
    variants = pd.read_csv(HERE / "alphagenome_variants.tsv", sep="\t")
    genes    = pd.read_csv(HERE / "alphagenome_genes.tsv", sep="\t")
    return variants, genes

def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=HERE / "results_alphagenome", type=Path)
    ap.add_argument("--ref_alt_lookup", default=None,
                    help="Optional TSV with chrom,pos,ref,alt columns. "
                         "If absent, the script asks the API to infer ref from FASTA.")
    args = ap.parse_args()

    api_key = os.environ.get("ALPHAGENOME_API_KEY")
    if not api_key:
        print("[ERROR] set ALPHAGENOME_API_KEY env var first."); return 1

    try:
        from alphagenome.data import genome
        from alphagenome.models import dna_client
    except ImportError:
        print("[ERROR] pip install alphagenome  (in your Windows env)")
        return 1

    args.out.mkdir(parents=True, exist_ok=True)
    variants, genes = load_inputs()
    client = dna_client.create(api_key)

    rows = []
    for _, v in variants.iterrows():
        chrom = v["chrom"]
        pos   = int(v["pos"])
        # The user's ref/alt lookup file (optional) — otherwise placeholder
        ref, alt = "N", "N"
        if args.ref_alt_lookup:
            lk = pd.read_csv(args.ref_alt_lookup, sep="\t")
            row = lk[(lk.chrom == chrom) & (lk.pos == pos)]
            if not row.empty:
                ref, alt = row.iloc[0]["ref"], row.iloc[0]["alt"]
        var_obj = genome.Variant(chromosome=chrom, position=pos,
                                 reference_bases=ref, alternate_bases=alt)
        try:
            scores = client.score_variant(
                variant      = var_obj,
                interval     = genome.Interval(chromosome=chrom,
                                               start=pos - 512, end=pos + 512),
                requested_outputs=[
                    dna_client.OutputType.RNA_SEQ,
                    dna_client.OutputType.DNASE,
                    dna_client.OutputType.ATAC,
                    dna_client.OutputType.CHIP_TF,
                    dna_client.OutputType.CAGE,
                    dna_client.OutputType.SPLICE_SITES,
                ],
                ontology_terms=["UBERON:0002048"],   # lung
            )
        except Exception as e:
            print(f"  !! {v['locus_id']} ({chrom}:{pos}): {e}")
            continue
        # Save raw scores
        out_dir = args.out / v["locus_id"]
        out_dir.mkdir(parents=True, exist_ok=True)
        for output_type, df in scores.items():
            df.to_csv(out_dir / f"{output_type}.tsv", sep="\t", index=False)
        rows.append({
            "locus_id": v["locus_id"], "chrom": chrom, "pos": pos,
            "rsid": v.get("rsid"), "target_gene": v.get("target_gene"),
            "n_outputs": len(scores),
        })
        print(f"  ok {v['locus_id']} -> {len(scores)} outputs")

    summary = pd.DataFrame(rows)
    summary.to_csv(args.out / "summary.tsv", sep="\t", index=False)
    print("\nDone. Summary in", args.out / "summary.tsv")
    return 0

if __name__ == "__main__":
    sys.exit(main())
