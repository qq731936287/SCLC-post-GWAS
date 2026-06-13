"""Run easyfinemap (7 methods: ABF / FINEMAP / SuSiE / SuSiE-RSS / PolyFun-FINEMAP /
PolyFun-SuSiE / CARMA) on every per-locus sumstats file shipped in
../loci/L_*.sumstats.tsv.

Usage on Windows:
    python run_easyfinemap.py --ld_ref C:\\path\\to\\1kg_eur_hg38_per_chrom \
                              --out  results_easyfinemap

The LD reference must be 1KG EUR hg38, per-chrom plink {bed,bim,fam} files
named EUR_chr1..EUR_chr22.

Tested with: easyfinemap >= 0.4.0
Coordinates: GRCh38
"""
from __future__ import annotations
import argparse
import os
import subprocess
import sys
from pathlib import Path

import pandas as pd

HERE  = Path(__file__).resolve().parent
LOCI  = (HERE.parent / "loci").resolve()
METHODS = ["abf", "finemap", "susie", "susie_rss",
           "polyfun_finemap", "polyfun_susie", "carma"]

def run_one(locus_id: str, sumstats_path: Path, ld_ref: Path,
            out_dir: Path, methods: list[str]) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    sumstats = pd.read_csv(sumstats_path, sep="\t")
    if sumstats.empty:
        print(f"  [skip] {locus_id}: empty sumstats")
        return
    chrom = int(sumstats["chr"].iloc[0])
    ld_pfile = ld_ref / f"EUR_chr{chrom}"
    for m in methods:
        cmd = [
            "easyfinemap", "run",
            "--sumstats", str(sumstats_path),
            "--ld",       str(ld_pfile),
            "--method",   m,
            "--out",      str(out_dir / m),
            "--credible", "0.95",
            "--max-causal", "5",
        ]
        print("  ->", " ".join(cmd))
        try:
            subprocess.run(cmd, check=True)
        except subprocess.CalledProcessError as e:
            print(f"    !! {m} failed for {locus_id}: {e}")

def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--ld_ref", required=True, type=Path)
    ap.add_argument("--out",    default=HERE / "results_easyfinemap", type=Path)
    ap.add_argument("--methods", nargs="+", default=METHODS,
                    choices=METHODS)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    files = sorted(LOCI.glob("L_*.sumstats.tsv"))
    if not files:
        print("No sumstats found in", LOCI); return 1
    for f in files:
        locus_id = f.name.replace(".sumstats.tsv", "")
        print("\n=== Locus:", locus_id, "===")
        run_one(locus_id, f, args.ld_ref, args.out / locus_id, args.methods)
    print("\nDone. Results in:", args.out)
    return 0

if __name__ == "__main__":
    sys.exit(main())
