

"""
S2: LDSC Genetic Correlation — SCLC ↔ NSCLC
=============================================
Munge summary statistics and run cross-trait LDSC.
"""



import subprocess, gzip, os

import pandas as pd

import numpy as np

from pathlib import Path



BASE = Path("/Volumes/Lenovo K122/SCLC")

GWAS = Path("/Volumes/Lenovo K122/GWAS")

DATA = BASE / "Data"

RESULTS = BASE / "results"

LDSC_REF = GWAS / "data_ref/LDSC_score"

LDSC_DIR = BASE / "insightgwas" / "ldsc"

LDSC_DIR.mkdir(parents=True, exist_ok=True)





LD_SCORES = LDSC_REF / "LDscore" / "LDscore."

WEIGHTS = LDSC_REF / "1000G_Phase3_weights_hm3_no_MHC" / "weights.hm3_noMHC."

HM3_SNPS = LDSC_REF / "hm3_no_MHC.list.txt"

FRQ_DIR = LDSC_REF / "1000G_Phase3_frq"



LDSC_BIN = "ldsc.py"



print("=" * 70)

print("S2: LDSC Genetic Correlation — SCLC ↔ NSCLC")

print("=" * 70)



def run(cmd, desc):

    print(f"\n  {desc}...")

    print(f"  CMD: {' '.join(cmd[:8])}...")

    result = subprocess.run(cmd, capture_output=True, text=True, timeout=600)

    if result.returncode != 0:

        print(f"  STDERR: {result.stderr[-500:]}")

        return False

    return True





print("\n[1] Preparing SCLC summary statistics...")



sclc_munged = LDSC_DIR / "sclc_munged"

if not Path(str(sclc_munged) + ".sumstats.gz").exists():





    sclc = pd.read_csv(BASE / "results/meta_SCLC_McKay_FinnGen.tsv.gz", sep="\t",

                         low_memory=False)

    sclc_ldsc = sclc[["RSID", "REF", "ALT", "Z_meta", "P_meta", "Neff"]].copy()

    sclc_ldsc.columns = ["SNP", "A1", "A2", "Z", "P", "N"]

    sclc_ldsc = sclc_ldsc.dropna(subset=["SNP", "Z", "P", "N"])

    sclc_ldsc = sclc_ldsc[sclc_ldsc["SNP"].str.startswith("rs")]

    sclc_ldsc["N"] = sclc_ldsc["N"].round().astype(int)

    sclc_ldsc_file = LDSC_DIR / "sclc_for_ldsc.tsv"

    sclc_ldsc.to_csv(sclc_ldsc_file, sep="\t", index=False)

    print(f"  SCLC variants with rsID: {len(sclc_ldsc):,}")



    run([LDSC_BIN, "--sumstats", str(sclc_ldsc_file),

         "--merge-alleles", str(HM3_SNPS),

         "--out", str(sclc_munged),

         "--a1-inc", "--snp", "SNP", "--a1", "A1", "--a2", "A2",

         "--p", "P", "--signed-sumstats", "Z,0",

         "--N-col", "N"],

        "Munging SCLC")

else:

    print("  SCLC already munged")





print("\n[2] Preparing NSCLC summary statistics...")



nsclc_munged = LDSC_DIR / "nsclc_munged"

if not Path(str(nsclc_munged) + ".sumstats.gz").exists():

    nsclc = pd.read_csv(DATA / "finngen_R12_C3_LUNG_NONSMALL_EXALLC.gz", sep="\t",

                          dtype={"#chrom": str}, low_memory=False)

    nsclc = nsclc[nsclc["#chrom"].str.isdigit()]

    nsclc["Z"] = nsclc["beta"] / nsclc["sebeta"]

    nsclc["N"] = 6446 + 378749

    nsclc_ldsc = nsclc[["rsids", "ref", "alt", "Z", "pval", "N"]].copy()

    nsclc_ldsc.columns = ["SNP", "A1", "A2", "Z", "P", "N"]

    nsclc_ldsc = nsclc_ldsc.dropna(subset=["SNP", "Z", "P"])

    nsclc_ldsc = nsclc_ldsc[nsclc_ldsc["SNP"].str.startswith("rs")]

    nsclc_ldsc_file = LDSC_DIR / "nsclc_for_ldsc.tsv"

    nsclc_ldsc.to_csv(nsclc_ldsc_file, sep="\t", index=False)

    print(f"  NSCLC variants with rsID: {len(nsclc_ldsc):,}")



    run([LDSC_BIN, "--sumstats", str(nsclc_ldsc_file),

         "--merge-alleles", str(HM3_SNPS),

         "--out", str(nsclc_munged),

         "--a1-inc", "--snp", "SNP", "--a1", "A1", "--a2", "A2",

         "--p", "P", "--signed-sumstats", "Z,0",

         "--N-col", "N"],

        "Munging NSCLC")

else:

    print("  NSCLC already munged")





print("\n[3] Running LDSC genetic correlation...")



rg_out = LDSC_DIR / "sclc_nsclc_rg"

sclc_ss = str(sclc_munged) + ".sumstats.gz"

nsclc_ss = str(nsclc_munged) + ".sumstats.gz"



if Path(sclc_ss).exists() and Path(nsclc_ss).exists():

    run([LDSC_BIN, "--rg", f"{sclc_ss},{nsclc_ss}",

         "--ref-ld-chr", str(LD_SCORES),

         "--w-ld-chr", str(WEIGHTS),

         "--out", str(rg_out)],

        "LDSC rg (SCLC vs NSCLC)")





    log_file = Path(str(rg_out) + ".log")

    if log_file.exists():

        log = log_file.read_text()

        print("\n" + "=" * 70)

        print("LDSC RESULTS")

        print("=" * 70)



        for line in log.split("\n"):

            if any(k in line for k in ["Genetic Correlation", "rg:", "p:", "h2",

                                        "Lambda GC", "Mean Chi", "Intercept",

                                        "Total Observed", "Summary of"]):

                print(f"  {line.strip()}")



        in_table = False

        for line in log.split("\n"):

            if "p1" in line and "p2" in line and "rg" in line:

                in_table = True

            if in_table:

                print(f"  {line.strip()}")

                if line.strip() and not line.strip().startswith("p1") and not line.strip().startswith("-"):

                    in_table = False

else:

    print("  ERROR: Munged sumstats not found")





print("\n[4] Computing SNP heritability for each trait...")



for name, ss in [("sclc", sclc_ss), ("nsclc", nsclc_ss)]:

    if Path(ss).exists():

        h2_out = LDSC_DIR / f"{name}_h2"

        run([LDSC_BIN, "--h2", ss,

             "--ref-ld-chr", str(LD_SCORES),

             "--w-ld-chr", str(WEIGHTS),

             "--out", str(h2_out)],

            f"h2 for {name.upper()}")



        log_file = Path(str(h2_out) + ".log")

        if log_file.exists():

            log = log_file.read_text()

            for line in log.split("\n"):

                if any(k in line for k in ["Total Observed", "Lambda GC",

                                            "Mean Chi", "Intercept", "Ratio"]):

                    print(f"    {name.upper()}: {line.strip()}")



print("\n" + "=" * 70)

print("S2 COMPLETE")

print("=" * 70)
