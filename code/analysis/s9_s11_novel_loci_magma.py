

"""
S9-S11: Novel Loci Identification, LD Clumping, MAGMA/eMAGMA Analysis
======================================================================
S9:  Identify novel loci (P_meta > 5e-8, InsightGWAS prob >= 0.99)
S10: LD clumping of predicted loci
S11: Standard MAGMA + eMAGMA + InsightGWAS-weighted eMAGMA (4-way comparison)
"""



import os, sys, gzip, subprocess, warnings

import numpy as np

import pandas as pd

from pathlib import Path

from scipy.stats import norm



warnings.filterwarnings("ignore")





BASE = Path("/Volumes/Lenovo K122/SCLC")

GWAS_BASE = Path("/Volumes/Lenovo K122/GWAS")

DATA = BASE / "insightgwas" / "data"

RESULTS = BASE / "results"

MAGMA_BIN = GWAS_BASE / "MAGMA" / "magma_v1.10_source" / "magma"

PLINK2 = Path.home() / "bin" / "plink2"

REF_1KG = GWAS_BASE / "data_ref" / "1kg.v3_hg38"

GTEX_LUNG = GWAS_BASE / "data_ref/GTEx_v8_eQTL/GTEx_Analysis_v8_eQTL/Lung.v8.signif_variant_gene_pairs.txt.gz"



MAGMA_DIR = BASE / "insightgwas" / "magma"

MAGMA_DIR.mkdir(parents=True, exist_ok=True)



print("=" * 70)

print("SCLC InsightGWAS — S9-S11: Novel Loci & Gene-Level Analysis")

print("=" * 70)









print("\n[LOAD] Loading InsightGWAS predictions...")



pred_file = DATA / "sclc_insightgwas_predictions.tsv.gz"

df = pd.read_csv(pred_file, sep="\t")

print(f"  Loaded {len(df):,} variants with predictions")





if "P_meta" not in df.columns:

    pvals = pd.read_csv(DATA / "sclc_meta_pvalues.tsv.gz", sep="\t")

    pvals.rename(columns={"VARID": "varid"}, inplace=True)

    df = df.merge(pvals[["varid", "RSID", "P_meta", "BETA_meta", "SE_meta",

                          "Z_meta", "CHR", "POS", "nearest_gene", "Neff"]],

                   on="varid", how="left", suffixes=("", "_pv"))



print(f"  GW-significant (P<5e-8): {(df['P_meta'] < 5e-8).sum():,}")

print(f"  Prob >= 0.99: {(df['insightgwas_prob'] >= 0.99).sum():,}")

print(f"  Prob >= 0.999: {(df['insightgwas_prob'] >= 0.999).sum():,}")









print("\n[S9] Identifying novel loci...")





novel = df[(df["insightgwas_prob"] >= 0.99) & (df["P_meta"] >= 5e-8)].copy()

novel = novel.sort_values("insightgwas_prob", ascending=False)





confirmed = df[(df["insightgwas_prob"] >= 0.99) & (df["P_meta"] < 5e-8)].copy()





missed = df[(df["insightgwas_prob"] < 0.99) & (df["P_meta"] < 5e-8)].copy()



print(f"  Novel (prob>=0.99, P>=5e-8): {len(novel):,}")

print(f"  Confirmed (prob>=0.99, P<5e-8): {len(confirmed):,}")

print(f"  Missed (prob<0.99, P<5e-8): {len(missed):,}")





novel_cols = ["snp", "varid", "chr", "bpos", "beta", "se", "pval",

              "insightgwas_prob", "P_meta", "BETA_meta", "nearest_gene"]

novel_cols = [c for c in novel_cols if c in novel.columns]

novel[novel_cols].to_csv(DATA / "novel_loci_raw.tsv", sep="\t", index=False)









print("\n[S10] LD Clumping of predicted loci...")











all_predicted = df[df["insightgwas_prob"] >= 0.99].copy()



if len(all_predicted) > 0:



    all_predicted["P_clump"] = 1 - all_predicted["insightgwas_prob"]

    all_predicted["P_clump"] = all_predicted["P_clump"].clip(lower=1e-300)





    if "RSID" in all_predicted.columns:

        snp_col = "RSID"

    elif "snp" in all_predicted.columns:

        snp_col = "snp"

    else:

        all_predicted["SNP_ID"] = all_predicted["varid"]

        snp_col = "SNP_ID"



    clump_input = all_predicted[[snp_col, "P_clump"]].copy()

    clump_input.columns = ["SNP", "P"]

    clump_input = clump_input.dropna(subset=["SNP"])



    clump_file = MAGMA_DIR / "clump_input.tsv"

    clump_input.to_csv(clump_file, sep="\t", index=False)





    clump_out = MAGMA_DIR / "clumped"

    ref_bfile = REF_1KG / "EUR_hg38"







    cmd = [

        str(PLINK2), "--bfile", str(ref_bfile),

        "--clump", str(clump_file),

        "--clump-p1", "0.01",

        "--clump-p2", "0.05",

        "--clump-r2", "0.1",

        "--clump-kb", "500",

        "--threads", "16",

        "--out", str(clump_out)

    ]



    print(f"  Running PLINK2 clumping on {len(clump_input):,} variants...")

    try:

        result = subprocess.run(cmd, capture_output=True, text=True, timeout=600)

        if result.returncode == 0:

            print("  Clumping completed successfully")



            clump_result_file = clump_out.with_suffix(".clumps")

            if clump_result_file.exists():

                clumped = pd.read_csv(clump_result_file, sep=r"\s+")

                print(f"  Independent loci after clumping: {len(clumped):,}")

            else:

                print("  Clump output file not found, trying .clumped")

                clump_result_file = clump_out.with_suffix(".clumped")

                if clump_result_file.exists():

                    clumped = pd.read_csv(clump_result_file, sep=r"\s+")

                    print(f"  Independent loci: {len(clumped):,}")

                else:

                    print("  No clumped output found")

                    clumped = None

        else:

            print(f"  PLINK2 stderr: {result.stderr[:500]}")

            clumped = None

    except Exception as e:

        print(f"  Clumping failed: {e}")

        clumped = None





    if clumped is None:

        print("\n  Performing distance-based clumping (fallback)...")

        all_predicted_sorted = all_predicted.sort_values("insightgwas_prob", ascending=False)

        clumped_snps = []

        used_regions = set()



        for _, row in all_predicted_sorted.iterrows():

            chrom = int(row["chr"])

            pos = int(row["bpos"])

            region_key = (chrom, pos // 500000)





            is_new = True

            for delta in [-1, 0, 1]:

                if (chrom, pos // 500000 + delta) in used_regions:

                    is_new = False

                    break



            if is_new:

                clumped_snps.append(row)

                used_regions.add(region_key)



        clumped = pd.DataFrame(clumped_snps)

        print(f"  Independent loci (distance-based, 500kb): {len(clumped):,}")





    if clumped is not None and len(clumped) > 0:

        if "P_meta" in clumped.columns:

            novel_clumped = clumped[clumped["P_meta"] >= 5e-8]

            confirmed_clumped = clumped[clumped["P_meta"] < 5e-8]

        else:

            novel_clumped = clumped

            confirmed_clumped = pd.DataFrame()



        print(f"  Novel independent loci: {len(novel_clumped):,}")

        print(f"  Confirmed independent loci: {len(confirmed_clumped):,}")





        clumped.to_csv(DATA / "clumped_loci_all.tsv", sep="\t", index=False)

        if len(novel_clumped) > 0:

            novel_clumped.to_csv(DATA / "novel_loci_clumped.tsv", sep="\t", index=False)



else:

    print("  No variants with prob >= 0.99, skipping clumping")

    clumped = None









print("\n" + "=" * 70)

print("[S11] MAGMA / eMAGMA Gene-Level Analysis")

print("=" * 70)





magma_gene_loc = GWAS_BASE / "MAGMA" / "MAGMA_gene_boundary_files"

gene_loc_files = list(magma_gene_loc.glob("*.gene.loc")) if magma_gene_loc.exists() else []





ncbi38_gene_loc = MAGMA_DIR / "NCBI38.gene.loc"

if not ncbi38_gene_loc.exists():



    aux_dir = GWAS_BASE / "MAGMA" / "aux_files"

    if aux_dir.exists():

        candidates = list(aux_dir.glob("*gene.loc*")) + list(aux_dir.glob("*38*"))

        if candidates:

            import shutil

            shutil.copy(candidates[0], ncbi38_gene_loc)

            print(f"  Found gene loc: {candidates[0]}")



    if not ncbi38_gene_loc.exists():



        print("  Downloading NCBI38 gene location file...")

        try:

            import urllib.request

            url = "https://ctg.cncr.nl/software/MAGMA/aux_files/NCBI38.gene.loc"

            urllib.request.urlretrieve(url, ncbi38_gene_loc)

            print("  Downloaded NCBI38.gene.loc")

        except Exception as e:

            print(f"  Download failed: {e}")





print("\n[S11a] Building eQTL-based gene annotations for lung tissue...")



emagma_annot = MAGMA_DIR / "emagma_lung.genes.annot"



if not emagma_annot.exists():











    gene_to_snps = {}

    print("  Parsing GTEx Lung eQTL pairs...")

    with gzip.open(GTEX_LUNG, "rt") as f:

        header = f.readline()

        for line in f:

            parts = line.strip().split("\t")

            vid = parts[0]

            gene_id = parts[1].split(".")[0]





            tokens = vid.split("_")

            chrom = tokens[0].replace("chr", "")

            pos = tokens[1]

            varid = f"{chrom}:{pos}"



            if gene_id not in gene_to_snps:

                gene_to_snps[gene_id] = set()

            gene_to_snps[gene_id].add(varid)



    print(f"  Genes with lung eQTL: {len(gene_to_snps):,}")













    with open(emagma_annot, "w") as f:

        for gene, snps in gene_to_snps.items():



            f.write(f"{gene}\t{' '.join(snps)}\n")



    print(f"  Wrote eMAGMA annotation: {emagma_annot}")





print("\n  Preparing MAGMA input files...")





snp_loc_file = MAGMA_DIR / "sclc_snp_loc.tsv"

pval_file = MAGMA_DIR / "sclc_pval.tsv"

pval_weighted_file = MAGMA_DIR / "sclc_pval_weighted.tsv"





if "P_meta" in df.columns and "insightgwas_prob" in df.columns:

    magma_df = df[["varid", "chr", "bpos", "P_meta", "insightgwas_prob",

                    "BETA_meta", "SE_meta", "Neff"]].dropna().copy()





    magma_df["SNP"] = magma_df["varid"]

    snp_loc = magma_df[["SNP", "chr", "bpos"]].copy()

    snp_loc.columns = ["SNP", "CHR", "BP"]

    snp_loc.to_csv(snp_loc_file, sep="\t", index=False)





    pval_df = magma_df[["varid", "P_meta", "Neff"]].copy()

    pval_df.columns = ["SNP", "P", "N"]

    pval_df.to_csv(pval_file, sep="\t", index=False)







    Z_original = magma_df["BETA_meta"] / magma_df["SE_meta"]

    w = magma_df["insightgwas_prob"].values

    Z_weighted = Z_original * np.sqrt(w)

    P_weighted = 2 * norm.sf(np.abs(Z_weighted))

    P_weighted = np.clip(P_weighted, 1e-300, 1.0)



    pval_w_df = pd.DataFrame({

        "SNP": magma_df["varid"].values,

        "P": P_weighted,

        "N": magma_df["Neff"].values

    })

    pval_w_df.to_csv(pval_weighted_file, sep="\t", index=False)



    print(f"  SNP locations: {len(snp_loc):,}")

    print(f"  P-values (standard): {len(pval_df):,}")

    print(f"  P-values (weighted): {len(pval_w_df):,}")





def run_magma(annot_file, pval_file, output_prefix, description):

    """Run MAGMA gene analysis."""

    ref_bfile = REF_1KG / "EUR_hg38"



    cmd = [

        str(MAGMA_BIN),

        "--bfile", str(ref_bfile),

        "--gene-annot", str(annot_file),

        "--pval", str(pval_file), "use=SNP,P", "ncol=N",

        "--gene-model", "snp-wise=mean",

        "--out", str(output_prefix)

    ]



    print(f"\n  Running MAGMA: {description}...")

    print(f"    Command: {' '.join(cmd[:6])}...")

    try:

        result = subprocess.run(cmd, capture_output=True, text=True, timeout=600)

        if result.returncode == 0:

            genes_out = Path(str(output_prefix) + ".genes.out")

            if genes_out.exists():

                genes = pd.read_csv(genes_out, sep=r"\s+", comment="#")

                n_sig = (genes["P"] < 2.5e-6).sum()

                print(f"    Genes tested: {len(genes):,}")

                print(f"    Significant (P<2.5e-6): {n_sig:,}")

                return genes

            else:

                print(f"    Output file not found")

                return None

        else:

            print(f"    MAGMA error: {result.stderr[:300]}")

            return None

    except Exception as e:

        print(f"    MAGMA failed: {e}")

        return None





print("\n  Running MAGMA annotation...")

if ncbi38_gene_loc.exists():



    annot_out = MAGMA_DIR / "sclc_positional"

    cmd_annot = [

        str(MAGMA_BIN),

        "--annotate",

        "--snp-loc", str(snp_loc_file),

        "--gene-loc", str(ncbi38_gene_loc),

        "--out", str(annot_out)

    ]

    try:

        result = subprocess.run(cmd_annot, capture_output=True, text=True, timeout=300)

        if result.returncode == 0:

            print(f"  Positional annotation complete")

            positional_annot = Path(str(annot_out) + ".genes.annot")

        else:

            print(f"  Annotation error: {result.stderr[:200]}")

            positional_annot = None

    except Exception as e:

        print(f"  Annotation failed: {e}")

        positional_annot = None

else:

    print("  Gene location file not available, skipping positional MAGMA")

    positional_annot = None





if positional_annot and positional_annot.exists():

    genes_s11a = run_magma(positional_annot, pval_file,

                            MAGMA_DIR / "s11a_standard_magma",

                            "S11a: Standard MAGMA (positional, standard P)")





if emagma_annot.exists():

    genes_s11b = run_magma(emagma_annot, pval_file,

                            MAGMA_DIR / "s11b_emagma_standard",

                            "S11b: eMAGMA (lung eQTL, standard P)")





if positional_annot and positional_annot.exists():

    genes_s11c = run_magma(positional_annot, pval_weighted_file,

                            MAGMA_DIR / "s11c_magma_weighted",

                            "S11c: MAGMA (positional, InsightGWAS-weighted P)")





if emagma_annot.exists():

    genes_s11d = run_magma(emagma_annot, pval_weighted_file,

                            MAGMA_DIR / "s11d_emagma_weighted",

                            "S11d: eMAGMA (lung eQTL, InsightGWAS-weighted P) [NOVEL]")





print("\n[S11e] Pathway enrichment analysis...")





gene_set_dir = GWAS_BASE / "MAGMA" / "Gene_set_files"

if gene_set_dir.exists():

    gene_set_files = list(gene_set_dir.glob("*"))

    print(f"  Gene set files available: {len(gene_set_files)}")

    for gsf in gene_set_files[:5]:

        print(f"    {gsf.name}")





s11d_genes = MAGMA_DIR / "s11d_emagma_weighted.genes.out"

if s11d_genes.exists() and gene_set_dir.exists():

    for gsf in gene_set_dir.glob("*.txt"):

        pathway_out = MAGMA_DIR / f"pathway_{gsf.stem}"

        cmd_pathway = [

            str(MAGMA_BIN),

            "--gene-results", str(s11d_genes),

            "--set-annot", str(gsf),

            "--out", str(pathway_out)

        ]

        try:

            result = subprocess.run(cmd_pathway, capture_output=True, text=True, timeout=300)

            if result.returncode == 0:

                gsa_out = Path(str(pathway_out) + ".gsa.out")

                if gsa_out.exists():

                    pathways = pd.read_csv(gsa_out, sep=r"\s+", comment="#")

                    n_sig = (pathways["P"] < 0.05).sum()

                    print(f"  {gsf.stem}: {n_sig} significant pathways (P<0.05)")

        except Exception as e:

            print(f"  Pathway analysis failed for {gsf.stem}: {e}")





print("\n[S11-Sensitivity] Testing alternative weighting schemes...")



if "insightgwas_prob" in magma_df.columns:

    Z_orig = magma_df["BETA_meta"].values / magma_df["SE_meta"].values

    prob = magma_df["insightgwas_prob"].values





    w_log = -np.log10(1 - prob + 1e-10)

    w_log = w_log / w_log.max()

    Z_log = Z_orig * np.sqrt(w_log)

    P_log = 2 * norm.sf(np.abs(Z_log))

    P_log = np.clip(P_log, 1e-300, 1.0)



    pval_log_df = pd.DataFrame({"SNP": magma_df["varid"].values, "P": P_log,

                                  "N": magma_df["Neff"].values})

    pval_log_file = MAGMA_DIR / "sclc_pval_weighted_log.tsv"

    pval_log_df.to_csv(pval_log_file, sep="\t", index=False)





    w_bin99 = (prob >= 0.99).astype(float)

    Z_bin99 = Z_orig * w_bin99

    P_bin99 = 2 * norm.sf(np.abs(Z_bin99))

    P_bin99[w_bin99 == 0] = 1.0

    P_bin99 = np.clip(P_bin99, 1e-300, 1.0)



    pval_bin99_df = pd.DataFrame({"SNP": magma_df["varid"].values, "P": P_bin99,

                                    "N": magma_df["Neff"].values})

    pval_bin99_file = MAGMA_DIR / "sclc_pval_binary99.tsv"

    pval_bin99_df.to_csv(pval_bin99_file, sep="\t", index=False)





    w_bin50 = (prob >= 0.50).astype(float)

    Z_bin50 = Z_orig * w_bin50

    P_bin50 = 2 * norm.sf(np.abs(Z_bin50))

    P_bin50[w_bin50 == 0] = 1.0

    P_bin50 = np.clip(P_bin50, 1e-300, 1.0)



    pval_bin50_df = pd.DataFrame({"SNP": magma_df["varid"].values, "P": P_bin50,

                                    "N": magma_df["Neff"].values})

    pval_bin50_file = MAGMA_DIR / "sclc_pval_binary50.tsv"

    pval_bin50_df.to_csv(pval_bin50_file, sep="\t", index=False)



    print("  Saved weighting scheme files: log, binary_0.99, binary_0.50")





    if emagma_annot.exists():

        for scheme, pfile in [("log", pval_log_file),

                               ("binary99", pval_bin99_file),

                               ("binary50", pval_bin50_file)]:

            run_magma(emagma_annot, pfile,

                      MAGMA_DIR / f"sensitivity_{scheme}",

                      f"Sensitivity: {scheme} weighting")









print("\n" + "=" * 70)

print("S9-S11 COMPLETE")

print("=" * 70)





comparison = {}

for prefix, label in [("s11a_standard_magma", "Standard MAGMA"),

                       ("s11b_emagma_standard", "eMAGMA (lung)"),

                       ("s11c_magma_weighted", "MAGMA + InsightGWAS"),

                       ("s11d_emagma_weighted", "eMAGMA + InsightGWAS")]:

    genes_file = MAGMA_DIR / f"{prefix}.genes.out"

    if genes_file.exists():

        g = pd.read_csv(genes_file, sep=r"\s+", comment="#")

        n_sig = (g["P"] < 2.5e-6).sum()

        n_sugg = (g["P"] < 1e-4).sum()

        comparison[label] = {"n_genes": len(g), "n_sig": n_sig, "n_suggestive": n_sugg}

        print(f"  {label}: {n_sig} sig, {n_sugg} suggestive genes")



import json

with open(DATA / "magma_comparison.json", "w") as f:

    json.dump(comparison, f, indent=2)



print(f"\n  Results saved to: {MAGMA_DIR}")

print("=" * 70)
