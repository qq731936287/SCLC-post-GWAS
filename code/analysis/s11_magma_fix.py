

"""
S11 Fix: MAGMA with correct SNP ID mapping
The 1KG EUR_hg38 reference uses rsIDs; our data uses chr:pos.
We need to create a mapping and convert everything to matching IDs.
"""



import os, gzip, subprocess

import numpy as np

import pandas as pd

from pathlib import Path

from scipy.stats import norm



BASE = Path("/Volumes/Lenovo K122/SCLC")

GWAS_BASE = Path("/Volumes/Lenovo K122/GWAS")

DATA = BASE / "insightgwas" / "data"

MAGMA_DIR = BASE / "insightgwas" / "magma"

MAGMA_BIN = GWAS_BASE / "MAGMA" / "magma_v1.10_source" / "magma"

REF_1KG = GWAS_BASE / "data_ref" / "1kg.v3_hg38"

GTEX_LUNG = GWAS_BASE / "data_ref/GTEx_v8_eQTL/GTEx_Analysis_v8_eQTL/Lung.v8.signif_variant_gene_pairs.txt.gz"



print("=" * 70)

print("S11 Fix: MAGMA with corrected SNP ID mapping")

print("=" * 70)





print("\n[1] Building SNP ID mapping from 1KG EUR_hg38.bim...")

bim = pd.read_csv(REF_1KG / "EUR_hg38.bim", sep="\t", header=None,

                   names=["CHR", "RSID", "CM", "POS", "A1", "A2"])

bim["VARID"] = bim["CHR"].astype(str) + ":" + bim["POS"].astype(str)



varid_to_rsid = dict(zip(bim["VARID"], bim["RSID"]))

print(f"  Mapping: {len(varid_to_rsid):,} chr:pos → rsID entries")





print("\n[2] Loading predictions and converting SNP IDs...")

pred = pd.read_csv(DATA / "sclc_insightgwas_predictions.tsv.gz", sep="\t")





pvals = pd.read_csv(DATA / "sclc_meta_pvalues.tsv.gz", sep="\t")

pvals.rename(columns={"VARID": "varid"}, inplace=True)





df = pred.merge(pvals[["varid", "RSID", "P_meta", "BETA_meta", "SE_meta", "Neff",

                        "CHR", "POS", "nearest_gene"]],

                 on="varid", how="left", suffixes=("", "_pv"))





df["rsid_1kg"] = df["varid"].map(varid_to_rsid)



df["SNP_MAGMA"] = df["rsid_1kg"].fillna(df.get("RSID", pd.Series()))

df = df.dropna(subset=["SNP_MAGMA", "P_meta", "BETA_meta", "SE_meta"])

print(f"  Variants with 1KG rsID mapping: {df['rsid_1kg'].notna().sum():,}")

print(f"  Total variants for MAGMA: {len(df):,}")





print("\n[3] Writing MAGMA input files with rsIDs...")





snp_loc = df[["SNP_MAGMA", "CHR", "POS"]].drop_duplicates(subset="SNP_MAGMA")

snp_loc.columns = ["SNP", "CHR", "BP"]

snp_loc.to_csv(MAGMA_DIR / "sclc_snp_loc_rsid.tsv", sep="\t", index=False)





pval_std = df[["SNP_MAGMA", "P_meta", "Neff"]].copy()

pval_std.columns = ["SNP", "P", "N"]

pval_std.to_csv(MAGMA_DIR / "sclc_pval_rsid.tsv", sep="\t", index=False)





Z_orig = df["BETA_meta"].values / df["SE_meta"].values

w = df["insightgwas_prob"].values

Z_weighted = Z_orig * np.sqrt(w)

P_weighted = 2 * norm.sf(np.abs(Z_weighted))

P_weighted = np.clip(P_weighted, 1e-300, 1.0)



pval_w = pd.DataFrame({"SNP": df["SNP_MAGMA"].values, "P": P_weighted,

                         "N": df["Neff"].values})

pval_w.to_csv(MAGMA_DIR / "sclc_pval_weighted_rsid.tsv", sep="\t", index=False)



print(f"  SNP loc: {len(snp_loc):,} | P-values: {len(pval_std):,} | Weighted: {len(pval_w):,}")





print("\n[4] Building eMAGMA lung annotation with rsIDs...")



gene_to_rsids = {}

n_mapped = 0

n_total = 0

with gzip.open(GTEX_LUNG, "rt") as f:

    f.readline()

    for line in f:

        parts = line.strip().split("\t")

        vid = parts[0]

        gene_id = parts[1].split(".")[0]

        tokens = vid.split("_")

        chrom = tokens[0].replace("chr", "")

        pos = tokens[1]

        varid = f"{chrom}:{pos}"

        rsid = varid_to_rsid.get(varid)

        n_total += 1

        if rsid:

            if gene_id not in gene_to_rsids:

                gene_to_rsids[gene_id] = set()

            gene_to_rsids[gene_id].add(rsid)

            n_mapped += 1



print(f"  eQTL pairs mapped to rsID: {n_mapped:,} / {n_total:,}")

print(f"  Genes with mapped eQTL: {len(gene_to_rsids):,}")





emagma_annot = MAGMA_DIR / "emagma_lung_rsid.genes.annot"

with open(emagma_annot, "w") as f:

    for gene, rsids in gene_to_rsids.items():

        f.write(f"{gene}\t{' '.join(rsids)}\n")





print("\n[5] Preparing gene location file...")

ncbi38_file = MAGMA_DIR / "NCBI38.gene.loc"

if not ncbi38_file.exists():

    try:

        import urllib.request

        print("  Downloading NCBI38.gene.loc...")

        urllib.request.urlretrieve("https://ctg.cncr.nl/software/MAGMA/aux_files/NCBI38.gene.loc",

                                   ncbi38_file)

    except:

        print("  Download failed, trying alternative...")



        import shutil

        src = GWAS_BASE / "MAGMA" / "aux_files" / "NCBI37.3.gene.loc"

        if src.exists():

            shutil.copy(src, ncbi38_file)

            print("  WARNING: Using NCBI37.3 gene locations (imperfect for hg38)")





print("\n[6] Running MAGMA annotation...")



def run_cmd(cmd, desc):

    print(f"  {desc}...")

    try:

        result = subprocess.run(cmd, capture_output=True, text=True, timeout=600)

        if result.returncode != 0:

            print(f"    ERROR: {result.stderr[:500]}")

            return False

        return True

    except Exception as e:

        print(f"    EXCEPTION: {e}")

        return False





annot_out = MAGMA_DIR / "sclc_positional_rsid"

if ncbi38_file.exists():

    ok = run_cmd([

        str(MAGMA_BIN), "--annotate",

        "--snp-loc", str(MAGMA_DIR / "sclc_snp_loc_rsid.tsv"),

        "--gene-loc", str(ncbi38_file),

        "--out", str(annot_out)

    ], "Positional annotation")



    pos_annot = Path(str(annot_out) + ".genes.annot")

    if pos_annot.exists():



        n_genes = sum(1 for _ in open(pos_annot))

        print(f"    Positional annotation: {n_genes:,} genes")





print("\n[7] Running MAGMA gene analyses (4-way comparison)...")



ref_bfile = str(REF_1KG / "EUR_hg38")



analyses = [

    ("s11a", str(pos_annot) if pos_annot.exists() else None,

     str(MAGMA_DIR / "sclc_pval_rsid.tsv"), "Standard MAGMA (positional)"),

    ("s11b", str(emagma_annot),

     str(MAGMA_DIR / "sclc_pval_rsid.tsv"), "eMAGMA (lung eQTL, standard P)"),

    ("s11c", str(pos_annot) if pos_annot.exists() else None,

     str(MAGMA_DIR / "sclc_pval_weighted_rsid.tsv"), "MAGMA (positional, InsightGWAS-weighted)"),

    ("s11d", str(emagma_annot),

     str(MAGMA_DIR / "sclc_pval_weighted_rsid.tsv"), "eMAGMA (lung, InsightGWAS-weighted) [NOVEL]"),

]



magma_results = {}

for prefix, annot, pval_file, desc in analyses:

    if annot is None or not Path(annot).exists():

        print(f"\n  SKIP {prefix}: annotation file missing")

        continue



    out_prefix = str(MAGMA_DIR / f"{prefix}_rsid")

    ok = run_cmd([

        str(MAGMA_BIN),

        "--bfile", ref_bfile,

        "--gene-annot", annot,

        "--pval", pval_file, "use=SNP,P", "ncol=N",

        "--gene-model", "snp-wise=mean",

        "--out", out_prefix

    ], desc)



    if ok:

        genes_file = Path(out_prefix + ".genes.out")

        if genes_file.exists():

            genes = pd.read_csv(genes_file, sep=r"\s+", comment="#")

            n_sig = (genes["P"] < 2.5e-6).sum()

            n_sugg = (genes["P"] < 1e-4).sum()

            top5 = genes.nsmallest(5, "P")

            print(f"    Genes tested: {len(genes):,}")

            print(f"    Significant (P<2.5e-6): {n_sig}")

            print(f"    Suggestive (P<1e-4): {n_sugg}")

            print(f"    Top 5 genes:")

            for _, row in top5.iterrows():

                print(f"      {str(row['GENE']):20s} P={row['P']:.2e}  ZSTAT={row.get('ZSTAT', 'N/A')}")



            magma_results[prefix] = {

                "description": desc,

                "n_genes": len(genes),

                "n_significant": int(n_sig),

                "n_suggestive": int(n_sugg),

                "top_gene": str(top5.iloc[0]["GENE"]) if len(top5) > 0 else "",

                "top_p": float(top5.iloc[0]["P"]) if len(top5) > 0 else 1.0

            }





print("\n[8] Pathway enrichment analysis...")



gene_set_file = GWAS_BASE / "MAGMA" / "Gene_set_files" / "MSigDB_20231Hs_MAGMA.txt"

for prefix in ["s11d_rsid", "s11b_rsid", "s11a_rsid", "s11c_rsid"]:

    genes_out = MAGMA_DIR / f"{prefix}.genes.out"

    if genes_out.exists() and gene_set_file.exists():

        pathway_out = str(MAGMA_DIR / f"{prefix}_pathway")

        ok = run_cmd([

            str(MAGMA_BIN),

            "--gene-results", str(genes_out),

            "--set-annot", str(gene_set_file),

            "--out", pathway_out

        ], f"Pathway enrichment: {prefix}")



        gsa_out = Path(pathway_out + ".gsa.out")

        if gsa_out.exists():

            pathways = pd.read_csv(gsa_out, sep=r"\s+", comment="#")

            n_sig = (pathways["P"] < 0.05 / len(pathways)).sum()

            n_nom = (pathways["P"] < 0.05).sum()

            print(f"    Pathways tested: {len(pathways):,}")

            print(f"    Bonferroni significant: {n_sig}")

            print(f"    Nominally significant (P<0.05): {n_nom}")

            top5p = pathways.nsmallest(5, "P")

            for _, row in top5p.iterrows():

                print(f"      {row.iloc[0]:40s} P={row['P']:.2e}")

        break





import json

with open(DATA / "magma_comparison.json", "w") as f:

    json.dump(magma_results, f, indent=2)



print("\n" + "=" * 70)

print("S11 Fix COMPLETE")

print("=" * 70)
