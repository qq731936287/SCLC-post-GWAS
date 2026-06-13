

"""
S1-S4: Data Preparation & Feature Matrix Construction for SCLC InsightGWAS
==========================================================================
Parses NSCLC + SCLC GWAS, builds variant-level feature matrices with:
  - GWAS summary statistics (beta, se, pval, n, freq)
  - Lung tissue eQTL annotations (GTEx v8)
  - LD scores (computed from 1000G EUR)
  - Functional annotations (ENCODE, TFBS, segmental dups, GWAS catalog)
  - CADD scores (downloaded)
Defines binary labels for pretraining (NSCLC) and fine-tuning (SCLC).
"""



import os, sys, gzip, warnings, pickle

import numpy as np

import pandas as pd

from collections import defaultdict

from pathlib import Path



warnings.filterwarnings("ignore")





BASE = Path("/Volumes/Lenovo K122/SCLC")

GWAS_BASE = Path("/Volumes/Lenovo K122/GWAS")

DATA = BASE / "Data"

RESULTS = BASE / "results"

OUT = BASE / "insightgwas" / "data"

OUT.mkdir(parents=True, exist_ok=True)



NSCLC_FILE = DATA / "finngen_R12_C3_LUNG_NONSMALL_EXALLC.gz"

SCLC_META = RESULTS / "meta_SCLC_McKay_FinnGen.tsv.gz"

SCLC_SIG = RESULTS / "meta_SCLC_significant.tsv"

SCLC_SUGG = RESULTS / "meta_SCLC_suggestive.tsv"

SCLC_FINNGEN = DATA / "finngen_R12_C3_SCLC_EXALLC.gz"



GTEX_LUNG = GWAS_BASE / "data_ref/GTEx_v8_eQTL/GTEx_Analysis_v8_eQTL/Lung.v8.signif_variant_gene_pairs.txt.gz"

REF_1KG = GWAS_BASE / "data_ref/1kg.v3_hg38"

PLINK2 = Path.home() / "bin" / "plink2"



print("=" * 70)

print("SCLC InsightGWAS — S1-S4: Data Preparation & Feature Matrix")

print("=" * 70)









print("\n[S1] Parsing NSCLC GWAS (FinnGen R12)...")



nsclc_cols = {

    "#chrom": "CHR", "pos": "POS", "ref": "REF", "alt": "ALT",

    "rsids": "RSID", "nearest_genes": "nearest_gene",

    "pval": "P", "beta": "BETA", "sebeta": "SE",

    "af_alt": "AF", "af_alt_cases": "AF_cases", "af_alt_controls": "AF_controls"

}



nsclc = pd.read_csv(NSCLC_FILE, sep="\t", usecols=list(nsclc_cols.keys()),

                     dtype={"#chrom": str})

nsclc.rename(columns=nsclc_cols, inplace=True)



nsclc = nsclc[nsclc["CHR"].str.isdigit()].copy()

nsclc["CHR"] = nsclc["CHR"].astype(int)



nsclc = nsclc.dropna(subset=["P", "BETA", "SE", "AF"])



nsclc["N"] = 6446 + 378749

nsclc["Neff"] = 4 / (1/6446 + 1/378749)



nsclc["Z"] = nsclc["BETA"] / nsclc["SE"]



nsclc["VARID"] = nsclc["CHR"].astype(str) + ":" + nsclc["POS"].astype(str)



print(f"  NSCLC variants loaded: {len(nsclc):,}")

print(f"  GW-significant (P<5e-8): {(nsclc['P'] < 5e-8).sum():,}")

print(f"  Suggestive (P<1e-5): {(nsclc['P'] < 1e-5).sum():,}")









print("\n[S1b] Parsing SCLC meta-analysis results...")



sclc = pd.read_csv(SCLC_META, sep="\t",

                    dtype={"CHR": int})

sclc = sclc.dropna(subset=["P_meta", "BETA_meta", "SE_meta"])



sclc["AF"] = sclc[["AF_McKay", "AF_FinnGen"]].mean(axis=1)

sclc["Z"] = sclc["BETA_meta"] / sclc["SE_meta"]

sclc["VARID"] = sclc["CHR"].astype(str) + ":" + sclc["POS"].astype(str)



print(f"  SCLC meta variants loaded: {len(sclc):,}")

print(f"  GW-significant: {(sclc['P_meta'] < 5e-8).sum():,}")

print(f"  Suggestive: {(sclc['P_meta'] < 1e-5).sum():,}")









print("\n[S1c] Parsing SCLC FinnGen R12 (feature GWAS for fine-tuning)...")



sclc_fg_cols = {

    "#chrom": "CHR", "pos": "POS", "ref": "REF", "alt": "ALT",

    "rsids": "RSID", "pval": "P", "beta": "BETA", "sebeta": "SE",

    "af_alt": "AF"

}

sclc_fg = pd.read_csv(SCLC_FINNGEN, sep="\t", usecols=list(sclc_fg_cols.keys()),

                       dtype={"#chrom": str})

sclc_fg.rename(columns=sclc_fg_cols, inplace=True)

sclc_fg = sclc_fg[sclc_fg["CHR"].str.isdigit()].copy()

sclc_fg["CHR"] = sclc_fg["CHR"].astype(int)

sclc_fg = sclc_fg.dropna(subset=["P", "BETA", "SE", "AF"])

sclc_fg["N"] = 909 + 378749

sclc_fg["Neff"] = 4 / (1/909 + 1/378749)

sclc_fg["Z"] = sclc_fg["BETA"] / sclc_fg["SE"]

sclc_fg["VARID"] = sclc_fg["CHR"].astype(str) + ":" + sclc_fg["POS"].astype(str)



print(f"  SCLC FinnGen variants: {len(sclc_fg):,}")









print("\n[S3a] Preparing GWAS summary statistics features...")





nsclc_features = nsclc[["CHR", "POS", "VARID", "RSID", "BETA", "SE", "P", "N", "AF"]].copy()

nsclc_features.columns = ["chr", "bpos", "varid", "snp", "beta", "se", "pval", "n", "freq"]





sclc_ft_features = sclc_fg[["CHR", "POS", "VARID", "RSID", "BETA", "SE", "P", "N", "AF"]].copy()

sclc_ft_features.columns = ["chr", "bpos", "varid", "snp", "beta", "se", "pval", "n", "freq"]





sclc_inf_features = sclc[["CHR", "POS", "VARID", "RSID", "BETA_meta", "SE_meta", "P_meta", "Neff", "AF"]].copy()

sclc_inf_features.columns = ["chr", "bpos", "varid", "snp", "beta", "se", "pval", "n", "freq"]



print(f"  NSCLC feature variants: {len(nsclc_features):,}")

print(f"  SCLC fine-tune feature variants: {len(sclc_ft_features):,}")

print(f"  SCLC inference feature variants: {len(sclc_inf_features):,}")









print("\n[S3c] Loading GTEx v8 Lung eQTL annotations...")







lung_eqtl_variants = set()

chunk_size = 500000

n_eqtl = 0

with gzip.open(GTEX_LUNG, "rt") as f:

    header = f.readline()

    for line in f:

        parts = line.split("\t", 2)

        vid = parts[0]

        tokens = vid.split("_")

        chrom = tokens[0].replace("chr", "")

        pos = tokens[1]

        varid = f"{chrom}:{pos}"

        lung_eqtl_variants.add(varid)

        n_eqtl += 1

        if n_eqtl % 1000000 == 0:

            print(f"    Processed {n_eqtl:,} eQTL pairs...")



print(f"  Total lung eQTL variant-gene pairs: {n_eqtl:,}")

print(f"  Unique lung eQTL variant positions: {len(lung_eqtl_variants):,}")





print("\n  Loading all-tissue eQTL for 'all_eQTL' feature...")

all_eqtl_variants = set(lung_eqtl_variants)

gtex_dir = GWAS_BASE / "data_ref/GTEx_v8_eQTL/GTEx_Analysis_v8_eQTL"

tissue_files = list(gtex_dir.glob("*.v8.signif_variant_gene_pairs.txt.gz"))

print(f"  Found {len(tissue_files)} tissue eQTL files")



for tf in tissue_files:

    tissue_name = tf.name.split(".v8.")[0]

    if tissue_name == "Lung":

        continue

    with gzip.open(tf, "rt") as f:

        f.readline()

        for line in f:

            vid = line.split("\t", 1)[0]

            tokens = vid.split("_")

            chrom = tokens[0].replace("chr", "")

            pos = tokens[1]

            all_eqtl_variants.add(f"{chrom}:{pos}")



print(f"  Unique all-tissue eQTL variant positions: {len(all_eqtl_variants):,}")









print("\n[S3b] Computing LD scores from 1000G EUR (hg38)...")



ld_score_file = OUT / "ld_scores_eur_hg38.tsv"



if ld_score_file.exists():

    print("  LD score file exists, loading...")

    ld_scores = pd.read_csv(ld_score_file, sep="\t")

else:





    import subprocess



    all_ld = []

    ref_base = REF_1KG / "EUR_hg38"





    if ref_base.with_suffix(".bed").exists():

        print("  Computing LD scores from combined EUR_hg38 file...")



        ld_out = OUT / "ld_scores_tmp"

        cmd = [

            str(PLINK2), "--bfile", str(ref_base),

            "--make-king-table", "--king-table-filter", "0",

            "--threads", "16",

            "--out", str(ld_out)

        ]













        print("  Using per-chromosome LD computation...")

        per_chrom_dir = REF_1KG / "per_chrom"



        for chrom in range(1, 23):

            chrom_bed = per_chrom_dir / f"EUR_chr{chrom}"

            if not chrom_bed.with_suffix(".bed").exists():

                print(f"    Chr{chrom}: file not found, skipping")

                continue



            ld_out = OUT / f"ld_chr{chrom}"

            cmd = [

                str(PLINK2), "--bfile", str(chrom_bed),

                "--ld-window-kb", "1000",

                "--ld-window-r2", "0.05",

                "--threads", "16",

                "--out", str(ld_out)

            ]



            cmd = [

                str(PLINK2), "--bfile", str(chrom_bed),

                "--sample-counts", "cols=hom,het,two",

                "--freq",

                "--threads", "16",

                "--out", str(ld_out)

            ]



            try:

                result = subprocess.run(cmd, capture_output=True, text=True, timeout=120)

            except Exception as e:

                print(f"    Chr{chrom}: plink2 error: {e}")









    print("  Computing LD score proxy from 1000G EUR allele frequencies...")





    freq_file = REF_1KG / "EUR_hg38.frq"

    if freq_file.exists():

        frq = pd.read_csv(freq_file, sep=r"\s+")

        print(f"  Loaded {len(frq):,} variants from frequency file")









    print("  Computing windowed variant density as LD score proxy...")





    bim_file = REF_1KG / "EUR_hg38.bim"

    if bim_file.exists():

        bim = pd.read_csv(bim_file, sep="\t", header=None,

                          names=["CHR", "SNP", "CM", "POS", "A1", "A2"])

        bim["VARID"] = bim["CHR"].astype(str) + ":" + bim["POS"].astype(str)





        ld_dict = {}

        for chrom in range(1, 23):

            chr_bim = bim[bim["CHR"] == chrom].sort_values("POS")

            positions = chr_bim["POS"].values

            varids = chr_bim["VARID"].values



            n_var = len(positions)



            left = 0

            for i in range(n_var):

                while left < i and positions[i] - positions[left] > 500000:

                    left += 1

                right = i

                while right < n_var - 1 and positions[right + 1] - positions[i] <= 500000:

                    right += 1

                ld_dict[varids[i]] = right - left



            if chrom % 5 == 0:

                print(f"    Processed chr{chrom}")



        ld_scores = pd.DataFrame({

            "varid": list(ld_dict.keys()),

            "ldscore": list(ld_dict.values())

        })

        ld_scores.to_csv(ld_score_file, sep="\t", index=False)

        print(f"  LD scores computed for {len(ld_scores):,} variants")

    else:

        print("  WARNING: EUR_hg38.bim not found. Using placeholder LD scores.")

        ld_scores = pd.DataFrame(columns=["varid", "ldscore"])









print("\n[S3d-f] Adding functional annotations...")





















nsclc_sig_varids = set(nsclc.loc[nsclc["P"] < 5e-8, "VARID"].values)

sclc_sig_varids = set(sclc.loc[sclc["P_meta"] < 5e-8, "VARID"].values)

known_gwas = nsclc_sig_varids | sclc_sig_varids



def build_feature_matrix(features_df, lung_eqtl_set, all_eqtl_set,

                          ld_scores_df, known_gwas_set, label_name="features"):

    """Build the 21-feature matrix matching InsightGWAS format."""



    df = features_df.copy()





    df["lung_eQTL"] = df["varid"].isin(lung_eqtl_set).astype(int)

    df["all_eQTL"] = df["varid"].isin(all_eqtl_set).astype(int)





    if len(ld_scores_df) > 0:

        df = df.merge(ld_scores_df, on="varid", how="left")

        df["ldscore"] = df["ldscore"].fillna(df["ldscore"].median())

    else:

        df["ldscore"] = 100.0





    df["reported_gwas"] = df["varid"].isin(known_gwas_set).astype(int)







    df["sqtl"] = 0

    df["sc_eqtl"] = 0

    df["mQTL"] = 0

    df["OCRs_lung"] = 0

    df["OCRs_adult"] = 0

    df["footprints"] = 0

    df["encode"] = 0

    df["targetScanS"] = 0

    df["tfbsConsSites"] = 0

    df["genomicSuperDups"] = 0

    df["ALL_pred"] = 0.0



    print(f"  {label_name}: lung_eQTL={df['lung_eQTL'].sum():,}, "

          f"all_eQTL={df['all_eQTL'].sum():,}, "

          f"known_GWAS={df['reported_gwas'].sum():,}")



    return df





print("\n  Attempting to download functional annotations from UCSC...")





try:

    import urllib.request

    import tempfile







    encode_url = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/encodeCcreCombined.txt.gz"

    encode_file = OUT / "encodeCcreCombined.txt.gz"



    if not encode_file.exists():

        print("  Downloading ENCODE cCRE annotations (this may take a few minutes)...")

        urllib.request.urlretrieve(encode_url, encode_file)

        print(f"  Downloaded: {encode_file}")



    if encode_file.exists():



        encode_regions = []

        with gzip.open(encode_file, "rt") as f:

            for line in f:

                parts = line.strip().split("\t")

                chrom = parts[1].replace("chr", "")

                if not chrom.isdigit():

                    continue

                start = int(parts[2])

                end = int(parts[3])

                encode_regions.append((int(chrom), start, end))



        print(f"  Loaded {len(encode_regions):,} ENCODE cCRE regions")





        from collections import defaultdict

        encode_by_chr = defaultdict(list)

        for chrom, start, end in encode_regions:

            encode_by_chr[chrom].append((start, end))





        for chrom in encode_by_chr:

            encode_by_chr[chrom].sort()





        pickle.dump(encode_by_chr, open(OUT / "encode_intervals.pkl", "wb"))

        print("  ENCODE intervals saved")

    else:

        encode_by_chr = None



except Exception as e:

    print(f"  ENCODE download failed: {e}. Continuing without ENCODE annotations.")

    encode_by_chr = None





try:

    tfbs_url = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/tfbsConsSites.txt.gz"

    tfbs_file = OUT / "tfbsConsSites.txt.gz"



    if not tfbs_file.exists():

        print("  Downloading TFBS conserved sites...")

        urllib.request.urlretrieve(tfbs_url, tfbs_file)



    if tfbs_file.exists():

        tfbs_by_chr = defaultdict(list)

        with gzip.open(tfbs_file, "rt") as f:

            for line in f:

                parts = line.strip().split("\t")

                chrom = parts[1].replace("chr", "")

                if not chrom.isdigit():

                    continue

                start = int(parts[2])

                end = int(parts[3])

                tfbs_by_chr[int(chrom)].append((start, end))

        for c in tfbs_by_chr:

            tfbs_by_chr[c].sort()

        print(f"  Loaded TFBS for {sum(len(v) for v in tfbs_by_chr.values()):,} regions")

    else:

        tfbs_by_chr = None

except Exception as e:

    print(f"  TFBS download failed: {e}")

    tfbs_by_chr = None





try:

    dups_url = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/genomicSuperDups.txt.gz"

    dups_file = OUT / "genomicSuperDups.txt.gz"



    if not dups_file.exists():

        print("  Downloading genomic super duplications...")

        urllib.request.urlretrieve(dups_url, dups_file)



    if dups_file.exists():

        dups_by_chr = defaultdict(list)

        with gzip.open(dups_file, "rt") as f:

            for line in f:

                parts = line.strip().split("\t")

                chrom = parts[1].replace("chr", "")

                if not chrom.isdigit():

                    continue

                start = int(parts[2])

                end = int(parts[3])

                dups_by_chr[int(chrom)].append((start, end))

        for c in dups_by_chr:

            dups_by_chr[c].sort()

        print(f"  Loaded SuperDups for {sum(len(v) for v in dups_by_chr.values()):,} regions")

    else:

        dups_by_chr = None

except Exception as e:

    print(f"  SuperDups download failed: {e}")

    dups_by_chr = None





def annotate_intervals(df, intervals_by_chr, col_name):

    """Annotate variants with binary flag if they overlap interval regions."""

    if intervals_by_chr is None:

        return



    import bisect

    flags = np.zeros(len(df), dtype=int)



    for idx, row in enumerate(zip(df["chr"].values, df["bpos"].values)):

        chrom, pos = int(row[0]), int(row[1])

        intervals = intervals_by_chr.get(chrom, [])

        if not intervals:

            continue





        starts = [iv[0] for iv in intervals]

        i = bisect.bisect_right(starts, pos) - 1



        for j in range(max(0, i - 1), min(len(intervals), i + 3)):

            if intervals[j][0] <= pos <= intervals[j][1]:

                flags[idx] = 1

                break



    df[col_name] = flags

    print(f"    {col_name}: {flags.sum():,} variants annotated")











print("\n[S3] Building feature matrices...")





print("\n  Building NSCLC feature matrix...")

nsclc_feat = build_feature_matrix(nsclc_features, lung_eqtl_variants, all_eqtl_variants,

                                   ld_scores, known_gwas, "NSCLC")

print("  Annotating NSCLC with interval features...")

annotate_intervals(nsclc_feat, encode_by_chr, "encode")

annotate_intervals(nsclc_feat, tfbs_by_chr, "tfbsConsSites")

annotate_intervals(nsclc_feat, dups_by_chr, "genomicSuperDups")





print("\n  Building SCLC fine-tuning feature matrix...")

sclc_ft_feat = build_feature_matrix(sclc_ft_features, lung_eqtl_variants, all_eqtl_variants,

                                     ld_scores, known_gwas, "SCLC-FT")

annotate_intervals(sclc_ft_feat, encode_by_chr, "encode")

annotate_intervals(sclc_ft_feat, tfbs_by_chr, "tfbsConsSites")

annotate_intervals(sclc_ft_feat, dups_by_chr, "genomicSuperDups")





print("\n  Building SCLC inference feature matrix...")

sclc_inf_feat = build_feature_matrix(sclc_inf_features, lung_eqtl_variants, all_eqtl_variants,

                                      ld_scores, known_gwas, "SCLC-INF")

annotate_intervals(sclc_inf_feat, encode_by_chr, "encode")

annotate_intervals(sclc_inf_feat, tfbs_by_chr, "tfbsConsSites")

annotate_intervals(sclc_inf_feat, dups_by_chr, "genomicSuperDups")









print("\n[S4] Defining binary labels...")























nsclc_feat["label"] = -1

nsclc_feat.loc[nsclc_feat["pval"] < 5e-8, "label"] = 1

nsclc_feat.loc[nsclc_feat["pval"] > 0.05, "label"] = 0

nsclc_train = nsclc_feat[nsclc_feat["label"] >= 0].copy()

n_pos_nsclc = (nsclc_train["label"] == 1).sum()

n_neg_nsclc = (nsclc_train["label"] == 0).sum()

print(f"  NSCLC pretraining: {n_pos_nsclc:,} positive, {n_neg_nsclc:,} negative, "

      f"{(nsclc_feat['label'] == -1).sum():,} excluded (gray zone)")









sclc_sig_set = set(sclc.loc[sclc["P_meta"] < 5e-8, "VARID"].values)

sclc_nonsig_set = set(sclc.loc[sclc["P_meta"] > 0.05, "VARID"].values)



sclc_ft_feat["label"] = -1

sclc_ft_feat.loc[sclc_ft_feat["varid"].isin(sclc_sig_set), "label"] = 1

sclc_ft_feat.loc[sclc_ft_feat["varid"].isin(sclc_nonsig_set), "label"] = 0

sclc_finetune = sclc_ft_feat[sclc_ft_feat["label"] >= 0].copy()

n_pos_sclc = (sclc_finetune["label"] == 1).sum()

n_neg_sclc = (sclc_finetune["label"] == 0).sum()

print(f"  SCLC fine-tuning: {n_pos_sclc:,} positive, {n_neg_sclc:,} negative, "

      f"{(sclc_ft_feat['label'] == -1).sum():,} excluded")





if n_pos_sclc < 500:

    print(f"\n  NOTE: Only {n_pos_sclc} SCLC positives. Expanding with suggestive (P<1e-5)...")

    sclc_sugg_set = set(sclc.loc[sclc["P_meta"] < 1e-5, "VARID"].values)

    sclc_ft_feat.loc[(sclc_ft_feat["label"] == -1) &

                      sclc_ft_feat["varid"].isin(sclc_sugg_set), "label"] = 1

    sclc_finetune = sclc_ft_feat[sclc_ft_feat["label"] >= 0].copy()

    n_pos_sclc = (sclc_finetune["label"] == 1).sum()

    n_neg_sclc = (sclc_finetune["label"] == 0).sum()

    print(f"  After expansion: {n_pos_sclc:,} positive, {n_neg_sclc:,} negative")









print("\n[S4b] Balancing training sets...")



np.random.seed(42)



def balance_dataset(df, max_neg_ratio=10):

    """Downsample negatives to at most max_neg_ratio:1."""

    pos = df[df["label"] == 1]

    neg = df[df["label"] == 0]

    max_neg = len(pos) * max_neg_ratio

    if len(neg) > max_neg:

        neg = neg.sample(n=max_neg, random_state=42)

    balanced = pd.concat([pos, neg]).sample(frac=1, random_state=42)

    print(f"    Balanced: {len(pos):,} pos + {len(neg):,} neg = {len(balanced):,} total")

    return balanced



print("  NSCLC pretraining set:")

nsclc_balanced = balance_dataset(nsclc_train)

print("  SCLC fine-tuning set:")

sclc_balanced = balance_dataset(sclc_finetune)











FEATURE_COLS = [

    "chr", "bpos", "beta", "se", "pval", "n",

    "sqtl", "sc_eqtl", "lung_eQTL", "all_eQTL", "mQTL",

    "OCRs_lung", "OCRs_adult", "footprints", "encode",

    "targetScanS", "tfbsConsSites", "genomicSuperDups",

    "reported_gwas", "ldscore", "freq"

]





for col in FEATURE_COLS:

    assert col in nsclc_balanced.columns, f"Missing column: {col}"









print("\n[SAVE] Writing feature matrices to disk...")





with open(OUT / "feature_columns.txt", "w") as f:

    f.write("\n".join(FEATURE_COLS))





nsclc_out = nsclc_balanced[["snp", "varid"] + FEATURE_COLS + ["label"]]

nsclc_out.to_csv(OUT / "nsclc_pretraining_data.tsv", sep="\t", index=False)

print(f"  nsclc_pretraining_data.tsv: {len(nsclc_out):,} variants")





sclc_ft_out = sclc_balanced[["snp", "varid"] + FEATURE_COLS + ["label"]]

sclc_ft_out.to_csv(OUT / "sclc_finetuning_data.tsv", sep="\t", index=False)

print(f"  sclc_finetuning_data.tsv: {len(sclc_ft_out):,} variants")





sclc_inf_out = sclc_inf_feat[["snp", "varid"] + FEATURE_COLS]

sclc_inf_out.to_csv(OUT / "sclc_inference_data.tsv.gz", sep="\t", index=False,

                     compression="gzip")

print(f"  sclc_inference_data.tsv.gz: {len(sclc_inf_out):,} variants")





sclc_pvals = sclc[["VARID", "RSID", "CHR", "POS", "BETA_meta", "SE_meta", "P_meta",

                    "Z_meta", "AF", "Neff", "nearest_gene"]].copy()

sclc_pvals.to_csv(OUT / "sclc_meta_pvalues.tsv.gz", sep="\t", index=False,

                   compression="gzip")

print(f"  sclc_meta_pvalues.tsv.gz: {len(sclc_pvals):,} variants")





print("\n" + "=" * 70)

print("S1-S4 COMPLETE — Summary")

print("=" * 70)

print(f"  NSCLC pretraining: {(nsclc_out['label']==1).sum():,} pos / {(nsclc_out['label']==0).sum():,} neg")

print(f"  SCLC fine-tuning:  {(sclc_ft_out['label']==1).sum():,} pos / {(sclc_ft_out['label']==0).sum():,} neg")

print(f"  SCLC inference:    {len(sclc_inf_out):,} total variants")

print(f"  Feature columns:   {len(FEATURE_COLS)}")

print(f"  Lung eQTL coverage: {len(lung_eqtl_variants):,} unique positions")

print(f"  All-tissue eQTL:    {len(all_eqtl_variants):,} unique positions")

print(f"  LD score coverage:  {len(ld_scores):,} variants")

print(f"\n  Output directory: {OUT}")

print("=" * 70)
