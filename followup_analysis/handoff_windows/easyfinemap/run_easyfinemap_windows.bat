@echo off
REM ─────────────────────────────────────────────────────────────────────────
REM SCLC follow-up: 7-method fine-mapping driver for the Windows machine.
REM Edit LD_REF below to point to your 1KG EUR hg38 per-chrom plink files.
REM ─────────────────────────────────────────────────────────────────────────

set "LD_REF=C:\path\to\1kg_eur_hg38_per_chrom"

if not exist "%LD_REF%" (
    echo [ERROR] LD reference folder not found: %LD_REF%
    echo Please edit %~f0 and set LD_REF to the directory containing
    echo EUR_chr1.bed/.bim/.fam ... EUR_chr22.bed/.bim/.fam
    exit /b 1
)

python run_easyfinemap.py --ld_ref "%LD_REF%" --out results_easyfinemap
