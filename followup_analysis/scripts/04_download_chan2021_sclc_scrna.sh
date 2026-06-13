#!/usr/bin/env bash
# Download Chan 2021 SCLC scRNA-seq atlas (GSE164019) for scTenifoldKnk.
# Reference: Chan JM et al., Cancer Cell 39(11):1479-1496 (2021)
#            "Signatures of plasticity, metastasis, and immunosuppression in
#             an atlas of human small cell lung cancer"
# Cells: ~155k from 21 SCLC tumors (10x Genomics v2/v3, GRCh38)
set -euo pipefail

DEST="/Volumes/Lenovo K122/SCLC/followup_analysis/data/scrna_sclc"
mkdir -p "$DEST"
cd "$DEST"

BASE="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE164nnn/GSE164019/suppl"
echo "Listing GSE164019 supplementary files ..."
curl -sSL "$BASE/" | grep -oE 'href="[^"]+"' | cut -d'"' -f2 | grep -v '^?' | tee remote_files.txt

# Pull the bundled matrix tarball (preferred), fall back to per-sample if missing
PREFERRED="GSE164019_RAW.tar"
if grep -q "$PREFERRED" remote_files.txt; then
    echo "Downloading $PREFERRED ..."
    curl -L -O "$BASE/$PREFERRED"
else
    echo "Bundle not present — downloading every individual matrix file ..."
    for f in $(cat remote_files.txt); do
        case "$f" in
            *.tar|*.tar.gz|*.h5|*.mtx*|*.tsv*|*.csv*|*.rds|*.RDS|*matrix*|*barcodes*|*features*|*genes*)
                echo "  -> $f"
                curl -L -O "$BASE/$f"
                ;;
        esac
    done
fi
echo "Saved to $DEST"
ls -lh "$DEST"
