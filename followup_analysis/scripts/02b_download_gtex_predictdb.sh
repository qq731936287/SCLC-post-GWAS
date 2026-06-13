#!/usr/bin/env bash
# Download GTEx v8 mashr PredictDB models from Zenodo (Barbeira 2018)
# and extract Lung + Whole_Blood (and a few extra tissues) for SCLC cTWAS.
#
# Source: https://zenodo.org/records/3518299  (mashr_eqtl.tar, ~262 MB)
set -euo pipefail

DEST="/Volumes/Lenovo K122/SCLC/followup_analysis/data/predictdb_gtex_v8"
TAR="$DEST/mashr_eqtl.tar"
URL="https://zenodo.org/records/3518299/files/mashr_eqtl.tar"

mkdir -p "$DEST"
if [[ ! -s "$TAR" ]]; then
    echo "Downloading mashr_eqtl.tar (~262 MB) ..."
    curl -L -C - -o "$TAR" "$URL"
fi

echo "Listing archive ..."
tar -tf "$TAR" | head -20

echo "Extracting Lung + Whole_Blood + Cells_Cultured_fibroblasts + Adipose_Subcutaneous + Brain_Cortex ..."
cd "$DEST"
WANTED=(Lung Whole_Blood Cells_Cultured_fibroblasts Adipose_Subcutaneous Brain_Cortex)
for t in "${WANTED[@]}"; do
    for ext in db txt.gz; do
        f="mashr_${t}.${ext}"
        # match either at top-level or under eqtl/mashr/
        tar -xvf "$TAR" --include "*${f}" 2>/dev/null || true
    done
done
# Move from any subfolder up to DEST
find . -name "mashr_*.db" -o -name "mashr_*.txt.gz" | while read p; do
    [[ "$p" != "./$(basename "$p")" ]] && mv "$p" "$DEST/" || true
done
ls -lh "$DEST"
