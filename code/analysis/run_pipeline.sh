#!/bin/bash



set -e

SCRIPT_DIR="/Volumes/Lenovo K122/SCLC/scripts/insightgwas"
LOG_DIR="/Volumes/Lenovo K122/SCLC/insightgwas/logs"
mkdir -p "$LOG_DIR"

echo "========================================"
echo "SCLC InsightGWAS Pipeline"
echo "Started: $(date)"
echo "========================================"


echo ""
echo "[Stage 1-4] Data Preparation & Feature Matrix"
python3 "$SCRIPT_DIR/s1_s4_prepare_features.py" 2>&1 | tee "$LOG_DIR/s1_s4.log"


echo ""
echo "[Stage 5-8] Model Training & Benchmarks"
python3 "$SCRIPT_DIR/s5_s8_train_and_benchmark.py" 2>&1 | tee "$LOG_DIR/s5_s8.log"


echo ""
echo "[Stage 9-11] Novel Loci & Gene-Level Analysis"
python3 "$SCRIPT_DIR/s9_s11_novel_loci_magma.py" 2>&1 | tee "$LOG_DIR/s9_s11.log"


echo ""
echo "[Stage 12-18] Publication Figures"
Rscript "$SCRIPT_DIR/s12_s18_figures.R" 2>&1 | tee "$LOG_DIR/s12_s18.log"


echo ""
echo "[Stage 19] Supplementary Tables"
python3 "$SCRIPT_DIR/s19_supplementary_tables.py" 2>&1 | tee "$LOG_DIR/s19.log"

echo ""
echo "========================================"
echo "Pipeline Complete: $(date)"
echo "========================================"
