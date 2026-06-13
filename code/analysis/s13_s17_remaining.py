

"""
S13: Pathway enrichment (fix ID mapping)
S17: Feature ablation study
"""



import json, subprocess, warnings, time

import numpy as np

import pandas as pd

import torch

import torch.nn as nn

import torch.optim as optim

from torch.utils.data import DataLoader, TensorDataset, random_split

from sklearn.preprocessing import StandardScaler

from sklearn.metrics import roc_auc_score

from pathlib import Path



warnings.filterwarnings("ignore")



BASE = Path("/Volumes/Lenovo K122/SCLC")

GWAS = Path("/Volumes/Lenovo K122/GWAS")

DATA = BASE / "insightgwas" / "data"

MD = BASE / "insightgwas" / "magma"

MODEL_DIR = BASE / "models"

MAGMA_BIN = GWAS / "MAGMA" / "magma_v1.10_source" / "magma"









print("=" * 70)

print("[S13] Pathway Enrichment — Fix ENSG→Entrez ID mapping")

print("=" * 70)









gene_loc = pd.read_csv(MD / "NCBI38.gene.loc", sep="\t", header=None,

                         names=["GENE", "CHR", "START", "END", "STRAND", "SYMBOL"])

entrez_to_symbol = dict(zip(gene_loc["GENE"], gene_loc["SYMBOL"]))

symbol_to_entrez = dict(zip(gene_loc["SYMBOL"], gene_loc["GENE"]))





import gzip

egenes_file = GWAS / "data_ref/GTEx_v8_eQTL/GTEx_Analysis_v8_eQTL/Lung.v8.egenes.txt.gz"

egenes = pd.read_csv(egenes_file, sep="\t", usecols=["gene_id", "gene_name"])

ensg_to_symbol = dict(zip(egenes["gene_id"].str.split(".").str[0], egenes["gene_name"]))







all_egenes_dir = GWAS / "data_ref/GTEx_v8_eQTL/GTEx_Analysis_v8_eQTL"

for f in all_egenes_dir.glob("*.v8.egenes.txt.gz"):

    try:

        eg = pd.read_csv(f, sep="\t", usecols=["gene_id", "gene_name"])

        for ensg, sym in zip(eg["gene_id"].str.split(".").str[0], eg["gene_name"]):

            if ensg not in ensg_to_symbol:

                ensg_to_symbol[ensg] = sym

    except:

        pass



ensg_to_entrez = {}

for ensg, sym in ensg_to_symbol.items():

    if sym in symbol_to_entrez:

        ensg_to_entrez[ensg] = symbol_to_entrez[sym]



print(f"  ENSG→Entrez mappings: {len(ensg_to_entrez):,}")





msigdb_file = GWAS / "MAGMA/Gene_set_files/MSigDB_20231Hs_MAGMA.txt"

msigdb_entrez = MD / "MSigDB_entrez.txt"



if msigdb_file.exists():

    n_sets = 0

    n_converted = 0

    with open(msigdb_file) as fin, open(msigdb_entrez, "w") as fout:

        for line in fin:

            parts = line.strip().split("\t")

            set_name = parts[0]

            url = parts[1] if len(parts) > 1 else ""

            genes = parts[2:] if len(parts) > 2 else []





            entrez_genes = []

            for g in genes:

                g_clean = g.strip()

                if g_clean in ensg_to_entrez:

                    entrez_genes.append(str(ensg_to_entrez[g_clean]))



            if len(entrez_genes) >= 5:

                fout.write(f"{set_name}\t{url}\t{chr(9).join(entrez_genes)}\n")

                n_converted += 1

            n_sets += 1



    print(f"  Gene sets: {n_sets:,} total, {n_converted:,} converted (≥5 genes)")





    for prefix, label in [("s11a_rsid", "Standard MAGMA"),

                           ("s11b_rsid", "eMAGMA"),

                           ("s11c_extended_fix", "MAGMA+InsightGWAS"),

                           ("s11d_extended_fix", "eMAGMA+InsightGWAS")]:

        raw_file = MD / f"{prefix}.genes.raw"

        if not raw_file.exists():

            print(f"  SKIP {label}: .genes.raw not found")

            continue



        out = MD / f"{prefix}_pathway"

        print(f"\n  Running pathway enrichment: {label}...")

        cmd = [str(MAGMA_BIN),

               "--gene-results", str(raw_file),

               "--set-annot", str(msigdb_entrez),

               "--out", str(out)]

        try:

            result = subprocess.run(cmd, capture_output=True, text=True, timeout=600)

            gsa_file = Path(str(out) + ".gsa.out")

            if gsa_file.exists():

                gsa = pd.read_csv(gsa_file, sep=r"\s+", comment="#")

                n_bonf = (gsa["P"] < 0.05 / len(gsa)).sum()

                n_nom = (gsa["P"] < 0.05).sum()

                print(f"    Pathways tested: {len(gsa):,}")

                print(f"    Bonferroni significant: {n_bonf}")

                print(f"    Nominally significant (P<0.05): {n_nom}")

                top5 = gsa.nsmallest(5, "P")

                for _, r in top5.iterrows():

                    print(f"      {str(r.iloc[0]):50s} P={r['P']:.3e}")

            else:

                print(f"    No output generated")

                if result.stderr:

                    print(f"    Error: {result.stderr[-300:]}")

        except Exception as e:

            print(f"    Failed: {e}")









print("\n" + "=" * 70)

print("[S17] Feature Ablation Study")

print("=" * 70)





with open(DATA / "feature_columns.txt") as f:

    FEATURE_COLS = [line.strip() for line in f if line.strip()]





class TransformerClassifier(nn.Module):

    def __init__(self, input_dim=21, d_model=20, num_heads=4, num_layers=2,

                 hidden_dim=64, dropout=0.1):

        super().__init__()

        self.input_mapping = nn.Linear(input_dim, d_model)

        encoder_layer = nn.TransformerEncoderLayer(

            d_model=d_model, nhead=num_heads, dim_feedforward=hidden_dim,

            dropout=dropout, batch_first=False)

        self.transformer = nn.TransformerEncoder(encoder_layer, num_layers=num_layers)

        self.fc = nn.Linear(d_model, 1)

        self.sigmoid = nn.Sigmoid()



    def forward(self, x):

        x = self.input_mapping(x)

        x = x.permute(1, 0, 2)

        x = self.transformer(x)

        x = x[0, :, :]

        x = self.fc(x)

        x = self.sigmoid(x)

        return x



if torch.backends.mps.is_available():

    DEVICE = torch.device("mps")

elif torch.cuda.is_available():

    DEVICE = torch.device("cuda")

else:

    DEVICE = torch.device("cpu")





df_ft = pd.read_csv(DATA / "sclc_finetuning_data.tsv", sep="\t")

y_all = df_ft["label"].values





X_all = df_ft[FEATURE_COLS].values.astype(np.float32)

scaler_full = StandardScaler()

X_scaled = scaler_full.fit_transform(X_all)



def train_and_eval(X, y, input_dim, epochs=50, lr=0.001):

    """Quick train/eval, return val AUC."""

    scaler = StandardScaler()

    X_s = scaler.fit_transform(X)

    X_t = torch.tensor(X_s, dtype=torch.float32)

    y_t = torch.tensor(y, dtype=torch.float32).view(-1, 1)

    ds = TensorDataset(X_t, y_t)

    tr_size = int(0.8 * len(ds))

    va_size = len(ds) - tr_size

    tr_ds, va_ds = random_split(ds, [tr_size, va_size],

                                 generator=torch.Generator().manual_seed(42))

    tr_loader = DataLoader(tr_ds, batch_size=32, shuffle=True)

    va_loader = DataLoader(va_ds, batch_size=32, shuffle=False)





    d_model = max(4, (input_dim // 4) * 4)

    if d_model < 4:

        d_model = 4



    model = TransformerClassifier(input_dim=input_dim, d_model=d_model,

                                   num_heads=4, num_layers=2, hidden_dim=64)

    model.to(DEVICE)

    criterion = nn.BCELoss()

    optimizer = optim.Adam(model.parameters(), lr=lr)



    best_auc = 0

    for epoch in range(epochs):

        model.train()

        for X_b, y_b in tr_loader:

            X_b = X_b.unsqueeze(1).to(DEVICE)

            y_b = y_b.to(DEVICE)

            optimizer.zero_grad()

            out = model(X_b)

            loss = criterion(out, y_b)

            loss.backward()

            optimizer.step()



        model.eval()

        all_p, all_l = [], []

        with torch.no_grad():

            for X_b, y_b in va_loader:

                X_b = X_b.unsqueeze(1).to(DEVICE)

                out = model(X_b)

                all_p.extend(out.cpu().numpy().flatten())

                all_l.extend(y_b.numpy().flatten())

        try:

            auc = roc_auc_score(all_l, all_p)

            best_auc = max(best_auc, auc)

        except:

            pass



    return best_auc





print("\n  Training full model (baseline)...")

full_auc = train_and_eval(X_all, y_all, len(FEATURE_COLS), epochs=50)

print(f"  Full model AUC: {full_auc:.4f}")





ablation_results = {"full_model": full_auc}

print(f"\n  Running ablation for {len(FEATURE_COLS)} features...")



for i, col in enumerate(FEATURE_COLS):



    cols_remaining = [c for c in FEATURE_COLS if c != col]

    X_drop = df_ft[cols_remaining].values.astype(np.float32)

    auc = train_and_eval(X_drop, y_all, len(cols_remaining), epochs=50)

    delta = full_auc - auc

    ablation_results[col] = {"auc_without": auc, "delta_auc": delta}

    print(f"  [{i+1:2d}/{len(FEATURE_COLS)}] Drop '{col:20s}': AUC={auc:.4f}  "

          f"ΔAUC={delta:+.4f}  {'IMPORTANT' if delta > 0.005 else ''}")





with open(DATA / "ablation_results.json", "w") as f:

    json.dump(ablation_results, f, indent=2)





print("\n  Feature importance ranking (by AUC drop):")

sorted_feats = sorted(

    [(k, v["delta_auc"]) for k, v in ablation_results.items() if k != "full_model"],

    key=lambda x: -x[1]

)

for rank, (feat, delta) in enumerate(sorted_feats, 1):

    bar = "█" * max(0, int(delta * 500))

    print(f"  {rank:2d}. {feat:20s}  ΔAUC={delta:+.4f}  {bar}")



print("\n" + "=" * 70)

print("S13 + S17 COMPLETE")

print("=" * 70)
