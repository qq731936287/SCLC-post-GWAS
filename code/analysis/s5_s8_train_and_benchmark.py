

"""
S5-S8: InsightGWAS Transformer Training, Transfer Learning & Benchmarks
========================================================================
S5: Pretrain Transformer on NSCLC GWAS
S6: Fine-tune on SCLC via transfer learning
S7: Inference on all SCLC variants
S8: Benchmark vs Ridge, Logistic, XGBoost, MLP baselines
"""



import os, sys, warnings, json, time

import numpy as np

import pandas as pd

import torch

import torch.nn as nn

import torch.optim as optim

from torch.utils.data import DataLoader, TensorDataset, random_split

from sklearn.preprocessing import StandardScaler

from sklearn.metrics import (roc_auc_score, precision_recall_curve,

                             average_precision_score, confusion_matrix,

                             classification_report, roc_curve, det_curve)

from sklearn.manifold import TSNE

from pathlib import Path

import pickle



warnings.filterwarnings("ignore")





BASE = Path("/Volumes/Lenovo K122/SCLC")

DATA = BASE / "insightgwas" / "data"

MODEL_DIR = BASE / "models"

MODEL_DIR.mkdir(parents=True, exist_ok=True)

RESULTS_DIR = BASE / "results"





if torch.backends.mps.is_available():

    DEVICE = torch.device("mps")

    print(f"Using Apple MPS GPU")

elif torch.cuda.is_available():

    DEVICE = torch.device("cuda")

    print(f"Using CUDA GPU")

else:

    DEVICE = torch.device("cpu")

    print(f"Using CPU")





with open(DATA / "feature_columns.txt") as f:

    FEATURE_COLS = [line.strip() for line in f if line.strip()]



print(f"Feature columns ({len(FEATURE_COLS)}): {FEATURE_COLS}")











class TransformerClassifier(nn.Module):

    """
    InsightGWAS Transformer classifier.
    Architecture: Linear(input_dim → d_model) → TransformerEncoder(2L, 4H, FFN=64) → Linear(d_model → 1) → Sigmoid
    Matches: Meng et al., Nat Commun 2025 & Wei et al., Commun Biol 2026
    """

    def __init__(self, input_dim=21, d_model=20, num_heads=4, num_layers=2,

                 hidden_dim=64, dropout=0.1):

        super().__init__()

        self.input_mapping = nn.Linear(input_dim, d_model)

        encoder_layer = nn.TransformerEncoderLayer(

            d_model=d_model,

            nhead=num_heads,

            dim_feedforward=hidden_dim,

            dropout=dropout,

            batch_first=False

        )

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





def prepare_data(filepath, feature_cols, has_label=True, batch_size=32):

    """Load data, scale features, return DataLoader(s)."""

    df = pd.read_csv(filepath, sep="\t")

    print(f"  Loaded {len(df):,} variants from {filepath.name}")



    features = df[feature_cols].values.astype(np.float32)

    scaler = StandardScaler()

    features_scaled = scaler.fit_transform(features)



    X = torch.tensor(features_scaled, dtype=torch.float32)



    if has_label:

        y = torch.tensor(df["label"].values, dtype=torch.float32).view(-1, 1)

        dataset = TensorDataset(X, y)

        train_size = int(0.8 * len(dataset))

        val_size = len(dataset) - train_size

        train_ds, val_ds = random_split(dataset, [train_size, val_size],

                                         generator=torch.Generator().manual_seed(42))

        train_loader = DataLoader(train_ds, batch_size=batch_size, shuffle=True)

        val_loader = DataLoader(val_ds, batch_size=batch_size, shuffle=False)

        return train_loader, val_loader, scaler, df

    else:

        dataset = TensorDataset(X)

        loader = DataLoader(dataset, batch_size=batch_size, shuffle=False)

        return loader, scaler, df





def train_model(model, train_loader, val_loader, epochs, lr, device,

                threshold=0.9, model_name="model"):

    """Train with BCE loss, return training history."""

    criterion = nn.BCELoss()

    optimizer = optim.Adam(model.parameters(), lr=lr)

    model.to(device)



    history = {"train_loss": [], "val_loss": [], "train_acc": [], "val_acc": [],

               "val_auc": [], "val_probs": [], "val_labels": []}



    best_val_auc = 0

    best_state = None



    for epoch in range(epochs):



        model.train()

        train_loss, train_correct, train_total = 0, 0, 0

        for X_batch, y_batch in train_loader:

            X_batch = X_batch.unsqueeze(1).to(device)

            y_batch = y_batch.to(device)



            optimizer.zero_grad()

            outputs = model(X_batch)

            loss = criterion(outputs, y_batch)

            loss.backward()

            optimizer.step()



            train_loss += loss.item() * len(y_batch)

            preds = (outputs > threshold).float()

            train_correct += (preds == y_batch).sum().item()

            train_total += len(y_batch)





        model.eval()

        val_loss, val_correct, val_total = 0, 0, 0

        all_probs, all_labels = [], []

        with torch.no_grad():

            for X_batch, y_batch in val_loader:

                X_batch = X_batch.unsqueeze(1).to(device)

                y_batch = y_batch.to(device)

                outputs = model(X_batch)

                loss = criterion(outputs, y_batch)

                val_loss += loss.item() * len(y_batch)

                preds = (outputs > threshold).float()

                val_correct += (preds == y_batch).sum().item()

                val_total += len(y_batch)

                all_probs.extend(outputs.cpu().numpy().flatten())

                all_labels.extend(y_batch.cpu().numpy().flatten())



        train_loss /= train_total

        val_loss /= val_total

        train_acc = train_correct / train_total

        val_acc = val_correct / val_total



        try:

            val_auc = roc_auc_score(all_labels, all_probs)

        except:

            val_auc = 0.5



        history["train_loss"].append(train_loss)

        history["val_loss"].append(val_loss)

        history["train_acc"].append(train_acc)

        history["val_acc"].append(val_acc)

        history["val_auc"].append(val_auc)



        if val_auc > best_val_auc:

            best_val_auc = val_auc

            best_state = model.state_dict().copy()



        if (epoch + 1) % 10 == 0 or epoch == 0:

            print(f"  Epoch {epoch+1:3d}/{epochs} | "

                  f"Train Loss: {train_loss:.4f} Acc: {train_acc:.4f} | "

                  f"Val Loss: {val_loss:.4f} Acc: {val_acc:.4f} AUC: {val_auc:.4f}")





    history["val_probs"] = all_probs

    history["val_labels"] = all_labels





    if best_state is not None:

        model.load_state_dict(best_state)



    print(f"  Best validation AUC: {best_val_auc:.4f}")

    return model, history











print("\n" + "=" * 70)

print("[S5] Pretraining Transformer on NSCLC GWAS")

print("=" * 70)



train_loader, val_loader, scaler_nsclc, df_nsclc = prepare_data(

    DATA / "nsclc_pretraining_data.tsv", FEATURE_COLS, has_label=True, batch_size=32

)



input_dim = len(FEATURE_COLS)

model = TransformerClassifier(input_dim=input_dim, d_model=20, num_heads=4,

                               num_layers=2, hidden_dim=64, dropout=0.1)



print(f"  Model parameters: {sum(p.numel() for p in model.parameters()):,}")

print(f"  Training on {DEVICE}...")



t0 = time.time()

model, history_pretrain = train_model(

    model, train_loader, val_loader,

    epochs=30, lr=0.001, device=DEVICE,

    threshold=0.9, model_name="NSCLC-pretrain"

)

t_pretrain = time.time() - t0

print(f"  Pretraining completed in {t_pretrain:.1f}s")





pretrained_path = MODEL_DIR / "transformer_pretrained_NSCLC.pt"

torch.save(model.state_dict(), pretrained_path)

print(f"  Saved: {pretrained_path}")





pickle.dump(scaler_nsclc, open(MODEL_DIR / "scaler_nsclc.pkl", "wb"))









print("\n" + "=" * 70)

print("[S6] Transfer Learning: Fine-tuning on SCLC")

print("=" * 70)



train_loader_sclc, val_loader_sclc, scaler_sclc, df_sclc_ft = prepare_data(

    DATA / "sclc_finetuning_data.tsv", FEATURE_COLS, has_label=True, batch_size=32

)





model_ft = TransformerClassifier(input_dim=input_dim, d_model=20, num_heads=4,

                                  num_layers=2, hidden_dim=64, dropout=0.1)

model_ft.load_state_dict(torch.load(pretrained_path, map_location="cpu", weights_only=True))

print("  Loaded pretrained NSCLC weights")



t0 = time.time()

model_ft, history_finetune = train_model(

    model_ft, train_loader_sclc, val_loader_sclc,

    epochs=100, lr=0.0001, device=DEVICE,

    threshold=0.99, model_name="SCLC-finetune"

)

t_finetune = time.time() - t0

print(f"  Fine-tuning completed in {t_finetune:.1f}s")





finetuned_path = MODEL_DIR / "transformer_finetuned_SCLC.pt"

torch.save(model_ft.state_dict(), finetuned_path)

print(f"  Saved: {finetuned_path}")

pickle.dump(scaler_sclc, open(MODEL_DIR / "scaler_sclc.pkl", "wb"))





print("\n  Training baseline model (no transfer learning)...")

model_baseline = TransformerClassifier(input_dim=input_dim, d_model=20, num_heads=4,

                                        num_layers=2, hidden_dim=64, dropout=0.1)

model_baseline, history_baseline = train_model(

    model_baseline, train_loader_sclc, val_loader_sclc,

    epochs=100, lr=0.001, device=DEVICE,

    threshold=0.99, model_name="SCLC-baseline"

)

torch.save(model_baseline.state_dict(), MODEL_DIR / "transformer_baseline_SCLC.pt")









print("\n" + "=" * 70)

print("[S7] Running inference on all SCLC variants")

print("=" * 70)



inf_loader, scaler_inf, df_inference = prepare_data(

    DATA / "sclc_inference_data.tsv.gz", FEATURE_COLS, has_label=False, batch_size=512

)



model_ft.eval()

model_ft.to(DEVICE)

all_probs = []

with torch.no_grad():

    for (X_batch,) in inf_loader:

        X_batch = X_batch.unsqueeze(1).to(DEVICE)

        outputs = model_ft(X_batch)

        all_probs.extend(outputs.cpu().numpy().flatten())



df_inference["insightgwas_prob"] = all_probs





pvals = pd.read_csv(DATA / "sclc_meta_pvalues.tsv.gz", sep="\t")

pvals.rename(columns={"VARID": "varid"}, inplace=True)





df_results = df_inference.merge(pvals, on="varid", how="left", suffixes=("", "_meta"))





df_results.to_csv(DATA / "sclc_insightgwas_predictions.tsv.gz", sep="\t",

                   index=False, compression="gzip")





n_total = len(df_results)

n_high = (df_results["insightgwas_prob"] >= 0.99).sum()

n_very_high = (df_results["insightgwas_prob"] >= 0.999).sum()

n_gw_sig = (df_results["P_meta"] < 5e-8).sum() if "P_meta" in df_results.columns else 0

n_novel = ((df_results["insightgwas_prob"] >= 0.99) &

           (df_results["P_meta"] >= 5e-8)).sum() if "P_meta" in df_results.columns else 0



print(f"  Total variants scored: {n_total:,}")

print(f"  P_meta < 5e-8 (GW-sig): {n_gw_sig:,}")

print(f"  InsightGWAS prob >= 0.99: {n_high:,}")

print(f"  InsightGWAS prob >= 0.999: {n_very_high:,}")

print(f"  NOVEL (prob>=0.99 & P>=5e-8): {n_novel:,}")









print("\n" + "=" * 70)

print("[S8] Benchmarking against baseline models")

print("=" * 70)



from sklearn.linear_model import LogisticRegression, RidgeClassifier

from sklearn.neural_network import MLPClassifier

try:

    import xgboost as xgb

    HAS_XGB = True

except ImportError:

    HAS_XGB = False

    print("  XGBoost not available, skipping")





df_train = pd.read_csv(DATA / "sclc_finetuning_data.tsv", sep="\t")

X_train_all = df_train[FEATURE_COLS].values.astype(np.float32)

y_train_all = df_train["label"].values



scaler_sk = StandardScaler()

X_scaled = scaler_sk.fit_transform(X_train_all)





from sklearn.model_selection import train_test_split

X_tr, X_va, y_tr, y_va = train_test_split(X_scaled, y_train_all,

                                            test_size=0.2, random_state=42,

                                            stratify=y_train_all)



benchmark_results = {}





print("\n  Training Logistic Regression...")

lr_model = LogisticRegression(max_iter=1000, random_state=42, C=1.0)

lr_model.fit(X_tr, y_tr)

lr_probs = lr_model.predict_proba(X_va)[:, 1]

lr_auc = roc_auc_score(y_va, lr_probs)

benchmark_results["Logistic Regression"] = {"auc": lr_auc, "probs": lr_probs,

                                              "model": lr_model, "features": X_va}

print(f"    AUC: {lr_auc:.4f}")





print("  Training Ridge Classifier...")

ridge_model = RidgeClassifier(alpha=1.0, random_state=42)

ridge_model.fit(X_tr, y_tr)

ridge_scores = ridge_model.decision_function(X_va)



from scipy.special import expit

ridge_probs = expit(ridge_scores)

ridge_auc = roc_auc_score(y_va, ridge_probs)

benchmark_results["Ridge Classifier"] = {"auc": ridge_auc, "probs": ridge_probs,

                                           "model": ridge_model, "features": X_va}

print(f"    AUC: {ridge_auc:.4f}")





if HAS_XGB:

    print("  Training XGBoost...")

    xgb_model = xgb.XGBClassifier(

        n_estimators=200, max_depth=6, learning_rate=0.1,

        random_state=42, eval_metric="logloss",

        use_label_encoder=False

    )

    xgb_model.fit(X_tr, y_tr, eval_set=[(X_va, y_va)], verbose=False)

    xgb_probs = xgb_model.predict_proba(X_va)[:, 1]

    xgb_auc = roc_auc_score(y_va, xgb_probs)

    benchmark_results["XGBoost"] = {"auc": xgb_auc, "probs": xgb_probs,

                                     "model": xgb_model, "features": X_va}

    print(f"    AUC: {xgb_auc:.4f}")





print("  Training MLP...")

mlp_model = MLPClassifier(hidden_layer_sizes=(64, 32), activation="relu",

                           max_iter=500, random_state=42, early_stopping=True)

mlp_model.fit(X_tr, y_tr)

mlp_probs = mlp_model.predict_proba(X_va)[:, 1]

mlp_auc = roc_auc_score(y_va, mlp_probs)

benchmark_results["MLP"] = {"auc": mlp_auc, "probs": mlp_probs,

                              "model": mlp_model, "features": X_va}

print(f"    AUC: {mlp_auc:.4f}")





tf_probs_val = np.array(history_finetune["val_probs"])

tf_labels_val = np.array(history_finetune["val_labels"])

tf_auc = roc_auc_score(tf_labels_val, tf_probs_val)

benchmark_results["InsightGWAS (transfer)"] = {"auc": tf_auc, "probs": tf_probs_val}

print(f"\n  InsightGWAS (transfer) AUC: {tf_auc:.4f}")





bl_probs_val = np.array(history_baseline["val_probs"])

bl_labels_val = np.array(history_baseline["val_labels"])

bl_auc = roc_auc_score(bl_labels_val, bl_probs_val)

benchmark_results["Transformer (no transfer)"] = {"auc": bl_auc, "probs": bl_probs_val}

print(f"  Transformer (no transfer) AUC: {bl_auc:.4f}")





benchmark_save = {k: {"auc": v["auc"]} for k, v in benchmark_results.items()}

with open(DATA / "benchmark_results.json", "w") as f:

    json.dump(benchmark_save, f, indent=2)





np.savez(DATA / "benchmark_data.npz",

         y_va=y_va, X_va=X_va,

         lr_probs=lr_probs, ridge_probs=ridge_probs,

         mlp_probs=mlp_probs,

         xgb_probs=xgb_probs if HAS_XGB else np.array([]),

         tf_probs=tf_probs_val, tf_labels=tf_labels_val,

         bl_probs=bl_probs_val, bl_labels=bl_labels_val)





histories = {

    "pretrain": {k: v for k, v in history_pretrain.items()

                 if k not in ("val_probs", "val_labels")},

    "finetune": {k: v for k, v in history_finetune.items()

                 if k not in ("val_probs", "val_labels")},

    "baseline": {k: v for k, v in history_baseline.items()

                 if k not in ("val_probs", "val_labels")},

}

with open(DATA / "training_histories.json", "w") as f:

    json.dump(histories, f)





print("\n  Computing t-SNE embeddings...")



def get_embeddings(model, loader, device):

    model.eval()

    model.to(device)

    embeddings = []

    with torch.no_grad():

        for batch in loader:

            if len(batch) == 2:

                X_batch, _ = batch

            else:

                X_batch = batch[0]

            X_batch = X_batch.unsqueeze(1).to(device)

            x = model.input_mapping(X_batch)

            x = x.permute(1, 0, 2)

            x = model.transformer(x)

            x = x[0, :, :]

            embeddings.append(x.cpu().numpy())

    return np.vstack(embeddings)



embeddings_ft = get_embeddings(model_ft, val_loader_sclc, DEVICE)

if len(embeddings_ft) > 2000:

    idx = np.random.choice(len(embeddings_ft), 2000, replace=False)

    embeddings_sub = embeddings_ft[idx]

else:

    idx = np.arange(len(embeddings_ft))

    embeddings_sub = embeddings_ft



tsne = TSNE(n_components=2, random_state=42, perplexity=30)

tsne_coords = tsne.fit_transform(embeddings_sub)

np.savez(DATA / "tsne_data.npz", coords=tsne_coords, indices=idx)

print(f"  t-SNE computed for {len(tsne_coords)} points")









print("\n" + "=" * 70)

print("S5-S8 COMPLETE — Summary")

print("=" * 70)

print("\n  Model Comparison (Validation AUC):")

for name, res in sorted(benchmark_results.items(), key=lambda x: -x[1]["auc"]):

    print(f"    {name:30s} AUC = {res['auc']:.4f}")

print(f"\n  Pretrained model: {pretrained_path}")

print(f"  Fine-tuned model: {finetuned_path}")

print(f"  Predictions: {DATA / 'sclc_insightgwas_predictions.tsv.gz'}")

print(f"\n  Pretraining time: {t_pretrain:.1f}s")

print(f"  Fine-tuning time: {t_finetune:.1f}s")

print("=" * 70)
