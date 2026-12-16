"""Mapas ilustrativos das embeddings ESM-2 150M (fase 1): t-SNE por categoria, onde o DIAMOND falha e matriz de confusão.

Tudo vem dos dados já em cache (embeddings/ e results/diamond/): sem GPU, cerca de 1 minuto.
FIG_LANG=en escreve as figuras em inglês em results/en/. Uso: python eval/embedding_maps.py
"""
import os
from pathlib import Path

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.manifold import TSNE
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

EN = os.environ.get("FIG_LANG") == "en"
T = lambda pt, en: en if EN else pt  # noqa: E731
ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / ("en" if EN else "")
OUT.mkdir(exist_ok=True)
plt.rcParams.update({"figure.dpi": 150, "font.size": 9, "figure.facecolor": "white"})

lab = pd.read_csv(ROOT / "data/splits/phase1/labels.csv")
diam = pd.read_csv(ROOT / "results/diamond/phase1_pred.csv").set_index("protein_id")["predicted_category"]
dpred = lab["protein_id"].map(diam).fillna("unannotated").to_numpy()
y = lab["category"].to_numpy()
with h5py.File(ROOT / "embeddings/phase1_esm2_150M.h5") as f:
    ids = [i.decode() for i in f["protein_ids"][:]]
    X = pd.DataFrame(f["embeddings"][:].astype("float32"), index=ids).loc[lab["protein_id"]].to_numpy()

pred = np.empty(len(y), dtype=object)
for tr, te in StratifiedKFold(5, shuffle=True, random_state=0).split(X, y):
    m = make_pipeline(StandardScaler(), LogisticRegression(C=0.05, max_iter=2000)).fit(X[tr], y[tr])
    pred[te] = m.predict(X[te])

Z = StandardScaler().fit_transform(X)
xy = TSNE(2, perplexity=30, init="pca", random_state=0).fit_transform(PCA(50, random_state=0).fit_transform(Z))

SHORT = {"DNA, RNA and nucleotide metabolism": "DNA/RNA metabolism", "connector": "connector", "head and packaging": "head & packaging",
         "integration and excision": "integration", "lysis": "lysis", "moron, auxiliary metabolic gene and host takeover": "moron / AMG",
         "other": "other", "tail": "tail", "transcription regulation": "transcription"}
cats = sorted(set(y), key=lambda c: -(y == c).sum())
cm = plt.get_cmap("tab10")
col = {c: cm(i) for i, c in enumerate(cats)}

# 1. universo de proteínas, por categoria
fig, ax = plt.subplots(figsize=(8, 6.2))
for c in cats:
    k = y == c
    ax.scatter(xy[k, 0], xy[k, 1], s=16, color=col[c], alpha=0.8, label=f"{SHORT[c]} ({k.sum()})", edgecolor="none")
ax.legend(frameon=False, fontsize=8, loc="center left", bbox_to_anchor=(1, 0.5), markerscale=1.6)
ax.set_xticks([]); ax.set_yticks([])
for sp in ax.spines.values():
    sp.set_visible(False)
ax.set_title(T("O universo de proteínas de fago: 1000 proteínas, uma por família, vistas pelo ESM-2", "The phage protein universe: 1,000 proteins, one per family, as seen by ESM-2"), fontsize=10)
fig.tight_layout(); fig.savefig(OUT / "fig_map_categories.png", bbox_inches="tight"); plt.close(fig)

# 2. onde a homologia falha e a sonda ajuda
ann = dpred != "unannotated"
state = np.where(ann & (dpred == y), 0, np.where(ann, 1, np.where(pred == y, 2, 3)))
names = [T("DIAMOND acerta", "DIAMOND right"), T("DIAMOND erra", "DIAMOND wrong"),
         T("sem hit; a sonda acerta", "no hit; the probe is right"), T("sem hit; a sonda erra", "no hit; the probe is wrong")]
colors = ["#2E7D32", "#C62828", "#1F77B4", "#BDBDBD"]
fig, ax = plt.subplots(figsize=(8, 6.2))
for s in [3, 2, 1, 0]:
    k = state == s
    ax.scatter(xy[k, 0], xy[k, 1], s=16, color=colors[s], alpha=0.85, edgecolor="none", label=f"{names[s]} ({k.sum()})")
ax.legend(frameon=False, fontsize=8, loc="center left", bbox_to_anchor=(1, 0.5), markerscale=1.6)
ax.set_xticks([]); ax.set_yticks([])
for sp in ax.spines.values():
    sp.set_visible(False)
ax.set_title(T("Onde a homologia falha: metade do universo não tem hit, e a sonda recupera parte dele", "Where homology fails: half the universe has no hit, and the probe recovers part of it"), fontsize=10)
fig.tight_layout(); fig.savefig(OUT / "fig_map_homology.png", bbox_inches="tight"); plt.close(fig)

# 3. matriz de confusão da combinação (DIAMOND onde anota, sonda no resto)
hyb = np.where(ann, dpred, pred)
M = np.array([[((y == a) & (hyb == b)).sum() for b in cats] for a in cats], float)
Mn = M / M.sum(1, keepdims=True)
fig, ax = plt.subplots(figsize=(6.6, 5.6))
im = ax.imshow(Mn, cmap="Blues", vmin=0, vmax=1)
ax.set_xticks(range(len(cats)), [SHORT[c] for c in cats], rotation=40, ha="right", fontsize=8)
ax.set_yticks(range(len(cats)), [SHORT[c] for c in cats], fontsize=8)
for i in range(len(cats)):
    for j in range(len(cats)):
        if Mn[i, j] >= 0.05:
            ax.text(j, i, f"{Mn[i, j]:.0%}", ha="center", va="center", fontsize=7, color="white" if Mn[i, j] > 0.5 else "#222")
ax.set_xlabel(T("categoria prevista", "predicted category")); ax.set_ylabel(T("categoria verdadeira", "true category"))
ax.set_title(T("O que a combinação acerta e confunde (por linha)", "What the combination gets right and confuses (per row)"), fontsize=10)
fig.colorbar(im, ax=ax, shrink=0.7, label=T("fração da categoria", "fraction of the category"))
fig.tight_layout(); fig.savefig(OUT / "fig_confusion.png", bbox_inches="tight"); plt.close(fig)
print("ok", (state == 0).sum(), (state == 1).sum(), (state == 2).sum(), (state == 3).sum())
