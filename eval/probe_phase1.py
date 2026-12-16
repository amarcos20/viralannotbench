"""Sonda linear sobre as embeddings ESM-2 já em cache (fase 1): custo quase nulo, só CPU.

Regressão logística multinomial, validação cruzada estratificada de 5 partições. A amostra tem uma proteína por
cluster PHROG, por isso nenhuma partição vê dois membros do mesmo cluster; clusters distintos ainda podem ser
homólogos remotos, logo isto é uma leitura de viabilidade e não uma medida de generalização a famílias novas.
Compara-se com o DIAMOND (results/diamond/phase1_pred.csv) e com a combinação: DIAMOND onde anota, sonda no resto.

Saída: results/phase1_probe.json
"""
import json
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import f1_score
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline

ROOT = Path(__file__).resolve().parents[1]
labels = pd.read_csv(ROOT / "data/splits/phase1/labels.csv")
diam = pd.read_csv(ROOT / "results/diamond/phase1_pred.csv").set_index("protein_id")["predicted_category"]
y = labels["category"].to_numpy()
dpred = labels["protein_id"].map(diam).fillna("unannotated").to_numpy()
ann = dpred != "unannotated"
out = {"n": len(y), "classes": sorted(set(y)), "majority_class_acc": float(pd.Series(y).value_counts(normalize=True).iloc[0])}

for m in ["8M", "35M", "150M"]:
    with h5py.File(ROOT / f"embeddings/phase1_esm2_{m}.h5") as f:
        ids = [i.decode() for i in f["protein_ids"][:]]
        X = pd.DataFrame(f["embeddings"][:].astype("float32"), index=ids)
    X = X.loc[labels["protein_id"]].to_numpy()
    pred = np.empty(len(y), dtype=object)
    for tr, te in StratifiedKFold(5, shuffle=True, random_state=0).split(X, y):
        clf = make_pipeline(StandardScaler(), LogisticRegression(C=0.05, max_iter=2000))
        clf.fit(X[tr], y[tr])
        pred[te] = clf.predict(X[te])
    hybrid = np.where(ann, dpred, pred)
    out[m] = {
        "accuracy": float((pred == y).mean()),
        "macro_f1": float(f1_score(y, pred, average="macro", labels=out["classes"])),
        "accuracy_on_diamond_unannotated": float((pred[~ann] == y[~ann]).mean()),
        "accuracy_on_diamond_annotated": float((pred[ann] == y[ann]).mean()),
        "hybrid_accuracy": float((hybrid == y).mean()),
        "hybrid_macro_f1": float(f1_score(y, hybrid, average="macro", labels=out["classes"])),
    }
    print(m, out[m])
out["diamond"] = {"accuracy_overall": float((dpred == y).mean()), "accuracy_on_unannotated": 0.0, "n_unannotated": int((~ann).sum()),
                  "macro_f1": float(f1_score(y, dpred, average="macro", labels=out["classes"]))}
(ROOT / "results/phase1_probe.json").write_text(json.dumps(out, indent=1))
print(out["majority_class_acc"], out["diamond"])
