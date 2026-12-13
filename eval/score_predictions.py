"""Pontua previsões no formato comum (protein_id, predicted_category, ...) contra labels.csv.

Uso:
  python eval/score_predictions.py --pred results/diamond/phase1_pred.csv --labels data/splits/phase1/labels.csv

Métricas (todas sem dependências além de pandas):
  coverage            fração de proteínas com previsão (predicted_category != 'unannotated')
  accuracy_annotated  exatidão só nas proteínas anotadas (a precisão do método quando se compromete)
  accuracy_overall    exatidão contando 'unannotated' como erro
  macro_f1            F1 macro sobre as categorias verdadeiras, com 'unannotated' como erro de omissão

Reportar cobertura e exatidão em separado evita que um método que quase não responde pareça bom.
"""
import argparse
import json

import pandas as pd

UNANNOTATED = "unannotated"


def score(pred: pd.DataFrame, labels: pd.DataFrame) -> dict:
    m = labels.merge(pred[["protein_id", "predicted_category"]], on="protein_id", how="left")
    m["predicted_category"] = m["predicted_category"].fillna(UNANNOTATED)
    annotated = m[m["predicted_category"] != UNANNOTATED]
    f1s = {}
    for c in sorted(m["category"].unique()):
        tp = ((m["predicted_category"] == c) & (m["category"] == c)).sum()
        fp = ((m["predicted_category"] == c) & (m["category"] != c)).sum()
        fn = ((m["predicted_category"] != c) & (m["category"] == c)).sum()
        f1s[c] = 0.0 if tp == 0 else 2 * tp / (2 * tp + fp + fn)
    return {
        "n": len(m),
        "n_annotated": len(annotated),
        "coverage": len(annotated) / len(m),
        "accuracy_annotated": float((annotated["predicted_category"] == annotated["category"]).mean()) if len(annotated) else None,
        "accuracy_overall": float((m["predicted_category"] == m["category"]).mean()),
        "macro_f1": sum(f1s.values()) / len(f1s),
        "f1_per_category": f1s,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pred", required=True)
    ap.add_argument("--labels", default="data/splits/phase1/labels.csv")
    ap.add_argument("--out", help="guardar o resultado em JSON")
    a = ap.parse_args()
    res = score(pd.read_csv(a.pred), pd.read_csv(a.labels))
    print(json.dumps(res, indent=2))
    if a.out:
        with open(a.out, "w") as fh:
            json.dump(res, fh, indent=2)


if __name__ == "__main__":
    main()
