"""Fase 1: prepara (a) amostra de 1000 proteínas PHROG anotadas e (b) a referência DIAMOND sem a amostra.

protein_id = '<phrog>|<id da proteína>' (o primeiro token do cabeçalho PHROG só identifica o cluster).
Amostra aleatória (semente fixa), uma proteína por cluster, só clusters com categoria != 'unknown function'.
Esses clusters ficam inteiros fora da referência DIAMOND, para não haver homólogos quase idênticos (fuga).
A estratificação por identidade a sério é a fase 2; isto serve só para a viabilidade.
"""
import argparse, random
from pathlib import Path
import pandas as pd

SEED = 42


def records(faa_dir):
    for f in sorted(Path(faa_dir).glob("phrog_*.faa"), key=lambda p: int(p.stem.split("_")[1])):
        phrog = int(f.stem.split("_")[1])
        pid, seq = None, []
        for line in open(f):
            line = line.rstrip()
            if line.startswith(">"):
                if pid:
                    yield phrog, pid, "".join(seq)
                parts = line.split("##")
                pid = f"phrog_{phrog}|" + (parts[1].split()[0] if len(parts) > 1 else str(random.random()))
                seq = []
            elif line:
                seq.append(line)
        if pid:
            yield phrog, pid, "".join(seq)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", default="data/raw/phrog")
    ap.add_argument("--n", type=int, default=1000)
    ap.add_argument("--out", default="data/splits/phase1")
    ap.add_argument("--ref", default="data/raw/phrog/reference_minus_sample.faa")
    a = ap.parse_args()
    annot = pd.read_csv(f"{a.raw}/phrog_annot_v4.tsv", sep="\t").set_index("phrog")
    labelled = set(annot.index[annot.category != "unknown function"])
    by_cluster = {}
    for phrog, pid, seq in records(f"{a.raw}/FAA_phrog"):
        by_cluster.setdefault(phrog, []).append((pid, seq))
    rng = random.Random(SEED)
    pool = sorted(c for c in by_cluster if c in labelled and len(by_cluster[c]) >= 2)
    chosen = rng.sample(pool, a.n)
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    sample, held = [], set(chosen)
    for c in chosen:
        pid, seq = rng.choice(by_cluster[c])
        sample.append((pid, c, annot.loc[c, "category"], seq))
    with open(out / "sample.faa", "w") as fh:
        for pid, _, _, seq in sample:
            fh.write(f">{pid}\n{seq}\n")
    pd.DataFrame([(p, c, cat, len(s)) for p, c, cat, s in sample],
                 columns=["protein_id", "phrog", "category", "length"]).to_csv(out / "labels.csv", index=False)
    n_ref = 0
    with open(a.ref, "w") as fh:
        for c, items in by_cluster.items():
            if c in held or c not in labelled:
                continue
            for pid, seq in items:
                fh.write(f">{pid}\n{seq}\n"); n_ref += 1
    print(f"amostra: {len(sample)} proteínas de {len(held)} clusters; referência DIAMOND: {n_ref} proteínas")


if __name__ == "__main__":
    main()
