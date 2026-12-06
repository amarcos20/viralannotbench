"""Wrapper DIAMOND (best hit contra proteínas PHROG). Interface comum: FASTA -> CSV.

Uso:
  python methods/diamond.py build --faa referencia.faa --db results/diamond/phrog.dmnd
  python methods/diamond.py predict --fasta in.faa --db phrog.dmnd --out pred.csv

runtime_seconds é o tempo total do comando `predict` (por proteína = total / n, repetido em todas as linhas
não faz sentido, por isso cada linha leva o tempo total da corrida; o custo ponta a ponta é medido em bench/).
Confiança = identidade (0-1) x cobertura da query (0-1) do melhor hit.
Proteínas sem hit recebem 'unannotated' com confiança 0.
"""
import argparse, subprocess, tempfile, time
from pathlib import Path
import pandas as pd

from common import UNANNOTATED, read_fasta, write_predictions


def phrog_of(subject_id):
    """Cabeçalhos de referência: 'phrog_123|p456' -> 'phrog_123' -> 123."""
    return int(subject_id.split("|")[0].split("_")[1])


def build(faa, db, threads):
    Path(db).parent.mkdir(parents=True, exist_ok=True)
    subprocess.run(["diamond", "makedb", "--in", faa, "--db", db, "--threads", str(threads), "--quiet"], check=True)


def predict(fasta, db, annot_tsv, out_csv, threads, evalue, sensitivity):
    t0 = time.perf_counter()
    annot = pd.read_csv(annot_tsv, sep="\t").set_index("phrog")["category"].to_dict()
    ids = [pid for pid, _ in read_fasta(fasta)]
    qlens = {pid: len(s) for pid, s in read_fasta(fasta)}
    with tempfile.TemporaryDirectory() as tmp:
        hits = Path(tmp) / "hits.tsv"
        subprocess.run(
            ["diamond", "blastp", "--query", fasta, "--db", db, "--out", str(hits), "--outfmt", "6",
             "qseqid", "sseqid", "pident", "length", "evalue", "bitscore",
             "--max-target-seqs", "1", "--evalue", str(evalue), f"--{sensitivity}",
             "--threads", str(threads), "--quiet"], check=True)
        best = {}
        if hits.stat().st_size:
            df = pd.read_csv(hits, sep="\t", names=["q", "s", "pident", "length", "evalue", "bitscore"])
            for r in df.sort_values("bitscore", ascending=False).drop_duplicates("q").itertuples():
                best[r.q] = (r.s, r.pident / 100 * min(1.0, r.length / qlens[r.q]))
    elapsed = time.perf_counter() - t0
    rows = []
    for pid in ids:
        if pid in best:
            s, conf = best[pid]
            rows.append((pid, annot.get(phrog_of(s), UNANNOTATED), round(conf, 4), round(elapsed, 3)))
        else:
            rows.append((pid, UNANNOTATED, 0.0, round(elapsed, 3)))
    write_predictions(rows, out_csv)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build"); b.add_argument("--faa", required=True); b.add_argument("--db", required=True)
    b.add_argument("--threads", type=int, default=4)
    p = sub.add_parser("predict"); p.add_argument("--fasta", required=True); p.add_argument("--db", required=True)
    p.add_argument("--annot", default="data/raw/phrog/phrog_annot_v4.tsv"); p.add_argument("--out", required=True)
    p.add_argument("--threads", type=int, default=4); p.add_argument("--evalue", type=float, default=1e-3)
    p.add_argument("--sensitivity", default="sensitive")
    a = ap.parse_args()
    if a.cmd == "build":
        build(a.faa, a.db, a.threads)
    else:
        predict(a.fasta, a.db, a.annot, a.out, a.threads, a.evalue, a.sensitivity)
