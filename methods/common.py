"""Interface comum dos métodos: FASTA -> CSV (protein_id, predicted_category, confidence, runtime_seconds)."""
import csv
from pathlib import Path

COLUMNS = ["protein_id", "predicted_category", "confidence", "runtime_seconds"]
UNANNOTATED = "unannotated"


def read_fasta(path):
    """Gera (protein_id, sequência). O protein_id é o primeiro token do cabeçalho."""
    pid, seq = None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if pid is not None:
                    yield pid, "".join(seq)
                pid, seq = line[1:].split()[0], []
            elif line:
                seq.append(line)
    if pid is not None:
        yield pid, "".join(seq)


def write_predictions(rows, out_csv):
    Path(out_csv).parent.mkdir(parents=True, exist_ok=True)
    with open(out_csv, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(COLUMNS)
        w.writerows(rows)
