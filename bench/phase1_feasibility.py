"""Fase 1: cronometra a extração de embeddings (3 repetições, mediana) e extrapola para 50k e 500k proteínas.

Cada repetição é um processo novo (inclui carregamento do modelo). A primeira repetição de cada modelo
pode incluir o download dos pesos; por isso se faz um aquecimento (--warmup) que não conta.
A extrapolação é linear no número de proteínas sobre o tempo de inferência, mais o carregamento fixo;
assume o mesmo perfil de comprimentos da amostra (aviso no output).
"""
import argparse, json, statistics, subprocess, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def run(model, fasta, out, threads, device, batch_tokens):
    r = subprocess.run([sys.executable, str(HERE / "extract_embeddings.py"), "--model", model, "--fasta", fasta,
                        "--out", out, "--threads", str(threads), "--device", device,
                        "--batch-tokens", str(batch_tokens)], capture_output=True, text=True)
    if r.returncode:
        raise SystemExit(f"falhou ({model}):\n{r.stderr[-2000:]}")
    return json.loads(r.stdout.strip().splitlines()[-1])


def fmt(sec):
    return f"{sec/3600:.1f} h" if sec >= 3600 else f"{sec/60:.1f} min"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fasta", default="data/splits/phase1/sample.faa")
    ap.add_argument("--models", nargs="+", default=["8M", "35M", "150M", "650M"])
    ap.add_argument("--reps", type=int, default=3)
    ap.add_argument("--threads", type=int, default=16)
    ap.add_argument("--device", default="cpu")
    ap.add_argument("--batch-tokens", type=int, default=4096)
    ap.add_argument("--warmup", action="store_true", help="uma corrida extra não contada (descarrega pesos)")
    ap.add_argument("--out-json", default="results/phase1_feasibility.json")
    a = ap.parse_args()
    results = {}
    for m in a.models:
        cache = f"embeddings/phase1_esm2_{m}.h5"
        if a.warmup:
            run(m, a.fasta, cache, a.threads, a.device, a.batch_tokens)
        reps = [run(m, a.fasta, cache, a.threads, a.device, a.batch_tokens) for _ in range(a.reps)]
        med = {k: statistics.median(r[k] for r in reps) for k in ("load_s", "infer_s", "total_s", "prot_per_s", "peak_rss_gb")}
        med.update(n=reps[0]["n"], cache_mb=reps[0]["cache_mb"], reps_total_s=[r["total_s"] for r in reps])
        results[m] = med
        print(f"[{m}] mediana de {a.reps}: total {med['total_s']:.1f}s | {med['prot_per_s']:.2f} prot/s | "
              f"pico RAM {med['peak_rss_gb']:.2f} GB | cache {med['cache_mb']:.2f} MB", flush=True)
    print("\nExtrapolação (carregamento fixo + inferência linear; assume o perfil de comprimentos da amostra):")
    print(f"{'modelo':8}{'50 000':>12}{'500 000':>12}{'cache 500k':>14}")
    for m, r in results.items():
        per = r["infer_s"] / r["n"]
        est = lambda N: r["load_s"] + per * N
        cache = r["cache_mb"] / r["n"] * 500_000 / 1000
        print(f"{m:8}{fmt(est(50_000)):>12}{fmt(est(500_000)):>12}{cache:>11.1f} GB")
        r["est_50k_s"], r["est_500k_s"] = est(50_000), est(500_000)
    Path(a.out_json).parent.mkdir(parents=True, exist_ok=True)
    json.dump({"device": a.device, "threads": a.threads, "results": results}, open(a.out_json, "w"), indent=1)


if __name__ == "__main__":
    main()
