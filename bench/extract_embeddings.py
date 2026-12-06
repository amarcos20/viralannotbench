"""Extrai embeddings ESM-2 (média por proteína, camada final) para um FASTA e guarda cache HDF5.

Uma execução = um modelo = um processo, para que o pico de memória (ru_maxrss) seja limpo.
Imprime uma linha JSON com tempos e memória. O tempo 'total_s' inclui o carregamento do modelo (ponta a ponta).
Sem otimização: lotes ordenados por comprimento, fp32, torch.inference_mode, truncagem a 1022 aa.
"""
import argparse, json, os, resource, sys, time
from pathlib import Path
import h5py, numpy as np, torch
from transformers import AutoTokenizer, EsmModel

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "methods"))
from common import read_fasta

MODELS = {"8M": "facebook/esm2_t6_8M_UR50D", "35M": "facebook/esm2_t12_35M_UR50D",
          "150M": "facebook/esm2_t30_150M_UR50D", "650M": "facebook/esm2_t33_650M_UR50D"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", required=True, choices=MODELS)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--batch-tokens", type=int, default=4096)
    ap.add_argument("--threads", type=int, default=os.cpu_count())
    ap.add_argument("--device", default="cpu")
    a = ap.parse_args()
    torch.set_num_threads(a.threads)
    torch.manual_seed(0)

    t0 = time.perf_counter()
    tok = AutoTokenizer.from_pretrained(MODELS[a.model])
    model = EsmModel.from_pretrained(MODELS[a.model], add_pooling_layer=False).eval().to(a.device)
    t_load = time.perf_counter() - t0

    prots = sorted(((p, s[:1022]) for p, s in read_fasta(a.fasta)), key=lambda x: len(x[1]))
    ids, vecs = [], []
    t1 = time.perf_counter()
    i = 0
    while i < len(prots):
        j, mx = i, 0
        while j < len(prots) and max(mx, len(prots[j][1])) * (j - i + 1) <= a.batch_tokens:
            mx = max(mx, len(prots[j][1])); j += 1
        j = max(j, i + 1)
        batch = prots[i:j]
        enc = tok([s for _, s in batch], return_tensors="pt", padding=True).to(a.device)
        with torch.inference_mode():
            h = model(**enc).last_hidden_state
        mask = enc["attention_mask"].clone(); mask[:, 0] = 0  # sem <cls>
        for k, (_, s) in enumerate(batch):
            mask[k, len(s) + 1:] = 0                             # sem <eos>/padding
        pooled = (h * mask.unsqueeze(-1)).sum(1) / mask.sum(1, keepdim=True)
        vecs.append(pooled.float().cpu().numpy()); ids += [p for p, _ in batch]
        i = j
    t_inf = time.perf_counter() - t1

    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(a.out, "w") as f:
        f.create_dataset("embeddings", data=np.concatenate(vecs).astype("float16"))
        f.create_dataset("protein_ids", data=np.array(ids, dtype="S"))
        f.attrs.update(model=MODELS[a.model], dtype="float16", pooling="mean")
    n = len(ids)
    print(json.dumps({"model": a.model, "n": n, "load_s": t_load, "infer_s": t_inf,
                      "total_s": time.perf_counter() - t0, "prot_per_s": n / (time.perf_counter() - t0),
                      "peak_rss_gb": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6,
                      "cache_mb": os.path.getsize(a.out) / 1e6, "device": a.device}))


if __name__ == "__main__":
    main()
