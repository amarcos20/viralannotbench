"""Figuras do estudo a partir de results/*.json. Uso: python eval/make_figures.py"""
import json
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

EN = os.environ.get("FIG_LANG") == "en"  # FIG_LANG=en: figura em inglês, results/en/
T = lambda pt, en: en if EN else pt  # noqa: E731
R = Path(__file__).resolve().parents[1] / "results"
OUT = R / "en" if EN else R
OUT.mkdir(exist_ok=True)
feas = json.loads((R / "phase1_feasibility.json").read_text())["results"]
probe = json.loads((R / "phase1_probe.json").read_text())
plt.rcParams.update({"figure.dpi": 130, "axes.spines.top": False, "axes.spines.right": False, "font.size": 9})
M = ["8M", "35M", "150M"]
fig, ax = plt.subplots(1, 3, figsize=(12, 3.6))

h = [feas[m]["est_50k_s"] / 3600 for m in M]
ax[0].bar(M, h, color="#7F7F7F")
for i, v in enumerate(h):
    ax[0].text(i, v, f"{v:.1f} h", ha="center", va="bottom")
ax[0].set_ylabel(T("horas, 50 mil proteínas","hours, 50,000 proteins")); ax[0].set_title(T("Custo em CPU (16 threads, 12 GB)","CPU cost (16 threads, 12 GB)"))
ax[0].set_xlabel("ESM-2")

names = [T("maioria","majority"), T("DIAMOND\n(cobre 48%)","DIAMOND\n(covers 48%)"), T("sonda\n8M","probe\n8M"), T("sonda\n35M","probe\n35M"), T("sonda\n150M","probe\n150M"), T("DIAMOND +\nsonda 150M","DIAMOND +\nprobe 150M")]
acc = [probe["majority_class_acc"], probe["diamond"]["accuracy_overall"]] + [probe[m]["accuracy"] for m in M] + [probe["150M"]["hybrid_accuracy"]]
cols = ["#BBBBBB", "#D62728", "#1F77B4", "#1F77B4", "#1F77B4", "#2CA02C"]
ax[1].bar(range(6), acc, color=cols)
for i, v in enumerate(acc):
    ax[1].text(i, v, f"{v:.2f}", ha="center", va="bottom")
ax[1].set_xticks(range(6), names, fontsize=7); ax[1].set_ylim(0, 0.8)
ax[1].set_ylabel(T("exatidão nas 1000 proteínas","accuracy on 1,000 proteins")); ax[1].set_title(T("Exatidão global (não anotada conta como erro)","Overall accuracy (unannotated counts as wrong)"))

u = [probe[m]["accuracy_on_diamond_unannotated"] for m in M]
ax[2].bar(M, u, color="#1F77B4"); ax[2].axhline(probe["majority_class_acc"], color="#666", ls="--", lw=1, label=T("classe maioritária","majority class"))
ax[2].legend(frameon=False, loc="upper left", fontsize=8)
for i, v in enumerate(u):
    ax[2].text(i, v, f"{v:.2f}", ha="center", va="bottom")
ax[2].set_ylim(0, 0.8); ax[2].set_xlabel(T("sonda sobre ESM-2","probe on ESM-2"))
ax[2].set_title(T(f"Nas {probe['diamond']['n_unannotated']} proteínas que o DIAMOND não anota", f"On the {probe['diamond']['n_unannotated']} proteins DIAMOND leaves unannotated"))
fig.tight_layout()
fig.savefig(OUT / "fig_phase1_summary.png")
