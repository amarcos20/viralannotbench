"""Figuras do estudo a partir de results/*.json. Uso: python eval/make_figures.py"""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

R = Path(__file__).resolve().parents[1] / "results"
feas = json.loads((R / "phase1_feasibility.json").read_text())["results"]
probe = json.loads((R / "phase1_probe.json").read_text())
plt.rcParams.update({"figure.dpi": 130, "axes.spines.top": False, "axes.spines.right": False, "font.size": 9})
M = ["8M", "35M", "150M"]
fig, ax = plt.subplots(1, 3, figsize=(12, 3.6))

h = [feas[m]["est_50k_s"] / 3600 for m in M]
ax[0].bar(M, h, color="#7F7F7F")
for i, v in enumerate(h):
    ax[0].text(i, v, f"{v:.1f} h", ha="center", va="bottom")
ax[0].set_ylabel("horas, 50 mil proteínas"); ax[0].set_title("Custo em CPU (16 threads, 12 GB)")
ax[0].set_xlabel("ESM-2")

names = ["maioria", "DIAMOND\n(cobre 48%)", "sonda\n8M", "sonda\n35M", "sonda\n150M", "DIAMOND +\nsonda 150M"]
acc = [probe["majority_class_acc"], probe["diamond"]["accuracy_overall"]] + [probe[m]["accuracy"] for m in M] + [probe["150M"]["hybrid_accuracy"]]
cols = ["#BBBBBB", "#D62728", "#1F77B4", "#1F77B4", "#1F77B4", "#2CA02C"]
ax[1].bar(range(6), acc, color=cols)
for i, v in enumerate(acc):
    ax[1].text(i, v, f"{v:.2f}", ha="center", va="bottom")
ax[1].set_xticks(range(6), names, fontsize=7); ax[1].set_ylim(0, 0.8)
ax[1].set_ylabel("exatidão nas 1000 proteínas"); ax[1].set_title("Exatidão global (não anotada conta como erro)")

u = [probe[m]["accuracy_on_diamond_unannotated"] for m in M]
ax[2].bar(M, u, color="#1F77B4"); ax[2].axhline(probe["majority_class_acc"], color="#666", ls="--", lw=1, label="classe maioritária")
ax[2].legend(frameon=False, loc="upper left", fontsize=8)
for i, v in enumerate(u):
    ax[2].text(i, v, f"{v:.2f}", ha="center", va="bottom")
ax[2].set_ylim(0, 0.8); ax[2].set_xlabel("sonda sobre ESM-2")
ax[2].set_title(f"Nas {probe['diamond']['n_unannotated']} proteínas que o DIAMOND não anota")
fig.tight_layout()
fig.savefig(R / "fig_phase1_summary.png")
