#!/usr/bin/env python3
"""Spearman's rho between the number of real control cells and the number of significant halves (FDR < 0.05) of the
model's drug arm (model drug cells vs real disease cells), one row per (study, cell type) that has model cells.
Rows are treated as independent (the author's decision). Ties get average ranks (Boslaugh, p. 142).
Significance: scipy.stats.spearmanr (t-approximation of rho), not taken from the book.
usage: spearman_controls_vs_halves.py RUN_DIR OUT_DIR      RUN_DIR holds <study>/summary_<study>.csv, cells_<study>.csv"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from scipy.stats import spearmanr

run, out = Path(sys.argv[1]), Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
rows = []
for d in sorted(p for p in run.iterdir() if p.is_dir() and (p / f"summary_{p.name}.csv").exists()):
    s = d.name
    sm = pd.read_csv(d / f"summary_{s}.csv")
    cells = pd.read_csv(d / f"cells_{s}.csv").set_index("cell_type")
    for _, r in sm[sm.arm == "drug"].iterrows():
        rows.append(dict(study=s, cell_type=r.cell_type, control_cells=int(cells.loc[r.cell_type, "real control"]),
                         disease_cells=int(cells.loc[r.cell_type, "real disease"]), sig_halves_model=int(r.fdr05)))
t = pd.DataFrame(rows)
t.to_csv(out / "controls_vs_halves_table.csv", index=False)
rho, p = spearmanr(t.control_cells, t.sig_halves_model)
print(t.to_string(index=False))
print(f"\nn = {len(t)}  Spearman rho = {rho:.3f}  p = {p:.4f}")
res = pd.DataFrame([dict(n=len(t), rho=rho, p_scipy=p, x="real control cells", y="significant halves, model drug arm")])
res.to_csv(out / "controls_vs_halves_spearman.csv", index=False)

fig, ax = plt.subplots(figsize=(7.5, 5.5))
for s, g in t.groupby("study"):
    ax.scatter(g.control_cells, g.sig_halves_model, label=s, s=45)
for _, r in t.iterrows():
    ax.annotate(r.cell_type, (r.control_cells, r.sig_halves_model), fontsize=7, xytext=(3, 3), textcoords="offset points")
ax.set_xscale("log")
ax.set_xlabel("real control cells (log scale)")
ax.set_ylabel("significant halves, model drug arm (FDR < 0.05)")
ax.set_title(f"Spearman rho = {rho:.2f}, n = {len(t)}")
ax.legend(fontsize=7)
fig.tight_layout()
fig.savefig(out / "controls_vs_halves.png", dpi=150)
