#!/usr/bin/env python3
"""Overlap of significant halves (FDR < 0.05) between the model's drug arm and the real drug arm, per study and cell type.
Same term in both = "common"; "same direction" = cameraPR direction equal. Also AEC per library.
usage: overlap_real_vs_model.py RUN_DIR OUT_CSV      RUN_DIR holds <study>/camerapr_<study>.csv.gz"""
import sys
from pathlib import Path

import pandas as pd

run, out = Path(sys.argv[1]), Path(sys.argv[2])
rows = []
for d in sorted(p for p in run.iterdir() if p.is_dir() and (p / f"camerapr_{p.name}.csv.gz").exists()):
    s = d.name
    res = pd.read_csv(d / f"camerapr_{s}.csv.gz")
    for ct, g in res[res.arm != "disease"].groupby("cell_type"):
        for lib, gl in [("ALL", g)] + list(g.groupby("library")):
            m = gl[gl.arm == "drug"].set_index("term")
            r = gl[gl.arm == "real_drug"].set_index("term")
            if not len(m) or not len(r):
                continue
            sm, sr = set(m.index[m.camerapr_fdr < 0.05]), set(r.index[r.camerapr_fdr < 0.05])
            both = sm & sr
            same = sum(m.camerapr_direction[t] == r.camerapr_direction[t] for t in both)
            rows.append(dict(study=s, cell_type=ct, library=lib, model=len(sm), real=len(sr), common=len(both),
                             same_direction=same,
                             pct_of_real_found_by_model=round(100 * len(both) / len(sr), 1) if sr else None,
                             pct_of_model_found_in_real=round(100 * len(both) / len(sm), 1) if sm else None))
t = pd.DataFrame(rows)
t.to_csv(out, index=False)
print(t[t.library == "ALL"].drop(columns="library").to_string(index=False))
