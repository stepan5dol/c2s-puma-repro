#!/usr/bin/env python3
"""Authors' Figure 6-S5 (AEC rescue genes, read off the photo 2026-12-15) as a gene-set library for rodent_camerapr.py:
{process: [genes]} from fig6S5_AEC_labelled_genes.csv, written to gene_sets/rat/Authors_6S5.json (run it with --libs Authors_6S5).
usage: make_authors_process_library.py [OUT_JSON]"""
import json
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parents[1]
out = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "gene_sets/rat/Authors_6S5.json"
d = pd.read_csv(Path(__file__).with_name("fig6S5_AEC_labelled_genes.csv"))
out.parent.mkdir(parents=True, exist_ok=True)
json.dump({p: list(g.gene) for p, g in d.groupby("process", sort=False)}, open(out, "w"), indent=1, ensure_ascii=False)
print(out)
