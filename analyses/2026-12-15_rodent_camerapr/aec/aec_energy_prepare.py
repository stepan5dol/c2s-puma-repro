#!/usr/bin/env python3
"""Real AEC cells as cell sentences for the energy distance of Figure 5-S1 (build_figures.py reads measured cells as the
`gt` of forward records). One record per real AEC cell (RA, HO, AZI of rat.ho.azi.integrated.h5ad): the genes of the cell
by log1p CP10k, expressed genes only, top K = 2000, with the prompt of the condition's generations.
usage: aec_energy_prepare.py OUT_JSONL"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import rodent_camerapr as RC  # noqa: E402

src = RC.build_study("aec", ["GO_BP"]).source
rat300 = RC.RV2 / "results/2026-12-15_aec_ready/inputs/rat300"
n = {}
with open(sys.argv[1], "w") as out:
    for g in ("RA", "HO", "AZI"):
        prompt = json.loads(open(rat300 / f"Rat_{g}_results.jsonl").readline())["prompt"]
        M = src.real("AEC", g)
        n[g] = len(M)
        for row in M:
            nz = np.flatnonzero(row > 0)
            order = nz[np.argsort(-row[nz], kind="stable")][:RC.K]
            out.write(json.dumps({"direction": "fwd", "prompt": prompt, "gt": " ".join(src.genes[i] for i in order),
                                  "pred": ""}) + "\n")
print("real AEC cells", n)
