#!/usr/bin/env python3
"""Standard rat file with all 22 cell types of rat.ho.azi.integrated.h5ad (RA, HO, AZI) for a build of the ready pipeline.

The converter retrain_prompt_std/preprocess/convert_rat.py runs unchanged. It keeps the cell types of
preprocess.vocab.TARGET_RAT_CELL_TYPES (gCAP, aCAP, Peri, VEC); the other labels are added to that set in memory for this
run, the way std_inputs/old3_arterial_alveolar/HOW_MADE.txt did it for AEC, AT1 and AT2. The names, full names and broad
classes of all 22 labels are already in preprocess/vocab.py. Nothing in retrain_prompt_std is edited.

usage: python3 -I make_std_rat_all_types.py OUT_DIR      (OUT_DIR/01_rat.h5ad must not exist)
then:  python3 -I retrain_prompt_std/pipeline/run_sources.py --data OUT_DIR --build <name> --model pythia \
           --ood std_inputs/ood_rat_aec_eval.json --upper
"""
import runpy
import sys
from pathlib import Path

import anndata

PS = Path("/Users/stepandolzhenko/Documents/AzithroGemma/retrain_v2/retrain_prompt_std")
if len(sys.argv) != 2:
    raise SystemExit(__doc__)
sys.path.insert(0, str(PS))
from preprocess import vocab as V  # noqa: E402

a = anndata.read_h5ad(V.RAT_PATH, backed="r")
labels = sorted(a.obs["cell_type_lab_fine"].astype(str).unique())
a.file.close()
V.TARGET_RAT_CELL_TYPES.update(V.harmonize_cell_type(x) for x in labels)
print(f"{len(labels)} labels; types now kept by the converter: {sorted(V.TARGET_RAT_CELL_TYPES)}")
sys.argv = [str(PS / "preprocess/convert_rat.py"), sys.argv[1]]
runpy.run_path(sys.argv[0], run_name="__main__")
