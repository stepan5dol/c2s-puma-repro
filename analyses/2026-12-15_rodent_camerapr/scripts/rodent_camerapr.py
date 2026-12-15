#!/usr/bin/env python3
"""cameraPR of the manuscript's human analysis, applied to rat and mouse studies. One script, classes.

The logic is the std-tree route that builds the manuscript's cameraPR tables
(c2s-puma-std/grid/tree/retrain_v2/analysis/real_counts_suite_ortho/human_panel_variants/):
  ablation_rescue_pipeline.py::_run_one   min.pct filters, top-K truncation, seurat_log2fc
  ablation_export_for_limma.py            arms and gene universe
  ablation_limma_sets.py                  halves, per-set cameraPR, BH
Nothing is reimplemented that the tree already has: rank_expr_model (calibration, reconstruction) and common_real
(truncate_topk, K = 2000) are imported from the tree. The constants below are the tree's own.

Per cell type:
  control, disease  real cells; drug  = the model's generated cells of the drug condition
  top-K truncation  real control and real disease, K = 2000 (model cells are K-capped by construction)
  universe          genes with  (pct_ctrl >= 0.1 | pct_dis >= 0.1)  &  (pct_ctrl >= 0.1 | pct_drug >= 0.1);
                    pct on the FULL real matrices, on the reconstructed matrix for the model
  halves            terms split by the sign of the disease log2FC (top-K, rounded to 4 decimals as the rescue table):
                    "@@dn" if < -0.25, "@@up" if > +0.25; a half is kept with >= 2 genes
  arms              disease : control -> real disease, whole terms (>= 2 genes)
                    drug    : real disease -> model drug cells, halves   <- the manuscript's "azi" arm
                    real_drug (extra, not in the human analysis, which has no real drug): real disease -> real drug, halves
  statistic         log2(mean(expm1(test)) + 1) - log2(mean(expm1(ref)) + 1) per gene, matrices through float32 as the export
  test              limma::cameraPR(use.ranks = TRUE, inter.gene.cor = 0.01) per term, FDR = Benjamini-Hochberg over the
                    terms of the arm and cell type
Gene sets: the species' own libraries (gene_sets/<rat|mouse>/<LIB>.json, built by build_gene_sets.py): GO_BP, KEGG,
Reactome, WikiPathways; terms are pooled as the human analysis pools its Enrichr libraries, names "<LIB>__<term>".
Not run here: limma camera and fry, which ablation_limma_sets.py also writes.
Terms of one cameraPR test are independent, so they are cut into chunks and run as separate processes (each its own R,
one BLAS thread); the Benjamini-Hochberg FDR is taken after the chunks are merged.

usage: rodent_camerapr.py STUDY OUT_DIR [--workers N] [--libs GO_BP,KEGG,Reactome,WikiPathways]
STUDY in {aec, mouse_amiloride_P0, mouse_HMGB1, mouse_antibiotics, rat_taurine, rat_azithromycin}
"""
from __future__ import annotations

import hashlib
import json
import os
import pickle
import shutil
import subprocess
import sys
import time
from abc import ABC, abstractmethod
from dataclasses import dataclass
from math import ceil
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

RV2 = Path("/Users/stepandolzhenko/Documents/AzithroGemma/retrain_v2")
HERE = Path(__file__).resolve().parents[1]
TREE = RV2 / "c2s-puma-std/grid/tree/retrain_v2/analysis"
sys.path[:0] = [str(TREE), str(TREE / "real_counts_suite_ortho")]
import common_real as CR  # noqa: E402
import rank_expr_model as rem  # noqa: E402

K = CR.K  # 2000
MIN_PCT = 0.1           # ablation_rescue_pipeline.py
HALF_LOGFC = 0.25       # ablation_limma_sets.py: v < -0.25, v > +0.25
MIN_SET = 2             # ablation_limma_sets.py
MIN_SET_HALF = 2        # ablation_limma_sets.py
FIXED_RHO = 0.01        # ablation_limma_sets.py
MIN_DRUG_CELLS = 3      # MIN_AZI_CELLS of ablation_export_for_limma.py
CT_OF = {"gCAP": "gCap", "aCAP": "aCap", "Peri": "Pericyte", "VEC": "VEC", "gCap": "gCap", "aCap": "aCap",
         "Pericyte": "Pericyte", "Pulmonary venous EC": "VEC"}


# ---------------------------------------------------------------------------------------------------------------
# expression helpers
# ---------------------------------------------------------------------------------------------------------------
def log1p_cpm(M) -> np.ndarray:
    M = np.asarray(M.toarray() if sp.issparse(M) else M, dtype=np.float64)
    lib = M.sum(1, keepdims=True)
    lib[lib == 0] = 1
    return np.log1p(M / lib * 1e4)


def seurat_log2fc(test: np.ndarray, ref: np.ndarray) -> np.ndarray:
    """ablation_rescue_pipeline.seurat_log2fc: log2(mean(expm1(x1)) + 1) - log2(mean(expm1(x2)) + 1), per gene."""
    return np.log2(np.expm1(test).mean(axis=0) + 1) - np.log2(np.expm1(ref).mean(axis=0) + 1)


def pct_expressed(M: np.ndarray) -> np.ndarray:
    return (M > 0).mean(axis=0)


# ---------------------------------------------------------------------------------------------------------------
# gene sets
# ---------------------------------------------------------------------------------------------------------------
class GeneSetLibrary:
    """Libraries of one species from <dir>/<LIB>.json ({term: [symbols]}), pooled as "<LIB>__<term>";
    symbols upper-cased when the study's gene axis is upper case."""

    def __init__(self, directory: Path, upper: bool, libs: list[str]):
        self.sets = {}
        for lib in libs:
            for t, m in json.load(open(directory / f"{lib}.json")).items():
                self.sets[f"{lib}__{t}"] = [g.upper() for g in m] if upper else list(m)
        self.path = Path(directory)
        self.libs = libs

    def halves(self, disease_lfc: dict[str, float]) -> dict[str, list[str]]:
        out = {}
        for t, members in self.sets.items():
            for half, keep in (("dn", lambda v: v < -HALF_LOGFC), ("up", lambda v: v > HALF_LOGFC)):
                h = [m for m in members if m in disease_lfc and keep(disease_lfc[m])]
                if len(h) >= MIN_SET_HALF:
                    out[f"{t} @@{half}"] = h
        return out


# ---------------------------------------------------------------------------------------------------------------
# cells: real and generated, on one gene axis
# ---------------------------------------------------------------------------------------------------------------
class CellSource(ABC):
    genes: list[str]
    model: "rem.RankExprModel"
    upper: bool

    @abstractmethod
    def real(self, ct: str, group: str) -> np.ndarray | None:
        """real cells, log1p CP10k, all genes (rows = cells)"""

    @abstractmethod
    def generated(self, ct: str, group: str) -> np.ndarray | None:
        """the model's cells of the group, reconstructed on the same axis"""


class RatOodSource(CellSource):
    """Rat h5ad (authors' counts) + 300 generations per condition from Rat_<group>_results.jsonl.
    Calibration rem.fit on the whole h5ad, as the rat violins and cameraPR of 15.12."""
    upper = False

    def __init__(self, h5ad: Path, rep_dir: Path, cell_types: dict[str, str], ct_prompt: dict[str, str],
                 groups: tuple[str, ...]):
        self.a = ad.read_h5ad(h5ad)
        self.model = rem.fit(h5ad, k=K)
        self.genes = list(self.model.gene_names)
        assert self.genes == list(self.a.var_names)
        X = self.a.layers["counts"]
        cond = self.a.obs["orig.ident"].astype(str).values
        ct = self.a.obs["cell_type_lab_fine"].astype(str).map(cell_types).values
        self._real = {(c, g): log1p_cpm(X[np.where((ct == c) & (cond == g))[0]])
                      for c in set(cell_types.values()) for g in groups}
        self._gen = {}
        for g in groups:
            recs: dict[str, list] = {c: [] for c in set(cell_types.values())}
            for line in open(rep_dir / f"Rat_{g}_results.jsonl"):
                r = json.loads(line)
                assert r["finish_reason"] in ("stop", "length")
                cline = [x for x in r["prompt"].splitlines() if x.startswith("Cell type:")][0]
                recs[ct_prompt[cline.split(": ", 1)[1].split("(")[0].strip().lower()]].append(r["pred"].strip().split())
            for c, p in recs.items():
                self._gen[(c, g)] = rem.reconstruct_batch(p, self.model, K) if p else None

    def real(self, ct, group):
        m = self._real.get((ct, group))
        return m if m is not None and m.shape[0] else None

    def generated(self, ct, group):
        return self._gen.get((ct, group))


class RegistrySource(CellSource):
    """Study h5ad + the model's 300 generations per prompt (REP300: rodent_drugs_full, bf16, seed 1; a record carries
    source, condition, cell_type). Genes upper case, as the build writes them. Calibration: _fit_from_matrix on 2000
    random cells (rng 0), as rodent_real_vs_model.py."""
    upper = True
    REP300 = RV2 / ("results/2026-12-09_rep300_model_compare/inputs/2026-11-19_1543_rodent_drugs_full/"
                    "inference_bfloat16_rep/all_rep300_results.jsonl")

    def __init__(self, h5ad: Path, source: str, groups: tuple[str, ...], cell_types: tuple[str, ...],
                 cond_col: str = "condition", ct_col: str = "cell_type"):
        a = ad.read_h5ad(h5ad)
        X = a.layers["counts"] if "counts" in a.layers else a.X
        self.genes = [g.upper() for g in a.var_names]
        assert len(set(self.genes)) == len(self.genes)
        cond = a.obs[cond_col].astype(str).values
        ct = a.obs[ct_col].astype(str).map(CT_OF).values
        pick = np.sort(np.random.default_rng(0).choice(X.shape[0], size=min(2000, X.shape[0]), replace=False))
        Xc = X[pick]
        self.model = rem._fit_from_matrix(np.asarray(Xc.toarray() if sp.issparse(Xc) else Xc, dtype=np.float64),
                                          self.genes, K, 2000, 0)
        rep = {}
        for line in open(self.REP300):
            r = json.loads(line)
            if r["source"] == source and r["direction"] == "fwd":
                rep.setdefault((r["condition"], CT_OF[r["cell_type"]]), []).append(r["pred"].strip().split())
        self._real, self._gen = {}, {}
        for c in cell_types:
            for g in groups:
                m = (ct == c) & (cond == g)
                self._real[(c, g)] = log1p_cpm(X[np.where(m)[0]]) if m.any() else None
                self._gen[(c, g)] = rem.reconstruct_batch(rep[(g, c)], self.model, K) if (g, c) in rep else None

    def real(self, ct, group):
        return self._real.get((ct, group))

    def generated(self, ct, group):
        return self._gen.get((ct, group))


# ---------------------------------------------------------------------------------------------------------------
# cameraPR, as ablation_limma_sets.py runs it
# ---------------------------------------------------------------------------------------------------------------
def _camera_task(genes, stat, sets, floor):
    """cameraPR of every term, one call per term as ablation_limma_sets.py does (runs inside a worker process)."""
    import rpy2.robjects as ro
    from rpy2.robjects import numpy2ri, pandas2ri
    from rpy2.robjects.packages import importr
    importr("limma")
    cv = ro.default_converter + numpy2ri.converter + pandas2ri.converter
    ro.globalenv["gene_names"] = ro.StrVector(genes)
    ro.globalenv["sets_r"] = ro.ListVector({k: ro.StrVector(v) for k, v in sets.items()})
    ro.r("idx <- ids2indices(sets_r, gene_names, remove.empty=TRUE)")
    ro.r(f"idx <- idx[sapply(idx, length) >= {floor}]")
    if int(ro.r("length(idx)")[0]) == 0:
        return pd.DataFrame(columns=["term", "n_genes", "camerapr_direction", "camerapr_p"])
    ro.globalenv["stat"] = ro.FloatVector(stat)
    ro.r("names(stat) <- gene_names")
    ro.r(f"""
        pr <- do.call(rbind, lapply(names(idx), function(nm) {{
            r <- cameraPR(stat, idx[nm], use.ranks=TRUE, inter.gene.cor={FIXED_RHO}, sort=FALSE)
            data.frame(term=nm, n_genes=r$NGenes, prDirection=r$Direction, prPValue=r$PValue)
        }}))
    """)
    with cv.context():
        pr = ro.r("pr")
    return pr.rename(columns={"prDirection": "camerapr_direction", "prPValue": "camerapr_p"})


def benjamini_hochberg(p: np.ndarray) -> np.ndarray:
    """p.adjust(method = "BH")"""
    n = len(p)
    order = np.argsort(p)
    adj = np.minimum.accumulate((p[order] * n / np.arange(1, n + 1))[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(adj, 1.0)
    return out


class CameraPR:
    CHUNK = 1500  # terms per worker task

    def __init__(self, workers: int, tmp: Path):
        self.workers, self.tmp = workers, tmp

    def run_many(self, jobs: dict) -> dict:
        """jobs {key: (genes, stat, sets, floor)} -> {key: table with FDR}; all chunks of all jobs share the worker pool"""
        self.tmp.mkdir(parents=True, exist_ok=True)
        tasks = []
        for key, (genes, stat, sets, floor) in jobs.items():
            names = list(sets)
            nch = max(1, ceil(len(names) / self.CHUNK))
            for c in range(nch):
                path = self.tmp / f"task_{len(tasks):05d}.pkl"
                pickle.dump((genes, stat, {n: sets[n] for n in names[c::nch]}, floor), open(path, "wb"))
                tasks.append((key, path))
        print(f"[cameraPR] {len(jobs)} tests in {len(tasks)} chunks on {self.workers} processes", flush=True)
        env = dict(os.environ, OMP_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
        queue, running = list(tasks), []
        while queue or running:
            while queue and len(running) < self.workers:
                key, path = queue.pop(0)
                log = open(path.with_suffix(".log"), "w")
                running.append((path, subprocess.Popen([sys.executable, __file__, "--worker", str(path)],
                                                       stdout=log, stderr=log, env=env)))
            for item in list(running):
                if item[1].poll() is not None:
                    assert item[1].returncode == 0, f"{item[0]} failed, see {item[0].with_suffix('.log')}"
                    running.remove(item)
            time.sleep(0.5)
        out = {}
        for key in jobs:
            parts = [pickle.load(open(p.with_suffix(".out.pkl"), "rb")) for k, p in tasks if k == key]
            df = pd.concat(parts, ignore_index=True)
            df["camerapr_fdr"] = benjamini_hochberg(df.camerapr_p.to_numpy(dtype=float)) if len(df) else []
            out[key] = df.sort_values("term", kind="stable").reset_index(drop=True)
        shutil.rmtree(self.tmp)
        return out


# ---------------------------------------------------------------------------------------------------------------
# the analysis
# ---------------------------------------------------------------------------------------------------------------
@dataclass
class Study:
    name: str
    ctrl: str
    dis: str
    drug: str
    cell_types: tuple[str, ...]
    library: GeneSetLibrary
    source: CellSource


@dataclass
class Arm:
    name: str
    ref: np.ndarray
    test: np.ndarray
    halves: bool
    extra: bool = False


class ManuscriptCameraPR:
    def __init__(self, study: Study, camera: CameraPR):
        self.s, self.camera = study, camera

    def arms(self, ct: str):
        s, src = self.s, self.s.source
        ctrl_full, dis_full = src.real(ct, s.ctrl), src.real(ct, s.dis)
        drug_gen, drug_real = src.generated(ct, s.drug), src.real(ct, s.drug)
        need = {"real control": ctrl_full, "real disease": dis_full, "generated drug": drug_gen}
        short = {k: (0 if v is None else v.shape[0]) for k, v in need.items()}
        if any(v < MIN_DRUG_CELLS for v in short.values()):
            return None, short
        ctrl_t, dis_t = CR.truncate_topk(ctrl_full), CR.truncate_topk(dis_full)
        pc, pd_, pa = pct_expressed(ctrl_full), pct_expressed(dis_full), pct_expressed(drug_gen)
        universe = ((pc >= MIN_PCT) | (pd_ >= MIN_PCT)) & ((pc >= MIN_PCT) | (pa >= MIN_PCT))
        keep = np.where(universe)[0]
        disease_lfc = np.round(seurat_log2fc(dis_t, ctrl_t), 4)[keep]  # avg_log2FC_disease_top800 is rounded to 4
        arms = [Arm("disease", ctrl_t[:, keep], dis_t[:, keep], halves=False),
                Arm("drug", dis_t[:, keep], drug_gen[:, keep], halves=True)]
        if drug_real is not None and drug_real.shape[0] >= MIN_DRUG_CELLS:
            arms.append(Arm("real_drug", dis_t[:, keep], CR.truncate_topk(drug_real)[:, keep], halves=True, extra=True))
        genes = [self.s.source.genes[i] for i in keep]
        return (genes, dict(zip(genes, disease_lfc)), arms), short

    def run(self):
        jobs, meta, cells = {}, {}, []
        for ct in self.s.cell_types:
            built, short = self.arms(ct)
            cells.append({"cell_type": ct, **short})
            if built is None:
                print(f"{ct}: skipped, cells {short}", flush=True)
                continue
            genes, dlfc, arms = built
            for arm in arms:
                sets = self.s.library.halves(dlfc) if arm.halves else self.s.library.sets
                # export_for_limma stores the matrix as float32 and limma_sets reads it back as float64
                ref, test = (m.astype(np.float32).astype(np.float64) for m in (arm.ref, arm.test))
                jobs[(ct, arm.name)] = (genes, seurat_log2fc(test, ref), sets, MIN_SET_HALF if arm.halves else MIN_SET)
                meta[(ct, arm.name)] = (arm, len(genes))
        done = self.camera.run_many(jobs)
        frames, rows = [], []
        for (ct, name), res in done.items():
            arm, ngenes = meta[(ct, name)]
            res.insert(0, "library", res.term.str.split("__", n=1).str[0])
            res.insert(0, "arm", name)
            res.insert(0, "cell_type", ct)
            frames.append(res)
            sig = res.camerapr_fdr < 0.05
            rec = {"cell_type": ct, "arm": name, "extra": arm.extra, "genes": ngenes, "terms": len(res),
                   "ref_cells": arm.ref.shape[0], "test_cells": arm.test.shape[0], "fdr05": int(sig.sum()),
                   "min_fdr": float(res.camerapr_fdr.min()) if len(res) else np.nan}
            if arm.halves:
                half = res.term.str.extract(r" @@(dn|up)$")[0]
                toward = ((half == "up") & (res.camerapr_direction == "Down")) | ((half == "dn") & (res.camerapr_direction == "Up"))
                rec.update(toward_ctrl=int((sig & toward).sum()), away_ctrl=int((sig & ~toward).sum()))
            rows.append(rec)
            print(rec, flush=True)
        res = pd.concat(frames, ignore_index=True)
        by_lib = (res.assign(fdr05=res.camerapr_fdr < 0.05).groupby(["cell_type", "arm", "library"])
                  .agg(terms=("term", "size"), fdr05=("fdr05", "sum")).reset_index())
        return res, pd.DataFrame(rows), pd.DataFrame(cells), by_lib


# ---------------------------------------------------------------------------------------------------------------
# studies
# ---------------------------------------------------------------------------------------------------------------
STD = RV2 / "foxf1_datasets/_std"
MOUSE_CT = ("gCap", "aCap", "Pericyte", "VEC")
MOUSE = {  # name: (h5ad, registry source, control, disease, drug) -- as SETS of rodent_real_vs_model.py
    "mouse_amiloride_P0": ("amiloride_GSE337641.h5ad", "amiloride_GSE337641", "P0_WT", "P0_KO", "P0_KO_Amil"),
    "mouse_HMGB1": ("HMGB1_GSE181497.h5ad", "HMGB1_GSE181497", "control_saline", "BPD_saline", "BPD_HMGB1"),
    "mouse_antibiotics": ("antibiotics_GSE276396.h5ad", "antibiotics_GSE276396", "NORM", "HYP", "HYP_AB"),
}


LIBS = ["GO_BP", "KEGG", "Reactome", "WikiPathways"]


def build_study(name: str, libs: list[str]) -> Study:
    if name == "aec":
        src = RatOodSource(RV2 / "rat.ho.azi.integrated.h5ad", RV2 / "results/2026-12-15_aec_ready/inputs/rat300",
                           {"AEC": "AEC"}, {"arterial endothelial cell": "AEC"}, ("RA", "HO", "AZI"))
        return Study(name, "RA", "HO", "AZI", ("AEC",), GeneSetLibrary(HERE / "gene_sets/rat", False, libs), src)
    if name in MOUSE:
        h5, source, ctrl, dis, drug = MOUSE[name]
        src = RegistrySource(STD / h5, source, (ctrl, dis, drug), MOUSE_CT)
        return Study(name, ctrl, dis, drug, MOUSE_CT, GeneSetLibrary(HERE / "gene_sets/mouse", True, libs), src)
    if name == "rat_taurine":
        src = RegistrySource(STD / "taurine_GSE294892.h5ad", "taurine_GSE294892", ("N", "H", "H_taurine"), MOUSE_CT)
        return Study(name, "N", "H", "H_taurine", MOUSE_CT, GeneSetLibrary(HERE / "gene_sets/rat", True, libs), src)
    if name == "rat_azithromycin":
        src = RegistrySource(RV2 / "rat.ho.azi.integrated.h5ad", "rat", ("RA", "HO", "AZI"), MOUSE_CT,
                             cond_col="orig.ident", ct_col="cell_type_lab_fine")
        return Study(name, "RA", "HO", "AZI", MOUSE_CT, GeneSetLibrary(HERE / "gene_sets/rat", True, libs), src)
    raise SystemExit(f"unknown study {name}")


def main():
    if sys.argv[1] == "--worker":
        task = Path(sys.argv[2])
        pickle.dump(_camera_task(*pickle.load(open(task, "rb"))), open(task.with_suffix(".out.pkl"), "wb"))
        return
    name, out = sys.argv[1], Path(sys.argv[2]).resolve()
    args = sys.argv[3:]
    workers = int(args[args.index("--workers") + 1]) if "--workers" in args else 6
    libs = args[args.index("--libs") + 1].split(",") if "--libs" in args else LIBS
    out.mkdir(parents=True, exist_ok=False)
    study = build_study(name, libs)
    m = study.source.model
    print(f"[calibration] slope={m.slope:.6f} intercept={m.intercept:.6f} r2={m.r2:.4f}; libraries {libs}", flush=True)
    res, summary, cells, by_lib = ManuscriptCameraPR(study, CameraPR(workers, out / "tasks")).run()
    res.to_csv(out / f"camerapr_{name}.csv.gz", index=False)
    summary.to_csv(out / f"summary_{name}.csv", index=False)
    by_lib.to_csv(out / f"summary_by_library_{name}.csv", index=False)
    cells.to_csv(out / f"cells_{name}.csv", index=False)
    json.dump({"study": name, "libraries": libs, "K": K, "MIN_PCT": MIN_PCT, "HALF_LOGFC": HALF_LOGFC, "MIN_SET": MIN_SET,
               "MIN_SET_HALF": MIN_SET_HALF, "FIXED_RHO": FIXED_RHO, "MIN_DRUG_CELLS": MIN_DRUG_CELLS,
               "calibration": {"slope": m.slope, "intercept": m.intercept, "r2": m.r2},
               "gene_sets": str(study.library.path.resolve()),
               "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest()},
              open(out / f"run_{name}.json", "w"), indent=1)
    print("done", flush=True)


if __name__ == "__main__":
    main()
