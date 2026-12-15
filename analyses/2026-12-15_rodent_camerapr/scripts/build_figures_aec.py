#!/usr/bin/env python3
"""Figure 5-S1 (energy distance) for rat arterial endothelial cells (AEC), a type the model was not trained on, with the
measured cells kept CONTINUOUS.

Copy of analyses/2026-11-23_manuscript_figures_model300/scripts/build_figures.py (diff in build_figures_aec_edits.diff).
The manuscript script turns the measured cells into cell sentences and then into numbers by rank, as it does the
generated ones. Here only the generated cells are decoded from ranks (rank_expr_model.reconstruct_batch); the measured
cells are their own expression, log1p CP10k with each cell's top K = 2000 genes (common_real.truncate_topk), the way the
real cells enter cameraPR (rodent_camerapr.py). Gene domain, distances and the energy formula are those of
grid/lib/a8_baselines.py.
Cells: AEC (311 measured, 300 generated per condition) and, for scale, the four trained rat types (measured: test split of
the rodent_drugs_v1 build; generated: the 2026-12-09 300 per prompt).
usage: python3 build_figures_aec.py <run folder>      (run folder exists, with an empty figures/ inside)
"""
from __future__ import annotations

import json
import shutil
import subprocess
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

BASE = Path("/Users/stepandolzhenko/Documents/AzithroGemma")
RUN_DIR = Path(sys.argv[1]).resolve()
OUT_DIR = RUN_DIR / "figures"
DRAW = RUN_DIR / "work" / "draw"
VIOLINS = RUN_DIR / "work/violins/runs/newgrid_lr1e-4_ep4_s42/violins"
PREPARED_RAT = BASE / ("retrain_v2/results/2026-12-09_rep300_model_compare/prepared/"
                       "2026-11-19_1543_rodent_drugs_full/rat.jsonl")
TRAINED_REGISTRY = BASE / "retrain_v2/retrain_prompt_std/builds/rodent_drugs_v1/cell_split_registry.csv"
ANALYSIS = BASE / "retrain_v2/analysis"
TREE_ANALYSIS = BASE / "retrain_v2/c2s-puma-std/grid/tree/retrain_v2/analysis"
NPZ_MODEL = TREE_ANALYSIS / "reports/rank_expr_model_k2000.npz"
GRID_LIB = BASE / "retrain_v2/c2s-puma-repro/grid/lib"

sys.path.insert(0, str(ANALYSIS / "real_counts_suite_ortho"))
sys.path.insert(0, str(TREE_ANALYSIS))
import common_human as CH  # noqa: E402
import plot_style as PS  # noqa: E402
import rank_expr_model as rem  # noqa: E402
from deck_figures import GRID, INK, MUTED, style as deck_style  # noqa: E402

K = 2000
CH.K = K
CTS = ["AEC", "gCap", "aCap", "Pericyte", "VEC"]
DRAW_SCRIPTS = ["build_panelC_dotplot.py", "venn_rat_human_model_run4.py", "build_main_figure.py",
                "deck_figures.py", "ortho.py"]
ORTHO_DATA = ["ortholog_pairs.tsv", "ortholog_pairs.provenance.json", "hgnc_complete_set.tsv", "genes_rat_rgd.tsv"]


def copy_violins() -> None:
    for src, dst in [
        ("human/figures/human_delta_fetal_gw22_to_ali_gw26_all_rescued.png", "Figure_5-S2_deltas_acute_injury.png"),
        ("human/figures/human_delta_term_born_to_bpd_7mo_all_rescued.png", "Figure_5-S3_deltas_bpd.png"),
        ("human/figures/human_delta_term_born_to_bpd_ph_7mo_all_rescued.png", "Figure_5-S4_deltas_bpd_ph.png"),
        ("rat/figures/rat_delta_room_air_to_hyperoxia_all_rescued.png", "Figure_5-S5_deltas_rat_hyperoxia.png"),
        ("rat/figures/rat_delta_hyperoxia_to_azithromycin_all_rescued.png", "Figure_5-S6_deltas_rat_azithromycin.png"),
    ]:
        shutil.copy2(VIOLINS / src, OUT_DIR / dst)
        print(f"-> {dst}")


def draw_manuscript_figures() -> None:
    suite = DRAW / "analysis" / "real_counts_suite_ortho"
    hpv = suite / "human_panel_variants"
    for d in (hpv / "autophagy_program" / "reports", hpv / "reports", hpv / "figures", suite / "rat_panel_variants" / "figures"):
        d.mkdir(parents=True)
    shutil.copy2(ANALYSIS / "plot_style.py", DRAW / "analysis" / "plot_style.py")
    for f in DRAW_SCRIPTS:
        shutil.copy2(ANALYSIS / "real_counts_suite_ortho" / f, suite / f)
    for f in ORTHO_DATA:
        (suite / f).symlink_to(ANALYSIS / "real_counts_suite_ortho" / f)
    cam = VIOLINS / "human" / "camerapr"
    for cond in ("bpd7mo", "bpdph7mo", "acute26"):
        shutil.copy2(cam / f"{cond}_limma_sets.csv", hpv / "autophagy_program" / "reports" / f"{cond}_limma_sets.csv")
    shutil.copy2(cam / "human_rescue_genomewide.csv", hpv / "reports" / "human_rescue_genomewide.csv")
    shutil.copy2(VIOLINS / "human/figures/human_delta_term_born_to_bpd_7mo_all_rescued_gcap.png", hpv / "figures")
    shutil.copy2(VIOLINS / "rat/figures/rat_delta_hyperoxia_to_azithromycin_all_rescued_gcap.png",
                 suite / "rat_panel_variants" / "figures")

    def run(*args: str) -> None:
        subprocess.run([sys.executable, *args], cwd=suite, check=True)

    for cohort in ("BPD7mo", "Acute26", "BPDPH7mo"):
        run("build_panelC_dotplot.py", "--cohort", cohort)
    run("venn_rat_human_model_run4.py", "--bare")
    run("build_main_figure.py")

    for src, dst in [
        ("figures_main/main_figure.png", "Figure_5_main.png"),
        ("figures_main/main_figure.pdf", "Figure_5_main.pdf"),
        ("figures_main/main_figure_caption.txt", "Figure_5_main_caption.txt"),
        ("deck_figures/camerapr_panelC_dotplot.csv", "Figure_5_main_panelC.csv"),
        ("deck_figures/camerapr_panelC_dotplot_acute26.png", "Figure_5-S8a_screen_acute_injury.png"),
        ("deck_figures/camerapr_panelC_dotplot_acute26.pdf", "Figure_5-S8a_screen_acute_injury.pdf"),
        ("deck_figures/camerapr_panelC_dotplot_acute26.csv", "Figure_5-S8a_screen_acute_injury.csv"),
        ("deck_figures/camerapr_panelC_dotplot_bpdph7mo.png", "Figure_5-S8b_screen_bpd_ph.png"),
        ("deck_figures/camerapr_panelC_dotplot_bpdph7mo.pdf", "Figure_5-S8b_screen_bpd_ph.pdf"),
        ("deck_figures/camerapr_panelC_dotplot_bpdph7mo.csv", "Figure_5-S8b_screen_bpd_ph.csv"),
        ("figures_venn_run4/venn_rat_bpd7mo_model_bare.png", "Figure_5-S7_venn.png"),
        ("figures_venn_run4/venn_rat_bpd7mo_model_bare.pdf", "Figure_5-S7_venn.pdf"),
        ("figures_venn_run4/venn_rat_bpd7mo_model_bare.csv", "Figure_5-S7_venn.csv"),
        ("figures_venn_run4/venn_rat_bpd7mo_model_bare_triple_genes.csv", "Figure_5-S7_venn_triple_genes.csv"),
    ]:
        shutil.copy2(suite / src, OUT_DIR / dst)
        print(f"-> {dst}")


def _energy_parts(D, pairs):
    """Distances R-R', P-R and P-P' and the energy distance 2*mean(P-R) - mean(R-R') - mean(P-P'), pooled over the
    (R, P) pairs. R: the measured cells as they are, log1p CP10k with each cell's top-K genes
    (common_real.truncate_topk), the way the real cells enter cameraPR. P: the generated cells decoded from their ranks
    (rank_expr_model.reconstruct_batch). Both on the gene axis of the rat h5ad. Gene domain, distances and the formula
    are those of grid/lib/a8_baselines.py; the measured cells are NOT turned into cell sentences."""
    rr, cross, pp = [], [], []
    for R, P in pairs:
        dom = D.domain(R, P)
        R, P = R[:, dom], P[:, dom]
        rr.append(D.pdist(R)), cross.append(D.cdist(P, R).ravel()), pp.append(D.pdist(P))
    rr, cross, pp = (np.concatenate(x) for x in (rr, cross, pp))
    return rr, cross, pp, 2 * cross.mean() - rr.mean() - pp.mean()


def measured_and_generated(D, rat_model):
    """(cell type, condition) -> (R, P) for AEC and the four trained rat types.
    AEC: the source of the AEC cameraPR (rodent_camerapr.build_study("aec")): all 311 measured cells, the 300 generations
    per condition of inputs/rat300. Trained types: the measured cells of the test split of the rodent_drugs_v1 build (as
    the manuscript's energy takes held-out cells) and the 300 generations of rodent_drugs_full that the 2026-12-09 energy
    run used (prepared/.../rat.jsonl)."""
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import rodent_camerapr as RC
    src = RC.build_study("aec", ["GO_BP"]).source
    assert list(rat_model.gene_names) == list(src.genes), "decoder and cells are not on the same gene axis"
    top = RC.CR.truncate_topk
    out = {("AEC", c): (top(src.real("AEC", c)), src.generated("AEC", c)) for c in ("RA", "HO", "AZI")}
    reg = pd.read_csv(TRAINED_REGISTRY, usecols=["barcode", "source", "split"])
    test = src.a.obs_names.isin(set(reg.loc[(reg.source == "rat") & (reg.split == "test"), "barcode"]))
    X = src.a.layers["counts"]
    cond = src.a.obs["orig.ident"].astype(str).values
    ct = src.a.obs["cell_type_lab_fine"].astype(str).values
    gen = D.energy_groups(PREPARED_RAT)
    for label, raw in (("gCap", "gCAP"), ("aCap", "aCAP"), ("Pericyte", "Peri"), ("VEC", "VEC")):
        for c in ("RA", "HO", "AZI"):
            rows = np.where((ct == raw) & (cond == c) & test)[0]
            P = rem.reconstruct_batch([x["pred"] for x in gen[("Rattus", label, c)]], rat_model, K)
            out[(label, c)] = (top(RC.log1p_cpm(X[rows])), P)
    return out


def build_s1_energy() -> None:
    sys.path.insert(0, str(GRID_LIB))
    import decide as D
    rat_model = rem.fit(BASE / "rat.ho.azi.integrated.h5ad", k=K)
    pairs = measured_and_generated(D, rat_model)
    states = [("Rattus", "RA", "Rat, room air"), ("Rattus", "HO", "Rat, hyperoxia"),
              ("Rattus", "AZI", "Rat, hyperoxia + azithromycin")]
    rows, panels = [], []
    for sp, cond, label in states:
        trained = [ct for ct in CTS if ct != "AEC"]
        for ct_label, cts in [(ct, [ct]) for ct in CTS] + [("pooled trained types", trained)]:
            ps = [pairs[(ct, cond)] for ct in cts]
            rr, cross, pp, e = _energy_parts(D, ps)
            n, n_gen = sum(len(R) for R, _ in ps), sum(len(P) for _, P in ps)
            rows.append({"species": sp, "condition": cond, "state": label, "cell_type": ct_label, "n_cells": n,
                         "n_generated": n_gen, "energy": e, "mean_measured_measured": rr.mean(),
                         "mean_generated_measured": cross.mean(), "mean_generated_generated": pp.mean()})
            if ct_label == "AEC":
                panels.append((label, n, n_gen, rr, cross, pp, e))
            print(f"  {sp} {label:34s} {ct_label:22s} n={n:4d} generated={n_gen:4d} energy={e:.3f}")
    pd.DataFrame(rows).to_csv(OUT_DIR / "Figure_5-S1_energy_AEC.csv", index=False)

    PS.apply()
    fig, axes = plt.subplots(1, 3, figsize=(PS.FIG_W, 3.4), layout="constrained", sharey=True)
    for ax, (label, n, n_gen, rr, cross, pp, e) in zip(axes.ravel(), panels):
        deck_style(ax)
        for arr, color, lab in ((rr, PS.GT_COLOR, "measured – measured"),
                                (cross, PS.PRED_COLOR, "generated – measured"),
                                (pp, PS.HO_COLOR, "generated – generated")):
            xs = np.sort(arr)
            ax.plot(xs, np.arange(1, len(xs) + 1) / len(xs), color=color, lw=1.8, label=lab)
        ax.set_title(f"{label}\n{n} measured, {n_gen} generated\nenergy = {e:.2f}",
                     fontsize=PS.FS_TITLE - 0.5, color=INK, loc="left")
        lo = min(float(a.min()) for a in (rr, cross, pp))
        hi = max(float(a.max()) for a in (rr, cross, pp))
        ax.set_ylim(-0.02, 1.02)
        ax.set_xlim(lo - 0.03 * (hi - lo), hi + 0.03 * (hi - lo))
        ax.grid(True, color=GRID, lw=0.6)
        ax.tick_params(labelsize=PS.FS_TICK - 1.5, colors=MUTED)
    for ax in axes:
        ax.set_xlabel("Pairwise distance", fontsize=PS.FS_LABEL - 0.5)
    axes[0].set_ylabel("Cumulative fraction of pairs", fontsize=PS.FS_LABEL - 0.5)
    h, lab = axes[0].get_legend_handles_labels()
    fig.legend(h, lab, loc="outside lower center", ncol=3, frameon=False, fontsize=PS.FS_LEGEND)
    fig.suptitle("Arterial endothelial cells (not in training): distances behind the energy distance",
                 fontsize=PS.FS_SUPTITLE)
    PS.save(fig, OUT_DIR / "Figure_5-S1_energy_AEC.png")
    PS.save(fig, OUT_DIR / "Figure_5-S1_energy_AEC.pdf")
    plt.close(fig)
    print("-> Figure_5-S1_energy_AEC")


def main() -> None:
    assert OUT_DIR.is_dir() and not any(OUT_DIR.iterdir()), f"{OUT_DIR} must exist and be empty"
    build_s1_energy()


if __name__ == "__main__":
    main()
