#!/usr/bin/env python3
"""Figure 5-S1 (energy distance) for rat arterial endothelial cells (AEC), a type the model was not trained on, with the
measured cells kept CONTINUOUS.

Copy of analyses/2026-11-23_manuscript_figures_model300/scripts/build_figures.py (diff in build_figures_aec_edits.diff).
The manuscript script turns the measured cells into cell sentences and then into numbers by rank, as it does the
generated ones. Here the measured cells are their own expression and only the generated cells are decoded from ranks,
both by the functions of the cameraPR / rat violins path, called as they are (see measured_and_generated):
  measured   updown_core.load_real_counts_by_barcode + common_real.truncate_topk (K = 2000)
  generated  rodent_camerapr.py sources (rank_expr_model.reconstruct_batch of the raw generated sentences)
Gene domain, distances and the energy formula are those of grid/lib/a8_baselines.py (_energy_parts below).
Cells: AEC (311 measured, 300 generated per condition) and, for scale, the four trained rat types (measured: test split
of the rodent_drugs_v1 build; generated: the 300 per prompt of rodent_drugs_full).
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
AEC_REGISTRY = BASE / "retrain_v2/retrain_prompt_std/builds/rat_aec_eval_upper/cell_split_registry.csv"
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


_SRC: dict = {}


def _sources() -> dict:
    """rodent_camerapr.py sources and the rat violins' loader, built once per run."""
    if not _SRC:
        sys.path.insert(0, str(Path(__file__).resolve().parent))
        sys.path.insert(0, str(TREE_ANALYSIS / "real_counts_suite_ortho" / "rat_panel_variants"))
        import rodent_camerapr as RC
        import updown_core as UC
        _SRC.update(RC=RC, UC=UC, aec=RC.build_study("aec", ["GO_BP"]).source,
                    trn=RC.build_study("rat_azithromycin", ["GO_BP"]).source)
    return _SRC


def measured_and_generated(genes_of_rat_h5ad=None):
    """(cell type, condition) -> (R, P) for AEC and the four trained rat types, nothing converted by code of this file.
    R, measured: updown_core.load_real_counts_by_barcode (the rat violins' loader, log1p CPM10k "EXACT same recipe as
    rank_expr_model._fit_from_matrix") for the cells of the build registries, then common_real.truncate_topk as in the
    cameraPR export. AEC: the 311 cells of the rat_aec_eval_upper registry. Trained types: the cells of the test split of
    the rodent_drugs_v1 registry (held out, as the manuscript's energy takes them).
    P, generated: the cameraPR sources of rodent_camerapr.py, i.e. rank_expr_model.reconstruct_batch of the raw generated
    sentences: build_study("aec") for AEC (inputs/rat300), build_study("rat_azithromycin") for the trained types
    (all_rep300_results.jsonl of rodent_drugs_full)."""
    S = _sources()
    RC, UC, aec, trn = S["RC"], S["UC"], S["aec"], S["trn"]
    genes = list(aec.genes)
    assert [g.upper() for g in genes] == list(trn.genes), "the two sources are not on the same gene axis"
    areg = pd.read_csv(AEC_REGISTRY, usecols=["barcode", "condition", "cell_type"])
    treg = pd.read_csv(TRAINED_REGISTRY, usecols=["barcode", "source", "condition", "cell_type", "split"])
    treg = treg[(treg.source == "rat") & (treg.split == "test")]
    real = UC.load_real_counts_by_barcode(list(areg.barcode) + list(treg.barcode), genes)
    assert len(real) == len(areg) + len(treg), "barcodes of the registries missing in the h5ad"

    def measured(reg, raw_ct, cond):
        bc = reg.loc[(reg.cell_type == raw_ct) & (reg.condition == cond), "barcode"]
        return RC.CR.truncate_topk(np.stack([real[b] for b in bc]))

    conds = ("RA", "HO", "AZI")
    out = {("AEC", c): (measured(areg, "AEC", c), aec.generated("AEC", c)) for c in conds}
    for label, raw in (("gCap", "gCAP"), ("aCap", "aCAP"), ("Pericyte", "Peri"), ("VEC", "VEC")):
        for c in conds:
            out[(label, c)] = (measured(treg, raw, c), trn.generated(label, c))
    return out


def build_s1_energy() -> None:
    sys.path.insert(0, str(GRID_LIB))
    import decide as D
    pairs = measured_and_generated()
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

# ---------------------------------------------------------------------------------------------------------------
# --matrix: energy between all pairs of groups, per condition
# ---------------------------------------------------------------------------------------------------------------
CONDS = ("RA", "HO", "AZI")
REAL_OF = {"AEC": "AEC", "gCap": "gCAP", "aCap": "aCAP", "Pericyte": "Peri", "VEC": "VEC"}  # names of the rat h5ad
MOUSE_STUDY, MOUSE_OF_COND = "mouse_HMGB1", {"RA": "control_saline", "HO": "BPD_saline"}
MIN_CELLS = 5  # a group with fewer cells is not compared (energy of 1-4 cells says nothing)
SMALL_ENDO = ["real AEC", "real gCAP", "real aCAP", "real VEC", "real LEC"]
SMALL_OTHER = ["real Peri", "real AT2", "real AF1", "real AM", "real T cell"]  # trained mural type + largest type of the other lineages
_MX: dict = {}


def matrix_groups():
    """G[(condition, name)] = cells x genes. Real rat cells: AEC, gCAP, aCAP, VEC, Peri as in measured_and_generated (AEC all
    311, the four trained types the test split); every other type of the rat h5ad all its cells, through the same loader
    (updown_core.load_real_counts_by_barcode + common_real.truncate_topk). Generated: the five groups of
    measured_and_generated (300 each). Mouse, real: the cells of rodent_camerapr.py's mouse_HMGB1 source
    (control_saline against RA, BPD_saline against HO), top-K as the rat ones, on the gene axis shared with the rat
    (upper-case symbols)."""
    S = _sources()
    RC, UC, aec = S["RC"], S["UC"], S["aec"]
    top = RC.CR.truncate_topk
    G = {}
    for (ct, c), (R, P) in measured_and_generated().items():
        G[(c, f"real {REAL_OF[ct]}")], G[(c, f"generated {ct}")] = R, P
    obs = aec.a.obs
    lab, cond = obs["cell_type_lab_fine"].astype(str), obs["orig.ident"].astype(str)
    others = sorted(set(lab) - set(REAL_OF.values()))
    real = UC.load_real_counts_by_barcode(list(obs.index[lab.isin(others) & cond.isin(CONDS)]), list(aec.genes))
    for t in others:
        for c in CONDS:
            bc = obs.index[(lab == t) & (cond == c)]
            G[(c, f"real {t}")] = top(np.stack([real[b] for b in bc]))
    del real
    ms = RC.build_study(MOUSE_STUDY, ["GO_BP"]).source
    rat_at = {g.upper(): i for i, g in enumerate(aec.genes)}
    mouse_at = {g: i for i, g in enumerate(ms.genes)}
    shared = [g for g in ms.genes if g in rat_at]
    _MX["rat_idx"], _MX["mouse_idx"] = np.array([rat_at[g] for g in shared]), np.array([mouse_at[g] for g in shared])
    print(f"  genes of the rat axis {len(aec.genes)}, of the mouse axis {len(ms.genes)}, shared (upper case) {len(shared)}", flush=True)
    skipped = []
    for c, mc in MOUSE_OF_COND.items():
        for ct in RC.MOUSE_CT:
            M = ms.real(ct, mc)
            if M is None or len(M) < MIN_CELLS:
                skipped.append(f"mouse real {ct} {c} (n={0 if M is None else len(M)})")
                continue
            G[(c, f"mouse real {ct}")] = top(M)
    return G, skipped


def _matrix_pair(job):
    c, a, b, cross = job
    A, B = _MX["G"][(c, a)], _MX["G"][(c, b)]
    if cross:  # rat group against a mouse group: the shared genes only
        A, B = A[:, _MX["rat_idx"]], B[:, _MX["mouse_idx"]]
    return c, a, b, _energy_parts(_MX["D"], [(A, B)])[3]


def _draw_matrix(ax, fig, M, rows, cols, n, title, frame=()):
    cmap = plt.get_cmap("cividis").copy()
    cmap.set_bad("#f3f3ef")
    S = np.sqrt(np.clip(M, 0, None))
    top = np.nanmax(S)
    im = ax.imshow(np.ma.masked_invalid(S), cmap=cmap, vmin=0, vmax=top, aspect="auto")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            e = M[i, j]
            if not np.isnan(e):
                s = f"{e:.2f}" if e < 1 else f"{e:.1f}" if e < 10 else f"{e:.0f}"
                ax.text(j, i, s, ha="center", va="center", fontsize=5.6 if M.shape[0] > 10 else 7.5,
                        color="white" if S[i, j] < 0.55 * top else "black")
    for i, j in frame:
        ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, ec="#e8a317", lw=2.2))
    ax.set_xticks(range(len(cols)), [f"{x} (n={n[x]})" for x in cols], rotation=90, fontsize=7.2)
    ax.set_yticks(range(len(rows)), [f"{x} (n={n[x]})" for x in rows], fontsize=7.2)
    for tl in list(ax.get_xticklabels()) + list(ax.get_yticklabels()):
        gen = tl.get_text().startswith("generated")
        tl.set_color("#7a4fc4" if gen else INK)
        tl.set_fontweight("bold" if gen else "normal")
    ax.tick_params(length=0)
    ax.set_title(title, fontsize=PS.FS_SUPTITLE - 1, color=INK, loc="left")
    return im


def build_s1_matrix() -> None:
    from scipy.cluster.hierarchy import leaves_list, linkage
    from scipy.spatial.distance import squareform
    sys.path.insert(0, str(GRID_LIB))
    import decide as D
    import multiprocessing as mp
    import os
    G, skipped = matrix_groups()
    print("  not compared (fewer than %d cells): %s" % (MIN_CELLS, skipped or "none"), flush=True)
    names = sorted({k[1] for k in G if not k[1].startswith("mouse")}, key=lambda s: (s.startswith("generated"), s))
    jobs = []
    for c in CONDS:
        here = [x for x in names if (c, x) in G]
        jobs += [(c, here[i], here[j], False) for i in range(len(here)) for j in range(i + 1, len(here))]
        jobs += [(c, g, m, True) for g in here if g.startswith("generated") for m in
                 sorted(k[1] for k in G if k[0] == c and k[1].startswith("mouse"))]
    jobs.sort(key=lambda j: -(len(G[(j[0], j[1])]) + len(G[(j[0], j[2])])) ** 2)
    _MX["D"], _MX["G"] = D, G
    workers = max(1, (os.cpu_count() or 2) - 2)
    print(f"  {len(names)} rat groups, {len(jobs)} pairs, {workers} workers", flush=True)
    rows = []
    with mp.get_context("fork").Pool(workers) as pool:
        for n, (c, a, b, e) in enumerate(pool.imap_unordered(_matrix_pair, jobs, chunksize=1), 1):
            rows.append({"condition": c, "group_a": a, "group_b": b, "n_a": len(G[(c, a)]), "n_b": len(G[(c, b)]),
                         "shared_genes_only": b.startswith("mouse"), "energy": e})
            if n % 100 == 0:
                print(f"  {n}/{len(jobs)} pairs", flush=True)
    df = pd.DataFrame(rows).sort_values(["condition", "group_a", "group_b"])
    df.to_csv(OUT_DIR / "Figure_5-S1_matrix.csv", index=False)
    E = {(r.condition, r.group_a, r.group_b): r.energy for r in df.itertuples()}
    E.update({(c, b, a): e for (c, a, b), e in list(E.items())})
    n_of = {c: {x: len(G[(c, x)]) for (cc, x) in G if cc == c} for c in CONDS}

    # the diagonal of the matrix is the energy table of the AEC run: same function, same cells
    tab = pd.read_csv(sorted(RUN_DIR.parent.glob("*_aec_energy_cameraPR_functions/figures/Figure_5-S1_energy_AEC.csv"))[-1])
    worst = 0.0
    for ct in CTS:
        for c in CONDS:
            ref = float(tab[(tab.cell_type == ct) & (tab.condition == c)].energy.iloc[0])
            worst = max(worst, abs(ref - E[(c, f"generated {ct}", f"real {REAL_OF[ct]}")]))
    print(f"  check: generated X against real X, largest difference to the energy table of the AEC run: {worst:.2e}", flush=True)

    PS.apply()
    title = {"RA": "room air", "HO": "hyperoxia", "AZI": "hyperoxia + azithromycin"}

    def square(c, lst):
        return np.array([[np.nan if a == b else E.get((c, a, b), np.nan) for b in lst] for a in lst])

    ho = square("HO", names)
    order = leaves_list(linkage(squareform(np.sqrt(np.clip(np.nan_to_num(ho), 0, None)), checks=False), "average"))
    ordered = [names[k] for k in order]
    note = "; real gCAP, aCAP, VEC, Peri: test cells only"
    for c in CONDS:
        fig, ax = plt.subplots(figsize=(11.6, 10.4), layout="constrained")
        im = _draw_matrix(ax, fig, square(c, ordered), ordered, ordered, n_of[c],
                          f"Energy distance between all groups, {title[c]}; generated groups in purple{note}")
        cb = fig.colorbar(im, ax=ax, shrink=0.55, pad=0.01)
        cb.set_label("square root of the energy distance (colour only; the numbers in the cells are the energy)",
                     fontsize=PS.FS_LABEL - 2)
        PS.save(fig, OUT_DIR / f"Figure_5-S1_matrix_{c}.png")
        PS.save(fig, OUT_DIR / f"Figure_5-S1_matrix_{c}.pdf")
        plt.close(fig)
        print(f"-> Figure_5-S1_matrix_{c}")

    # the selected version: the five generated groups against groups of five kinds
    gens = [f"generated {ct}" for ct in CTS]
    for c in CONDS:
        blocks = [("the model against itself", gens), ("real rat endothelium", SMALL_ENDO),
                  ("real rat cells of other types", SMALL_OTHER),
                  ("real mouse cells, other species", [x for x in (f"mouse real {t}" for t in ("gCap", "aCap", "VEC", "Pericyte"))
                                                         if (c, x) in G])]
        blocks = [(t, b) for t, b in blocks if b]
        cols = [x for _, b in blocks for x in b]
        M = np.array([[np.nan if g == x else E.get((c, g, x), np.nan) for x in cols] for g in gens])
        frame = [(i, cols.index(f"real {REAL_OF[ct]}")) for i, ct in enumerate(CTS)]
        fig, ax = plt.subplots(figsize=(0.62 * len(cols) + 2.6, 4.9), layout="constrained")
        im = _draw_matrix(ax, fig, M, gens, cols, n_of[c], f"Energy distance of the generated groups, {title[c]}", frame)
        edge = -0.5
        for k, (t, b) in enumerate(blocks):
            if k:
                ax.axvline(edge, color="white", lw=4)
            ax.text(edge + len(b) / 2, -0.62, t, ha="center", va="bottom", fontsize=7.6, color=INK, fontweight="bold")
            edge += len(b)
        ax.set_title("", loc="left")  # _draw_matrix put its title on the left
        ax.text(-0.5, -1.25, f"Energy distance of the generated groups, {title[c]}; the framed cell is the same cell type",
                ha="left", va="bottom", fontsize=PS.FS_SUPTITLE - 1, color=INK)
        cb = fig.colorbar(im, ax=ax, shrink=0.8, pad=0.01)
        cb.set_label("square root of the energy (colour only)", fontsize=PS.FS_LABEL - 2)
        PS.save(fig, OUT_DIR / f"Figure_5-S1_matrix_selected_{c}.png")
        PS.save(fig, OUT_DIR / f"Figure_5-S1_matrix_selected_{c}.pdf")
        plt.close(fig)
        print(f"-> Figure_5-S1_matrix_selected_{c}")
        for g in gens:
            near = sorted(((E[(c, g, x)], x) for x in names if x != g and (c, g, x) in E))[:5]
            print(f"  {c:3s} {g:20s} nearest: " + ", ".join(f"{x} {e:.2f}" for e, x in near))


def main() -> None:
    assert OUT_DIR.is_dir() and not any(OUT_DIR.iterdir()), f"{OUT_DIR} must exist and be empty"
    (build_s1_matrix if "--matrix" in sys.argv else build_s1_energy)()


if __name__ == "__main__":
    main()
