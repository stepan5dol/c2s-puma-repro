#!/usr/bin/env python3
"""Figure 5 and Figures 5-S1 to 5-S8 of the manuscript for newgrid_lr1e-4_ep4_s42.

Violins (5A, 5B, 5-S2 to 5-S6) and the cameraPR tables come from scripts/run_violins.sh. Panel 5C, the screens of
5-S8 and the Venn diagram of 5-S7 are drawn by the manuscript's own scripts in retrain_v2/analysis/
real_counts_suite_ortho (build_panelC_dotplot.py, venn_rat_human_model_run4.py, build_main_figure.py), run
unchanged on a copy under <run folder>/work/draw. 5-S1 is the energy distance between generated and measured cells
of each state (grid/lib/a8_baselines.py construction).
usage: python3 build_figures.py <run folder> [model jsonl ...]
  model jsonl  generated cells per state for 5-S1, replacing the test file's for the states they hold
With --trained among the arguments the script does not do AEC but the rat cell types the model was trained on, in the same
way: the measured cells are the held-out test cells (gt of TEST_JSONL, as in the manuscript's 5-S1), the generated ones the
model jsonl (rat.jsonl, 300 per prompt); per cell type the picture of the measured and generated cells on one PCA basis
and the reference energies (Figure_5-S1_overlap_<cell type>.png, Figure_5-S1_overlap_energies_<cell type>.csv).
With --vs-types (and the three AEC jsonl) the script computes the energy between the generated AEC cells and the measured
cells of every other rat cell type of the h5ad, in the same condition (Figure_5-S1_energy_aec_vs_types.csv / .png).
With --generated-groups (no jsonl) the script computes the energy between groups of the model's own generated cells, 300 cells
per prompt of rodent_drugs_full, rat and mouse, gCap / aCap / VEC / pericyte: hyperoxia without treatment (with the measured
cells of the same groups beside them) and control without treatment (model only) (Figure_generated_groups_energy_<set>.csv / .png).
With --aec-references (and the three AEC jsonl) the script computes the references for the energy of AEC: measured AEC against
the measured cells of each other rat type, generated AEC against the measured cells of each type, generated AEC against the
model's generated gCap / aCap / VEC / pericyte, same condition (Figure_5-S1_aec_references.csv / .png).
With --matrix (and the three AEC jsonl) the script computes, for each condition, the energy between ALL pairs of groups: the measured
cells of the 22 cell types of the rat h5ad, the generated AEC and the generated gCap / aCap / VEC / pericyte (300 cells each). It draws one
heatmap per condition, groups ordered by average-linkage clustering of the square root of the energy in hyperoxia
(Figure_5-S1_matrix_<condition>.png, long table Figure_5-S1_matrix.csv). With --heldout the measured cells of the four trained types
(gCAP, aCAP, VEC, Peri) are only those of the test split of the training build (cell_split_registry.csv); without it all h5ad cells of
these types are used, about 85% of which the model was trained on.
"""
from __future__ import annotations

import json
import multiprocessing as mp
import os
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
TRAINED = "--trained" in sys.argv[2:]
VS_TYPES = "--vs-types" in sys.argv[2:]
GEN_GROUPS = "--generated-groups" in sys.argv[2:]
AEC_REFS = "--aec-references" in sys.argv[2:]
MATRIX = "--matrix" in sys.argv[2:]
HELDOUT = "--heldout" in sys.argv[2:]
MODEL_JSONL = [Path(p) for p in sys.argv[2:] if p not in ("--trained", "--vs-types", "--generated-groups", "--aec-references", "--matrix", "--heldout")]
SPLIT_REGISTRY = BASE / "retrain_v2/retrain_prompt_std/builds/rodent_drugs_v1/cell_split_registry.csv"
OUT_DIR = RUN_DIR / "figures"
DRAW = RUN_DIR / "work" / "draw"
VIOLINS = RUN_DIR / "work/violins/runs/newgrid_lr1e-4_ep4_s42/violins"
TEST_JSONL = BASE / ("retrain_prompt/results/puma_answers/xdisk/vkalin/dolzhenko/c2s/results/"
                     "2026-11-16_132201_puma-a100mig-repro-ep4-fp32-lr1e-4-s42/inference_float32/test_t10.jsonl")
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
CTS = ["AEC"]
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


def real_aec_groups():
    """Measured cells of the AEC panels: the real AEC cells (RA, HO, AZI of rat.ho.azi.integrated.h5ad) as cell sentences,
    the `gt` that D.energy_groups reads from the test file. AEC is not in the build's test file, so no ready sentences:
    expressed genes by log1p CP10k, top K, as the OOP cameraPR script (rodent_camerapr.py, same folder) loads the cells."""
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import rodent_camerapr as RC
    src = RC.build_study("aec", ["GO_BP"]).source
    g = {}
    for cond in ("RA", "HO", "AZI"):
        g[("Rattus", "AEC", cond)] = []
        for row in src.real("AEC", cond):
            nz = np.flatnonzero(row > 0)
            order = nz[np.argsort(-row[nz], kind="stable")][:K]
            g[("Rattus", "AEC", cond)].append(dict(gt=[src.genes[i] for i in order], pred=[]))
    return g


def _energy_parts(D, g, gen, keys, sp):
    """Distances R-R', P-R and P-P' between measured cells R and generated cells P, and the energy distance
    2*mean(P-R) - mean(R-R') - mean(P-P'), pooled over the groups in keys (grid/lib/a8_baselines.py construction)."""
    slope, icpt = D.CALIB[sp]
    vocab = {}
    for k in keys:
        for genes in [c["gt"] for c in g[k]] + gen[k]:
            for gene in genes:
                vocab.setdefault(gene, len(vocab))
    rr, cross, pp = [], [], []
    for k in keys:
        R = D.recon([c["gt"] for c in g[k]], vocab, slope, icpt)
        P = D.recon(gen[k], vocab, slope, icpt)
        dom = D.domain(R, P)
        R, P = R[:, dom], P[:, dom]
        rr.append(D.pdist(R)), cross.append(D.cdist(P, R).ravel()), pp.append(D.pdist(P))
    rr, cross, pp = (np.concatenate(x) for x in (rr, cross, pp))
    return rr, cross, pp, 2 * cross.mean() - rr.mean() - pp.mean()


def build_s1_overlap(D, g, gen, ct="AEC", label="Arterial endothelial cells", suffix="") -> None:
    """Measured and generated AEC cells in one space, and reference energies. PCA (SVD) of the reconstructed expression
    vectors behind the energy distance (D.recon, genes of the domain), the six groups on one basis; one panel per condition:
    scatter of PC1-PC2 and the PC1 distributions. The reference energies say how large 4 is: measured groups against each
    other, generated groups against each other, a split of the measured RA cells in two halves (even / odd cells)."""
    slope, icpt = D.CALIB["Rattus"]
    conds = ("RA", "HO", "AZI")
    real = {c: [x["gt"] for x in g[("Rattus", ct, c)]] for c in conds}
    model = {c: gen[("Rattus", ct, c)] for c in conds}
    vocab = {}
    for lists in list(real.values()) + list(model.values()):
        for genes in lists:
            for gene in genes:
                vocab.setdefault(gene, len(vocab))

    def energy(a, b):
        k = ("Rattus", ct, "pair")
        return _energy_parts(D, {k: [{"gt": s} for s in a]}, {k: b}, [k], "Rattus")[3]

    rows = [{"comparison": f"measured {a} vs measured {b}", "energy": energy(real[a], real[b])}
            for a, b in (("RA", "HO"), ("RA", "AZI"), ("HO", "AZI"))]
    rows += [{"comparison": f"generated {a} vs generated {b}", "energy": energy(model[a], model[b])}
             for a, b in (("RA", "HO"), ("RA", "AZI"), ("HO", "AZI"))]
    rows += [{"comparison": f"generated {c} vs measured {c}", "energy": energy(real[c], model[c])} for c in conds]
    rows += [{"comparison": "measured RA, even vs odd cells", "energy": energy(real["RA"][0::2], real["RA"][1::2])}]
    pd.DataFrame(rows).to_csv(OUT_DIR / f"Figure_5-S1_overlap_energies{suffix}.csv", index=False)
    for r in rows:
        print(f"  {r['comparison']:36s} energy={r['energy']:.3f}")

    mats = {(s, c): D.recon(lists[c], vocab, slope, icpt) for s, lists in (("real", real), ("model", model)) for c in conds}
    dom = D.domain(np.vstack([mats[("real", c)] for c in conds]), np.vstack([mats[("model", c)] for c in conds]))
    keys = list(mats)
    X = np.vstack([mats[k][:, dom] for k in keys])
    Xc = X - X.mean(0)
    _, S, Vt = np.linalg.svd(Xc, full_matrices=False)
    pcs, var = Xc @ Vt[:2].T, S[:2] ** 2 / (S ** 2).sum()
    at, coords = 0, {}
    for k in keys:
        coords[k] = pcs[at:at + len(mats[k])]
        at += len(mats[k])

    PS.apply()
    fig, axes = plt.subplots(2, 3, figsize=(PS.FIG_W, 6.0), layout="constrained")
    lim = [(pcs[:, i].min(), pcs[:, i].max()) for i in (0, 1)]
    bins = np.linspace(lim[0][0], lim[0][1], 41)
    for j, c in enumerate(conds):
        a, b = axes[0, j], axes[1, j]
        for ax in (a, b):
            deck_style(ax)
            ax.grid(True, color=GRID, lw=0.6)
            ax.tick_params(labelsize=PS.FS_TICK - 1.5, colors=MUTED)
        a.scatter(*coords[("model", c)].T, s=7, alpha=0.35, color=PS.PRED_COLOR, linewidths=0, label=f"generated ({len(model[c])})")
        a.scatter(*coords[("real", c)].T, s=16, alpha=0.85, color=PS.GT_COLOR, linewidths=0, label=f"measured ({len(real[c])})")
        e = [r["energy"] for r in rows if r["comparison"] == f"generated {c} vs measured {c}"][0]
        a.set_title(f"{ct}, {c}\nenergy = {e:.2f}", fontsize=PS.FS_TITLE - 0.5, color=INK, loc="left")
        a.set_xlim(*lim[0]), a.set_ylim(*lim[1])
        a.set_xlabel(f"PC1 ({100 * var[0]:.0f}% of variance)", fontsize=PS.FS_LABEL - 0.5)
        a.set_ylabel(f"PC2 ({100 * var[1]:.0f}%)", fontsize=PS.FS_LABEL - 0.5)
        for s, color in (("model", PS.PRED_COLOR), ("real", PS.GT_COLOR)):
            b.hist(coords[(s, c)][:, 0], bins=bins, density=True, histtype="step", lw=1.8, color=color)
        b.set_xlim(*lim[0])
        b.set_xlabel("PC1", fontsize=PS.FS_LABEL - 0.5)
        b.set_ylabel("Density", fontsize=PS.FS_LABEL - 0.5)
    axes[0, 0].legend(frameon=False, fontsize=PS.FS_LEGEND - 1, loc="best")
    fig.suptitle(f"{label}: measured and generated cells on one PCA basis", fontsize=PS.FS_SUPTITLE)
    PS.save(fig, OUT_DIR / f"Figure_5-S1_overlap_{ct}.png")
    PS.save(fig, OUT_DIR / f"Figure_5-S1_overlap_{ct}.pdf")
    plt.close(fig)
    print(f"-> Figure_5-S1_overlap_{ct}")


def _calibrated_decide():
    sys.path.insert(0, str(GRID_LIB))
    import decide as D
    z = np.load(NPZ_MODEL, allow_pickle=True)
    assert int(z["k"]) == K, f"{NPZ_MODEL} is not the K = {K} fit"
    rat_model = rem.fit(BASE / "rat.ho.azi.integrated.h5ad", k=K)
    D.CALIB = {"Rattus": (rat_model.slope, rat_model.intercept), "Homo": (float(z["slope"]), float(z["intercept"]))}
    return D


def build_s1_trained() -> None:
    """The rat cell types of the training data in the same way as AEC: held-out test cells against the 300 generated
    cells per prompt, one picture and one table of reference energies per cell type."""
    D = _calibrated_decide()
    g = {k: v for k, v in D.energy_groups(TEST_JSONL).items() if k[0] == "Rattus"}
    gen = {k: [c["pred"] for c in v] for k, v in g.items()}
    for path in MODEL_JSONL:
        for key, cells in D.energy_groups(path).items():
            if key[0] == "Rattus":
                gen[key] = [c["pred"] for c in cells]
    for ct in sorted({k[1] for k in g}):
        assert all(len(g.get(("Rattus", ct, c), [])) >= 5 and len(gen[("Rattus", ct, c)]) == 300 for c in ("RA", "HO", "AZI")), ct
        print(f"{ct}:")
        build_s1_overlap(D, g, gen, ct, f"Rat {ct}, held-out test cells", f"_{ct}")


def real_groups_all_types(test_only=()):
    """Measured cells of every cell type of the rat h5ad (cell_type_lab_fine) in RA, HO and AZI as cell sentences, built as
    real_aec_groups builds the AEC ones (one group at a time: the dense matrices of all types would not fit in memory).
    For the types in test_only only the cells of the test split of the training build are kept."""
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import rodent_camerapr as RC
    src = RC.build_study("aec", ["GO_BP"]).source
    X, obs = src.a.layers["counts"], src.a.obs
    cond, ct = obs["orig.ident"].astype(str).values, obs["cell_type_lab_fine"].astype(str).values
    g = {}
    if test_only:
        reg = pd.read_csv(SPLIT_REGISTRY, usecols=["barcode", "source", "split"], low_memory=False)
        test_bc = set(reg.loc[(reg.source == "rat") & (reg.split == "test"), "barcode"])
    for label in sorted(set(ct)):
        for c in ("RA", "HO", "AZI"):
            g[("Rattus", label, c)] = []
            idx = np.where((ct == label) & (cond == c))[0]
            if label in test_only:
                idx = idx[pd.Index(src.a.obs_names[idx]).isin(test_bc)]
            for row in RC.log1p_cpm(X[idx]):
                nz = np.flatnonzero(row > 0)
                order = nz[np.argsort(-row[nz], kind="stable")][:K]
                g[("Rattus", label, c)].append(dict(gt=[src.genes[i] for i in order], pred=[]))
    return g


def build_s1_vs_types() -> None:
    """Generated AEC cells against the measured cells of each rat cell type of the h5ad, same condition: the energy distance
    of build_s1_energy (2*mean(P-R) - mean(R-R') - mean(P-P')) with R the measured cells of that type; the row AEC is the
    energy of the AEC panels."""
    D = _calibrated_decide()
    D.CT_MAP["arterial endothelial cell"] = "AEC"
    g = real_groups_all_types()
    gen = {}
    for path in MODEL_JSONL:
        for key, cells in D.energy_groups(path).items():
            gen[key] = [c["pred"] for c in cells]
    rows = []
    for c in ("RA", "HO", "AZI"):
        P = gen[("Rattus", "AEC", c)]
        for label in sorted({k[1] for k in g}):
            R, k = g[("Rattus", label, c)], ("Rattus", "pair", c)
            e = _energy_parts(D, {k: R}, {k: P}, [k], "Rattus")[3]
            rows.append({"condition": c, "real_cell_type": label, "n_real": len(R), "n_generated": len(P), "energy": e})
            print(f"  generated AEC {c:3s} vs measured {label:9s} n={len(R):5d} generated={len(P)} energy={e:.3f}")
    df = pd.DataFrame(rows)
    df.to_csv(OUT_DIR / "Figure_5-S1_energy_aec_vs_types.csv", index=False)

    PS.apply()
    order = df.groupby("real_cell_type").energy.mean().sort_values().index.tolist()
    fig, axes = plt.subplots(1, 3, figsize=(PS.FIG_W, 5.2), layout="constrained", sharex=True, sharey=True, squeeze=False)
    for ax, c in zip(axes.ravel(), ("RA", "HO", "AZI")):
        deck_style(ax)
        d = df[df.condition == c].set_index("real_cell_type")
        for y, label in enumerate(order):
            e, n = float(d.loc[label, "energy"]), int(d.loc[label, "n_real"])
            color = "#7a4fc4" if label == "AEC" else PS.GT_COLOR
            ax.plot([0, e], [y, y], color=color, lw=1.4, solid_capstyle="butt")
            ax.plot(e, y, "o", color=color, ms=5, zorder=3)
            ax.annotate(f"{e:.2f}  n={n}", (e, y), xytext=(5, 0), textcoords="offset points", va="center",
                        fontsize=PS.FS_TICK - 2.5, color=MUTED)
        ax.set_yticks(range(len(order)), order)
        ax.set_title({"RA": "room air", "HO": "hyperoxia", "AZI": "hyperoxia + azithromycin"}[c], fontsize=PS.FS_TITLE - 0.5,
                     color=INK, loc="left")
        ax.set_xlim(0, df.energy.max() * 1.35)
        ax.invert_yaxis()
        ax.grid(True, axis="x", color=GRID, lw=0.6)
        ax.set_xlabel("Energy distance", fontsize=PS.FS_LABEL - 0.5)
        ax.tick_params(labelsize=PS.FS_TICK - 1.5, colors=MUTED)
    fig.suptitle("Generated AEC cells against the measured cells of each rat cell type (same condition)",
                 fontsize=PS.FS_SUPTITLE)
    PS.save(fig, OUT_DIR / "Figure_5-S1_energy_aec_vs_types.png")
    PS.save(fig, OUT_DIR / "Figure_5-S1_energy_aec_vs_types.pdf")
    plt.close(fig)
    print("-> Figure_5-S1_energy_aec_vs_types")


def build_s1_aec_references() -> None:
    """References for reading the energy of AEC (generated AEC against measured AEC, 4.2-4.4), same condition each:
    measured AEC against the measured cells of every other rat type of the h5ad; generated AEC against the same measured
    cells (as build_s1_vs_types); generated AEC against the model's generated gCap / aCap / VEC / pericyte (300 cells per
    prompt of rodent_drugs_full, gene symbols upper-cased on both sides); measured AEC, even against odd cells."""
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import rodent_camerapr as RC
    D = _calibrated_decide()
    D.CT_MAP["arterial endothelial cell"] = "AEC"
    g = real_groups_all_types()
    gen = {}
    for path in MODEL_JSONL:
        for key, cells in D.energy_groups(path).items():
            gen[key] = [c["pred"] for c in cells]
    rep = {}
    for line in open(RC.RegistrySource.REP300):
        r = json.loads(line)
        if r["source"] == "rat" and r["direction"] == "fwd":
            rep.setdefault((r["condition"], RC.CT_OF[r["cell_type"]]), []).append([x.upper() for x in r["pred"].strip().split()])
    types = sorted({k[1] for k in g} - {"AEC"})
    rows = []
    for c in ("RA", "HO", "AZI"):
        k = ("Rattus", "pair", c)

        def en(A, B):
            return _energy_parts(D, {k: [{"gt": x} for x in A]}, {k: B}, [k], "Rattus")[3]

        P, real_aec = gen[("Rattus", "AEC", c)], [x["gt"] for x in g[("Rattus", "AEC", c)]]
        rows.append({"condition": c, "comparison": "generated AEC vs real", "other": "AEC", "n_other": len(real_aec), "energy": en(real_aec, P)})
        rows.append({"condition": c, "comparison": "real AEC, even vs odd cells", "other": "AEC", "n_other": len(real_aec) // 2, "energy": en(real_aec[0::2], real_aec[1::2])})
        for label in types:
            X = [x["gt"] for x in g[("Rattus", label, c)]]
            rows.append({"condition": c, "comparison": "real AEC vs real", "other": label, "n_other": len(X), "energy": en(X, real_aec)})
            rows.append({"condition": c, "comparison": "generated AEC vs real", "other": label, "n_other": len(X), "energy": en(X, P)})
        Pu = [[x.upper() for x in s] for s in P]
        for ct in CT_ORDER:
            rows.append({"condition": c, "comparison": "generated AEC vs generated", "other": ct, "n_other": len(rep[(c, ct)]), "energy": en(rep[(c, ct)], Pu)})
        for r in rows[-(2 + 2 * len(types) + len(CT_ORDER)):]:
            print(f"  {c:3s} {r['comparison']:30s} {r['other']:9s} n={r['n_other']:5d} energy={r['energy']:.3f}")
    df = pd.DataFrame(rows)
    df.to_csv(OUT_DIR / "Figure_5-S1_aec_references.csv", index=False)

    PS.apply()
    RR, GR, GG = "real AEC vs real", "generated AEC vs real", "generated AEC vs generated"
    order = (df[df.comparison == RR].groupby("other").energy.mean().sort_values().index.tolist())
    fig, axes = plt.subplots(1, 3, figsize=(PS.FIG_W, 7.2), layout="constrained", sharex=True, sharey=True, squeeze=False)
    ys = {("gen", ct): i for i, ct in enumerate(CT_ORDER)}
    ys.update({("real", t): len(CT_ORDER) + 1 + i for i, t in enumerate(order)})
    for ax, c in zip(axes.ravel(), ("RA", "HO", "AZI")):
        deck_style(ax)
        d = df[df.condition == c]
        e_main = float(d[(d.comparison == GR) & (d.other == "AEC")].energy.iloc[0])
        ax.axvline(e_main, color="#7a4fc4", lw=1.2, ls="--", zorder=1)
        ax.text(e_main, -0.9, f"generated AEC vs real AEC = {e_main:.2f}", color="#7a4fc4", fontsize=PS.FS_TICK - 2.5, ha="left", va="bottom")
        for ct in CT_ORDER:
            e = float(d[(d.comparison == GG) & (d.other == ct)].energy.iloc[0])
            ax.plot(e, ys[("gen", ct)], "o", color="#2a9d6f", ms=5, zorder=3)
            ax.annotate(f"{e:.2f}", (e, ys[("gen", ct)]), xytext=(5, 0), textcoords="offset points", va="center", fontsize=PS.FS_TICK - 2.5, color=MUTED,
                        bbox=dict(fc="white", ec="none", pad=0.6, alpha=0.85))
        for t in order:
            a = float(d[(d.comparison == RR) & (d.other == t)].energy.iloc[0])
            b = float(d[(d.comparison == GR) & (d.other == t)].energy.iloc[0])
            y = ys[("real", t)]
            ax.plot([a, b], [y, y], color=GRID, lw=1.0, zorder=1)
            ax.plot(a, y, "o", color=PS.GT_COLOR, ms=5, zorder=3)
            ax.plot(b, y, "o", color=PS.PRED_COLOR, ms=5, zorder=3)
        ax.set_yticks(list(ys.values()), [f"generated {ct}" for ct in CT_ORDER] + [f"real {t}" for t in order], fontsize=PS.FS_TICK - 2)
        ax.set_title({"RA": "room air", "HO": "hyperoxia", "AZI": "hyperoxia + azithromycin"}[c], fontsize=PS.FS_TITLE - 0.5, color=INK, loc="left")
        ax.invert_yaxis()
        ax.grid(True, axis="x", color=GRID, lw=0.6)
        ax.set_xlabel("Energy distance", fontsize=PS.FS_LABEL - 0.5)
        ax.tick_params(labelsize=PS.FS_TICK - 1.5, colors=MUTED)
    h = [plt.Line2D([], [], marker="o", ls="", color=col) for col in ("#2a9d6f", PS.GT_COLOR, PS.PRED_COLOR)]
    fig.legend(h, ["generated AEC vs the model's generated cells of the type", "measured AEC vs measured cells of the type",
                   "generated AEC vs measured cells of the type"], loc="outside lower center", ncol=1, frameon=False, fontsize=PS.FS_LEGEND - 1)
    fig.suptitle("How far is generated AEC from measured AEC (dashed line) compared with other cell types", fontsize=PS.FS_SUPTITLE)
    PS.save(fig, OUT_DIR / "Figure_5-S1_aec_references.png")
    PS.save(fig, OUT_DIR / "Figure_5-S1_aec_references.pdf")
    plt.close(fig)
    print("-> Figure_5-S1_aec_references")


_MX: dict = {}


def _matrix_pair(job):
    """Energy of one pair of groups of the matrix; the first group is the measured side, as in _energy_parts everywhere else."""
    c, a, b = job
    k = ("Rattus", "pair", c)
    G = _MX["G"][c]
    return c, a, b, _energy_parts(_MX["D"], {k: [{"gt": x} for x in G[a]]}, {k: G[b]}, [k], "Rattus")[3]


def build_s1_matrix() -> None:
    """Energy between all pairs of groups, per condition (RA, HO, AZI): measured cells of the 22 cell types of the rat h5ad
    (real_groups_all_types) and the model's generated cells, 300 each, for AEC (the three AEC jsonl) and for the four trained
    types (all_rep300_results.jsonl, rat, forward prompts). Gene symbols are upper-cased on every side. The pairs are computed in
    parallel; each pair is one _energy_parts call, so the numbers equal those of --aec-references and --vs-types."""
    from scipy.cluster.hierarchy import leaves_list, linkage
    from scipy.spatial.distance import squareform
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import rodent_camerapr as RC
    D = _calibrated_decide()
    D.CT_MAP["arterial endothelial cell"] = "AEC"
    up = {}

    def U(sentence):
        return [up.get(s) or up.setdefault(s, s.upper()) for s in sentence]

    real = real_groups_all_types(("gCAP", "aCAP", "VEC", "Peri") if HELDOUT else ())
    for k in list(real):
        real[k] = [U(x["gt"]) for x in real[k]]
    gen = {}
    for path in MODEL_JSONL:
        for key, cells in D.energy_groups(path).items():
            gen[key] = [U(c["pred"]) for c in cells]
    rep = {}
    for line in open(RC.RegistrySource.REP300):
        r = json.loads(line)
        if r["source"] == "rat" and r["direction"] == "fwd":
            rep.setdefault((r["condition"], RC.CT_OF[r["cell_type"]]), []).append(r["pred"].strip().split())
    conds = ("RA", "HO", "AZI")
    labels = sorted({k[1] for k in real})
    G = {c: {f"real {t}": real[("Rattus", t, c)] for t in labels} for c in conds}
    for c in conds:
        G[c]["generated AEC"] = gen[("Rattus", "AEC", c)]
        for ct in CT_ORDER:
            G[c][f"generated {ct}"] = rep[(c, ct)]
    names = list(G["HO"])
    jobs = [(c, names[i], names[j]) for c in conds for i in range(len(names)) for j in range(i + 1, len(names))]
    jobs.sort(key=lambda j: -(len(G[j[0]][j[1]]) + len(G[j[0]][j[2]])) ** 2)
    _MX["D"], _MX["G"] = D, G
    workers = min(8, os.cpu_count() or 1)
    print(f"  {len(names)} groups, {len(jobs)} pairs, {workers} workers", flush=True)
    rows = []
    with mp.get_context("fork").Pool(workers) as pool:
        for n, (c, a, b, e) in enumerate(pool.imap_unordered(_matrix_pair, jobs, chunksize=1), 1):
            rows.append({"condition": c, "group_a": a, "group_b": b, "n_a": len(G[c][a]), "n_b": len(G[c][b]), "energy": e})
            if n % 100 == 0:
                print(f"  {n}/{len(jobs)} pairs", flush=True)
    df = pd.DataFrame(rows).sort_values(["condition", "group_a", "group_b"])
    df.to_csv(OUT_DIR / "Figure_5-S1_matrix.csv", index=False)

    def matrix(c):
        M = np.full((len(names), len(names)), np.nan)
        for r in df[df.condition == c].itertuples():
            i, j = names.index(r.group_a), names.index(r.group_b)
            M[i, j] = M[j, i] = r.energy
        return M

    order = leaves_list(linkage(squareform(np.sqrt(np.nan_to_num(np.clip(matrix("HO"), 0, None))), checks=False), "average"))
    PS.apply()
    title = {"RA": "room air", "HO": "hyperoxia", "AZI": "hyperoxia + azithromycin"}
    cmap = plt.get_cmap("cividis").copy()
    cmap.set_bad("#f3f3ef")
    for c in conds:
        M = matrix(c)[np.ix_(order, order)]
        S = np.sqrt(np.clip(M, 0, None))
        fig, ax = plt.subplots(figsize=(11.6, 10.4), layout="constrained")
        im = ax.imshow(np.ma.masked_invalid(S), cmap=cmap, vmin=0, vmax=np.nanmax(S))
        for i in range(len(order)):
            for j in range(len(order)):
                e = M[i, j]
                if np.isnan(e):
                    continue
                s = f"{e:.2f}" if e < 1 else f"{e:.1f}" if e < 10 else f"{e:.0f}"
                ax.text(j, i, s, ha="center", va="center", fontsize=5.6, color="white" if S[i, j] < 0.55 * np.nanmax(S) else "black")
        lab = [f"{names[k]} (n={len(G[c][names[k]])})" for k in order]
        ax.set_xticks(range(len(order)), lab, rotation=90, fontsize=7.2)
        ax.set_yticks(range(len(order)), lab, fontsize=7.2)
        for tl in list(ax.get_xticklabels()) + list(ax.get_yticklabels()):
            gen_label = tl.get_text().startswith("generated")
            tl.set_color("#7a4fc4" if gen_label else INK)
            tl.set_fontweight("bold" if gen_label else "normal")
        ax.tick_params(length=0)
        cb = fig.colorbar(im, ax=ax, shrink=0.55, pad=0.01)
        cb.set_label("square root of the energy distance (colour only; the numbers in the cells are the energy)", fontsize=PS.FS_LABEL - 2)
        ax.set_title(f"Energy distance between all groups, {title[c]}; generated groups in purple"
                     + ("; real gCAP, aCAP, VEC, Peri: test cells only" if HELDOUT else ""), fontsize=PS.FS_SUPTITLE - 1, color=INK, loc="left")
        PS.save(fig, OUT_DIR / f"Figure_5-S1_matrix_{c}.png")
        PS.save(fig, OUT_DIR / f"Figure_5-S1_matrix_{c}.pdf")
        plt.close(fig)
        print(f"-> Figure_5-S1_matrix_{c}")
        d = df[df.condition == c]
        for g in [x for x in names if x.startswith("generated")]:
            m = d[(d.group_a == g) | (d.group_b == g)].copy()
            m["other"] = np.where(m.group_a == g, m.group_b, m.group_a)
            print(f"  {c:3s} {g:18s} nearest: " + ", ".join(f"{o} {e:.2f}" for o, e in m.sort_values("energy")[["other", "energy"]].head(5).itertuples(index=False)))


# (label, source, condition) of the prompts in all_rep300_results.jsonl, treatment "none" in all of them; then the study of
# rodent_camerapr.py and its condition that hold the measured cells of the same group (None: model only)
GEN_SETS = {
    "HO": [("rat HO, P14", "rat", "HO", "rat_azithromycin", "HO"),
           ("rat taurine H, P10", "taurine_GSE294892", "H", "rat_taurine", "H"),
           ("mouse HMGB1 BPD saline, P14", "HMGB1_GSE181497", "BPD_saline", "mouse_HMGB1", "BPD_saline"),
           ("mouse antibiotics HYP, P8", "antibiotics_GSE276396", "HYP", "mouse_antibiotics", "HYP")],
    "control": [("rat RA, P14", "rat", "RA", None, None), ("rat taurine N, P10", "taurine_GSE294892", "N", None, None),
                ("mouse HMGB1 control, P14", "HMGB1_GSE181497", "control_saline", None, None),
                ("mouse antiHH IgG, P6", "antiHH_GSE207061", "IgG", None, None),
                ("mouse antibiotics NORM, P8", "antibiotics_GSE276396", "NORM", None, None),
                ("mouse amiloride WT, P0.5", "amiloride_GSE337641", "P0_WT", None, None),
                ("mouse amiloride WT, P4", "amiloride_GSE337641", "P4_WT", None, None)],
}
CT_ORDER = ("gCap", "aCap", "VEC", "Pericyte")


def build_s1_generated_groups() -> None:
    """Energy distance (the one of build_s1_energy, 2*mean(P-R) - mean(R-R') - mean(P-P')) between the groups of a set: the
    model's generated groups (300 cells of one prompt: cell type x source x condition) and, where GEN_SETS names a study, the
    measured cells of the same group (cell sentences as in real_aec_groups): how far the output for one prompt lies from the
    output for another and from the measured cells, within the rat, between rat and mouse, between cell types.
    The calibration of the rat h5ad is used for every group (one rank-to-expression map for all of them)."""
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import rodent_camerapr as RC
    D = _calibrated_decide()
    wanted = {(s, c) for sets in GEN_SETS.values() for _, s, c, *_ in sets}
    real_sources = {}

    def sentence(row, genes):
        nz = np.flatnonzero(row > 0)
        return [genes[i] for i in nz[np.argsort(-row[nz], kind="stable")][:K]]

    rep = {}
    for line in open(RC.RegistrySource.REP300):
        r = json.loads(line)
        if r["direction"] == "fwd" and (r["source"], r["condition"]) in wanted:
            rep.setdefault((r["source"], r["condition"], RC.CT_OF[r["cell_type"]]), []).append(r["pred"].strip().split())
    for name, sets in GEN_SETS.items():
        groups = {f"model {label} | {ct}": rep[(s, c, ct)] for label, s, c, *_ in sets for ct in CT_ORDER if (s, c, ct) in rep}
        for label, _, _, study, real_cond in sets:
            if study is None:
                continue
            if study not in real_sources:
                real_sources[study] = RC.build_study(study, ["GO_BP"]).source
            for ct in CT_ORDER:
                M0 = real_sources[study].real(ct, real_cond)
                if M0 is not None and M0.shape[0] >= 5:
                    groups[f"real {label} | {ct}"] = [sentence(row, real_sources[study].genes) for row in M0]
        names = list(groups)
        n = len(names)
        M, rows = np.full((n, n), np.nan), []
        for i in range(n):
            for j in range(i + 1, n):
                k = ("Rattus", "pair", name)
                e = _energy_parts(D, {k: [{"gt": x} for x in groups[names[i]]]}, {k: groups[names[j]]}, [k], "Rattus")[3]
                M[i, j] = M[j, i] = e
                rows.append({"set": name, "group_a": names[i], "group_b": names[j], "n_a": len(groups[names[i]]),
                             "n_b": len(groups[names[j]]), "energy": e})
        pd.DataFrame(rows).to_csv(OUT_DIR / f"Figure_generated_groups_energy_{name}.csv", index=False)
        for i, a in enumerate(names):
            near = sorted((M[i, j], names[j]) for j in range(n) if j != i)[:3]
            print(f"  [{name}] {a:42s} nearest: " + "; ".join(f"{b} {e:.2f}" for e, b in near))

        PS.apply()
        size = 0.55 * n + 3.0
        fig, ax = plt.subplots(figsize=(size, size * 0.92), layout="constrained")
        im = ax.imshow(M, cmap="viridis")
        for i in range(n):
            for j in range(n):
                if i != j:
                    ax.text(j, i, f"{M[i, j]:.1f}" if M[i, j] >= 10 else f"{M[i, j]:.2f}", ha="center", va="center",
                            fontsize=5.2 if n > 12 else 7, color="white" if M[i, j] < np.nanmax(M) * 0.6 else "black")
        ax.set_xticks(range(n), names, rotation=90, fontsize=5.5 if n > 12 else 7.5)
        ax.set_yticks(range(n), names, fontsize=5.5 if n > 12 else 7.5)
        fig.colorbar(im, ax=ax, shrink=0.6, label="Energy distance (smaller = closer)")
        ax.set_title(f"Model-generated (300 cells per prompt) and measured groups ({name}, no treatment): energy distance",
                     fontsize=PS.FS_TITLE - 0.5, color=INK, loc="left")
        PS.save(fig, OUT_DIR / f"Figure_generated_groups_energy_{name}.png")
        PS.save(fig, OUT_DIR / f"Figure_generated_groups_energy_{name}.pdf")
        plt.close(fig)
        print(f"-> Figure_generated_groups_energy_{name}")


def build_s1_energy() -> None:
    D = _calibrated_decide()
    D.CT_MAP["arterial endothelial cell"] = "AEC"
    g = real_aec_groups()
    gen = {k: [c["pred"] for c in v] for k, v in g.items()}
    for path in MODEL_JSONL:
        for key, cells in D.energy_groups(path).items():
            gen[key] = [c["pred"] for c in cells]
    states = [("Rattus", "RA", "Rat AEC, room air"), ("Rattus", "HO", "Rat AEC, hyperoxia"),
              ("Rattus", "AZI", "Rat AEC, hyperoxia + azithromycin")]
    rows, panels = [], []
    for sp, cond, label in states:
        keys = [(sp, ct, cond) for ct in CTS if len(g.get((sp, ct, cond), [])) >= 5]
        for ct_label, ks in [(k[1], [k]) for k in keys] + [("pooled", keys)]:
            rr, cross, pp, e = _energy_parts(D, g, gen, ks, sp)
            n, n_gen = sum(len(g[k]) for k in ks), sum(len(gen[k]) for k in ks)
            rows.append({"species": sp, "condition": cond, "state": label, "cell_type": ct_label, "n_cells": n,
                         "n_generated": n_gen, "energy": e, "mean_measured_measured": rr.mean(),
                         "mean_generated_measured": cross.mean(), "mean_generated_generated": pp.mean()})
            if ct_label == "AEC":
                panels.append((label, n, n_gen, rr, cross, pp, e))
            print(f"  {sp} {label:34s} {ct_label:8s} n={n:4d} generated={n_gen:4d} energy={e:.3f}")
    pd.DataFrame(rows).to_csv(OUT_DIR / "Figure_5-S1_energy.csv", index=False)

    PS.apply()
    fig, axes = plt.subplots(1, 3, figsize=(PS.FIG_W, 3.2), layout="constrained", sharey=True, squeeze=False)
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
    for ax in axes[-1]:
        ax.set_xlabel("Pairwise distance", fontsize=PS.FS_LABEL - 0.5)
    for ax in axes[:, 0]:
        ax.set_ylabel("Cumulative fraction of pairs", fontsize=PS.FS_LABEL - 0.5)
    h, lab = axes[0, 0].get_legend_handles_labels()
    fig.legend(h, lab, loc="outside lower center", ncol=3, frameon=False, fontsize=PS.FS_LEGEND)
    fig.suptitle("Arterial endothelial cells: distances behind the energy distance", fontsize=PS.FS_SUPTITLE)
    PS.save(fig, OUT_DIR / "Figure_5-S1_energy.png")
    PS.save(fig, OUT_DIR / "Figure_5-S1_energy.pdf")
    plt.close(fig)
    print("-> Figure_5-S1_energy")
    build_s1_overlap(D, g, gen)


def main() -> None:
    assert OUT_DIR.is_dir() and not any(OUT_DIR.iterdir()), f"{OUT_DIR} must exist and be empty"
    assert not DRAW.exists(), f"{DRAW} exists"
    (build_s1_trained() if TRAINED else build_s1_vs_types() if VS_TYPES else
     build_s1_matrix() if MATRIX else build_s1_generated_groups() if GEN_GROUPS else build_s1_aec_references() if AEC_REFS else build_s1_energy())


if __name__ == "__main__":
    main()
