"""Draft replacement for Figure 5-S1: the energy distances between generated and measured cells as dots, one panel per cell
type, nine states in rows. Drawn from the table the figure run saved (Figure_5-S1_energy.csv); nothing is recomputed.

Copy of results/2026-12-10_energy_dotplot/scripts/energy_dotplot.py with a fifth panel, arterial endothelial cells (AEC): rat
states only, AEC is not in the model's training data. The diff to the original is energy_dotplot_aec_edits.diff.

usage: MPLCONFIGDIR=<writable dir> python3 -I -B energy_dotplot_aec.py RECORDS_DIR ENERGY_CSV AEC_CSV OUT_STEM
"""
from __future__ import annotations

import hashlib
import sys
from datetime import datetime
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

STAMP = datetime.now().strftime("%Y-%m-%d_%H%M")
TYPES = {"gCap": ("gCap", "#2a78d6"), "aCap": ("aCap", "#eb6834"), "VEC": ("Venous EC", "#1baf7a"),
         "Pericyte": ("Pericytes", "#eda100"), "AEC": ("Arterial EC", "#7a4fc4")}  # colours of cells_vs_overlap; AEC is new
GROUPS = (("Rat", (("Rat, room air", "Room air"), ("Rat, hyperoxia", "Hyperoxia"),
                   ("Rat, hyperoxia + azithromycin", "Hyperoxia + azithromycin"))),
          ("Human, control", (("Human, fetal lung GW24", "Fetal lung, 24 weeks"),
                              ("Human, term-born day 7", "Term-born, day 7"),
                              ("Human, term-born day 20", "Term-born, day 20"))),
          ("Human, disease", (("Human, acute preterm injury wk 26", "Acute preterm injury, 26 weeks"),
                              ("Human, BPD 7 months", "BPD, 7 months"),
                              ("Human, BPD-PH 7 months", "BPD-PH, 7 months"))))
INK, MUTED, GRID = "#1a1a19", "#6f6e69", "#e6e5e0"


def sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def rows():
    """(y, state in the table, label) top to bottom, and the heading position of each group."""
    y, out, heads = 0.0, [], []
    for group, states in GROUPS:
        heads.append((y, group))
        y += 0.8
        for state, label in states:
            out.append((y, state, label))
            y += 1.0
        y += 0.15
    return out, heads, y


def draw(t: pd.DataFrame, stem: Path) -> None:
    plt.rcParams.update({"font.family": "Arial", "font.size": 8.5, "pdf.fonttype": 42})
    layout, heads, bottom = rows()
    top = 1.55 * max(t["energy"])
    fig, axes = plt.subplots(1, 5, figsize=(11.6, 4.9), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.18, right=0.99, top=0.82, bottom=0.17, wspace=0.07)
    for ax, (ct, (name, colour)) in zip(axes, TYPES.items()):
        d = t[t["cell_type"] == ct].set_index("state")
        for y, state, _ in layout:
            if state not in d.index:  # AEC has the rat states only
                continue
            e, n = float(d.loc[state, "energy"]), int(d.loc[state, "n_cells"])
            ax.plot([0, e], [y, y], color=colour, lw=1.4, solid_capstyle="butt")
            ax.plot(e, y, "o", color=colour, ms=6.5, clip_on=False, zorder=3)
            ax.annotate(f"{e:.2f}", (e, y), xytext=(6, 0), textcoords="offset points", va="center", fontsize=8,
                        color=INK)
            ax.annotate(f"n={n}", (e, y), xytext=(29, 0), textcoords="offset points", va="center", fontsize=7.2,
                        color=MUTED)
        ax.set_title(name, fontsize=10, color=INK, fontweight="bold", loc="left", pad=6)
        ax.set_xlim(0, top)
        ax.set_xticks([0, 2, 4, 6])
        ax.grid(True, axis="x", color=GRID, lw=0.7)
        ax.set_axisbelow(True)
        for side in ("top", "right", "bottom"):
            ax.spines[side].set_visible(False)
        ax.spines["left"].set_color("#b5b4ae")
        ax.tick_params(length=0, colors=MUTED, labelsize=8)
    axes[0].set_ylim(bottom - 0.4, -0.45)
    axes[0].set_yticks([y for y, _, _ in layout], [label for _, _, label in layout])
    axes[0].tick_params(axis="y", colors=INK, labelsize=8.5)
    for y, group in heads:
        axes[0].text(-0.015, y, group, transform=axes[0].get_yaxis_transform(), ha="right", va="center", fontsize=8.5,
                     fontweight="bold", color=INK)
    fig.text(0.012, 0.955, "Distance between model-generated and measured cells (rodent_drugs_full)", fontsize=12, fontweight="bold",
             color=INK)
    fig.text(0.012, 0.905, "Energy distance; smaller = closer. n (grey): measured cells compared (held-out test set; AEC: all measured AEC cells).",
             fontsize=8.5, color=MUTED)
    fig.text(0.585, 0.075, "Energy distance", ha="center", fontsize=9, color=INK)
    fig.text(0.012, 0.02, "Generated cells: 300 per prompt (rat states and human disease); one per measured cell (human "
                          "controls). AEC is not in the training data.", fontsize=7.5, color=MUTED)
    fig.savefig(stem.with_suffix(".png"), dpi=300)
    fig.savefig(stem.with_suffix(".pdf"))
    plt.close(fig)


def main(argv: list[str]) -> None:
    if len(argv) != 4:
        raise SystemExit(__doc__)
    records, csv, aec_csv, stem = (Path(p).resolve() for p in argv)
    rec = records / f"{STAMP}_energy-точечно-с-AEC.md"
    if rec.exists():
        raise SystemExit(f"{rec} exists")
    aec = pd.read_csv(aec_csv)
    aec["state"] = aec["state"].str.replace("Rat AEC", "Rat")  # build_figures_energy_aec.py names the states "Rat AEC, ..."
    t = pd.concat([pd.read_csv(csv), aec])
    t = t[t["cell_type"].isin(TYPES)]
    states = [s for _, group in GROUPS for s, _ in group]
    assert len(t) == (len(TYPES) - 1) * len(states) + 3 and set(t["state"]) == set(states)
    draw(t, stem)
    me = Path(__file__).resolve()
    L = ["---", f"метка: {STAMP}", "теги: [c2s, рукопись, energy-distance, рисунок]", "---", "",
         f"# {STAMP} Figure 5-S1 точками, модель rodent_drugs_full: четыре типа клеток и AEC", "",
         f"- скрипт: `{me}`, sha256 `{sha256(me)}` (папка results не в git)",
         f"- вход: `{csv}` sha256 `{sha256(csv)}`; ничего не пересчитывалось",
         f"- вход, AEC: `{aec_csv}` sha256 `{sha256(aec_csv)}`",
         f"- выход: `{stem.with_suffix('.png')}` sha256 `{sha256(stem.with_suffix('.png'))}`",
         f"- выход: `{stem.with_suffix('.pdf')}` sha256 `{sha256(stem.with_suffix('.pdf'))}`",
         "- рисунок в рукописи не менялся", "", "## Что видно", ""]
    rec.write_text("\n".join(L) + "\n")
    print(f"record: {rec}")


if __name__ == "__main__":
    main(sys.argv[1:])
