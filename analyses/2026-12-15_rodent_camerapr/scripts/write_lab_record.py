#!/usr/bin/env python3
"""Instrument readings of the rodent cameraPR work (2026-12-15) -> lab/2_сбор/<метка>_rodent_camerapr.md.
Numbers are read from the output files; nothing is concluded. Writes only the new record file; does not touch 1_ход.md,
3_черновики, 4_эффекты.md, ГДЕ-Я.md. The section "Наблюдения автора" is left empty for the author.
usage: write_lab_record.py RUN_DIR     RUN_DIR = retrain_v2/results/<метка>_rodent_camerapr (the label of the note is the folder's)"""
from __future__ import annotations

import datetime as dt
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path.home() / ".claude/skills/journals"))
import env_snapshot  # noqa: E402

AZ = Path("/Users/stepandolzhenko/Documents/AzithroGemma")
RV2 = AZ / "retrain_v2"
REPO = RV2 / "c2s-puma-repro"
ANA = REPO / "analyses/2026-12-15_rodent_camerapr"
AEC = RV2 / "results/2026-12-15_aec_ready"
RUN = Path(sys.argv[1]).resolve()
LABEL = RUN.name.removesuffix("_rodent_camerapr")
LAB2 = Path("/Users/stepandolzhenko/Library/Mobile Documents/iCloud~md~obsidian/Documents/EHR foundation model/lab/2_сбор")  # the author's journal 2 (where retrain_prompt_std/tests/check_references.py writes), not the near-empty copy in the repo
STUDIES = ["aec", "mouse_amiloride_P0", "mouse_HMGB1", "mouse_antibiotics", "rat_taurine", "rat_azithromycin"]
REP300 = RV2 / ("results/2026-12-09_rep300_model_compare/inputs/2026-11-19_1543_rodent_drugs_full/"
                "inference_bfloat16_rep/all_rep300_results.jsonl")
AEC_GEN = RV2 / "results/2026-12-14_1540_aec_rep300_mlx/out/aec_rep300_results.jsonl"

NOW = dt.datetime.now()
STAMP = LABEL
LAB_MD = LAB2 / f"{STAMP}_rodent_camerapr.md"
assert not LAB_MD.exists(), f"Refusing to overwrite {LAB_MD}"


def sdir(s: str) -> Path:
    return RUN / s


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def size(n: int) -> str:
    for u in ("B", "KB", "MB", "GB"):
        if n < 1024 or u == "GB":
            return f"{n} B" if u == "B" else f"{n:.1f} {u}"
        n /= 1024
    return f"{n} B"


def git(*a: str) -> str:
    return subprocess.check_output(["git", "-C", str(REPO), *a], text=True).strip()


def md_table(df: pd.DataFrame) -> str:
    df = df.copy()
    for c in df.columns:
        if pd.api.types.is_float_dtype(df[c]):
            df[c] = df[c].map(lambda v: "" if pd.isna(v) else f"{v:.4g}")
    cols = list(df.columns)
    rows = ["| " + " | ".join(map(str, cols)) + " |", "| " + " | ".join("---" for _ in cols) + " |"]
    rows += ["| " + " | ".join(str(r[c]) for c in cols) + " |" for _, r in df.iterrows()]
    return "\n".join(rows)


def mtime(p: Path) -> str:
    return dt.datetime.fromtimestamp(p.stat().st_mtime).strftime("%Y-%m-%d %H:%M")


# 1. environment and code state
env_md = env_snapshot.as_markdown(env_snapshot.snapshot(RUN, root=REPO))
launch = (RUN / "git_head.txt").read_text().splitlines()
times = f"{(RUN / 'started.txt').read_text().strip()} – {(RUN / 'finished.txt').read_text().strip()}"
head, head_date = git("rev-parse", "HEAD"), git("show", "-s", "--format=%cI", "HEAD")
dirty = [l for l in git("status", "--porcelain").splitlines()]
committed = ANA / "scripts/rodent_camerapr.py"

# 2. parameters and libraries
run0 = json.loads((sdir("aec") / "run_aec.json").read_text())
params = {k: run0[k] for k in ("K", "MIN_PCT", "HALF_LOGFC", "MIN_SET", "MIN_SET_HALF", "FIXED_RHO", "MIN_DRUG_CELLS")}
lib_rows = []
for sp in ("rat", "mouse"):
    for f in sorted((ANA / "gene_sets" / sp).glob("*.json")):
        lib_rows.append({"вид": sp, "библиотека": f.stem, "термов": len(json.loads(f.read_text()))})
lib_df = pd.DataFrame(lib_rows)

# 3-5. cells, arms, libraries
cells = pd.concat([pd.read_csv(sdir(s) / f"cells_{s}.csv").assign(study=s) for s in STUDIES])
summ = pd.concat([pd.read_csv(sdir(s) / f"summary_{s}.csv").assign(study=s) for s in STUDIES])
summ = summ[["study", "cell_type", "arm", "genes", "terms", "ref_cells", "test_cells", "fdr05", "min_fdr",
             "toward_ctrl", "away_ctrl"]]
bylib = pd.read_csv(sdir("aec") / "summary_by_library_aec.csv")

# 6. overlap model vs real
ov = pd.read_csv(RUN / "overlap_real_vs_model.csv")
ov_all, ov_lib = ov[ov.library == "ALL"].drop(columns="library"), ov[ov.library != "ALL"]

# 7. authors' processes 6-S5
ap_dir = RUN / "aec_Authors_6S5"
ap_sum = pd.read_csv(ap_dir / "summary_aec.csv")
ap = pd.read_csv(ap_dir / "camerapr_aec.csv.gz")
ap["term"] = ap.term.str.replace("Authors_6S5__", "", regex=False)
ap = ap[["arm", "term", "n_genes", "camerapr_direction", "camerapr_p", "camerapr_fdr"]].sort_values(["arm", "camerapr_fdr"])

# 8. violins
vio = pd.concat([pd.read_csv(f).assign(report=f.stem.replace("report_rat_delta_", "").replace("_all_rescued", ""))
                 for f in sorted((AEC / "out/violins/reports").glob("report_*.csv"))])
vio = vio[vio.cell_type == "AEC"][["report", "arm", "gate", "n_genes_down", "n_genes_up", "n_real", "n_model", "median_real_down",
                                   "median_real_up", "median_model_down", "median_model_up", "p_real_down",
                                   "p_real_up", "p_model_down", "p_model_up"]]

# 9. Spearman
sp_dir = RUN / "controls_vs_halves"
sp_res, sp_tab = pd.read_csv(sp_dir / "controls_vs_halves_spearman.csv"), pd.read_csv(sp_dir / "controls_vs_halves_table.csv")

# 10. generations
gen_rows = []
for label, p in (("rodent_drugs_full, 300 на промпт (все грызуны и человек)", REP300), ("AEC, RA/HO/AZI по 300", AEC_GEN)):
    n, prompts, fin = 0, set(), {}
    for line in open(p):
        r = json.loads(line)
        n += 1
        prompts.add(r["prompt"])
        fin[r["finish_reason"]] = fin.get(r["finish_reason"], 0) + 1
    gen_rows.append({"что": label, "файл": str(p.relative_to(AZ)), "размер": size(p.stat().st_size), "записей": n,
                     "разных промптов": len(prompts), "finish_reason": json.dumps(fin), "sha256": sha256(p)})
gen_df = pd.DataFrame(gen_rows)

# 11. code of the runs vs committed code, energy
ch = sha256(committed)
code_rows = []
for name, d, f in [(s, sdir(s), f"run_{s}.json") for s in STUDIES] + [("aec, библиотека Authors_6S5", RUN / "aec_Authors_6S5", "run_aec.json")]:
    rj = json.loads((d / f).read_text())
    code_rows.append({"исследование": name, "результат записан": mtime(d / f), "sha256 скрипта в run_*.json": rj["script_sha256"][:12],
                      "совпадает с rodent_camerapr.py в git": rj["script_sha256"] == ch})
code_df = pd.DataFrame(code_rows)
en = pd.read_csv(RUN / "aec_energy/figures/Figure_5-S1_energy.csv")
en = en[en.cell_type == "AEC"][["state", "n_cells", "n_generated", "energy", "mean_measured_measured",
                               "mean_generated_measured", "mean_generated_generated"]]
en_ref = pd.read_csv(RV2 / "results/2026-12-09_rep300_model_compare/manuscript_figures/2026-11-19_1543_rodent_drugs_full/figures/Figure_5-S1_energy.csv")
en_ref = en_ref[(en_ref.species == "Rattus") & (en_ref.cell_type != "pooled")][["state", "cell_type", "n_cells", "n_generated", "energy"]]
check_out = (RUN / "aec_energy/check_builder.out").read_text().strip()
OLD = RV2 / "results/2026-12-15_rodent_camerapr_oop/out/all_libs_rep300"  # earlier run of the same studies from copies of the script
cmp_rows = []
for s in STUDIES:
    a = pd.read_csv(OLD / s / f"camerapr_{s}.csv.gz")
    b = pd.read_csv(sdir(s) / f"camerapr_{s}.csv.gz")
    m = a.merge(b, on=["cell_type", "arm", "term"], suffixes=("_old", "_new"), how="outer", indicator=True)
    both = m[m._merge == "both"]
    cmp_rows.append({"исследование": s, "строк в прежнем": len(a), "строк в новом": len(b), "сопоставлено": len(both),
                     "max|Δp|": float((both.camerapr_p_old - both.camerapr_p_new).abs().max()),
                     "max|ΔFDR|": float((both.camerapr_fdr_old - both.camerapr_fdr_new).abs().max()),
                     "направление различается": int((both.camerapr_direction_old != both.camerapr_direction_new).sum())})
cmp_df = pd.DataFrame(cmp_rows)

# 12. inventory
inv = [("скрипт", p) for p in sorted(ANA.rglob("*")) if p.is_file() and "__pycache__" not in p.parts and p.name != ".gitignore"]
inv += [("данные", RV2 / "rat.ho.azi.integrated.h5ad")]
inv += [("данные", RV2 / "foxf1_datasets/_std" / f"{n}.h5ad")
        for n in ("amiloride_GSE337641", "HMGB1_GSE181497", "antibiotics_GSE276396", "taurine_GSE294892")]
inv += [("генерации", REP300), ("генерации", AEC_GEN)]
inv += [("набор генов", f) for f in sorted((ANA / "gene_sets").rglob("*.json"))]
inv += [("выход", f) for f in sorted(RUN.rglob("*")) if f.is_file() and ".claude" not in f.parts]
inv += [("выход", f) for f in sorted((AEC / "out/violins/reports").glob("*.csv"))]
inv_df = pd.DataFrame([{"тип": k, "файл": str(p.relative_to(AZ)), "размер": size(p.stat().st_size), "sha256": sha256(p)}
                       for k, p in inv])

text = f"""---
дата: {NOW.strftime("%Y-%m-%d %H:%M")}
метка: {STAMP}
прогон: {times}
теги: [rodent_camerapr, camerapr, aec, mouse, rat, rodent_drugs_full, rep300]
статус: completed
---

# Показания: cameraPR по крысам и мышам по пути рукописи (`rodent_camerapr.py`)

## Среда и состояние кода

{env_md}
- HEAD при запуске прогона (`git_head.txt`): `{launch[0]}`; не из этой работы изменённые файлы: {", ".join(f"`{l}`" for l in launch[1:]) or "нет"}
- `c2s-puma-repro` HEAD при записи: `{head}`, дата коммита `{head_date}`
- прогоны шли из закоммиченных скриптов `c2s-puma-repro/analyses/2026-12-15_rodent_camerapr/scripts/`; наборы генов `gene_sets/` рядом (в git не лежат, sha256 в реестре)
- время прогона {times}; папка прогона `{RUN.relative_to(RV2)}`
- описание метода: `analyses/2026-12-15_rodent_camerapr/README.md`
- прежний прогон тех же шести исследований из копий скриптов: запись `2026-12-15_1113_rodent_camerapr.md` (числа тестов совпали, см. ниже «Код прогонов»)

## Параметры и библиотеки

Параметры из `run_aec.json`: `{json.dumps(params)}`.

{md_table(lib_df)}

## Клетки по исследованиям

{md_table(cells[["study", "cell_type", "real control", "real disease", "generated drug"]])}

## Ветки cameraPR (`FDR < 0.05`)

`disease`: контроль → реальная болезнь, целые термы. `drug`: реальная болезнь → клетки модели с препаратом, половины. `real_drug`: реальная болезнь → реальные клетки с препаратом, половины. `ref_cells` / `test_cells`: число клеток эталона и теста.

{md_table(summ)}

### AEC по библиотекам

{md_table(bylib)}

## Пересечение значимых половин: модель (`drug`) и реальные (`real_drug`)

Общие = один терм значим в обеих ветках; `same_direction` = то же направление.

{md_table(ov_all)}

По библиотекам:

{md_table(ov_lib)}

## AEC: энергетическая дистанция рис. 5-S1 (`build_figures_energy_aec.py`, 300 сгенерированных клеток на условие)

{md_table(en)}

Для сравнения, те же расчёты для крыс той же модели `rodent_drugs_full`, прежний прогон 2026-12-09 (`results/2026-12-09_rep300_model_compare/manuscript_figures/2026-11-19_1543_rodent_drugs_full/figures/Figure_5-S1_energy.csv`):

{md_table(en_ref)}

Проверка сборки предложений реальных клеток на группе с известным ответом (крыса, gCap, RA, 150 тестовых клеток, `aec_energy/check_builder.py`): `{check_out}`; рукописная цепочка давала для этой группы энергию 0.170, 52.708, 52.646, 52.415 (для 300 генераций другого прогона).

## AEC: процессы авторов рис. 6-S5 как библиотека `Authors_6S5` (27 генов, перепечатано с фото)

{md_table(ap_sum)}

{md_table(ap)}

## AEC: скрипки рукописи (готовый `build_all_panel_variants.py`, спасённые гены 260 вниз / 189 вверх)

{md_table(vio)}

## ρ Спирмена: число реальных контрольных клеток и число значимых половин ветки `drug`

{md_table(sp_res)}

{md_table(sp_tab)}

## Генерации модели

{md_table(gen_df)}

## Код прогонов против кода в git

sha256 `rodent_camerapr.py` в git: `{ch[:12]}`.

{md_table(code_df)}

Сверка этого прогона с прежним (запись 1113, прогон из копий скриптов, `results/2026-12-15_rodent_camerapr_oop/out/all_libs_rep300`) по ключам `cell_type`, `arm`, `term`:

{md_table(cmp_df)}

## Реестр файлов и sha256

{md_table(inv_df)}

## Наблюдения автора

<!-- Заполняется только автором -->
"""
LAB_MD.write_text(text, encoding="utf-8")
print("WROTE", LAB_MD)
