# cameraPR по крысам и мышам, по пути рукописи

Один скрипт `scripts/rodent_camerapr.py` (классы) повторяет логику человеческого cameraPR рукописи для крысиных и мышиных исследований. Сделан 2026-12-15.

## Где что лежит

- `scripts/`: весь код, которым считались числа: `rodent_camerapr.py` (cameraPR), `build_gene_sets.py` (библиотеки), `overlap_real_vs_model.py`, `spearman_controls_vs_halves.py`, `build_figures_energy_aec.py` (энергетическая дистанция AEC), `write_lab_record.py` (автозаметка).
- `aec/`: только то, что готовит данные AEC: таблица спасённых генов (копии готовых скриптов с диффами) и процессы авторов рис. 6-S5.
- Результаты в git не лежат: `retrain_v2/results/<метка>_rodent_camerapr/` (ссылка `results/последний`); путь и хеши файлов каждого прогона в записи `lab/2_сбор/<метка>_rodent_camerapr.md`.

## Какой путь считается путём рукописи

Проверено по коду 2026-12-15: `analyses/2026-11-23_manuscript_figures_model300/scripts/build_figures.py` берёт таблицы `human/camerapr/<cond>_limma_sets.csv`; их пишет `run_violins.sh` через `violins_only.py`, а тот вызывает `ablation_rescue_pipeline.py`, `ablation_export_for_limma.py` и `ablation_limma_sets.py` из `c2s-puma-std/grid/tree/retrain_v2/analysis/real_counts_suite_ortho/human_panel_variants/`.

`camerapr_azi_noazi.py` (c2s-puma-repro, 2026-11-20) и скрипты 2026-11-30 / 2026-12-01 на его основе (`rat_camerapr_sets.py`, `rat_real_vs_model.py`, `rat_go_camerapr_halves.py`) — другой, старый путь. Он сравнивает клетки модели с препаратом с клетками модели без препарата; в рукописной схеме такого сравнения нет. Здесь он не используется.

## Логика (как в человеческом анализе)

На каждый тип клеток:

- **Матрицы.** Реальные контроль и болезнь обрезаны до top-K (K = 2000, `common_real.truncate_topk`). Клетки модели: генерации условия с препаратом, экспрессия восстанавливается по рангам (`rank_expr_model`: калибровка и `reconstruct_batch`), они уже обрезаны до K.
- **Набор генов.** Гены с `(pct_ctrl >= 0.1 | pct_dis >= 0.1) & (pct_ctrl >= 0.1 | pct_drug >= 0.1)`. pct считается по полным реальным матрицам и по восстановленной матрице модели.
- **Половины.** Терм делится по знаку log2FC болезни против контроля (top-K, округление до 4 знаков): `@@dn` при < −0.25, `@@up` при > +0.25. Половина остаётся при ≥ 2 генов.
- **Статистика.** На ген `log2(mean(expm1(test)) + 1) − log2(mean(expm1(ref)) + 1)`, матрицы через float32. `limma::cameraPR(use.ranks = TRUE, inter.gene.cor = 0.01)` на каждый терм. FDR Бенджамини–Хохберга по термам внутри ветки и типа клеток.
- **Ветки.**
  - `disease`: контроль → реальная болезнь, целые термы (≥ 2 гена).
  - `drug`: реальная болезнь → клетки модели с препаратом, половины. Это ветка «azi» рукописи.
  - `real_drug`: реальная болезнь → реальные клетки с препаратом, половины. В человеческом анализе реального препарата нет, ветка добавлена как реальный аналог.
- **Порог клеток модели.** Не меньше 3 (`MIN_AZI_CELLS` скрипта экспорта).
- **Не считается.** `camera` и `fry` из `ablation_limma_sets.py`.
- **Параллель.** Термы одного теста независимы, их режет на куски по 1500, каждый кусок идёт отдельным процессом (свой R, один поток BLAS), FDR считается после слияния. `--workers N`.

Константы (`MIN_PCT`, `HALF_LOGFC`, `MIN_SET`, `MIN_SET_HALF`, `FIXED_RHO`, `MIN_DRUG_CELLS`) взяты из скриптов дерева, источники в комментариях `rodent_camerapr.py`.

## Библиотеки наборов генов

`scripts/build_gene_sets.py` пишет `gene_sets/<rat|mouse>/<LIB>.json` (`{терм: [символы]}`, символы своего вида; в git `gene_sets/` не лежит). Термы всех библиотек сливаются под именами `<LIB>__<терм>`, как человеческий анализ сливает библиотеки Enrichr.

| библиотека | крыса, термов | мышь, термов | источник |
|---|---|---|---|
| GO_BP | 15100 | 15169 | org.Rn.eg.db / org.Mm.eg.db, GOALL, BP |
| KEGG | 369 | 303 | крыса: rest.kegg.jp (rno); мышь: Enrichr `KEGG_2019_Mouse` |
| Reactome | 1819 | 1842 | `NCBI2Reactome_All_Levels.txt`, Entrez → символ через org.*.eg.db |
| WikiPathways | 128 | 188 | крыса: gmt Rattus norvegicus (data.wikipathways.org); мышь: Enrichr `WikiPathways_2024_Mouse` |

MSigDB Hallmark не включён: родного источника для крысы и мыши не нашли (Enrichr даёт только человеческий).

Своя библиотека: положить `gene_sets/<вид>/<ИМЯ>.json` и запустить с `--libs <ИМЯ>`. Так подключены процессы авторов рис. 6-S5 для AEC: `aec/make_authors_process_library.py` делает `Authors_6S5.json` из `aec/fig6S5_AEC_labelled_genes.csv` (27 генов, 8 процессов, перепечатано с фото рисунка 2026-12-15).

## Исследования (STUDY)

| STUDY | клетки реальные | клетки модели |
|---|---|---|
| `aec` | `rat.ho.azi.integrated.h5ad`, `cell_type_lab_fine == AEC` (311: RA 122, HO 111, AZI 78) | 300 генераций на условие RA / HO / AZI, `results/2026-12-14_1540_aec_rep300_mlx` |
| `mouse_amiloride_P0` | `amiloride_GSE337641.h5ad`, P0_WT / P0_KO / P0_KO_Amil | 300 генераций на промпт |
| `mouse_HMGB1` | `HMGB1_GSE181497.h5ad`, control_saline / BPD_saline / BPD_HMGB1 | то же |
| `mouse_antibiotics` | `antibiotics_GSE276396.h5ad`, NORM / HYP / HYP_AB | то же; промпты есть только у Pericyte |
| `rat_taurine` | `taurine_GSE294892.h5ad`, N / H / H_taurine | то же |
| `rat_azithromycin` | `rat.ho.azi.integrated.h5ad`, RA / HO / AZI | то же |

h5ad мышиных и таурина лежат в `retrain_v2/foxf1_datasets/_std/`. 300 генераций для не-AEC исследований берутся из `results/2026-12-09_rep300_model_compare/inputs/2026-11-19_1543_rodent_drugs_full/inference_bfloat16_rep/all_rep300_results.jsonl` (модель `rodent_drugs_full`, bf16, seed 1, N = 300, 160 промптов; записи несут поля `source`, `condition`, `cell_type`).

Типы клеток: AEC; для остальных gCap, aCap, Pericyte, VEC. Пропускаются типы без клеток модели с препаратом или с одной реальной клеткой болезни (HMGB1 VEC; антибиотики gCap, aCap, VEC). Anti-Hedgehog не считается: в нём нет болезни.

## Запуск

```
python3 scripts/build_gene_sets.py                      # один раз, нужна сеть и R
python3 scripts/rodent_camerapr.py STUDY OUT_DIR --workers 12 [--libs GO_BP,KEGG,Reactome,WikiPathways]
```

`OUT_DIR` не должен существовать (скрипт падает, а не перезаписывает). В `OUT_DIR`: `camerapr_<STUDY>.csv.gz` (все тесты), `summary_<STUDY>.csv` (по типу клеток и ветке: число генов, термов, клеток, значимых, к контролю / от контроля), `summary_by_library_<STUDY>.csv`, `cells_<STUDY>.csv`, `run_<STUDY>.json` (параметры, калибровка, sha256 скрипта).

Дальше по выходам:

- `scripts/overlap_real_vs_model.py RUN_DIR OUT_CSV`: пересечение значимых половин (FDR < 0.05) в ветках `drug` и `real_drug`.
- `scripts/spearman_controls_vs_halves.py RUN_DIR OUT_DIR`: ρ Спирмена между числом реальных контрольных клеток и числом значимых половин ветки `drug`; p из `scipy.stats.spearmanr` (в Boslaugh формулы значимости для ρ нет).
- `scripts/build_figures_energy_aec.py RUN_DIR RA.jsonl HO.jsonl AZI.jsonl`: энергетическая дистанция рис. 5-S1 для AEC. Полная копия `analyses/2026-11-23_manuscript_figures_model300/scripts/build_figures.py`, правки в `build_figures_energy_aec_edits.diff` рядом: тип клеток AEC, три крысиные группы, одна строка панелей, в `main()` только 5-S1. Энергия и расстояния считает код рукописи без изменений. Реальных клеток AEC нет в тестовом файле сборки, поэтому их предложения скрипт строит сам из h5ad (функция `real_aec_groups`: экспрессированные гены по log1p CP10k, top K). Сгенерированные клетки: три файла `Rat_<RA|HO|AZI>_results.jsonl` (`results/2026-12-15_aec_ready/inputs/rat300`, 300 на условие, символы как в h5ad). В `RUN_DIR` должна быть пустая папка `figures/`; выход `figures/Figure_5-S1_energy.{csv,png,pdf}`. Тем же запуском рисует `Figure_5-S1_overlap_AEC.png`: реальные и сгенерированные клетки AEC на одном базисе PCA (рассеяние PC1–PC2 и распределения по PC1) и пишет `Figure_5-S1_overlap_energies.csv`, энергии для сравнения: реальные группы между собой, сгенерированные между собой, реальные RA на чётные и нечётные клетки. С флагом `--trained` (вместо трёх jsonl AEC: `RUN_DIR --trained rat.jsonl`) считает то же самое для обученных типов крысы: реальные клетки — отложенные тестовые (как в рис. 5-S1 рукописи), сгенерированные — `rat.jsonl` (300 на промпт); на каждый тип `Figure_5-S1_overlap_<тип>.png` и `Figure_5-S1_overlap_energies_<тип>.csv`. С флагом `--vs-types` (`RUN_DIR --vs-types RA.jsonl HO.jsonl AZI.jsonl`) считает энергию между сгенерированными клетками AEC и реальными клетками каждого другого типа крысы из h5ad (`cell_type_lab_fine`, все 22 типа, то же условие RA/HO/AZI): `Figure_5-S1_energy_aec_vs_types.csv` и `.png`. С флагом `--generated-groups` (`RUN_DIR --generated-groups`, без jsonl) считает энергию между собственными сгенерированными группами модели (300 клеток на промпт, `all_rep300_results.jsonl`): крыса и мышь, gCap / aCap / VEC / перициты, гипероксия без лечения (`HO`, рядом реальные клетки тех же групп) и контроль без лечения (`control`, только модель); `Figure_generated_groups_energy_<набор>.csv` и `.png`. С флагом `--aec-references` (`RUN_DIR --aec-references RA.jsonl HO.jsonl AZI.jsonl`) считает для AEC опорные энергии: реальные AEC против реальных клеток каждого другого типа, сгенерированные AEC против тех же реальных клеток, сгенерированные AEC против сгенерированных gCap / aCap / VEC / перицитов, реальные AEC (чётные против нечётных клеток): `Figure_5-S1_aec_references.csv` и `.png`. С флагом `--matrix` (`RUN_DIR --matrix RA.jsonl HO.jsonl AZI.jsonl`) считает энергию между всеми парами групп для каждого условия: реальные клетки 22 типов крысы, сгенерированные AEC и сгенерированные gCap / aCap / VEC / перициты (по 300 клеток), 351 пара на условие, параллельно в 8 процессах. Рисует тепловую карту на условие (порядок групп по кластеризации корня из энергии в гипероксии): `Figure_5-S1_matrix_<RA|HO|AZI>.png`, таблица пар `Figure_5-S1_matrix.csv`. Флаг `--heldout` (вместе с `--matrix`): реальные клетки gCAP, aCAP, VEC, Peri берутся только из тестовой части сборки (`cell_split_registry.csv`); без него берутся все клетки h5ad этих типов, из них около 85% — обучающие.
- `scripts/energy_dotplot_aec.py RECORDS_DIR ENERGY_CSV AEC_CSV OUT_STEM`: рисунок «точками» (черновик Figure 5-S1 из `results/2026-12-10_energy_dotplot/scripts/energy_dotplot.py`) с пятой колонкой, AEC. Полная копия того скрипта, правки в `energy_dotplot_aec_edits.diff`. `ENERGY_CSV` — таблица энергии модели `rodent_drugs_full` для четырёх типов (`results/2026-12-09_rep300_model_compare/manuscript_figures/2026-11-19_1543_rodent_drugs_full/figures/Figure_5-S1_energy.csv`), `AEC_CSV` — выход `build_figures_energy_aec.py`. Скрипт сам пишет запись в `RECORDS_DIR` (журнал 2).
- `scripts/write_lab_record.py`: пишет запись прогона в журнал 2 (`lab/2_сбор/` в Obsidian) по выходам прогона.

## AEC: таблица спасённых генов и скрипки

Папка `aec/`: копии готовых скриптов с точечными правками, диффы к оригиналам лежат рядом (`*_edits.diff`, `tree_edits.diff`).

- `findmarkers_rescue.R` + `compare_rescue.py`: правило спасения авторов (`FindMarkers` HO и AZI против RA, `min.pct` 0.1, `|log2FC_HO| > 0.25`, `recovery_ratio < 0.9`) на экспорте счётчиков h5ad; сверка с таблицей порта `rescue_port.py`.
- `make_xlsx_from_findmarkers.py`: `AEC rescue gene.xlsx` в колонках таблиц авторов (у авторов листа для AEC нет).
- `make_inputs.py`, `run_violins.sh`: вход и запуск готовых скрипок рукописи (`rat_panel_variants/build_all_panel_variants.py`) для AEC; `tree_edits.diff` — правки копии дерева `c2s-puma-std/grid/tree`.

## Что не проверено / ограничения

- Число клеток по группам в `cells_<STUDY>.csv`.
- У мышиных Pericyte амилорида в реальных группах 14 контрольных и 17 клеток болезни.
- Ветка `drug` сравнивает клетки модели с реальными клетками болезни; сравнения клеток модели с препаратом и без препарата в рукописной схеме нет и здесь не считается.
- Процессы авторов 6-S5 прочитаны с фото вручную; перепечатка проверена только против рисунка 6-S6 (VEC) на совпадение с прежней перепечаткой.
