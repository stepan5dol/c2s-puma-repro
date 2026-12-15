---
дата: 2026-12-15 11:24
метка: 2026-12-15_1118
прогон: 11:18:23 – 11:22:00
теги: [rodent_camerapr, camerapr, aec, mouse, rat, rodent_drugs_full, rep300]
статус: completed
---

# Показания: cameraPR по крысам и мышам по пути рукописи (`rodent_camerapr.py`)

## Среда и состояние кода

- машина: `Stepans-MacBook-Pro.local`, macOS-27.2.1-arm64-arm-64bit-Mach-O
- python 3.13.12, blas accelerate
- ускоритель: cpu ×0 (—), torch 2.12.0
- seed None, deterministic False
- зависимости: pip freeze `6452c7fe8fd2`
- коммит `6ae2ad3538ae` — дерево было грязным
- HEAD при запуске прогона (`git_head.txt`): `e256f77cdfee5b9678eff54797438d16fc167a96`; не из этой работы изменённые файлы: ` M grid/reanalysis_old/tree/retrain_v2/analysis/real_counts_suite_ortho/human_panel_variants/ablation_export_for_limma.py`, ` M grid/tree/retrain_v2/analysis/real_counts_suite_ortho/human_panel_variants/ablation_export_for_limma.py`
- `c2s-puma-repro` HEAD при записи: `6ae2ad3538aec9e4d3d44771261646c8ee8a3c0a`, дата коммита `2026-12-15T11:24:49-07:00`
- прогоны шли из закоммиченных скриптов `c2s-puma-repro/analyses/2026-12-15_rodent_camerapr/scripts/`; наборы генов `gene_sets/` рядом (в git не лежат, sha256 в реестре)
- время прогона 11:18:23 – 11:22:00; папка прогона `results/2026-12-15_1118_rodent_camerapr`
- описание метода: `analyses/2026-12-15_rodent_camerapr/README.md`
- прежний прогон тех же шести исследований из копий скриптов: запись `2026-12-15_1113_rodent_camerapr.md` (числа тестов совпали, см. ниже «Код прогонов»)

## Параметры и библиотеки

Параметры из `run_aec.json`: `{"K": 2000, "MIN_PCT": 0.1, "HALF_LOGFC": 0.25, "MIN_SET": 2, "MIN_SET_HALF": 2, "FIXED_RHO": 0.01, "MIN_DRUG_CELLS": 3}`.

| вид | библиотека | термов |
| --- | --- | --- |
| rat | Authors_6S5 | 8 |
| rat | GO_BP | 15100 |
| rat | KEGG | 369 |
| rat | Reactome | 1819 |
| rat | WikiPathways | 128 |
| mouse | GO_BP | 15169 |
| mouse | KEGG | 303 |
| mouse | Reactome | 1842 |
| mouse | WikiPathways | 188 |

## Клетки по исследованиям

| study | cell_type | real control | real disease | generated drug |
| --- | --- | --- | --- | --- |
| aec | AEC | 122 | 111 | 300 |
| mouse_amiloride_P0 | gCap | 573 | 395 | 300 |
| mouse_amiloride_P0 | aCap | 159 | 99 | 300 |
| mouse_amiloride_P0 | Pericyte | 14 | 17 | 300 |
| mouse_amiloride_P0 | VEC | 155 | 132 | 300 |
| mouse_HMGB1 | gCap | 425 | 85 | 300 |
| mouse_HMGB1 | aCap | 66 | 42 | 300 |
| mouse_HMGB1 | Pericyte | 29 | 20 | 300 |
| mouse_HMGB1 | VEC | 33 | 1 | 300 |
| mouse_antibiotics | gCap | 31 | 28 | 0 |
| mouse_antibiotics | aCap | 8 | 7 | 0 |
| mouse_antibiotics | Pericyte | 721 | 148 | 300 |
| mouse_antibiotics | VEC | 8 | 14 | 0 |
| rat_taurine | gCap | 1888 | 1370 | 300 |
| rat_taurine | aCap | 423 | 168 | 300 |
| rat_taurine | Pericyte | 502 | 365 | 300 |
| rat_taurine | VEC | 217 | 78 | 300 |
| rat_azithromycin | gCap | 1564 | 732 | 300 |
| rat_azithromycin | aCap | 417 | 95 | 300 |
| rat_azithromycin | Pericyte | 294 | 238 | 300 |
| rat_azithromycin | VEC | 168 | 139 | 300 |

## Ветки cameraPR (`FDR < 0.05`)

`disease`: контроль → реальная болезнь, целые термы. `drug`: реальная болезнь → клетки модели с препаратом, половины. `real_drug`: реальная болезнь → реальные клетки с препаратом, половины. `ref_cells` / `test_cells`: число клеток эталона и теста.

| study | cell_type | arm | genes | terms | ref_cells | test_cells | fdr05 | min_fdr | toward_ctrl | away_ctrl |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| aec | AEC | disease | 4573 | 10243 | 122 | 111 | 58 | 0.0002207 |  |  |
| aec | AEC | drug | 4573 | 10942 | 111 | 300 | 1491 | 8.18e-09 | 1484 | 7 |
| aec | AEC | real_drug | 4573 | 10942 | 111 | 78 | 586 | 0.0007011 | 584 | 2 |
| mouse_amiloride_P0 | gCap | disease | 6875 | 11685 | 573 | 395 | 0 | 0.7838 |  |  |
| mouse_amiloride_P0 | gCap | drug | 6875 | 6005 | 395 | 300 | 38 | 0.003107 | 38 | 0 |
| mouse_amiloride_P0 | gCap | real_drug | 6875 | 6005 | 395 | 195 | 1 | 0.009384 | 1 | 0 |
| mouse_amiloride_P0 | aCap | disease | 6943 | 11706 | 159 | 99 | 0 | 0.9818 |  |  |
| mouse_amiloride_P0 | aCap | drug | 6943 | 9951 | 99 | 300 | 1405 | 2.547e-09 | 1403 | 2 |
| mouse_amiloride_P0 | aCap | real_drug | 6943 | 9951 | 99 | 89 | 372 | 0.0001507 | 363 | 9 |
| mouse_amiloride_P0 | Pericyte | disease | 6830 | 11761 | 14 | 17 | 0 | 0.7602 |  |  |
| mouse_amiloride_P0 | Pericyte | drug | 6830 | 15557 | 17 | 300 | 2153 | 2.514e-10 | 2153 | 0 |
| mouse_amiloride_P0 | Pericyte | real_drug | 6830 | 15557 | 17 | 45 | 1084 | 2.33e-05 | 1080 | 4 |
| mouse_amiloride_P0 | VEC | disease | 8538 | 12513 | 155 | 132 | 2 | 0.03837 |  |  |
| mouse_amiloride_P0 | VEC | drug | 8538 | 9088 | 132 | 300 | 385 | 0.0004017 | 382 | 3 |
| mouse_amiloride_P0 | VEC | real_drug | 8538 | 9088 | 132 | 100 | 14 | 0.01056 | 14 | 0 |
| mouse_HMGB1 | gCap | disease | 6004 | 11167 | 425 | 85 | 144 | 0.0001173 |  |  |
| mouse_HMGB1 | gCap | drug | 6004 | 12706 | 85 | 300 | 2062 | 2.346e-12 | 2060 | 2 |
| mouse_HMGB1 | gCap | real_drug | 6004 | 12706 | 85 | 226 | 1996 | 1.302e-10 | 1996 | 0 |
| mouse_HMGB1 | aCap | disease | 6501 | 11415 | 66 | 42 | 39 | 9.762e-07 |  |  |
| mouse_HMGB1 | aCap | drug | 6501 | 13932 | 42 | 300 | 2196 | 5.974e-13 | 2195 | 1 |
| mouse_HMGB1 | aCap | real_drug | 6501 | 13932 | 42 | 97 | 1454 | 6.96e-10 | 1454 | 0 |
| mouse_HMGB1 | Pericyte | disease | 6901 | 11566 | 29 | 20 | 87 | 5.397e-20 |  |  |
| mouse_HMGB1 | Pericyte | drug | 6901 | 14482 | 20 | 300 | 2684 | 3.255e-11 | 2651 | 33 |
| mouse_HMGB1 | Pericyte | real_drug | 6901 | 14482 | 20 | 32 | 960 | 5.09e-07 | 932 | 28 |
| mouse_antibiotics | Pericyte | disease | 5076 | 10592 | 721 | 148 | 0 | 0.2964 |  |  |
| mouse_antibiotics | Pericyte | drug | 5076 | 8542 | 148 | 300 | 3665 | 7.77e-20 | 3665 | 0 |
| mouse_antibiotics | Pericyte | real_drug | 5076 | 8542 | 148 | 346 | 2248 | 1.503e-13 | 2227 | 21 |
| rat_taurine | gCap | disease | 6778 | 11553 | 1888 | 1370 | 417 | 9.928e-16 |  |  |
| rat_taurine | gCap | drug | 6778 | 10099 | 1370 | 300 | 845 | 3.581e-06 | 709 | 136 |
| rat_taurine | gCap | real_drug | 6778 | 10099 | 1370 | 1362 | 1540 | 4.087e-10 | 1033 | 507 |
| rat_taurine | aCap | disease | 6837 | 11549 | 423 | 168 | 357 | 1.056e-16 |  |  |
| rat_taurine | aCap | drug | 6837 | 11908 | 168 | 300 | 1091 | 1.918e-09 | 1077 | 14 |
| rat_taurine | aCap | real_drug | 6837 | 11908 | 168 | 295 | 0 | 0.3292 | 0 | 0 |
| rat_taurine | Pericyte | disease | 5505 | 10970 | 502 | 365 | 229 | 2.601e-18 |  |  |
| rat_taurine | Pericyte | drug | 5505 | 10834 | 365 | 300 | 714 | 1.763e-06 | 714 | 0 |
| rat_taurine | Pericyte | real_drug | 5505 | 10834 | 365 | 562 | 43 | 0.0004062 | 4 | 39 |
| rat_taurine | VEC | disease | 8402 | 12221 | 217 | 78 | 178 | 4.497e-17 |  |  |
| rat_taurine | VEC | drug | 8402 | 11560 | 78 | 300 | 2175 | 3.927e-15 | 2172 | 3 |
| rat_taurine | VEC | real_drug | 8402 | 11560 | 78 | 118 | 516 | 3.147e-05 | 453 | 63 |
| rat_azithromycin | gCap | disease | 4406 | 10189 | 1564 | 732 | 168 | 3.094e-14 |  |  |
| rat_azithromycin | gCap | drug | 4406 | 10473 | 732 | 300 | 0 | 0.05748 | 0 | 0 |
| rat_azithromycin | gCap | real_drug | 4406 | 10473 | 732 | 608 | 4 | 0.008649 | 0 | 4 |
| rat_azithromycin | aCap | disease | 4035 | 9879 | 417 | 95 | 39 | 2.151e-11 |  |  |
| rat_azithromycin | aCap | drug | 4035 | 11294 | 95 | 300 | 1036 | 6.185e-06 | 1036 | 0 |
| rat_azithromycin | aCap | real_drug | 4035 | 11294 | 95 | 86 | 295 | 0.001006 | 295 | 0 |
| rat_azithromycin | Pericyte | disease | 3811 | 9652 | 294 | 238 | 95 | 1.166e-15 |  |  |
| rat_azithromycin | Pericyte | drug | 3811 | 10910 | 238 | 300 | 283 | 0.0023 | 283 | 0 |
| rat_azithromycin | Pericyte | real_drug | 3811 | 10910 | 238 | 188 | 26 | 0.0287 | 26 | 0 |
| rat_azithromycin | VEC | disease | 5149 | 10711 | 168 | 139 | 35 | 2.085e-06 |  |  |
| rat_azithromycin | VEC | drug | 5149 | 10151 | 139 | 300 | 1858 | 1.234e-11 | 1856 | 2 |
| rat_azithromycin | VEC | real_drug | 5149 | 10151 | 139 | 113 | 151 | 0.01923 | 149 | 2 |

### AEC по библиотекам

| cell_type | arm | library | terms | fdr05 |
| --- | --- | --- | --- | --- |
| AEC | disease | GO_BP | 8491 | 15 |
| AEC | disease | KEGG | 352 | 5 |
| AEC | disease | Reactome | 1295 | 37 |
| AEC | disease | WikiPathways | 105 | 1 |
| AEC | drug | GO_BP | 8874 | 1329 |
| AEC | drug | KEGG | 537 | 52 |
| AEC | drug | Reactome | 1414 | 101 |
| AEC | drug | WikiPathways | 117 | 9 |
| AEC | real_drug | GO_BP | 8874 | 515 |
| AEC | real_drug | KEGG | 537 | 35 |
| AEC | real_drug | Reactome | 1414 | 34 |
| AEC | real_drug | WikiPathways | 117 | 2 |

## Пересечение значимых половин: модель (`drug`) и реальные (`real_drug`)

Общие = один терм значим в обеих ветках; `same_direction` = то же направление.

| study | cell_type | model | real | common | same_direction | pct_of_real_found_by_model | pct_of_model_found_in_real |
| --- | --- | --- | --- | --- | --- | --- | --- |
| aec | AEC | 1491 | 586 | 373 | 373 | 63.7 | 25 |
| mouse_HMGB1 | Pericyte | 2684 | 960 | 836 | 836 | 87.1 | 31.1 |
| mouse_HMGB1 | aCap | 2196 | 1454 | 1206 | 1206 | 82.9 | 54.9 |
| mouse_HMGB1 | gCap | 2062 | 1996 | 1387 | 1387 | 69.5 | 67.3 |
| mouse_amiloride_P0 | Pericyte | 2153 | 1084 | 877 | 877 | 80.9 | 40.7 |
| mouse_amiloride_P0 | VEC | 385 | 14 | 11 | 11 | 78.6 | 2.9 |
| mouse_amiloride_P0 | aCap | 1405 | 372 | 311 | 311 | 83.6 | 22.1 |
| mouse_amiloride_P0 | gCap | 38 | 1 | 1 | 1 | 100 | 2.6 |
| mouse_antibiotics | Pericyte | 3665 | 2248 | 2015 | 2015 | 89.6 | 55 |
| rat_azithromycin | Pericyte | 283 | 26 | 13 | 13 | 50 | 4.6 |
| rat_azithromycin | VEC | 1858 | 151 | 137 | 137 | 90.7 | 7.4 |
| rat_azithromycin | aCap | 1036 | 295 | 274 | 274 | 92.9 | 26.4 |
| rat_azithromycin | gCap | 0 | 4 | 0 | 0 | 0 |  |
| rat_taurine | Pericyte | 714 | 43 | 3 | 3 | 7 | 0.4 |
| rat_taurine | VEC | 2175 | 516 | 450 | 450 | 87.2 | 20.7 |
| rat_taurine | aCap | 1091 | 0 | 0 | 0 |  | 0 |
| rat_taurine | gCap | 845 | 1540 | 727 | 727 | 47.2 | 86 |

По библиотекам:

| study | cell_type | library | model | real | common | same_direction | pct_of_real_found_by_model | pct_of_model_found_in_real |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| aec | AEC | GO_BP | 1329 | 515 | 350 | 350 | 68 | 26.3 |
| aec | AEC | KEGG | 52 | 35 | 16 | 16 | 45.7 | 30.8 |
| aec | AEC | Reactome | 101 | 34 | 6 | 6 | 17.6 | 5.9 |
| aec | AEC | WikiPathways | 9 | 2 | 1 | 1 | 50 | 11.1 |
| mouse_HMGB1 | Pericyte | GO_BP | 2285 | 834 | 731 | 731 | 87.6 | 32 |
| mouse_HMGB1 | Pericyte | KEGG | 90 | 20 | 12 | 12 | 60 | 13.3 |
| mouse_HMGB1 | Pericyte | Reactome | 282 | 100 | 89 | 89 | 89 | 31.6 |
| mouse_HMGB1 | Pericyte | WikiPathways | 27 | 6 | 4 | 4 | 66.7 | 14.8 |
| mouse_HMGB1 | aCap | GO_BP | 1817 | 1206 | 1038 | 1038 | 86.1 | 57.1 |
| mouse_HMGB1 | aCap | KEGG | 68 | 57 | 33 | 33 | 57.9 | 48.5 |
| mouse_HMGB1 | aCap | Reactome | 287 | 178 | 128 | 128 | 71.9 | 44.6 |
| mouse_HMGB1 | aCap | WikiPathways | 24 | 13 | 7 | 7 | 53.8 | 29.2 |
| mouse_HMGB1 | gCap | GO_BP | 1757 | 1663 | 1208 | 1208 | 72.6 | 68.8 |
| mouse_HMGB1 | gCap | KEGG | 83 | 109 | 51 | 51 | 46.8 | 61.4 |
| mouse_HMGB1 | gCap | Reactome | 202 | 200 | 118 | 118 | 59 | 58.4 |
| mouse_HMGB1 | gCap | WikiPathways | 20 | 24 | 10 | 10 | 41.7 | 50 |
| mouse_amiloride_P0 | Pericyte | GO_BP | 1827 | 876 | 730 | 730 | 83.3 | 40 |
| mouse_amiloride_P0 | Pericyte | KEGG | 59 | 40 | 19 | 19 | 47.5 | 32.2 |
| mouse_amiloride_P0 | Pericyte | Reactome | 245 | 152 | 118 | 118 | 77.6 | 48.2 |
| mouse_amiloride_P0 | Pericyte | WikiPathways | 22 | 16 | 10 | 10 | 62.5 | 45.5 |
| mouse_amiloride_P0 | VEC | GO_BP | 347 | 9 | 7 | 7 | 77.8 | 2 |
| mouse_amiloride_P0 | VEC | KEGG | 6 | 0 | 0 | 0 |  | 0 |
| mouse_amiloride_P0 | VEC | Reactome | 30 | 4 | 4 | 4 | 100 | 13.3 |
| mouse_amiloride_P0 | VEC | WikiPathways | 2 | 1 | 0 | 0 | 0 | 0 |
| mouse_amiloride_P0 | aCap | GO_BP | 1198 | 326 | 273 | 273 | 83.7 | 22.8 |
| mouse_amiloride_P0 | aCap | KEGG | 36 | 6 | 4 | 4 | 66.7 | 11.1 |
| mouse_amiloride_P0 | aCap | Reactome | 159 | 38 | 32 | 32 | 84.2 | 20.1 |
| mouse_amiloride_P0 | aCap | WikiPathways | 12 | 2 | 2 | 2 | 100 | 16.7 |
| mouse_amiloride_P0 | gCap | GO_BP | 29 | 0 | 0 | 0 |  | 0 |
| mouse_amiloride_P0 | gCap | KEGG | 0 | 0 | 0 | 0 |  |  |
| mouse_amiloride_P0 | gCap | Reactome | 9 | 1 | 1 | 1 | 100 | 11.1 |
| mouse_amiloride_P0 | gCap | WikiPathways | 0 | 0 | 0 | 0 |  |  |
| mouse_antibiotics | Pericyte | GO_BP | 2912 | 1828 | 1637 | 1637 | 89.6 | 56.2 |
| mouse_antibiotics | Pericyte | KEGG | 172 | 97 | 87 | 87 | 89.7 | 50.6 |
| mouse_antibiotics | Pericyte | Reactome | 525 | 292 | 265 | 265 | 90.8 | 50.5 |
| mouse_antibiotics | Pericyte | WikiPathways | 56 | 31 | 26 | 26 | 83.9 | 46.4 |
| rat_azithromycin | Pericyte | GO_BP | 262 | 15 | 12 | 12 | 80 | 4.6 |
| rat_azithromycin | Pericyte | KEGG | 6 | 1 | 0 | 0 | 0 | 0 |
| rat_azithromycin | Pericyte | Reactome | 15 | 10 | 1 | 1 | 10 | 6.7 |
| rat_azithromycin | Pericyte | WikiPathways | 0 | 0 | 0 | 0 |  |  |
| rat_azithromycin | VEC | GO_BP | 1553 | 134 | 126 | 126 | 94 | 8.1 |
| rat_azithromycin | VEC | KEGG | 74 | 2 | 1 | 1 | 50 | 1.4 |
| rat_azithromycin | VEC | Reactome | 222 | 15 | 10 | 10 | 66.7 | 4.5 |
| rat_azithromycin | VEC | WikiPathways | 9 | 0 | 0 | 0 |  | 0 |
| rat_azithromycin | aCap | GO_BP | 879 | 240 | 228 | 228 | 95 | 25.9 |
| rat_azithromycin | aCap | KEGG | 84 | 25 | 22 | 22 | 88 | 26.2 |
| rat_azithromycin | aCap | Reactome | 69 | 29 | 23 | 23 | 79.3 | 33.3 |
| rat_azithromycin | aCap | WikiPathways | 4 | 1 | 1 | 1 | 100 | 25 |
| rat_azithromycin | gCap | GO_BP | 0 | 3 | 0 | 0 | 0 |  |
| rat_azithromycin | gCap | KEGG | 0 | 0 | 0 | 0 |  |  |
| rat_azithromycin | gCap | Reactome | 0 | 1 | 0 | 0 | 0 |  |
| rat_azithromycin | gCap | WikiPathways | 0 | 0 | 0 | 0 |  |  |
| rat_taurine | Pericyte | GO_BP | 670 | 6 | 3 | 3 | 50 | 0.4 |
| rat_taurine | Pericyte | KEGG | 13 | 8 | 0 | 0 | 0 | 0 |
| rat_taurine | Pericyte | Reactome | 28 | 29 | 0 | 0 | 0 | 0 |
| rat_taurine | Pericyte | WikiPathways | 3 | 0 | 0 | 0 |  | 0 |
| rat_taurine | VEC | GO_BP | 1973 | 471 | 437 | 437 | 92.8 | 22.1 |
| rat_taurine | VEC | KEGG | 86 | 23 | 11 | 11 | 47.8 | 12.8 |
| rat_taurine | VEC | Reactome | 99 | 18 | 0 | 0 | 0 | 0 |
| rat_taurine | VEC | WikiPathways | 17 | 4 | 2 | 2 | 50 | 11.8 |
| rat_taurine | aCap | GO_BP | 964 | 0 | 0 | 0 |  | 0 |
| rat_taurine | aCap | KEGG | 47 | 0 | 0 | 0 |  | 0 |
| rat_taurine | aCap | Reactome | 78 | 0 | 0 | 0 |  | 0 |
| rat_taurine | aCap | WikiPathways | 2 | 0 | 0 | 0 |  | 0 |
| rat_taurine | gCap | GO_BP | 689 | 1269 | 588 | 588 | 46.3 | 85.3 |
| rat_taurine | gCap | KEGG | 53 | 81 | 44 | 44 | 54.3 | 83 |
| rat_taurine | gCap | Reactome | 95 | 174 | 88 | 88 | 50.6 | 92.6 |
| rat_taurine | gCap | WikiPathways | 8 | 16 | 7 | 7 | 43.8 | 87.5 |

## AEC: энергетическая дистанция рис. 5-S1 (`build_figures_energy_aec.py`, 300 сгенерированных клеток на условие)

| state | n_cells | n_generated | energy | mean_measured_measured | mean_generated_measured | mean_generated_generated |
| --- | --- | --- | --- | --- | --- | --- |
| Rat AEC, room air | 122 | 300 | 4.19 | 52.22 | 55.52 | 54.62 |
| Rat AEC, hyperoxia | 111 | 300 | 4.434 | 53.79 | 57.68 | 57.14 |
| Rat AEC, hyperoxia + azithromycin | 78 | 300 | 4.216 | 53.43 | 56.92 | 56.19 |

Для сравнения, те же расчёты для крыс той же модели `rodent_drugs_full`, прежний прогон 2026-12-09 (`results/2026-12-09_rep300_model_compare/manuscript_figures/2026-11-19_1543_rodent_drugs_full/figures/Figure_5-S1_energy.csv`):

| state | cell_type | n_cells | n_generated | energy |
| --- | --- | --- | --- | --- |
| Rat, room air | gCap | 150 | 300 | 0.1699 |
| Rat, room air | aCap | 63 | 300 | 0.6801 |
| Rat, room air | Pericyte | 44 | 300 | 0.3193 |
| Rat, room air | VEC | 25 | 300 | 0.5876 |
| Rat, hyperoxia | gCap | 110 | 300 | 0.3674 |
| Rat, hyperoxia | aCap | 14 | 300 | 1.211 |
| Rat, hyperoxia | Pericyte | 36 | 300 | 0.3491 |
| Rat, hyperoxia | VEC | 21 | 300 | 0.2532 |
| Rat, hyperoxia + azithromycin | gCap | 91 | 300 | 0.3622 |
| Rat, hyperoxia + azithromycin | aCap | 13 | 300 | 0.7877 |
| Rat, hyperoxia + azithromycin | Pericyte | 28 | 300 | 0.7054 |
| Rat, hyperoxia + azithromycin | VEC | 17 | 300 | 0.6438 |

Проверка сборки предложений реальных клеток на группе с известным ответом (крыса, gCap, RA, 150 тестовых клеток, `aec_energy/check_builder.py`): `{'cells': 150, 'generated': 300, 'energy': np.float64(0.323), 'mm': np.float64(52.769), 'gm': np.float64(52.715), 'gg': np.float64(52.338)}`; рукописная цепочка давала для этой группы энергию 0.170, 52.708, 52.646, 52.415 (для 300 генераций другого прогона).

## AEC: процессы авторов рис. 6-S5 как библиотека `Authors_6S5` (27 генов, перепечатано с фото)

| cell_type | arm | extra | genes | terms | ref_cells | test_cells | fdr05 | min_fdr | toward_ctrl | away_ctrl |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| AEC | disease | False | 4573 | 7 | 122 | 111 | 6 | 0.001813 |  |  |
| AEC | drug | False | 4573 | 8 | 111 | 300 | 6 | 0.003225 | 6 | 0 |
| AEC | real_drug | True | 4573 | 8 | 111 | 78 | 0 | 0.09428 | 0 | 0 |

| arm | term | n_genes | camerapr_direction | camerapr_p | camerapr_fdr |
| --- | --- | --- | --- | --- | --- |
| disease | ECM/adhesion | 5 | Up | 0.0002591 | 0.001813 |
| disease | Ubiquitin-proteasome | 5 | Up | 0.002846 | 0.009962 |
| disease | Endothelial development | 3 | Up | 0.006363 | 0.01485 |
| disease | Alveolar development | 2 | Up | 0.01991 | 0.02787 |
| disease | Hypoxia/oxidative stress | 2 | Up | 0.01883 | 0.02787 |
| disease | Autophagosome maturation/lysosome | 4 | Up | 0.03001 | 0.03502 |
| disease | Alveolar simplification/BPD | 5 | Up | 0.5814 | 0.5814 |
| drug | ECM/adhesion @@up | 5 | Down | 0.0004031 | 0.003225 |
| drug | Autophagosome maturation/lysosome @@up | 3 | Down | 0.007175 | 0.0287 |
| drug | Alveolar development @@up | 2 | Down | 0.01825 | 0.03504 |
| drug | Alveolar simplification/BPD @@up | 3 | Down | 0.0219 | 0.03504 |
| drug | Hypoxia/oxidative stress @@up | 2 | Down | 0.01727 | 0.03504 |
| drug | Ubiquitin-proteasome @@up | 3 | Down | 0.03349 | 0.04466 |
| drug | Endothelial development @@up | 3 | Up | 0.587 | 0.6709 |
| drug | Alveolar simplification/BPD @@dn | 2 | Down | 0.7163 | 0.7163 |
| real_drug | Alveolar simplification/BPD @@dn | 2 | Up | 0.01822 | 0.09428 |
| real_drug | ECM/adhesion @@up | 5 | Down | 0.02357 | 0.09428 |
| real_drug | Alveolar simplification/BPD @@up | 3 | Down | 0.0919 | 0.1366 |
| real_drug | Autophagosome maturation/lysosome @@up | 3 | Down | 0.1025 | 0.1366 |
| real_drug | Endothelial development @@up | 3 | Down | 0.0616 | 0.1366 |
| real_drug | Hypoxia/oxidative stress @@up | 2 | Down | 0.07293 | 0.1366 |
| real_drug | Alveolar development @@up | 2 | Down | 0.1907 | 0.1991 |
| real_drug | Ubiquitin-proteasome @@up | 3 | Down | 0.1991 | 0.1991 |

## AEC: скрипки рукописи (готовый `build_all_panel_variants.py`, спасённые гены 260 вниз / 189 вверх)

| report | arm | gate | n_genes_down | n_genes_up | n_real | n_model | median_real_down | median_real_up | median_model_down | median_model_up | p_real_down | p_real_up | p_model_down | p_model_up |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| hyperoxia_to_azithromycin | azi | full_list | 260 | 189 | 78 | 300 | 0.1658 | -0.3327 | 0.1101 | -0.4962 | 8.279e-08 | 1.048e-06 | 1.531e-10 | 1.875e-31 |
| room_air_to_hyperoxia | ho | full_list | 260 | 189 | 111 | 300 | -0.5937 | 0.8403 | -0.539 | 0.5037 | 1.912e-31 | 9.254e-33 | 5.214e-51 | 7.002e-27 |

## ρ Спирмена: число реальных контрольных клеток и число значимых половин ветки `drug`

| n | rho | p_scipy | x | y |
| --- | --- | --- | --- | --- |
| 17 | -0.4632 | 0.06111 | real control cells | significant halves, model drug arm |

| study | cell_type | control_cells | disease_cells | sig_halves_model |
| --- | --- | --- | --- | --- |
| aec | AEC | 122 | 111 | 1491 |
| mouse_HMGB1 | gCap | 425 | 85 | 2062 |
| mouse_HMGB1 | aCap | 66 | 42 | 2196 |
| mouse_HMGB1 | Pericyte | 29 | 20 | 2684 |
| mouse_amiloride_P0 | gCap | 573 | 395 | 38 |
| mouse_amiloride_P0 | aCap | 159 | 99 | 1405 |
| mouse_amiloride_P0 | Pericyte | 14 | 17 | 2153 |
| mouse_amiloride_P0 | VEC | 155 | 132 | 385 |
| mouse_antibiotics | Pericyte | 721 | 148 | 3665 |
| rat_azithromycin | gCap | 1564 | 732 | 0 |
| rat_azithromycin | aCap | 417 | 95 | 1036 |
| rat_azithromycin | Pericyte | 294 | 238 | 283 |
| rat_azithromycin | VEC | 168 | 139 | 1858 |
| rat_taurine | gCap | 1888 | 1370 | 845 |
| rat_taurine | aCap | 423 | 168 | 1091 |
| rat_taurine | Pericyte | 502 | 365 | 714 |
| rat_taurine | VEC | 217 | 78 | 2175 |

## Генерации модели

| что | файл | размер | записей | разных промптов | finish_reason | sha256 |
| --- | --- | --- | --- | --- | --- | --- |
| rodent_drugs_full, 300 на промпт (все грызуны и человек) | retrain_v2/results/2026-12-09_rep300_model_compare/inputs/2026-11-19_1543_rodent_drugs_full/inference_bfloat16_rep/all_rep300_results.jsonl | 424.5 MB | 48000 | 160 | {"stop": 47995, "length": 5} | 034e6accb3ab21326d7d76447d946875c15ff18c4c4ea678d2a0a87245d09c2d |
| AEC, RA/HO/AZI по 300 | retrain_v2/results/2026-12-14_1540_aec_rep300_mlx/out/aec_rep300_results.jsonl | 7.7 MB | 900 | 3 | {"stop": 897, "length": 3} | 80ca23379071092ac19aab8b42e669d77f953c3e0e71cc94d124090a7ad0f37c |

## Код прогонов против кода в git

sha256 `rodent_camerapr.py` в git: `d313dede7327`.

| исследование | результат записан | sha256 скрипта в run_*.json | совпадает с rodent_camerapr.py в git |
| --- | --- | --- | --- |
| aec | 2026-12-15 11:18 | d313dede7327 | True |
| mouse_amiloride_P0 | 2026-12-15 11:20 | d313dede7327 | True |
| mouse_HMGB1 | 2026-12-15 11:21 | d313dede7327 | True |
| mouse_antibiotics | 2026-12-15 11:18 | d313dede7327 | True |
| rat_taurine | 2026-12-15 11:20 | d313dede7327 | True |
| rat_azithromycin | 2026-12-15 11:21 | d313dede7327 | True |
| aec, библиотека Authors_6S5 | 2026-12-15 11:21 | d313dede7327 | True |

Сверка этого прогона с прежним (запись 1113, прогон из копий скриптов, `results/2026-12-15_rodent_camerapr_oop/out/all_libs_rep300`) по ключам `cell_type`, `arm`, `term`:

| исследование | строк в прежнем | строк в новом | сопоставлено | max|Δp| | max|ΔFDR| | направление различается |
| --- | --- | --- | --- | --- | --- | --- |
| aec | 32127 | 32127 | 32127 | 0 | 0 | 0 |
| mouse_amiloride_P0 | 128867 | 128867 | 128867 | 0 | 0 | 0 |
| mouse_HMGB1 | 116388 | 116388 | 116388 | 0 | 0 | 0 |
| mouse_antibiotics | 27676 | 27676 | 27676 | 0 | 0 | 0 |
| rat_taurine | 135095 | 135095 | 135095 | 0 | 0 | 0 |
| rat_azithromycin | 126087 | 126087 | 126087 | 0 | 0 | 0 |

## Реестр файлов и sha256

| тип | файл | размер | sha256 |
| --- | --- | --- | --- |
| скрипт | retrain_v2/c2s-puma-repro/analyses/2026-12-15_rodent_camerapr/README.md | 12.2 KB | 1315ac3fbf591437763ce306a13ffc864b44a124b462bed81df0b64808f55446 |
| скрипт | retrain_v2/c2s-puma-repro/analyses/2026-12-15_rodent_camerapr/aec/compare_rescue.py | 3.1 KB | 726111db9a7a055ce4dcd9d64ad5bed0dceca18ee9b0c167f46d16aa8d15b13b |
| скрипт | retrain_v2/c2s-puma-repro/analyses/2026-12-15_rodent_camerapr/aec/compare_rescue_edits.diff | 617 B | ea6ec05b04c057fe5facdc57e59a3d26264c2fa2b077c60b1444b03ab1fe0835 |
| скрипт | retrain_v2/c2s-puma-repro/analyses/2026-12-15_rodent_camerapr/aec/fig6S5_AEC_labelled_genes.csv | 1.1 KB | 66957f41d1fb92fdcb303990ce2766fe7c431529b540afe561f308f562e48561 |
| скрипт | retrain_v2/c2s-puma-repro/analyses/2026-12-15_rodent_camerapr/aec/findmarkers_rescue.R | 2.1 KB | 6b2489a8589f13dcca7dbe63f551cd6aa8cd8b0b7a633d7f9a0ec06a6f80393e |
| скрипт | retrain_v2/c2s-puma-repro/analyses/2026-12-15_rodent_camerapr/aec/findmarkers_rescue_edits.diff | 599 B | 5e5cb5f38fd95187fd7324d2cf79fc230a3983be8f40496587a045517ffd0924 |
| скрипт | retrain_v2/c2s-puma-repro/analyses/2026-12-15_rodent_camerapr/aec/make_authors_process_library.py | 782 B | aae0b82bb9e9260e42a7ed66e13cc7914ea03accbee3dd6565ee1f0b7f5d3bab |
| скрипт | retrain_v2/c2s-puma-repro/analyses/2026-12-15_rodent_camerapr/aec/make_inputs.py | 1.5 KB | 49d2dfb126cb54864ebc60afb95dcdb284fb29fa42095eeda5dd4d17f0419741 |
| скрипт | retrain_v2/c2s-puma-repro/analyses/2026-12-15_rodent_camerapr/aec/make_xlsx_from_findmarkers.py | 1.6 KB | c12530449354af517ef5306a489e584ce7f2a2a20f606c9fecf6432bad91e577 |
| скрипт | retrain_v2/c2s-puma-repro/analyses/2026-12-15_rodent_camerapr/aec/rescue_port.py | 4.3 KB | faa1b8aef6286c4581fff84d1e97e889bfb31f26a26e64f2202e92d6b3fe3080 |
| скрипт | retrain_v2/c2s-puma-repro/analyses/2026-12-15_rodent_camerapr/aec/rescue_port_edits.diff | 1.0 KB | 0285b1ee867da06884b09e27da49001fe1d65dbac236b2459b629d70e5bed8e3 |
| скрипт | retrain_v2/c2s-puma-repro/analyses/2026-12-15_rodent_camerapr/aec/run_violins.sh | 1.5 KB | b65827b124c8f1db069272130f80cb756ad031361598826ea93c068c17a3e51e |
| скрипт | retrain_v2/c2s-puma-repro/analyses/2026-12-15_rodent_camerapr/aec/tree_edits.diff | 1.9 KB | 14a2d9572003edaef8d93fa729a0254d77b6029158b93884b9685c06cacf70fa |
| скрипт | retrain_v2/c2s-puma-repro/analyses/2026-12-15_rodent_camerapr/gene_sets/mouse/GO_BP.json | 13.2 MB | 202666cea5255c390a957d451d9453bc626d02a0b155aeeb84cad4764a7be13c |
| скрипт | retrain_v2/c2s-puma-repro/analyses/2026-12-15_rodent_camerapr/gene_sets/mouse/KEGG.json | 276.6 KB | bdc81ab1dffaefcb4c54ccecb266ad01f914b2c893964c7648940cabd64407db |
| скрипт | retrain_v2/c2s-puma-repro/analyses/2026-12-15_rodent_camerapr/gene_sets/mouse/Reactome.json | 886.1 KB | 16e0d96970adfd9e595430797948909895b48609ec41d1f5e56e4a534032191c |
| скрипт | retrain_v2/c2s-puma-repro/analyses/2026-12-15_rodent_camerapr/gene_sets/mouse/WikiPathways.json | 91.2 KB | 27729f16438c95343f41753dc0ca7edf251fa7de838d0e20a5941f18b39991a2 |
| скрипт | retrain_v2/c2s-puma-repro/analyses/2026-12-15_rodent_camerapr/gene_sets/rat/Authors_6S5.json | 565 B | 899fe5ff0704020861dc0dfb182f5a38df27148bd0263e552e7fe3a2e511ee66 |
| скрипт | retrain_v2/c2s-puma-repro/analyses/2026-12-15_rodent_camerapr/gene_sets/rat/GO_BP.json | 13.2 MB | cb16c58ec50e89809ba15f993f279bf6987f4cddc908e0e1f1027532323ad9d6 |
| скрипт | retrain_v2/c2s-puma-repro/analyses/2026-12-15_rodent_camerapr/gene_sets/rat/KEGG.json | 428.3 KB | d2a3c6a04771afa6d2d2133650d926399370659089bb004f7c6bc6b241e6ac48 |
| скрипт | retrain_v2/c2s-puma-repro/analyses/2026-12-15_rodent_camerapr/gene_sets/rat/Reactome.json | 712.1 KB | d1c277cf98c88a22ec929f6bf752a8f982a8493d1679555fd5301e5ec063f45a |
| скрипт | retrain_v2/c2s-puma-repro/analyses/2026-12-15_rodent_camerapr/gene_sets/rat/WikiPathways.json | 45.5 KB | 5cfdfe504142f287ebe09f1ff07b040ed81fd1cac09cc53dbc4d10386e40abda |
| скрипт | retrain_v2/c2s-puma-repro/analyses/2026-12-15_rodent_camerapr/scripts/build_figures_energy_aec.py | 10.9 KB | 010ecae0b4f0db5e9e2e7c8b036dfab2103684f5c872583694fd27fdbce73a61 |
| скрипт | retrain_v2/c2s-puma-repro/analyses/2026-12-15_rodent_camerapr/scripts/build_figures_energy_aec_edits.diff | 5.6 KB | fb99aafccfedd6f17e2b2953fb7b129e518e0ed1fadf59052a1bc746ecb8ecad |
| скрипт | retrain_v2/c2s-puma-repro/analyses/2026-12-15_rodent_camerapr/scripts/build_gene_sets.py | 5.0 KB | c4b4204c218a5a2442ffde1d77d8bc5777d11e0d25d338b34e39334a59cfd098 |
| скрипт | retrain_v2/c2s-puma-repro/analyses/2026-12-15_rodent_camerapr/scripts/overlap_real_vs_model.py | 1.6 KB | ef8aad4755c103c07fd027a60f18e2800d632051832e1cba802e1e0af70b96fc |
| скрипт | retrain_v2/c2s-puma-repro/analyses/2026-12-15_rodent_camerapr/scripts/rodent_camerapr.py | 21.9 KB | d313dede732726da31ec1e3b9a2332ad80ea928ad5d25b50d8ad2985df942d83 |
| скрипт | retrain_v2/c2s-puma-repro/analyses/2026-12-15_rodent_camerapr/scripts/spearman_controls_vs_halves.py | 2.3 KB | 8cbed6cac62de9a62d7308ca892cef30aa320e4c738a3b8cb5e99e582a400ebc |
| скрипт | retrain_v2/c2s-puma-repro/analyses/2026-12-15_rodent_camerapr/scripts/write_lab_record.py | 13.3 KB | 106d439e2c4bf4e5e94b84aef195ad599668f9fbceba55c65eab4f400e9b411d |
| данные | retrain_v2/rat.ho.azi.integrated.h5ad | 927.1 MB | d7e76861bbbdec752b7adda8c6d548586c8ad6e19d80bf08752f4ca790c2fba0 |
| данные | retrain_v2/foxf1_datasets/_std/amiloride_GSE337641.h5ad | 368.6 MB | eee70718097e61b217d04b8667511aeb727e373612fcd1e8da1a13f50bfdab2f |
| данные | retrain_v2/foxf1_datasets/_std/HMGB1_GSE181497.h5ad | 82.6 MB | 8833cdbb2bc7dfdebce0374b55063a83c2c0905a4348938c43254c57edce1fb3 |
| данные | retrain_v2/foxf1_datasets/_std/antibiotics_GSE276396.h5ad | 193.2 MB | 3d4ea2f1f43324a925095b2d3c34ecea3b7c49c97c82f98ac100035359021b3e |
| данные | retrain_v2/foxf1_datasets/_std/taurine_GSE294892.h5ad | 448.5 MB | ac9c38d6a50395ce2e7507c0b8d93cd627d351ac5691bdf69b67140cacbd3d13 |
| генерации | retrain_v2/results/2026-12-09_rep300_model_compare/inputs/2026-11-19_1543_rodent_drugs_full/inference_bfloat16_rep/all_rep300_results.jsonl | 424.5 MB | 034e6accb3ab21326d7d76447d946875c15ff18c4c4ea678d2a0a87245d09c2d |
| генерации | retrain_v2/results/2026-12-14_1540_aec_rep300_mlx/out/aec_rep300_results.jsonl | 7.7 MB | 80ca23379071092ac19aab8b42e669d77f953c3e0e71cc94d124090a7ad0f37c |
| набор генов | retrain_v2/c2s-puma-repro/analyses/2026-12-15_rodent_camerapr/gene_sets/mouse/GO_BP.json | 13.2 MB | 202666cea5255c390a957d451d9453bc626d02a0b155aeeb84cad4764a7be13c |
| набор генов | retrain_v2/c2s-puma-repro/analyses/2026-12-15_rodent_camerapr/gene_sets/mouse/KEGG.json | 276.6 KB | bdc81ab1dffaefcb4c54ccecb266ad01f914b2c893964c7648940cabd64407db |
| набор генов | retrain_v2/c2s-puma-repro/analyses/2026-12-15_rodent_camerapr/gene_sets/mouse/Reactome.json | 886.1 KB | 16e0d96970adfd9e595430797948909895b48609ec41d1f5e56e4a534032191c |
| набор генов | retrain_v2/c2s-puma-repro/analyses/2026-12-15_rodent_camerapr/gene_sets/mouse/WikiPathways.json | 91.2 KB | 27729f16438c95343f41753dc0ca7edf251fa7de838d0e20a5941f18b39991a2 |
| набор генов | retrain_v2/c2s-puma-repro/analyses/2026-12-15_rodent_camerapr/gene_sets/rat/Authors_6S5.json | 565 B | 899fe5ff0704020861dc0dfb182f5a38df27148bd0263e552e7fe3a2e511ee66 |
| набор генов | retrain_v2/c2s-puma-repro/analyses/2026-12-15_rodent_camerapr/gene_sets/rat/GO_BP.json | 13.2 MB | cb16c58ec50e89809ba15f993f279bf6987f4cddc908e0e1f1027532323ad9d6 |
| набор генов | retrain_v2/c2s-puma-repro/analyses/2026-12-15_rodent_camerapr/gene_sets/rat/KEGG.json | 428.3 KB | d2a3c6a04771afa6d2d2133650d926399370659089bb004f7c6bc6b241e6ac48 |
| набор генов | retrain_v2/c2s-puma-repro/analyses/2026-12-15_rodent_camerapr/gene_sets/rat/Reactome.json | 712.1 KB | d1c277cf98c88a22ec929f6bf752a8f982a8493d1679555fd5301e5ec063f45a |
| набор генов | retrain_v2/c2s-puma-repro/analyses/2026-12-15_rodent_camerapr/gene_sets/rat/WikiPathways.json | 45.5 KB | 5cfdfe504142f287ebe09f1ff07b040ed81fd1cac09cc53dbc4d10386e40abda |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/aec/camerapr_aec.csv.gz | 931.8 KB | 584f9cd4d02449703fa97f1477fe8d0a47e9ebdf026cf3a481a74110f4324294 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/aec/cells_aec.csv | 67 B | f7fc46d2b5eae67e39fb8a05171186bd9a20f64da0ace9c4b56de44715b0fd04 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/aec/run_aec.json | 558 B | c13d1fa7b209bb600f885be2c0a5ed6efda5fb8de1723a57932b467cefd8fd74 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/aec/summary_aec.csv | 298 B | c35b30d1e414f18e728fee5405c7dfba6795cd32515f54519c081f6c74e2f787 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/aec/summary_by_library_aec.csv | 363 B | 3f16af117410a86331b981d396dff9abe285dd85a2c401904f739000606e3f09 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/aec.log | 751 B | 4446283d1f18130da8cfdf1e27c766b2f4a170babca2fa2fdcf2319990937abc |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/aec_Authors_6S5/camerapr_aec.csv.gz | 783 B | da1e96cef0ee02edf460454032ce064a3469df85a58da9b19893ae57b9b1a014 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/aec_Authors_6S5/cells_aec.csv | 67 B | f7fc46d2b5eae67e39fb8a05171186bd9a20f64da0ace9c4b56de44715b0fd04 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/aec_Authors_6S5/run_aec.json | 522 B | b39a61121bf8fbd34e2de2640574437d9b05df01773eb4522dbde3b8fa2715b7 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/aec_Authors_6S5/summary_aec.csv | 273 B | 9cff4d45e7cd96d9becfbc9bacc3181e6e3f04a5625d85946523d926d690363e |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/aec_Authors_6S5/summary_by_library_aec.csv | 117 B | 1338bb132e5015fb9f221662369d48e780bccc0f91a52b335af1235e587d1135 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/aec_Authors_6S5.log | 695 B | c87e29491b3aefa0ef847e9feeaf97d8e6149eabdcc9a505249a13de0b919d55 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/aec_energy/check_builder.out | 140 B | f6f40ce5b07ff339771db36ce2672871051771fef517d9ea46033b25f9025b95 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/aec_energy/check_builder.py | 2.6 KB | ff3ece59981714b798357b18e985c7bc5921889c59823b4d7c4ad213bb1ebd9c |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/aec_energy/figures/Figure_5-S1_energy.csv | 872 B | f445fd98fda97473800b4efe52abba7de55fa2003cb16d69895de871ddfbadb7 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/aec_energy/figures/Figure_5-S1_energy.pdf | 36.5 KB | 56e56b51a3af457ffd00dd92f9138de358acaf3ca2bb1547bf7fa10d55749b17 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/aec_energy/figures/Figure_5-S1_energy.png | 184.4 KB | 668761e3c044a195bde8b8a0ec7a2676047b4b363c119936d68292eeca446322 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/aec_energy_first_version_two_scripts/aec_real_cells.jsonl | 2.8 MB | fda6582c7b65b19a885102016bddc149c2486c4d37f4a541b7eb4e44786233ff |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/aec_energy_first_version_two_scripts/figures/Figure_5-S1_energy.csv | 872 B | f445fd98fda97473800b4efe52abba7de55fa2003cb16d69895de871ddfbadb7 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/aec_energy_first_version_two_scripts/figures/Figure_5-S1_energy.pdf | 36.5 KB | 9237b208cfcce859fc599731ba9ed770d4d5fc16059bd5f09aec293862f5f02c |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/aec_energy_first_version_two_scripts/figures/Figure_5-S1_energy.png | 184.4 KB | 668761e3c044a195bde8b8a0ec7a2676047b4b363c119936d68292eeca446322 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/aec_energy_first_version_two_scripts/figures_failed_subplots_typeerror/Figure_5-S1_energy.csv | 872 B | f445fd98fda97473800b4efe52abba7de55fa2003cb16d69895de871ddfbadb7 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/controls_vs_halves/controls_vs_halves.png | 65.7 KB | 55b8232f1bb01172fa14d32d63c80515925a14250cad05d26b146ddaca57b99e |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/controls_vs_halves/controls_vs_halves_spearman.csv | 119 B | 296a7ef2f9d047c53cca94825ef9fce63cd55d7f911cde2fd54b040e812f8929 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/controls_vs_halves/controls_vs_halves_table.csv | 617 B | fd7ffd9eea009d076bd5b563e9f3d3525990ff8780ff03972cd5abc8ef338f27 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/env.json | 850 B | 1d0f15b6d2b664608b18425460a0500519939ab2abc8a56851e61c1895c08d95 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/finished.txt | 9 B | 1ad4cf857875fd7b742f8dc3c0a528c4d7eb283f8663b0cbdd9ec204a62df087 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/git_head.txt | 270 B | 6fcc9530247ddf4dfad54843d757bd0438861ec39128671217cb860122aeb193 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/mouse_HMGB1/camerapr_mouse_HMGB1.csv.gz | 3.4 MB | 87de987b7ac26b6c0d6d37655ef812db8fe36db2e3919c4862ec7a678c80e5ae |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/mouse_HMGB1/cells_mouse_HMGB1.csv | 114 B | 0092d246a9119f73a49e98dcb40d69477f656318da93d039343553b6ac065ffb |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/mouse_HMGB1/run_mouse_HMGB1.json | 569 B | 0b923b8056f58cddf44e09a4b3a0f9b6f997c84ae67ddf224bb6aa4d68f9e02f |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/mouse_HMGB1/summary_by_library_mouse_HMGB1.csv | 1.1 KB | fd6bbc75addaa044269122d5ab54445d4d54ca720ec0839a192c95699a3617b4 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/mouse_HMGB1/summary_mouse_HMGB1.csv | 738 B | 9d8921109128c255f210e5eca04cd8449734c076cc1994bf7f194eba68837636 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/mouse_HMGB1.log | 2.0 KB | 62ce5ff9072a146cf88eb98381542fe55d88fe8b3f525071afbdcfc1bfdb864b |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/mouse_amiloride_P0/camerapr_mouse_amiloride_P0.csv.gz | 3.5 MB | 301864413c6939b64a1ce2a9a5ed933c37e9c8d54d1e1212674977d7b3603630 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/mouse_amiloride_P0/cells_mouse_amiloride_P0.csv | 119 B | d09743d68e2fc01fd873744bdfbf62542adaa346a09dc4e974fad92f27d0b179 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/mouse_amiloride_P0/run_mouse_amiloride_P0.json | 575 B | a1219c9808b68e15f6740be30e871e2d614a0b3d98558f94a285ad39e24b8bba |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/mouse_amiloride_P0/summary_by_library_mouse_amiloride_P0.csv | 1.4 KB | 81020f7b4c3f18d127b8f59889945fc6dcbfe246525006c4454460cf80131a9f |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/mouse_amiloride_P0/summary_mouse_amiloride_P0.csv | 912 B | b377bb6aef174f0b7d614f00b48fae46253e6badac5d67a61ffbe5642c676482 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/mouse_amiloride_P0.log | 2.4 KB | e1726749eef77e858a12e088a238643fb2208d78b42a590bd1f509092ee2c492 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/mouse_antibiotics/camerapr_mouse_antibiotics.csv.gz | 793.7 KB | d1ef75e13ac56ab527b0b73d63ce8f6dbb3524c51497e22f26ac9eac2c0b3264 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/mouse_antibiotics/cells_mouse_antibiotics.csv | 107 B | b2b63e4efc73199b048197a8c4cd9ef58f64d4404a550d224b6dfadaf80cab25 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/mouse_antibiotics/run_mouse_antibiotics.json | 574 B | d50a58ac70c00e95ca5a5fb1ef70c05333e69738e96fd39a04d039cc747133b4 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/mouse_antibiotics/summary_by_library_mouse_antibiotics.csv | 426 B | f87627702062f23604784871a87b4733ed4807fc3b8d6b98926e631f0831c1c9 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/mouse_antibiotics/summary_mouse_antibiotics.csv | 312 B | 807744f324dafa35ae5e8c51e8998c769d7921aaa5b489be851cfd1b940da682 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/mouse_antibiotics.log | 1010 B | 93b863775ce219a19c333a56dea8b6a8f714e500348ebd3201ea46156955abec |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/overlap_real_vs_model.csv | 4.2 KB | 41fe1843b09d1bbc9e98f3116e79163dd139bdfd905db3cfcb189d433c4f8949 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/pip-freeze.txt | 13.5 KB | 6452c7fe8fd29c44945e409fbf3244008271aca6ddbbcaa7a5c9f007d99a362e |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/rat_azithromycin/camerapr_rat_azithromycin.csv.gz | 3.5 MB | e3e6c8c4ae244e1fe09e5a53ad5b87cf7a85cfc9cc98a93de0e734249fd54bc3 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/rat_azithromycin/cells_rat_azithromycin.csv | 122 B | d07646924189e7d9e70829570bdd7499a87a7963e682cf7e6cb77f2dce4c4fa6 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/rat_azithromycin/run_rat_azithromycin.json | 572 B | cc2cdd981cc63777bf9de949208ae1b4186f8e99c6332e15d73a39944e31e557 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/rat_azithromycin/summary_by_library_rat_azithromycin.csv | 1.4 KB | 9bed7caea10a03847e38badc4cda85c72e2fb244e1272488b50edbd6f10ef0f7 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/rat_azithromycin/summary_rat_azithromycin.csv | 928 B | d4ec03e045a6fcd0a4053c4c6fd1b8d0d7f8efb7f8ba7f51316ac331cc78ecc5 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/rat_azithromycin.log | 2.4 KB | d18bbd5adffb2dc5514bc1a714c8f83200bac9824fbdef005916aa114840832b |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/rat_taurine/camerapr_rat_taurine.csv.gz | 3.9 MB | 06b4347dfd51b82579e0dcebf7267f4a9efad98f82defb2222782546380159b6 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/rat_taurine/cells_rat_taurine.csv | 123 B | 2901e959973a3622f036322e3c0484763592f2fc0d927a6c942c252c2affd183 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/rat_taurine/run_rat_taurine.json | 566 B | d1ee8e953d85b14d090af33ce40b3647d185f1b93956ce39230897ef42ee09cc |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/rat_taurine/summary_by_library_rat_taurine.csv | 1.4 KB | c2cf77bddea99e1291b6fa33ba1df7c3b71dbce0bd3189d302b4a40592687d9d |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/rat_taurine/summary_rat_taurine.csv | 956 B | 2be4efc9882b9968e4397a1b905fce69fead4dd9affce076ecdf717deaf10007 |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/rat_taurine.log | 2.5 KB | eb7dc37a02838525969d3df427ac1e91ad42a422fee9094e9a52955c4a13a59f |
| выход | retrain_v2/results/2026-12-15_1118_rodent_camerapr/started.txt | 9 B | 079a241cd144ee0707d50a3ca43a87e739a8c11dbba541ec83f7b35473a99805 |
| выход | retrain_v2/results/2026-12-15_aec_ready/out/violins/reports/report_rat_delta_hyperoxia_to_azithromycin_all_rescued.csv | 744 B | 6b7b4763d8d186397def7b73930abeb53587d1fd436f8475b33a6d5590a1b752 |
| выход | retrain_v2/results/2026-12-15_aec_ready/out/violins/reports/report_rat_delta_room_air_to_hyperoxia_all_rescued.csv | 732 B | 375256e4d2e8ca757f5da992e6da5fb0b2a000ee9d0125056e937b7ef7352817 |

## Наблюдения автора

<!-- Заполняется только автором -->
