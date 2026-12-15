#!/bin/bash
# Ready rat violins of the manuscript (rat_panel_variants/build_all_panel_variants.py) from the edited copy of grid/tree
# (scripts/tree_edits.diff), same root set-up as c2s-puma-repro/analyses/2026-11-23_manuscript_figures_model300/scripts/run_violins.sh.
# EXAMPLE_REG_PATH = all 311 AEC cells as 'test' rows (inputs/aec_all_cells_registry.csv), TEST_INFERENCE_PATH = the 900 generations
# with the rat gene spelling of the h5ad (ready prepare_run.py).
set -uo pipefail
AZ=/Users/stepandolzhenko/Documents/AzithroGemma
RV2=$AZ/retrain_v2
D=$RV2/results/2026-12-15_aec_ready
TD=$(mktemp -d "${TMPDIR:-/tmp}/c2s_aec_data_XXXX")
mkdir -p "$TD/data/BPD-PH"
for f in GSE275938_compiled_counts.h5ad GSE275938_compiled_counts.csv GSE275938_cell_metadata.csv; do
    [ -e "$AZ/BPD-PH/$f" ] && ln -s "$AZ/BPD-PH/$f" "$TD/data/BPD-PH/$f"
done
for f in rat.ho.azi.integrated.h5ad he_lung_atlas.h5ad 2022FetalLungIntCounts.h5ad; do ln -s "$AZ/$f" "$TD/data/$f"; done
ln -s "$RV2/scripts/cell_types_config.json" "$TD/data/cell_types_config.json"
python3 "$RV2/c2s-puma-std/grid/lib/prepare_root.py" "$D/tree" "$TD/data" "$TD/root" || exit 1
cd "$TD/root/retrain_v2/analysis/real_counts_suite_ortho/rat_panel_variants"
EXAMPLE_REG_PATH=$D/inputs/aec_all_cells_registry.csv TEST_INFERENCE_PATH=$D/inputs/run/test_t10.jsonl \
    python3 -u build_all_panel_variants.py
echo "exit code of build_all_panel_variants.py: $?"
mkdir -p "$D/out/violins" && cp -R figures reports "$D/out/violins/"
rm -rf "$TD"
