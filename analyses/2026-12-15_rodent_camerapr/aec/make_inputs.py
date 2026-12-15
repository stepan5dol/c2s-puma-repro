"""Two data files for the ready scripts (no pipeline code):
1. tree/"AEC rescue gene.xlsx": the rescued rows of out/aec_rescue_real.csv (ready rescue_port.py real) in the columns and
   names of ablation_rescue_pipeline.write_rat_schema_workbooks (= the authors' workbooks, Sheet1).
2. inputs/aec_all_cells_registry.csv: the example-registry columns updown_core.load_pairs_df reads (split, direction, source,
   condition, cell_type, barcode, line_idx), one 'test' forward row per AEC cell of the build's cell registry (all 311 cells)."""
import pandas as pd
R = "/Users/stepandolzhenko/Documents/AzithroGemma/retrain_v2"
D = f"{R}/results/2026-12-15_aec_ready"
t = pd.read_csv(f"{D}/out/aec_rescue_real.csv")
s = t[t.rescued]
pd.DataFrame({"gene": s.gene.values, "avg_log2FC_HO": s.avg_log2FC_disease_top800.values,
              "p_val_adj_HO": s.p_val_adj_disease_top800.values, "avg_log2FC_AZI": s.avg_log2FC_azi_top800.values,
              "p_val_adj_AZI": s.p_val_adj_azi_top800.values, "recovery_ratio": s.recovery_ratio.values,
              "recovery_type": s.recovery_type.values}).to_excel(f"{D}/tree/AEC rescue gene.xlsx", index=False, sheet_name="Sheet1")
c = pd.read_csv(f"{R}/retrain_prompt_std/builds/rat_aec_eval_upper/cell_split_registry.csv")
pd.DataFrame({"split": "test", "direction": "fwd", "source": c.source, "condition": c.condition, "cell_type": c.cell_type,
              "barcode": c.barcode, "line_idx": range(len(c))}).to_csv(f"{D}/inputs/aec_all_cells_registry.csv", index=False)
print(s.recovery_type.value_counts().to_dict(), len(c))
