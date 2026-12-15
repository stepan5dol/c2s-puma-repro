"""AEC rescue gene.xlsx from the Seurat FindMarkers output (out/fm_AEC), by the rule and columns of the authors' gcap.R
(lines 211-243) and compare_rescue.rule_table: genes in both HO-vs-RA and AZI-vs-RA with |avg_log2FC| > 0.25 and pct >= 0.1 in
either group, recovery_ratio = |lfc_AZI| / |lfc_HO| < 0.9, recovery_type by the sign of lfc_HO. Columns of the authors' workbooks."""
import numpy as np
import pandas as pd
D = "/Users/stepandolzhenko/Documents/AzithroGemma/retrain_v2/results/2026-12-15_aec_ready"
ho = pd.read_csv(f"{D}/out/fm_AEC/AEC_HO_vs_RA.csv").set_index("gene")
az = pd.read_csv(f"{D}/out/fm_AEC/AEC_AZI_vs_RA.csv").set_index("gene")
ok = lambda m: m[(m.avg_log2FC.abs() > 0.25) & ((m["pct.1"] >= 0.1) | (m["pct.2"] >= 0.1))]
g = ok(ho).index.intersection(ok(az).index)
ratio = az.avg_log2FC[g].abs() / ho.avg_log2FC[g].abs()
g = g[ratio.values < 0.9]
t = pd.DataFrame({"gene": g, "avg_log2FC_HO": ho.avg_log2FC[g].values, "p_val_adj_HO": ho.p_val_adj[g].values,
                  "avg_log2FC_AZI": az.avg_log2FC[g].values, "p_val_adj_AZI": az.p_val_adj[g].values})
t["recovery_ratio"] = t.avg_log2FC_AZI.abs() / t.avg_log2FC_HO.abs()
t["recovery_type"] = np.where(t.avg_log2FC_HO > 0, "Rescued_HO_up", "Rescued_HO_down")
t.to_excel(f"{D}/tree/AEC rescue gene.xlsx", index=False, sheet_name="Sheet1")
p = pd.read_excel(f"{D}/inputs/AEC_rescue_gene_port.xlsx")
print(len(t), t.recovery_type.value_counts().to_dict(), "same genes as the port table:", set(t.gene) == set(p.gene),
      "same recovery_type:", bool((t.set_index("gene").recovery_type == p.set_index("gene").recovery_type.reindex(t.gene)).all()))
