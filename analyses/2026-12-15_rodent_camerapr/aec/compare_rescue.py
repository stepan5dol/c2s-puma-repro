"""Build rescue tables from FindMarkers output with the authors' rule and compare with their xlsx.

Rule (read off the authors' tables, same as ablation_rescue_pipeline.py):
  gene present in both HO-vs-RA and AZI-vs-RA FindMarkers output with |avg_log2FC| > 0.25 and min.pct 0.1,
  recovery_ratio = |log2FC_AZI| / |log2FC_HO| < 0.9, recovery_type by sign of log2FC_HO.
usage: python compare_rescue.py <FindMarkers dir> <out csv> [reference FindMarkers dir]
With a reference dir, the reference table is built from it by the same rule instead of the authors' xlsx.
"""
import sys
import numpy as np
import pandas as pd

AZ = "/Users/stepandolzhenko/Documents/AzithroGemma/"
XLSX = {"AEC": "retrain_v2/results/2026-12-15_aec_ready/inputs/AEC_rescue_gene_port.xlsx"}
LFC, MIN_PCT, RATIO = 0.25, 0.1, 0.9

fm_dir, out = sys.argv[1], sys.argv[2]
ref_dir = sys.argv[3] if len(sys.argv) > 3 else None


def rule_table(d, ct):
    """FindMarkers output -> table in the authors' columns, rows = genes passing the rule."""
    ho = pd.read_csv(f"{d}/{ct}_HO_vs_RA.csv").set_index("gene")
    az = pd.read_csv(f"{d}/{ct}_AZI_vs_RA.csv").set_index("gene")
    keep_ho = ho[(ho.avg_log2FC.abs() > LFC) & ((ho["pct.1"] >= MIN_PCT) | (ho["pct.2"] >= MIN_PCT))]
    keep_az = az[(az.avg_log2FC.abs() > LFC) & ((az["pct.1"] >= MIN_PCT) | (az["pct.2"] >= MIN_PCT))]
    both = keep_ho.index.intersection(keep_az.index)
    ratio = keep_az.avg_log2FC[both].abs() / keep_ho.avg_log2FC[both].abs()
    g = both[ratio.values < RATIO]
    return pd.DataFrame({"avg_log2FC_HO": ho.avg_log2FC[g], "p_val_adj_HO": ho.p_val_adj[g],
                         "avg_log2FC_AZI": az.avg_log2FC[g]}, index=pd.Index(g, name="gene"))

rows = []
for ct, f in XLSX.items():
    au = rule_table(ref_dir, ct) if ref_dir else pd.read_excel(AZ + f).set_index("gene")
    ho = pd.read_csv(f"{fm_dir}/{ct}_HO_vs_RA.csv").set_index("gene")
    az = pd.read_csv(f"{fm_dir}/{ct}_AZI_vs_RA.csv").set_index("gene")
    g = au.index
    # values for the authors' genes
    d = pd.DataFrame({"lfc_HO_auth": au.avg_log2FC_HO, "lfc_HO_ours": ho.avg_log2FC.reindex(g),
                      "lfc_AZI_auth": au.avg_log2FC_AZI, "lfc_AZI_ours": az.avg_log2FC.reindex(g),
                      "padj_HO_auth": au.p_val_adj_HO, "padj_HO_ours": ho.p_val_adj.reindex(g)})
    # our table by the rule
    ours = set(rule_table(fm_dir, ct).index)
    auth = set(g)
    rows.append({
        "cell_type": ct, "reference": ref_dir or "authors_xlsx", "authors_genes": len(auth), "our_genes": len(ours),
        "common": len(auth & ours), "only_authors": len(auth - ours), "only_ours": len(ours - auth),
        "max_abs_diff_lfc_HO": float((d.lfc_HO_ours - d.lfc_HO_auth).abs().max()),
        "max_abs_diff_lfc_AZI": float((d.lfc_AZI_ours - d.lfc_AZI_auth).abs().max()),
        "r_lfc_HO": float(np.corrcoef(d.lfc_HO_ours.fillna(0), d.lfc_HO_auth)[0, 1]),
        "median_log10_padj_ratio_HO": float(np.median(np.log10(d.padj_HO_ours.clip(1e-300)) - np.log10(d.padj_HO_auth.clip(1e-300)))),
    })
    print(rows[-1])
    print(d.head(4).to_string())
pd.DataFrame(rows).to_csv(out, index=False)
