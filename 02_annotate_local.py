#!/usr/bin/env python3
"""
Marker-based annotation, local port of 02_annotate.py.

  report : cluster x marker-set score table + mean / pct expression of individual markers
           -> results/cluster_scores_<run>.csv, cluster_mean_expression_<run>.csv,
              cluster_pct_expression_<run>.csv
  apply  : read results/cluster_annotation_<run>.csv (leiden -> celltype) and write celltype

Usage: python 02_annotate_local.py <run> report|apply
"""
import os, sys
import numpy as np
import pandas as pd
import scanpy as sc

WORK = r"C:\Users\17407\Desktop\GSE_WEB\escc_work"
OUT = os.path.join(WORK, "proc")
PROJ = r"C:\Users\17407\DoubaoWork\chats\2026-11-13\new-chat"
RES = os.path.join(PROJ, "results")
os.makedirs(RES, exist_ok=True)
np.random.seed(0)

MARKERS = {
    "B cells":          ["CD79A", "MS4A1", "CD79B", "CD19"],
    "T cells":          ["CD3D", "CD2", "CD3E", "CD3G", "CD8A"],
    "Epithelial cells": ["KRT5", "KRT15", "KRT18", "KRT19", "EPCAM"],
    "Fibroblasts":      ["DCN", "COL1A1", "COL3A1"],
    "Myeloid cells":    ["LYZ", "MS4A6A", "CD68"],
    "Endothelial cells": ["PECAM1", "EGFL7", "VWF"],
}
EXTRA = {
    "Plasma cells":   ["MZB1", "JCHAIN", "IGHG1", "IGKC", "DERL3"],
    "Mast cells":     ["TPSAB1", "TPSB2", "CPA3", "MS4A2", "KIT"],
    "DC":             ["LAMP3", "CLEC9A", "CD1C", "FCER1A", "ITGAX"],
    "pDC":            ["LILRA4", "CLEC4C", "GZMB", "IRF7"],
    "NK cells":       ["NKG7", "GNLY", "KLRD1", "NCAM1", "PRF1"],
    "Proliferating":  ["MKI67", "TOP2A", "PCNA", "CCNB1"],
    "SMC/pericyte":   ["ACTA2", "MYH11", "RGS5", "TAGLN", "DES"],
    "Erythrocytes":   ["HBB", "HBA1", "HBA2", "ALAS2"],
    "Nerve/Schwann":  ["SOX10", "PLP1", "S100B", "MPZ"],
}


def main(run, mode):
    adata = sc.read_h5ad(os.path.join(OUT, f"{run}.h5ad"))
    sets = {**MARKERS, **EXTRA}
    for name, genes in sets.items():
        g = [x for x in genes if x in adata.var_names]
        if len(g) < 2:
            print(f"  [warn] {name}: too few genes found ({g})")
            continue
        sc.tl.score_genes(adata, g, score_name=f"score_{name}", random_state=0)

    score_cols = [f"score_{n}" for n in sets if f"score_{n}" in adata.obs]
    tab = adata.obs.groupby("leiden", observed=True)[score_cols].mean()
    tab.columns = [c.replace("score_", "") for c in tab.columns]
    sizes = adata.obs["leiden"].value_counts().sort_index()

    genes_all = sorted({g for v in sets.values() for g in v if g in adata.var_names})
    expr = adata[:, genes_all].X
    expr = expr.toarray() if hasattr(expr, "toarray") else np.asarray(expr)
    df = pd.DataFrame(expr, columns=genes_all, index=adata.obs_names)
    lab = adata.obs["leiden"].astype(str).values
    mean_expr = df.groupby(lab, observed=True).mean()
    pct_expr = df.gt(0).groupby(lab, observed=True).mean() * 100
    sizes.index = sizes.index.astype(str)
    mean_expr.index = mean_expr.index.astype(str)
    pct_expr.index = pct_expr.index.astype(str)
    tab.index = tab.index.astype(str)

    out = pd.concat([sizes.rename("n_cells"), tab.round(3)], axis=1)
    out.to_csv(os.path.join(RES, f"cluster_scores_{run}.csv"))
    mean_expr.round(2).to_csv(os.path.join(RES, f"cluster_mean_expression_{run}.csv"))
    pct_expr.round(1).to_csv(os.path.join(RES, f"cluster_pct_expression_{run}.csv"))

    if mode == "report":
        pd.set_option("display.width", 250, "display.max_columns", 60)
        print(f"\n=== {run}: cluster x marker-set scores (mean per cluster)")
        print(out.round(2).to_string())
        print(f"\n=== {run}: mean log-normalised expression of individual markers")
        print(mean_expr.round(2).to_string())
        print(f"\n=== {run}: % cells expressing")
        print(pct_expr.round(0).to_string())
        print(f"\n=== {run}: cells per tissue")
        print(pd.crosstab(adata.obs["leiden"], adata.obs["tissue"]).to_string())
        return

    mp = pd.read_csv(os.path.join(RES, f"cluster_annotation_{run}.csv"), dtype={"leiden": str})
    m = dict(zip(mp["leiden"].astype(str), mp["celltype"]))
    adata.obs["celltype"] = adata.obs["leiden"].astype(str).map(m)
    missing = adata.obs["celltype"].isna()
    if missing.any():
        print(f"  [warn] {missing.sum()} cells in unmapped clusters: "
              f"{sorted(adata.obs.loc[missing,'leiden'].unique())}")
        adata.obs.loc[missing, "celltype"] = "Unassigned"
    adata.obs["celltype"] = adata.obs["celltype"].astype(str)
    # score_* columns carry "/" in a few names, which h5ad keys forbid
    adata.obs = adata.obs.drop(columns=[c for c in adata.obs.columns if c.startswith("score_")],
                               errors="ignore")
    adata.write_h5ad(os.path.join(OUT, f"{run}.h5ad"), compression="gzip")
    print(f"\n[{run}] cell type composition (all samples):")
    print(adata.obs["celltype"].value_counts().to_string())
    print(pd.crosstab(adata.obs["tissue"], adata.obs["celltype"]).to_string())


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
