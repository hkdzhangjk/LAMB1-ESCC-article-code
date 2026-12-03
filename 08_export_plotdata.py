"""Export per-cell / per-pair plot data for the runs so R can bundle them into .rds.

usage: python 08_export_plotdata.py [run ...]    (default: GSE188900 GSE145370 INTEGRATED)
"""
import os
import sys
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

WORK = r"C:\Users\17407\Desktop\GSE_WEB\escc_work"
PROJ = r"C:\Users\17407\DoubaoWork\chats\2026-11-13\new-chat"
RES = os.path.join(PROJ, "results")
STAGE = os.path.join(WORK, "_rds_stage")
os.makedirs(STAGE, exist_ok=True)
GENES = ["LAMB1", "LAMB3", "LAMC2", "CDC25B"]
SIX = ["B cells", "T cells", "Myeloid cells", "Fibroblasts", "Plasma cells",
       "Epithelial cells", "Endothelial cells"]

SIX = ["B cells", "T cells", "Myeloid cells", "Fibroblasts", "Plasma cells",
       "Epithelial cells", "Endothelial cells"]
RUNS = sys.argv[1:] if len(sys.argv) > 1 else ["GSE188900", "GSE145370", "INTEGRATED"]

for run in RUNS:
    ctfile = os.path.join(RES, f"celltype_set_{run}.txt")
    if os.path.exists(ctfile):
        SIX_RUN = [l.strip() for l in open(ctfile, encoding="utf-8") if l.strip()]
    else:
        SIX_RUN = SIX
    print("==", run, flush=True)
    a = sc.read_h5ad(os.path.join(WORK, "proc", f"{run}.h5ad"))
    obs = a.obs.copy()
    obs["cell"] = obs.index.astype(str)

    # ---- panel A: QC metrics per cell
    qc = pd.DataFrame({
        "cell": obs["cell"].values,
        "sample": obs["sample"].astype(str).values,
        "tissue": obs["tissue"].astype(str).values,
        "nFeature_RNA": obs["n_genes_by_counts"].astype(float).values,
        "percent.mt": obs["pct_counts_mt"].astype(float).values,
        "nCount_RNA": obs["total_counts"].astype(float).values,
    })
    qc.to_csv(os.path.join(STAGE, f"qc_{run}.csv"), index=False)

    # ---- panel B: tSNE coordinates + identity
    xy = np.asarray(a.obsm["X_tsne"], dtype=float)
    ts = pd.DataFrame({
        "cell": obs["cell"].values,
        "tSNE_1": xy[:, 0], "tSNE_2": xy[:, 1],
        "celltype": obs["celltype"].astype(str).values,
        "tissue": obs["tissue"].astype(str).values,
        "sample": obs["sample"].astype(str).values,
        "leiden": obs["leiden"].astype(str).values,
    })
    ts.to_csv(os.path.join(STAGE, f"tsne_{run}.csv"), index=False)

    # ---- panel C: the four genes per cell
    present = [g for g in GENES if g in a.var_names]
    missing = [g for g in GENES if g not in a.var_names]
    sub = a[:, present].X
    sub = sub.toarray() if sp.issparse(sub) else np.asarray(sub)
    gdf = pd.DataFrame(sub, columns=present)
    for g in missing:
        gdf[g] = np.nan
    gdf = gdf[GENES]
    gdf.insert(0, "cell", obs["cell"].values)
    gdf["celltype"] = obs["celltype"].astype(str).values
    gdf["tissue"] = obs["tissue"].astype(str).values
    gdf = gdf[["cell", "celltype", "tissue"] + GENES]
    gdf.to_csv(os.path.join(STAGE, f"genes_{run}.csv"), index=False)
    print("  genes present:", present, "missing:", missing, flush=True)

    # ---- panel C summary (mean / pct by celltype x tissue)
    s = gdf[gdf.celltype.isin(SIX_RUN)]
    mean_t = s.groupby(["celltype", "tissue"], observed=True)[GENES].mean().round(3)
    pct_t = s.groupby(["celltype", "tissue"], observed=True)[GENES].apply(
        lambda d: (d > 0).mean() * 100).round(1)
    mean_t.to_csv(os.path.join(STAGE, f"gene_mean_{run}.csv"))
    pct_t.to_csv(os.path.join(STAGE, f"gene_pct_{run}.csv"))

    # ---- panels D/E: interaction counts and strength per source->target
    cnt = pd.read_csv(os.path.join(RES, f"ccc_counts_by_pair_{run}.csv"))
    stg = pd.read_csv(os.path.join(RES, f"ccc_strength_by_pair_{run}.csv"))
    cnt.to_csv(os.path.join(STAGE, f"ccc_counts_{run}.csv"), index=False)
    stg.to_csv(os.path.join(STAGE, f"ccc_strength_{run}.csv"), index=False)

    # ---- composition + cluster annotation
    ct = pd.crosstab(obs["celltype"].astype(str), obs["tissue"].astype(str))
    ct.to_csv(os.path.join(STAGE, f"celltype_tissue_{run}.csv"))
    comp = os.path.join(RES, f"composition_per_sample_{run}.csv")
    if os.path.exists(comp):
        pd.read_csv(comp).to_csv(os.path.join(STAGE, f"composition_{run}.csv"), index=False)

    print(f"  cells {a.n_obs}, genes {a.n_vars}", flush=True)
    del a, sub, gdf, s
    import gc
    gc.collect()
print("done")
