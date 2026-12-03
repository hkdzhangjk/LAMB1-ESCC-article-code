#!/usr/bin/env python3
"""
Stage GSE203067 (ESCC primary / adjacent normal / lymph-node metastasis, 12 samples).

GEO ships ONE combined 10x matrix; the sample of each cell is encoded in the barcode
suffix ("-1".."-12", see GSE203067_README_barcode-descriptions.txt):

  1-4   ESCC_L1..L4   lymph-node metastasis of P1..P4
  5-8   ESCC_N1..N4   adjacent normal of P1..P4
  9-12  ESCC_T1..T4   primary tumour of P1..P4

Output: <WORK>/geo/GSE203067/GSE203067_raw.h5ad  (raw counts, obs = sample/patient/tissue)
"""
import os
import gzip
import numpy as np
import pandas as pd
import scanpy as sc

WORK = r"C:\Users\17407\Desktop\GSE_WEB\escc_work"
RAW = r"C:\Users\17407\Desktop\GSE_WEB\GSE203067_RAW"
OUT = os.path.join(WORK, "geo", "GSE203067")
os.makedirs(OUT, exist_ok=True)

DESC = {1: ("L1", "Metastasis"), 2: ("L2", "Metastasis"), 3: ("L3", "Metastasis"), 4: ("L4", "Metastasis"),
        5: ("N1", "Normal"), 6: ("N2", "Normal"), 7: ("N3", "Normal"), 8: ("N4", "Normal"),
        9: ("T1", "Tumor"), 10: ("T2", "Tumor"), 11: ("T3", "Tumor"), 12: ("T4", "Tumor")}


def main():
    target = os.path.join(OUT, "GSE203067_raw.h5ad")
    if os.path.exists(target):
        print("already staged:", target)
        return

    mtx = os.path.join(RAW, "GSE203067_matrix.mtx.gz")
    feat = os.path.join(RAW, "GSE203067_features.tsv.gz")
    barc = os.path.join(RAW, "GSE203067_barcodes.tsv.gz")

    print("reading matrix ...", flush=True)
    a = sc.read_mtx(mtx)                     # genes x cells
    a = a.T.copy()
    a.X = a.X.tocsr().astype(np.float32)

    with gzip.open(feat, "rt") as fh:
        rows = [l.rstrip("\r\n").split("\t") for l in fh if l.strip()]
    symbols = [r[1] if len(r) > 1 and r[1] else r[0] for r in rows]
    a.var_names = pd.Index(symbols, dtype=object)
    a.var_names_make_unique()

    with gzip.open(barc, "rt") as fh:
        bc = [l.strip() for l in fh if l.strip()]
    a.obs_names = bc
    a.obs_names_make_unique()

    suffix = pd.Index([b.split("-")[-1] for b in bc])
    smp = suffix.map(lambda x: DESC[int(x)][0] if x.isdigit() and int(x) in DESC else "NA")
    tis = suffix.map(lambda x: DESC[int(x)][1] if x.isdigit() and int(x) in DESC else "NA")
    a.obs["sample"] = pd.Categorical(smp)
    a.obs["tissue"] = pd.Categorical(tis)
    a.obs["patient"] = pd.Categorical([s[1:] for s in smp])
    a.obs["dataset"] = "GSE203067"

    print(a.shape, a.obs["sample"].value_counts().to_dict(), flush=True)
    sc.pp.filter_genes(a, min_cells=3)
    print("after gene filter:", a.shape, flush=True)

    a.write_h5ad(target, compression="gzip")
    print("saved", target, flush=True)


if __name__ == "__main__":
    main()
    print(np.__version__)
