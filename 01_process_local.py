#!/usr/bin/env python3
"""
ESCC two-dataset pipeline, local Windows port of 01_process.py / 06_integrate.py.

  stage 1  per-sample 10x load -> QC -> doublet removal -> proc_samples/<sample>.h5ad
  stage 2  concat (on disk) -> normalise -> HVG -> scale/PCA -> Harmony(sample)
           -> neighbours -> Leiden -> UMAP -> tSNE(openTSNE) -> proc/<run>.h5ad

Runs:
  GSE145370   7 tumour (S*_A) + 7 adjacent normal (S*_B), paired
  GSE188900   7 tumour + 1 distal normal (Patient6_normal)
  INTEGRATED  both datasets pooled, batch = sample

Usage: python process.py <run> [--qc-only]
"""
import os, sys, gc, json, gzip
import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad

sc.settings.verbosity = 1
SEED = 0
np.random.seed(SEED)
sc.settings.n_jobs = 8

WORK = r"C:\Users\17407\Desktop\GSE_WEB\escc_work"
GEO = os.path.join(WORK, "geo")
PER = os.path.join(WORK, "proc_samples")
OUT = os.path.join(WORK, "proc")
PROJ = r"C:\Users\17407\DoubaoWork\chats\2026-11-13\new-chat"
RES = os.path.join(PROJ, "results")
os.makedirs(PER, exist_ok=True)
os.makedirs(OUT, exist_ok=True)
os.makedirs(RES, exist_ok=True)

HB = ["HBA1", "HBA2", "HBB", "HBD", "HBM", "HBQ1", "HBZ"]

META = {}
for _s in ["133A", "134A", "135A", "149A", "150A", "158A", "159A"]:
    META[f"S{_s}"] = dict(dataset="GSE145370", patient=f"S{_s[:-1]}", tissue="Tumor")
for _s in ["133B", "134B", "135B", "149B", "150B", "158B", "159B"]:
    META[f"S{_s}"] = dict(dataset="GSE145370", patient=f"S{_s[:-1]}", tissue="Normal")
for _i in range(1, 6):
    META[f"Patient{_i}"] = dict(dataset="GSE188900", patient=f"Patient{_i}", tissue="Tumor")
META["Patient6_ESCC1"] = dict(dataset="GSE188900", patient="Patient6", tissue="Tumor")
META["Patient6_ESCC2"] = dict(dataset="GSE188900", patient="Patient6", tissue="Tumor")
META["Patient6_normal"] = dict(dataset="GSE188900", patient="Patient6", tissue="Normal")

for _i in range(1, 5):
    META[f"L{_i}"] = dict(dataset="GSE203067", patient=f"P{_i}", tissue="Metastasis")
for _i in range(1, 5):
    META[f"N{_i}"] = dict(dataset="GSE203067", patient=f"P{_i}", tissue="Normal")
for _i in range(1, 5):
    META[f"T{_i}"] = dict(dataset="GSE203067", patient=f"P{_i}", tissue="Tumor")

RUNS = {"GSE145370": ["GSE145370"], "GSE188900": ["GSE188900"], "GSE203067": ["GSE203067"],
        "INTEGRATED": ["GSE145370", "GSE188900", "GSE203067"]}

# per-dataset QC override: GSE203067 uses lower-bound-only filtering
# (nFeature >= 500, nCount >= 500, no upper cap, no mt / HB cut)
QC_OVERRIDE = {
    "GSE203067": dict(min_genes=500, min_counts=500,
                     max_genes=np.inf, max_pct_mt=np.inf, max_pct_hb=np.inf),
}


def sample_dirs():
    """sample -> matrix directory for both datasets"""
    m145 = json.load(open(os.path.join(GEO, "GSE145370_manifest.json"), encoding="utf-8"))
    d = {r["sample"]: r["dir"] for r in m145}
    base = os.path.join(GEO, "GSE188900")
    for s in sorted(os.listdir(base)):
        p = os.path.join(base, s)
        if os.path.isdir(p):
            d[s] = p
    return d


def _open_text(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p, "rt")


def _pick(d, prefixes):
    """first file in d whose name starts with any of the prefixes (gz or plain)"""
    files = sorted(os.listdir(d))
    for pre in prefixes:
        hit = [x for x in files if x.startswith(pre)]
        if hit:
            return os.path.join(d, hit[0])
    raise FileNotFoundError(f"{prefixes} not found in {d}")


def load_sample(sample, path):
    """10x mtx + barcodes + features, tolerant to mixed gz / plain files (Patient5)."""
    mtx = _pick(path, ["matrix.mtx"])
    barc = _pick(path, ["barcodes.tsv"])
    feat = _pick(path, ["features.tsv", "genes.tsv"])
    a = sc.read_mtx(mtx)                    # genes x cells
    a = a.T.copy()
    a.X = a.X.tocsr().astype(np.float32)
    with _open_text(barc) as fh:
        bc = [l.strip() for l in fh if l.strip()]
    with _open_text(feat) as fh:
        rows = [l.rstrip("\r\n").split("\t") for l in fh if l.strip()]
    symbols = [r[1] if len(r) > 1 and r[1] else r[0] for r in rows]
    a.var_names = pd.Index(symbols, dtype=object)
    a.var_names_make_unique()
    a.obs_names = [f"{sample}_{b}" for b in bc]
    a.obs["sample"] = sample
    return a


def qc_one(a, sample, min_genes=300, min_counts=500, max_genes=6000,
           max_pct_mt=20.0, max_pct_hb=5.0):
    log = {"sample": sample, "dataset": META[sample]["dataset"], "n_cells_raw": a.n_obs}
    a.X = a.X.astype(np.float32)
    sym = a.var_names.str.upper()
    a.var["mt"] = np.asarray(sym.str.startswith("MT-"))
    a.var["hb"] = np.asarray(pd.Index(sym).isin(HB))
    sc.pp.calculate_qc_metrics(a, qc_vars=["mt", "hb"], percent_top=None, log1p=False, inplace=True)

    m = (a.obs["n_genes_by_counts"] >= min_genes) & (a.obs["total_counts"] >= min_counts)
    a = a[np.asarray(m)].copy()
    m = a.obs["n_genes_by_counts"] <= max_genes
    a = a[np.asarray(m)].copy()
    m = a.obs["pct_counts_mt"] < max_pct_mt
    a = a[np.asarray(m)].copy()
    m = a.obs["pct_counts_hb"] < max_pct_hb
    a = a[np.asarray(m)].copy()
    log["n_cells_qc"] = int(a.n_obs)

    a.obs["doublet_score"] = 0.0
    a.obs["predicted_doublet"] = False
    try:
        if a.n_obs >= 500:
            sc.pp.scrublet(a, expected_doublet_rate=0.06, random_state=SEED,
                           n_prin_comps=min(30, max(10, a.n_obs // 100)), verbose=False)
    except Exception as ex:
        print(f"  scrublet failed for {sample}: {ex}", flush=True)
        a.obs["predicted_doublet"] = False
    log["n_predicted_doublets"] = int(a.obs["predicted_doublet"].sum())
    a = a[~np.asarray(a.obs["predicted_doublet"])].copy()
    log["n_cells_out"] = int(a.n_obs)

    a.obs["sample"] = sample
    a.obs["patient"] = META[sample]["patient"]
    a.obs["tissue"] = META[sample]["tissue"]
    a.obs["dataset"] = META[sample]["dataset"]
    a.obs = a.obs.drop(columns=["doublet_score", "predicted_doublet"], errors="ignore")
    return a, log


def stage_samples():
    dirs = sample_dirs()
    logs, todo = [], []
    for s in sorted(dirs):
        f = os.path.join(PER, f"{s}.h5ad")
        if os.path.exists(f):
            continue
        todo.append((s, dirs[s]))
    print(f"{len(todo)} samples to load ({len(dirs)-len(todo)} cached)", flush=True)
    for s, p in todo:
        a = load_sample(s, p)
        a, lg = qc_one(a, s, **QC_OVERRIDE.get(META[s]["dataset"], {}))
        a.write_h5ad(os.path.join(PER, f"{s}.h5ad"), compression="gzip")
        logs.append(lg)
        print(f"  {s}: raw {lg['n_cells_raw']} -> qc {lg['n_cells_qc']} -> "
              f"doublets {lg['n_predicted_doublets']} -> {lg['n_cells_out']}", flush=True)
        del a
        gc.collect()
    stage_203067(logs)
    old = os.path.join(RES, "qc_per_sample.csv")
    new = pd.DataFrame(logs)
    if os.path.exists(old):
        new = pd.concat([pd.read_csv(old), new], ignore_index=True).drop_duplicates("sample")
    new.sort_values("sample").to_csv(old, index=False)


def stage_203067(logs):
    """GSE203067 ships as one combined matrix; split it per sample and QC each of them."""
    samples = [s for s in META if META[s]["dataset"] == "GSE203067"]
    todo = [s for s in sorted(samples) if not os.path.exists(os.path.join(PER, f"{s}.h5ad"))]
    if not todo:
        return
    src = os.path.join(GEO, "GSE203067", "GSE203067_raw.h5ad")
    if not os.path.exists(src):
        print("GSE203067: raw h5ad missing, skipping")
        return
    print(f"GSE203067: splitting {len(todo)} samples from the combined matrix", flush=True)
    full = sc.read_h5ad(src)
    for s in todo:
        a = full[np.asarray(full.obs["sample"] == s)].copy()
        a, lg = qc_one(a, s, **QC_OVERRIDE.get(META[s]["dataset"], {}))
        a.write_h5ad(os.path.join(PER, f"{s}.h5ad"), compression="gzip")
        logs.append(lg)
        print(f"  {s}: raw {lg['n_cells_raw']} -> qc {lg['n_cells_qc']} -> "
              f"doublets {lg['n_predicted_doublets']} -> {lg['n_cells_out']}", flush=True)
        del a
        gc.collect()
    del full
    gc.collect()


def stage_embed(run, resolution=0.8, perplexity=30):
    import harmonypy as hm
    from openTSNE import TSNE

    datasets = RUNS[run]
    files = [os.path.join(PER, f"{s}.h5ad") for s in sorted(META)
             if META[s]["dataset"] in datasets and os.path.exists(os.path.join(PER, f"{s}.h5ad"))]
    merged = os.path.join(OUT, f"{run}_raw.h5ad")
    if os.path.exists(merged):
        print(f"[{run}] reusing merged {merged}", flush=True)
    else:
        print(f"[{run}] merging {len(files)} samples", flush=True)
        ad.experimental.concat_on_disk(files, merged, join="outer", fill_value=0,
                                       index_unique="-", label="sample_file")
    adata = sc.read_h5ad(merged)
    print(f"[{run}] merged {adata.shape}", flush=True)
    # block-wise gene detection counts (avoids a full CSR->CSC transpose on 250k cells)
    det = np.zeros(adata.n_vars, dtype=np.int32)
    for i in range(0, adata.n_obs, 40000):
        blk = adata.X[i:i + 40000]
        det += np.asarray((blk > 0).sum(axis=0)).ravel().astype(np.int32)
        del blk
    keep = np.asarray(det >= 10)
    print(f"[{run}] genes kept {int(keep.sum())}/{adata.n_vars}", flush=True)
    adata = adata[:, keep].copy()
    gc.collect()
    adata.X = adata.X.astype(np.float32)

    # QC per sample was already applied; QC metrics are recomputed on the merged set
    # (they feed panel A)
    adata.var["mt"] = np.asarray(adata.var_names.str.upper().str.startswith("MT-"))
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)

    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=2000, batch_key="sample",
                                flavor="seurat", subset=False)
    hv = adata[:, adata.var["highly_variable"].values].copy()
    sc.pp.scale(hv, max_value=10)
    hv.X = np.asarray(hv.X, dtype=np.float32)
    sc.pp.pca(hv, n_comps=50, svd_solver="randomized", random_state=SEED,
              chunked=True, chunk_size=20000)
    adata.obsm["X_pca"] = np.asarray(hv.obsm["X_pca"], dtype=np.float32).copy()
    del hv
    gc.collect()

    print(f"[{run}] harmony", flush=True)
    ho = hm.run_harmony(adata.obsm["X_pca"], adata.obs, "sample",
                        random_state=SEED, max_iter_harmony=20, verbose=False)
    Z = np.asarray(ho.Z_corr, dtype=np.float32)
    adata.obsm["X_pca_harmony"] = Z.T if Z.shape[0] != adata.n_obs else Z

    print(f"[{run}] neighbours + leiden", flush=True)
    sc.pp.neighbors(adata, n_neighbors=20, n_pcs=30, use_rep="X_pca_harmony", random_state=SEED)
    sc.tl.leiden(adata, resolution=resolution, key_added="leiden", flavor="igraph",
                 n_iterations=2, directed=False, random_state=SEED)
    print(f"[{run}] umap", flush=True)
    sc.tl.umap(adata, random_state=SEED, min_dist=0.3)

    print(f"[{run}] tSNE (openTSNE)", flush=True)
    emb = TSNE(n_components=2, perplexity=perplexity, n_jobs=16, random_state=SEED,
               initialization="pca", negative_gradient_method="fft").fit(
        adata.obsm["X_pca_harmony"][:, :30])
    adata.obsm["X_tsne"] = np.asarray(emb, dtype=np.float32)

    out = os.path.join(OUT, f"{run}.h5ad")
    adata.write_h5ad(out, compression="gzip")
    os.remove(merged)
    print(f"[{run}] saved {out}: {adata.n_obs} cells, {adata.n_vars} genes, "
          f"{adata.obs['leiden'].nunique()} clusters", flush=True)


if __name__ == "__main__":
    run = sys.argv[1]
    stage_samples()
    if "--qc-only" not in sys.argv:
        res = 1.0 if run == "INTEGRATED" else 0.8
    prx = 50 if run == "INTEGRATED" else 30
    if "--qc-only" not in sys.argv:
        stage_embed(run, resolution=res, perplexity=prx)
