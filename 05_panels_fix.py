#!/usr/bin/env python3
"""
Revised standalone panel figures for INTEGRATED (fix round):
  A  QC violins nFeature_RNA / percent.mt / nCount_RNA, Normal vs Tumor
     - no upper cutoff: metrics recomputed from RAW matrices, lower-bound only,
       no nFeature>6000 / mt>20% / HB cap; y-axis autoscales to full range
  B  tSNE split Normal | Tumor with donut composition
  C  LAMB1 / LAMB3 / LAMC2 / CDC25B violins, yellow filled
  D  CCC number / strength bars
  E  differential interaction number / strength heatmaps; row labels do not
     collide with the sender colour strip

Only standalone panels are saved; no composite multipanel figure.

Usage: python 05_panels_fix.py INTEGRATED [--recompute-ccc]
"""
import os, sys, gc, gzip, json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import gridspec
from matplotlib.patches import Rectangle
import matplotlib.patheffects as pe
import scanpy as sc
import scipy.sparse as sp
from scipy.stats import mannwhitneyu, ttest_ind

WORK = r"C:\Users\17407\Desktop\GSE_WEB\escc_work"
OUT = os.path.join(WORK, "proc")
PROJ = r"C:\Users\17407\DoubaoWork\chats\2026-11-13\new-chat"
FIG = os.path.join(PROJ, os.environ.get("FIG_DIR", "figures/6markers_fix"))
RES = os.path.join(PROJ, "results")
os.makedirs(FIG, exist_ok=True); os.makedirs(RES, exist_ok=True)
RNG = np.random.default_rng(0)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "axes.unicode_minus": False, "font.size": 8.5,
    "axes.linewidth": 0.9, "xtick.major.width": 0.9, "ytick.major.width": 0.9,
    "axes.spines.top": False, "axes.spines.right": False,
    "savefig.dpi": 400,
})

COLORS = {
    "B cells": "#E64B35", "T cells": "#4DBBD5", "Epithelial cells": "#F39B7F",
    "Fibroblasts": "#8491B4", "Myeloid cells": "#3C5488", "Endothelial cells": "#00A087",
    "Plasma cells": "#DC0000", "Mast cells": "#7E6148", "DC": "#91D1C2", "pDC": "#B09C85",
    "NK cells": "#FDBF6F", "Proliferating cells": "#A20056", "Proliferating": "#A20056",
    "SMC/pericyte": "#7F7F7F", "Neutrophils": "#999999",
    "Neuroendocrine cells": "#B2DF8A", "Erythrocytes": "#67001F", "Nerve/Schwann": "#B2DF8A",
    "Unassigned": "#D9D9D9", "Doublets": "#D9D9D9",
}
DROP = {"Doublets", "Unassigned", "Low-quality"}
SIX = ["B cells", "T cells", "Myeloid cells", "Fibroblasts", "Plasma cells",
       "Epithelial cells", "Endothelial cells"]
COND_COLORS = {"Normal": "#E8544C", "Tumor": "#2AB0C4"}
GENES = ["LAMB1", "LAMB3", "LAMC2", "CDC25B"]
YELLOW = "#FFD93D"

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


def celltype_set(run):
    f = os.path.join(RES, f"celltype_set_{run}.txt")
    if os.path.exists(f):
        with open(f, encoding="utf-8") as fh:
            t = [l.strip() for l in fh if l.strip()]
        if t:
            return t
    return SIX


# ------------------------------------------------------- raw QC (no upper cap)
def _open_text(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p, "rt")


def _pick(d, prefixes):
    files = sorted(os.listdir(d))
    for pre in prefixes:
        hit = [x for x in files if x.startswith(pre)]
        if hit:
            return os.path.join(d, hit[0])
    raise FileNotFoundError(f"{prefixes} not found in {d}")


def _qc_metrics(a):
    a.X = a.X.astype(np.float32)
    sym = a.var_names.str.upper()
    a.var["mt"] = np.asarray(sym.str.startswith("MT-"))
    a.var["hb"] = np.asarray(pd.Index(sym).isin(HB))
    sc.pp.calculate_qc_metrics(a, qc_vars=["mt", "hb"], percent_top=None,
                               log1p=False, inplace=True)
    return a


def raw_qc_frame(run):
    """QC metrics from raw matrices, lower-bound filtering only (no upper cap)."""
    out_csv = os.path.join(RES, f"raw_qc_{run}.csv")
    if os.path.exists(out_csv):
        return pd.read_csv(out_csv)

    rows = []
    GEO = os.path.join(WORK, "geo")

    # GSE145370 + GSE188900 from 10x mtx
    m145 = json.load(open(os.path.join(GEO, "GSE145370_manifest.json"), encoding="utf-8"))
    dirs = {r["sample"]: r["dir"] for r in m145}
    base188 = os.path.join(GEO, "GSE188900")
    for s in sorted(os.listdir(base188)):
        p = os.path.join(base188, s)
        if os.path.isdir(p):
            dirs[s] = p
    for s in sorted(dirs):
        if META[s]["dataset"] not in ("GSE145370", "GSE188900"):
            continue
        a = sc.read_mtx(_pick(dirs[s], ["matrix.mtx"])).T.copy()
        a.X = a.X.tocsr().astype(np.float32)
        with _open_text(_pick(dirs[s], ["barcodes.tsv"])) as fh:
            bc = [l.strip() for l in fh if l.strip()]
        with _open_text(_pick(dirs[s], ["features.tsv", "genes.tsv"])) as fh:
            rows_f = [l.rstrip("\r\n").split("\t") for l in fh if l.strip()]
        a.var_names = pd.Index([r[1] if len(r) > 1 and r[1] else r[0] for r in rows_f],
                              dtype=object)
        a.var_names_make_unique()
        a.obs_names = [f"{s}_{b}" for b in bc]
        a = _qc_metrics(a)
        min_g, min_c = 300, 500
        m = ((a.obs["n_genes_by_counts"] >= min_g) &
             (a.obs["total_counts"] >= min_c))
        a = a[np.asarray(m)].copy()
        rows.append(pd.DataFrame({
            "sample": s, "tissue": META[s]["tissue"],
            "nFeature_RNA": a.obs["n_genes_by_counts"].to_numpy(float),
            "percent.mt": a.obs["pct_counts_mt"].to_numpy(float),
            "nCount_RNA": a.obs["total_counts"].to_numpy(float)}))
        print(f"  raw QC {s}: {a.n_obs} cells", flush=True)
        del a; gc.collect()

    # GSE203067 from combined raw h5ad
    full = sc.read_h5ad(os.path.join(GEO, "GSE203067", "GSE203067_raw.h5ad"))
    for s in sorted(full.obs["sample"].unique()):
        a = full[np.asarray(full.obs["sample"] == s)].copy()
        a = _qc_metrics(a)
        m = ((a.obs["n_genes_by_counts"] >= 500) &
             (a.obs["total_counts"] >= 500))
        a = a[np.asarray(m)].copy()
        rows.append(pd.DataFrame({
            "sample": s, "tissue": META[s]["tissue"],
            "nFeature_RNA": a.obs["n_genes_by_counts"].to_numpy(float),
            "percent.mt": a.obs["pct_counts_mt"].to_numpy(float),
            "nCount_RNA": a.obs["total_counts"].to_numpy(float)}))
        print(f"  raw QC {s}: {a.n_obs} cells", flush=True)
        del a; gc.collect()
    del full; gc.collect()

    df = pd.concat(rows, ignore_index=True)
    df.to_csv(out_csv, index=False)
    print(f"  raw QC cached {out_csv}: {len(df)} cells", flush=True)
    return df


# ----------------------------------------------------------------- drawing utils
def violins(ax, data, positions, width=0.72, face="#f2f2f2", edge="#666666",
            zorder=1, lw=0.7, alpha=0.65):
    parts = ax.violinplot(data, positions=positions, widths=width, showextrema=False)
    for pc in parts["bodies"]:
        pc.set_facecolor(face); pc.set_edgecolor(edge); pc.set_linewidth(lw)
        pc.set_alpha(alpha); pc.set_zorder(zorder)


def strip(ax, data, positions, width=0.6, size=0.5, alpha=0.9, color="black"):
    for d, p in zip(data, positions):
        if len(d) == 0:
            continue
        x = p + RNG.uniform(-width / 2, width / 2, len(d))
        ax.scatter(x, d, s=size, c=color, alpha=alpha, linewidths=0, rasterized=True)


def _letter(fig, letter, spec, dx=-0.048, dy=0.012, size=20):
    bb = spec.get_position(fig)
    fig.text(bb.x0 + dx, bb.y1 + dy, letter, fontsize=size, fontweight="bold",
             va="top", ha="left")


# ------------------------------------------------------------------------- A
def panel_A(axs, qc_df):
    qc = qc_df[qc_df["tissue"].isin(["Normal", "Tumor"])]
    metrics = [("nFeature_RNA", "nFeature_RNA"), ("percent.mt", "percent.mt"),
               ("nCount_RNA", "nCount_RNA")]
    for ax, (col, label) in zip(axs, metrics):
        n = qc.loc[qc.tissue == "Normal", col].to_numpy(dtype=float)
        t = qc.loc[qc.tissue == "Tumor", col].to_numpy(dtype=float)
        strip(ax, [n, t], [0, 1], width=0.52, size=0.4, alpha=0.85)
        violins(ax, [n, t], [0, 1], width=0.66, face="none", edge="#4d4d4d",
                zorder=4, lw=0.8, alpha=1.0)
        ax.set_xticks([0, 1]); ax.set_xticklabels(["Normal", "Tumor"],
                                                  fontsize=8, rotation=45, ha="right")
        ax.set_xlabel("Identity", fontsize=9, labelpad=1)
        ax.set_ylabel(label, fontsize=9)
        ax.set_title(label, fontsize=9.5, fontweight="bold", pad=4)
        ax.tick_params(labelsize=7.5, pad=2, length=3)
        ax.grid(axis="y", ls=":", lw=.5, color="#cccccc")
        ax.set_axisbelow(True)
        # no upper cap: autoscale to the full observed range, small headroom only
        ax.relim(); ax.autoscale_view(scalex=True, scaley=True)
        ax.margins(y=0.05)


def _p_stars(p):
    if not np.isfinite(p):
        return "ns"
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return "ns"


# ------------------------------------------------------------------------- C
def panel_C(axs, adata, genes, test="mwu"):
    obs = adata.obs
    sub = adata[:, genes]
    X = sub.X
    X = X.toarray() if sp.issparse(X) else np.asarray(X)
    for j, (ax, g) in enumerate(zip(axs, genes)):
        vals = []
        for ct in SIX:
            for tissue in ("Normal", "Tumor"):
                m = (obs["celltype"].values == ct) & (obs["tissue"].values == tissue)
                vals.append(X[m, j])
        pos = np.arange(len(vals))
        strip(ax, vals, pos, width=0.34, size=0.35, alpha=0.8)
        parts = ax.violinplot(vals, positions=pos, widths=0.46, showextrema=False)
        for k, pc in enumerate(parts["bodies"]):
            cond = "Normal" if k % 2 == 0 else "Tumor"
            pc.set_facecolor(COND_COLORS[cond]); pc.set_edgecolor("#4d4d4d")
            pc.set_linewidth(0.7); pc.set_alpha(0.75); pc.set_zorder(4)
        ax.set_xticks(pos)
        ax.set_xticklabels(["N" if i % 2 == 0 else "T" for i in range(len(pos))],
                           fontsize=7, rotation=45, ha="right")
        ax.set_ylabel("Expression Level", fontsize=8.5)
        ax.set_title(g, fontsize=9.5, fontweight="bold", pad=3)
        ax.tick_params(axis="y", labelsize=7, pad=1)
        ax.grid(axis="y", ls=":", lw=.5, color="#cccccc")
        ax.set_axisbelow(True)
        ax.set_xlim(-1.05, len(pos) - 0.15)

        # ---- Normal vs Tumor Wilcoxon brackets + p-values, per cell type
        ymax = max(float(np.max(v)) for v in vals if len(v) > 0)
        ymax = ymax if ymax > 0 else 1.0
        yb = ymax * 1.08
        for i, ct in enumerate(SIX):
            n, t = vals[2 * i], vals[2 * i + 1]
            if len(n) >= 3 and len(t) >= 3:
                if test == "welch":
                    p = ttest_ind(n, t, equal_var=False).pvalue
                else:
                    p = mannwhitneyu(n, t, alternative="two-sided").pvalue
                lab = _p_stars(p)
            else:
                lab = "ns"
            x0, x1 = 2 * i - 0.30, 2 * i + 1 + 0.30
            ax.plot([x0, x0, x1, x1], [yb - ymax * 0.04, yb, yb, yb - ymax * 0.04],
                    lw=0.6, c="black", clip_on=False)
            ax.text(2 * i + 0.5, yb + ymax * 0.02, lab, ha="center", va="bottom",
                    fontsize=6, clip_on=False)
        ax.set_ylim(0, ymax * 1.22)

        # ---- cell-type names on a second strip below the N/T tick labels
        trans = ax.get_xaxis_transform()
        for i, ct in enumerate(SIX):
            ax.text(2 * i + 0.5, -0.30, ct.replace(" cells", ""), transform=trans,
                    ha="right", va="top", fontsize=6.8, rotation=45,
                    rotation_mode="anchor", clip_on=False)


# ----------------------------------------------------- patient-level comparison
def patient_gene_table(adata):
    """Per-patient mean expression of the four genes, Normal / Tumor only."""
    obs = adata.obs
    sub = adata[:, GENES]
    X = sub.X
    X = X.toarray() if sp.issparse(X) else np.asarray(X)
    rows = []
    for j, g in enumerate(GENES):
        df = pd.DataFrame({"patient": obs["patient"].values,
                           "tissue": obs["tissue"].values, "v": X[:, j]})
        pm = (df[df.tissue.isin(["Normal", "Tumor"])]
              .groupby(["patient", "tissue"], observed=True)["v"].mean().reset_index())
        pm["gene"] = g
        rows.append(pm.rename(columns={"v": "mean"}))
    return pd.concat(rows, ignore_index=True)


def panel_F(axs, pt, test="mwu"):
    for ax, g in zip(axs, GENES):
        sub = pt[pt.gene == g]
        n = sub.loc[sub.tissue == "Normal", "mean"].to_numpy(dtype=float)
        t = sub.loc[sub.tissue == "Tumor", "mean"].to_numpy(dtype=float)
        bp = ax.boxplot([n, t], positions=[0, 1], widths=0.5, showfliers=False,
                        patch_artist=True)
        for patch, c in zip(bp["boxes"], [COND_COLORS["Normal"], COND_COLORS["Tumor"]]):
            patch.set_facecolor(c); patch.set_alpha(0.75)
            patch.set_edgecolor("#4d4d4d"); patch.set_linewidth(0.7)
        for med in bp["medians"]:
            med.set_color("#4d4d4d"); med.set_linewidth(0.8)
        for wh in bp["whiskers"] + bp["caps"]:
            wh.set_color("#4d4d4d"); wh.set_linewidth(0.7)
        rng = np.random.default_rng(0)
        for vals, p, c in [(n, 0, COND_COLORS["Normal"]), (t, 1, COND_COLORS["Tumor"])]:
            x = p + rng.uniform(-0.22, 0.22, len(vals))
            ax.scatter(x, vals, s=18, c=c, alpha=0.9, linewidths=0, zorder=3)
        if len(n) >= 3 and len(t) >= 3:
            if test == "welch":
                p = ttest_ind(n, t, equal_var=False).pvalue
            else:
                p = mannwhitneyu(n, t, alternative="two-sided").pvalue
        else:
            p = np.nan
        lab = _p_stars(p)
        ymax = max(float(np.max(n)), float(np.max(t)))
        ymax = ymax if ymax > 0 else 1.0
        yb = ymax * 1.12
        ax.plot([-0.30, -0.30, 1.30, 1.30], [yb - ymax * 0.04, yb, yb, yb - ymax * 0.04],
                lw=0.6, c="black", clip_on=False)
        ax.text(0.5, yb + ymax * 0.02, lab, ha="center", va="bottom", fontsize=7,
                clip_on=False)
        ax.set_xticks([0, 1]); ax.set_xticklabels(["Normal", "Tumor"], fontsize=8)
        ax.set_ylabel("Mean expression\n(per patient)", fontsize=8.5)
        ax.set_title(g, fontsize=9.5, fontweight="bold", pad=3)
        ax.tick_params(axis="y", labelsize=7, pad=1)
        ax.grid(axis="y", ls=":", lw=.5, color="#cccccc")
        ax.set_axisbelow(True)
        ax.set_ylim(0, ymax * 1.25)
        ax.set_xlim(-0.6, 1.6)


def panel_F_cell(axs, adata, test="welch"):
    obs = adata.obs
    mask = obs["tissue"].astype(str).isin(["Normal", "Tumor"]).to_numpy()
    tis = obs["tissue"].astype(str).to_numpy()[mask]
    Xall = adata[:, GENES].X
    Xall = Xall.toarray() if sp.issparse(Xall) else np.asarray(Xall)
    Xall = Xall[mask]
    rng = np.random.default_rng(0)
    for ax, j, g in zip(axs, range(len(GENES)), GENES):
        v = Xall[:, j]
        n = v[tis == "Normal"]; t = v[tis == "Tumor"]
        parts = ax.violinplot([n, t], positions=[0, 1], widths=0.46, showextrema=False)
        for pc, c in zip(parts["bodies"], [COND_COLORS["Normal"], COND_COLORS["Tumor"]]):
            pc.set_facecolor(c); pc.set_edgecolor("#4d4d4d"); pc.set_linewidth(0.7)
            pc.set_alpha(0.75); pc.set_zorder(1)
        for vals, p, c in [(n, 0, COND_COLORS["Normal"]), (t, 1, COND_COLORS["Tumor"])]:
            k = min(CELLS_PER_GROUP, len(vals))
            idx = rng.choice(len(vals), size=k, replace=False)
            xs = p + rng.uniform(-0.22, 0.22, k)
            ax.scatter(xs, vals[idx], s=3, c=c, alpha=0.5, linewidths=0, zorder=2)
        if len(n) >= 3 and len(t) >= 3:
            if test == "welch":
                pval = ttest_ind(n, t, equal_var=False).pvalue
            else:
                pval = mannwhitneyu(n, t, alternative="two-sided").pvalue
        else:
            pval = np.nan
        lab = _p_stars(pval)
        ymax = max(float(np.max(n)), float(np.max(t)))
        ymax = ymax if ymax > 0 else 1.0
        yb = ymax * 1.12
        ax.plot([-0.30, -0.30, 1.30, 1.30], [yb - ymax * 0.04, yb, yb, yb - ymax * 0.04],
                lw=0.6, c="black", clip_on=False)
        ax.text(0.5, yb + ymax * 0.02, lab, ha="center", va="bottom", fontsize=7,
                clip_on=False)
        ax.set_xticks([0, 1]); ax.set_xticklabels(["Normal", "Tumor"], fontsize=8)
        ax.set_ylabel("Expression Level", fontsize=8.5)
        ax.set_title(g, fontsize=9.5, fontweight="bold", pad=3)
        ax.tick_params(axis="y", labelsize=7, pad=1)
        ax.grid(axis="y", ls=":", lw=.5, color="#cccccc")
        ax.set_axisbelow(True)
        ax.set_ylim(0, ymax * 1.25)
        ax.set_xlim(-0.6, 1.6)


# -------------------------------------------------------------- communication
CELLS_PER_GROUP = 2000

def run_ccc(adata, run, recompute=False):
    import liana as li
    out = {}
    for tissue in ("Normal", "Tumor"):
        f = os.path.join(RES, f"ccc_{run}_{tissue}.csv")
        if os.path.exists(f) and not recompute:
            out[tissue] = pd.read_csv(f)
            continue
        sub = adata[(adata.obs["tissue"] == tissue) &
                    (adata.obs["celltype"].isin(SIX))].copy()
        cap = []
        for ct in SIX:
            idx = np.where(sub.obs["celltype"].values == ct)[0]
            if len(idx) > CELLS_PER_GROUP:
                idx = RNG.choice(idx, CELLS_PER_GROUP, replace=False)
            cap.append(idx)
        sub = sub[np.sort(np.concatenate(cap))].copy()
        print(f"  [{run}/{tissue}] {sub.n_obs} cells", flush=True)
        li.mt.cellphonedb(sub, groupby="celltype", resource_name="cellchatdb",
                          expr_prop=0.1, n_perms=1000, seed=0, n_jobs=8,
                          verbose=False, use_raw=False, inplace=True)
        r = sub.uns["liana_res"].copy()
        r.to_csv(f, index=False)
        out[tissue] = r
        del sub
        gc.collect()
    return out


def pval_col(res):
    for c in ("cellphone_pvals", "cellphonedb_pvals", "pvals"):
        if c in res.columns:
            return c
    raise KeyError(res.columns.tolist())


def lr_col(res):
    for c in ("lr_means", "lr_means_norm", "magnitude"):
        if c in res.columns:
            return c
    raise KeyError(res.columns.tolist())


def ccc_metrics(res):
    sig = res[res[pval_col(res)] < 0.05]
    cnt = sig.groupby(["source", "target"], observed=True).size()
    strength = sig.groupby(["source", "target"], observed=True)[lr_col(res)].sum()
    idx = pd.MultiIndex.from_product([SIX, SIX], names=["source", "target"])
    cnt = cnt.reindex(idx, fill_value=0)
    strength = strength.reindex(idx, fill_value=0.0)
    return cnt, strength


# ------------------------------------------------------------------------- D
def panel_D(axs, cnt, strength):
    for ax, (series, title) in zip(axs, [(cnt, "Number of inferred\ninteractions"),
                                         (strength, "Interaction strength")]):
        vals = [float(series["Normal"].sum()), float(series["Tumor"].sum())]
        x = [0, 1]
        ax.bar(x, vals, width=.62, color=[COND_COLORS["Normal"], COND_COLORS["Tumor"]],
               edgecolor="none", zorder=3)
        for xi, v in zip(x, vals):
            ax.text(xi, v * 1.02, f"{v:,.0f}", ha="center", va="bottom", fontsize=8.5)
        ax.set_xticks(x); ax.set_xticklabels(["Normal", "Tumor"], fontsize=8.5)
        ax.set_title(title, fontsize=9, fontweight="bold", pad=6)
        ax.set_ylim(0, max(vals) * 1.16 if max(vals) > 0 else 1)
        ax.set_xlim(-0.6, 1.6)
        ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
        ax.tick_params(labelsize=7.5, pad=2)
        ax.grid(axis="y", ls=":", lw=.5, color="#bbbbbb", zorder=0)


# ------------------------------------------------------------------------- E
def heat(ax, mat, title, cmap="RdBu_r"):
    v = float(np.nanmax(np.abs(mat.values))) if np.isfinite(mat.values).any() else 1.0
    if v == 0:
        v = 1.0
    im = ax.imshow(mat.values, cmap=cmap, vmin=-v, vmax=v, aspect="equal")
    ax.set_xticks(range(len(mat.columns)))
    ax.set_yticks(range(len(mat.index)))
    ax.set_xticklabels([c.replace(" cells", "") for c in mat.columns],
                       fontsize=6.8, rotation=90, ha="center")
    ax.set_yticklabels([c.replace(" cells", "") for c in mat.index], fontsize=6.8)
    ax.set_title(title, fontsize=9, fontweight="bold", pad=16)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(length=0)
    # sender strip: immediately left of the heatmap; labels pushed further left
    # so the long cell-type names no longer overlap the colour bar
    for i, ct in enumerate(mat.index):
        ax.add_patch(Rectangle((-0.82, i - .5), .30, 1, color=COLORS.get(ct, "#999"),
                               clip_on=False, lw=0))
    ax.tick_params(axis="y", pad=10)
    for j, ct in enumerate(mat.columns):
        ax.add_patch(Rectangle((j - .5, -.95), 1, .3, color=COLORS.get(ct, "#999"),
                               clip_on=False, lw=0))
    return im


def panel_E(axs, cnt, strength):
    d_cnt = (cnt["Tumor"] - cnt["Normal"]).unstack().reindex(index=SIX, columns=SIX)
    d_str = (strength["Tumor"] - strength["Normal"]).unstack().reindex(index=SIX, columns=SIX)
    ims = []
    for ax, mat, title in zip(axs, [d_cnt, d_str],
                              ["Differential number of\ninteractions",
                               "Differential interaction strength"]):
        ims.append(heat(ax, mat, title))
    for ax, im in zip(axs, ims):
        cb = plt.colorbar(im, ax=ax, fraction=0.045, pad=0.10)
        cb.ax.tick_params(labelsize=6.5)
        cb.outline.set_linewidth(0.4)
    axs[0].set_ylabel("Sources (Sender)", fontsize=7.5, labelpad=26)
    for ax in axs:
        ax.set_xlabel("Targets (Receiver)", fontsize=7.5, labelpad=2)


# ------------------------------------------------------------------------- B
def panel_B(pie_axes, axes, adata):
    types = [t for t in COLORS if t in set(adata.obs["celltype"]) and t not in DROP]
    xy = adata.obsm["X_tsne"]
    for c, ax, axp in zip(("Normal", "Tumor"), axes, pie_axes):
        sub = (adata.obs["tissue"] == c).values
        for t in types[::-1]:
            m = sub & (adata.obs["celltype"] == t).values
            if m.sum() == 0:
                continue
            ax.scatter(xy[m, 0], xy[m, 1], s=1.4, lw=0, c=COLORS[t], rasterized=True)
        ax.set_title(c, fontsize=10, fontweight="bold", pad=6)
        ax.tick_params(labelsize=7.5, length=3, pad=1)
        pts, labs = [], []
        for t in types:
            m = sub & (adata.obs["celltype"] == t).values
            if m.sum() < 10:
                continue
            pts.append(np.median(xy[m], axis=0)); labs.append(t)
        span = xy.max(0) - xy.min(0)
        pts = np.array(pts)
        for _ in range(300):
            moved = False
            for i in range(len(pts)):
                for j in range(i + 1, len(pts)):
                    d = (pts[j] - pts[i]) / np.array([0.40 * span[0], 0.085 * span[1]])
                    r = np.hypot(*d)
                    if r < 1:
                        if r < 1e-6:
                            d = np.array([1., 1.]); r = np.hypot(*d)
                        push = (1 - r) / 2 * (d / r) * np.array([0.40 * span[0], 0.085 * span[1]])
                        pts[i] -= push; pts[j] += push; moved = True
            if not moved:
                break
        for (x, y), lab in zip(pts, labs):
            ax.text(x, y, lab, fontsize=8, ha="center", va="center", zorder=20,
                    path_effects=[pe.withStroke(linewidth=2, foreground="white")])
        counts = adata.obs.loc[sub, "celltype"].value_counts()
        vals = [counts.get(t, 0) for t in types]
        keep = [i for i, v in enumerate(vals) if v > 0]
        axp.pie([vals[i] for i in keep], colors=[COLORS[types[i]] for i in keep],
                startangle=90, counterclock=False,
                wedgeprops=dict(width=.42, edgecolor="white", linewidth=.8))


def standalone_B(adata, run):
    fig = plt.figure(figsize=(11.5, 5.8))
    gs = gridspec.GridSpec(2, 2, figure=fig, height_ratios=[0.72, 2.3],
                           hspace=0.03, wspace=0.10, left=0.07, right=0.99,
                           top=0.94, bottom=0.11)
    pie = [fig.add_subplot(gs[0, i]) for i in range(2)]
    axB = [fig.add_subplot(gs[1, i]) for i in range(2)]
    axB[1].sharey(axB[0])
    panel_B(pie, axB, adata)
    for p_ in pie:
        p_.set_position(p_.get_position().shrunk(0.62, 0.86))
    axB[0].set_ylabel("tSNE_2", fontsize=10)
    axB[0].set_xlabel("tSNE_1", fontsize=10)
    _letter(fig, "B", gs[0, 0], dx=-0.055, dy=0.06)
    out = os.path.join(FIG, f"fig_panelB_tsne_{run}")
    fig.savefig(out + ".png", bbox_inches="tight")
    fig.savefig(out + ".pdf", bbox_inches="tight")
    plt.close(fig)
    print("saved", out + ".png")


# ----------------------------------------------------------------------- main
def main(run, recompute=False):
    global SIX
    SIX = celltype_set(run)
    print(f"[{run}] cell types in panels C-E: {SIX}", flush=True)
    adata = sc.read_h5ad(os.path.join(OUT, f"{run}.h5ad"))
    adata.obs["celltype"] = adata.obs["celltype"].astype(str)
    adata.obs["tissue"] = adata.obs["tissue"].astype(str)

    qc_df = raw_qc_frame(run)

    ccc = run_ccc(adata, run, recompute)
    cnt_n, str_n = ccc_metrics(ccc["Normal"])
    cnt_t, str_t = ccc_metrics(ccc["Tumor"])
    cnt = pd.DataFrame({"Normal": cnt_n, "Tumor": cnt_t})
    strength = pd.DataFrame({"Normal": str_n, "Tumor": str_t})
    cnt.to_csv(os.path.join(RES, f"ccc_counts_by_pair_{run}.csv"))
    strength.to_csv(os.path.join(RES, f"ccc_strength_by_pair_{run}.csv"))
    summary = pd.DataFrame([dict(dataset=run, tissue="Normal",
                                 interactions=int(cnt_n.sum()),
                                 strength=round(float(str_n.sum()), 1)),
                            dict(dataset=run, tissue="Tumor",
                                 interactions=int(cnt_t.sum()),
                                 strength=round(float(str_t.sum()), 1))])
    summary.to_csv(os.path.join(RES, f"ccc_summary_{run}.csv"), index=False)
    print(summary.to_string(index=False))

    pt = patient_gene_table(adata)
    pt.to_csv(os.path.join(RES, f"patient_gene_mean_{run}.csv"), index=False)

    # ---- standalone panels only (no composite multipanel)
    specs = [
        ("A_qc", lambda axs: panel_A(axs, qc_df), (1, 3), (7.4, 3.1), 0.50, 0.30, {}),
        ("C_genes", lambda axs: panel_C(axs, adata, GENES), (4, 1), (4.6, 12.0), 0.30, 1.05,
         {"bottom": 0.09}),
        ("D_ccc", lambda axs: panel_D(axs, cnt, strength), (1, 2), (6.6, 3.4), 0.50, 0.30, {}),
        ("E_diff", lambda axs: panel_E(axs, cnt, strength), (1, 2), (11.0, 5.2), 0.62, 0.34,
         {"left": 0.18}),
        ("F_patient", lambda axs: panel_F(axs, pt), (1, 4), (11.0, 3.6), 0.35, 0.30, {}),
    ]
    for name, drawer, (nr, nc), figsize, ws, hs, kw in specs:
        gridspec_kw = {"hspace": hs, "wspace": ws}
        gridspec_kw.update(kw)
        f, axs = plt.subplots(nr, nc, figsize=figsize,
                              gridspec_kw=gridspec_kw, squeeze=False)
        drawer(list(axs.ravel()))
        p = os.path.join(FIG, f"fig_panel{name}_{run}")
        f.savefig(p + ".png", bbox_inches="tight")
        f.savefig(p + ".pdf", bbox_inches="tight")
        plt.close(f)
        print("saved", p + ".png")
    standalone_B(adata, run)

    keep = ~adata.obs["celltype"].isin(DROP)
    ct = (adata.obs[keep].groupby(["sample", "tissue", "celltype"], observed=True).size()
          .rename("n").reset_index())
    tot = ct.groupby("sample", observed=True)["n"].transform("sum")
    ct["pct"] = ct["n"] / tot * 100
    ct.to_csv(os.path.join(RES, f"composition_per_sample_{run}.csv"), index=False)


if __name__ == "__main__":
    run = sys.argv[1]
    main(run, "--recompute-ccc" in sys.argv)
