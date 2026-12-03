import os, importlib.util
import scanpy as sc
import matplotlib.pyplot as plt

spec = importlib.util.spec_from_file_location("pf", os.path.join(os.path.dirname(__file__), "05_panels_fix.py"))
pf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pf)

RUN = "INTEGRATED"
adata = sc.read_h5ad(os.path.join(pf.OUT, f"{RUN}.h5ad"))
adata.obs["celltype"] = adata.obs["celltype"].astype(str)
adata.obs["tissue"] = adata.obs["tissue"].astype(str)

pt = pf.patient_gene_table(adata)
pt.to_csv(os.path.join(pf.RES, f"patient_gene_mean_{RUN}.csv"), index=False)

for test, tag in [("mwu", "patient"), ("welch", "patient_welch")]:
    f, axs = plt.subplots(1, 4, figsize=(11.0, 3.6),
                          gridspec_kw={"hspace": 0.30, "wspace": 0.35}, squeeze=False)
    pf.panel_F(list(axs.ravel()), pt, test=test)
    p = os.path.join(pf.FIG, f"fig_panelF_{tag}_{RUN}")
    f.savefig(p + ".png", bbox_inches="tight")
    f.savefig(p + ".pdf", bbox_inches="tight")
    plt.close(f)
    print("saved", p + ".png")
    print("saved", p + ".pdf")
