import importlib.util, os
import matplotlib.pyplot as plt
import scanpy as sc

WORK = r"C:\Users\17407\Desktop\GSE_WEB\escc_work"
PROJ = r"C:\Users\17407\DoubaoWork\chats\2026-11-13\new-chat"
spec = importlib.util.spec_from_file_location("fix", os.path.join(os.path.dirname(os.path.abspath(__file__)), "05_panels_fix.py"))
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)

run = "INTEGRATED"
m.SIX = m.celltype_set(run)
adata = sc.read_h5ad(os.path.join(WORK, "proc", f"{run}.h5ad"))
adata.obs["celltype"] = adata.obs["celltype"].astype(str)
adata.obs["tissue"] = adata.obs["tissue"].astype(str)

f, axs = plt.subplots(4, 1, figsize=(4.6, 12.0),
                      gridspec_kw={"hspace": 1.05, "bottom": 0.09}, squeeze=False)
m.panel_C(list(axs.ravel()), adata, m.GENES, test="welch")

out_png = os.path.join(PROJ, "figures", "6markers_fix", f"fig_panelC_genes_welch_{run}.png")
out_pdf = os.path.join(PROJ, "figures", "6markers_fix", f"fig_panelC_genes_welch_{run}.pdf")
f.savefig(out_png, bbox_inches="tight")
f.savefig(out_pdf, bbox_inches="tight")
plt.close(f)
print("saved", out_png)
print("saved", out_pdf)
