#!/usr/bin/env python3
"""
Local (Windows) version of 00_prepare_data.py.

Stage both datasets into one 10x directory per sample:

  <WORK>/geo/<GSE>/<sample>/{barcodes,features,matrix}.gz

Sources
  GSE145370 : Desktop\\GSE_WEB\\_gse145370_unpacked\\GSM4317xxx_S133A\\filtered_feature_bc_matrix (already unpacked)
  GSE188900 : Desktop\\GSE_WEB\\GSE188900_RAW\\GSM56916xx_<sample>.tar.gz (per-sample archives)

Nothing is copied for GSE145370; the loader is simply told where the matrix
folder of each sample lives (a small manifest is written).
"""
import os, sys, tarfile, shutil, glob, json

WORK = r"C:\Users\17407\Desktop\GSE_WEB\escc_work"
GEO = os.path.join(WORK, "geo")
RAW188 = r"C:\Users\17407\Desktop\GSE_WEB\GSE188900_RAW"
SRC145 = r"C:\Users\17407\Desktop\GSE_WEB\_gse145370_unpacked"


def sample_from_name(fn):
    base = os.path.basename(fn).replace(".tar.gz", "").replace(".tar", "")
    if base.startswith("GSM"):
        base = base.split("_", 1)[1]
    base = base.replace("_filtered_feature_bc_matrix", "").replace("_filtered_gene_bc_matrices", "")
    return base


def prep_188900():
    target = os.path.join(GEO, "GSE188900")
    os.makedirs(target, exist_ok=True)
    tgz = sorted(glob.glob(os.path.join(RAW188, "*.tar.gz")))
    print(f"GSE188900: {len(tgz)} per-sample archives")
    for f in tgz:
        sample = sample_from_name(f)
        out = os.path.join(target, sample)
        if os.path.isdir(out) and glob.glob(os.path.join(out, "*matrix*")):
            print(f"  {sample}: already extracted")
            continue
        tmp = os.path.join(WORK, "_tmp", sample)
        shutil.rmtree(tmp, ignore_errors=True)
        os.makedirs(tmp, exist_ok=True)
        with tarfile.open(f) as t1:
            t1.extractall(tmp)
        hit = None
        for root, _, files in os.walk(tmp):
            if any(x.startswith("matrix.mtx") for x in files):
                hit = root
                break
        if hit is None:
            print(f"  {sample}: NO MATRIX FOUND")
            continue
        shutil.rmtree(out, ignore_errors=True)
        shutil.move(hit, out)
        shutil.rmtree(tmp, ignore_errors=True)
        print(f"  {sample}: {sorted(os.listdir(out))} -> {out}")


def manifest_145370():
    rows = []
    for d in sorted(os.listdir(SRC145)):
        p = os.path.join(SRC145, d)
        if not os.path.isdir(p):
            continue
        sample = sample_from_name(d)
        hit = None
        for root, _, files in os.walk(p):
            if any(x.startswith("matrix.mtx") for x in files):
                hit = root
                break
        if hit is None:
            print(f"  {sample}: NO MATRIX in {p}")
            continue
        rows.append({"sample": sample, "dir": hit})
    os.makedirs(GEO, exist_ok=True)
    with open(os.path.join(GEO, "GSE145370_manifest.json"), "w", encoding="utf-8") as fh:
        json.dump(rows, fh, indent=1)
    print(f"GSE145370: {len(rows)} samples listed")
    for r in rows:
        print("  ", r["sample"], r["dir"])


if __name__ == "__main__":
    prep_188900()
    manifest_145370()
    print("done")
