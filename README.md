# ESCC INTEGRATED 单细胞分析全流程代码 + Welch t 检验四基因图

数据：GSE145370 + GSE188900 + GSE203067 三数据集整合（run = `INTEGRATED`）。
下游对象：244,220 细胞 × 31,983 基因；6 类细胞（B / T / Myeloid / Fibroblasts / Epithelial / Endothelial）。
四个目标基因：`LAMB1`、`LAMB3`、`LAMC2`、`CDC25B`。

> 说明：脚本内 `WORK` / `PROJ` 为本机绝对路径，迁移到其他机器时只需改这两个常量。
> Python 环境：scanpy 1.12.5、harmonypy、openTSNE、scipy、matplotlib；R 环境：ggplot2、patchwork、cowplot、scales。

## 一、脚本清单与运行顺序

| 顺序 | 脚本 | 阶段 | 作用 |
|---|---|---|---|
| 1 | `00_prep_local.py` | 原始数据整理 | 解包 GSE188900 逐样本 tar.gz；为 GSE145370 写样本→矩阵目录 manifest |
| 2 | `00b_prep_203067.py` | 原始数据整理 | GSE203067 单一大矩阵按 barcode 后缀拆成 12 样本，打 sample/patient/tissue 标签 |
| 3 | `01_process_local.py` | 质控 → 标准化 → 降维整合 → 聚类 | 逐样本 QC + Scrublet 去双细胞；合并、过滤基因、normalize/log1p、HVG、scale、PCA、Harmony 去批次、neighbors/Leiden/UMAP/tSNE |
| 4 | `02_annotate_local.py` | 细胞注释 | marker 基因 `score_genes` 打分；`report` 出 cluster 打分/均值/阳性率表，人工核对后 `apply` 把 leiden 映射为 celltype 写回 h5ad |
| 5 | `08_export_plotdata.py` | 出图数据导出 | 导出 QC / tSNE / 四基因 / CCC 配对表 CSV，供 R 打包 RDS |
| 6 | `08_make_rds.R` | 出图数据打包 | 把上一步 CSV  bundle 成单个 `.rds` 供 R 脚本读取 |
| 7 | `05_panels_fix.py` | Python 出图 | A QC 三小提琴 / B tSNE / C 四基因分细胞类型 / D CCC 柱图 / E 差异热图 / F 患者层面四基因；检验方法 `test="mwu"` 或 `"welch"` |
| 7 | `05_panels_fix.R` | R 出图 | 与 Python 对应的 R 版本；同样支持 MWU / Welch 两种检验 |
| — | `run_panelC_welch.py` | 导出脚本 | 从 h5ad 直接重出 **Panel C（Welch 双侧）** 独立面板 |
| — | `run_panelF_patient_welch.py` | 导出脚本 | 从 h5ad 直接重出 **Panel F 患者层面（MWU + Welch 双侧）** 独立面板 |

### 复现命令

```bash
# 1-2. 原始数据落盘
python 00_prep_local.py
python 00b_prep_203067.py

# 3. 质控 / 标准化 / 整合 / 聚类 / 降维
python 01_process_local.py INTEGRATED

# 4. 注释：先 report 看打分表，人工确认 results/cluster_annotation_INTEGRATED.csv 后再 apply
python 02_annotate_local.py INTEGRATED report
python 02_annotate_local.py INTEGRATED apply

# 5-6. 导出 R 出图数据并打包 RDS
python 08_export_plotdata.py INTEGRATED
Rscript 08_make_rds.R INTEGRATED <n_genes> <stage_dir> <results_dir> <out.rds>

# 7. 出图（Python）
python run_panelC_welch.py            # C 图 Welch 双侧版
python run_panelF_patient_welch.py    # F 患者层面 MWU + Welch 双侧版

# 7. 出图（R；脚本内同时保存 MWU 与 Welch 两套 C/F 面板）
Rscript 05_panels_fix.R INTEGRATED <rds_dir> <fig_dir>
```

## 二、质控与标准化参数（`01_process_local.py`）

**逐样本 QC（GSE145370 / GSE188900 默认口径）**
- 下限：`n_genes_by_counts >= 300`，`total_counts >= 500`
- 上限：`n_genes_by_counts <= 6000`，`pct_counts_mt < 20%`，`pct_counts_hb < 5%`
- 双细胞：Scrublet，expected doublet rate 0.06，随机种子 0，判定为 doublet 的细胞剔除
- GSE203067 为仅下界口径：`nFeature >= 500`、`nCount >= 500`，不设 mt / HB / nFeature 上限

**合并后标准化与整合**
- 基因过滤：在 ≥10 个细胞中检测到
- `sc.pp.normalize_total(target_sum=1e4)` → `log1p`
- HVG：`n_top_genes=2000`，seurat flavor，`batch_key="sample"`
- HVG 子集 `scale(max_value=10)` → PCA 50 维（randomized SVD）
- Harmony 以 `sample` 为批次校正 PCA（20 次迭代）
- neighbors：20 近邻，30 个 Harmony PC；Leiden 聚类（INTEGRATED resolution=1.0）
- UMAP（min_dist=0.3）；tSNE 用 openTSNE（perplexity=50，PCA 初始化，FFT 梯度）

**注释 marker（`02_annotate_local.py`）**
- B：CD79A/MS4A1/CD79B/CD19；T：CD3D/CD2/CD3E/CD3G/CD8A；
- Epithelial：KRT5/KRT15/KRT18/KRT19/EPCAM；Fibroblasts：DCN/COL1A1/COL3A1；
- Myeloid：LYZ/MS4A6A/CD68；Endothelial：PECAM1/EGFL7/VWF；
- 另有 Plasma / Mast / DC / pDC / NK / Proliferating / SMC / Erythrocyte / Nerve 备选 marker 集。

## 三、Welch t 检验（双侧）四基因图

检验定义：两组独立样本、不假设方差齐，双侧 Welch t 检验；
星号阈值：`***` p<0.001，`**` p<0.01，`*` p<0.05，`ns` p≥0.05。

### 1. Panel C —— 不分患者、按细胞类型比较（细胞层面）
每类细胞内 Normal vs Tumor 比较四基因表达，小提琴 + 散点，括号上方标星号。

| 基因 | B | T | Myeloid | Fibroblasts | Epithelial | Endothelial |
|---|---|---|---|---|---|---|
| LAMB1 | ns | *** | *** | *** | *** | * |
| LAMB3 | *** | *** | *** | *** | *** | *** |
| LAMC2 | *** | *** | *** | ns | *** | *** |
| CDC25B | * | *** | * | ns | *** | ns |

### 2. Panel F —— 患者层面比较（每患者基因均值，12 Normal vs 17 Tumor）

| 基因 | Welch t p 值 | 标注 |
|---|---|---|
| LAMB1 | 0.653 | ns |
| LAMB3 | 0.359 | ns |
| LAMC2 | 0.278 | ns |
| CDC25B | 0.210 | ns |

患者层面逐患者均值明细见 `data/patient_gene_mean_INTEGRATED.csv`（列：patient / tissue / gene / mean）。

> 注意：Panel C 为细胞层面检验，细胞间不独立，大样本量会放大显著性；正式结论建议与 Panel F 患者层面结果对照解读。

## 四、交付图件清单（`figures_welch/`）

```
figures_welch/
├── Python/
│   ├── fig_panelC_genes_welch_INTEGRATED.png / .pdf      # C 图，Welch 双侧
│   └── fig_panelF_patient_welch_INTEGRATED.png / .pdf    # F 患者层面，Welch 双侧
└── R/
    ├── fig_panelC_genes_welch_INTEGRATED.png / .pdf
    └── fig_panelF_patient_welch_INTEGRATED.png / .pdf
```

所有图 400 dpi，PNG + PDF 双份；Python 与 R 两版星号结论一致。
配色：Normal `#E8544C`（红），Tumor `#2AB0C4`（青）。
