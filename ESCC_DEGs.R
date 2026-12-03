#devtools::install_github("Tong-Chen/ImageGP")
library(ImageGP)
library(ggplot2)
library(ggpubr)
library(tidyverse)
library(ggrepel)

#++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
DEG<-read.delim(file.choose(),row.names = 1,header = T)
DEG$gene<-row.names(DEG)
DEG$P.Value<-DEG$adj.P.Val
ggplot(DEG, aes(logFC, -log10(P.Value), colour = regulate)) +
  geom_point(size =3, alpha = 0.8) +
  scale_color_manual(
    values = c("Down" = "green", 
               "NoSig" = "gray95", 
               "Up" = "red")) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "#999999", linewidth = 0.6) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "#999999", linewidth = 0.6) +
  geom_text_repel(data = filter(DEG, gene %in% c("EPB41L3", "ENDOU", "SH3GLB2", "UBL3", "CXCR2", 
                                                 "GDPD3", "CWH43", "CRISP3", "EREG", "KAT2B", 
                                                 "MCM2", "ECT2", "CBX3", "NEK2", "ORC6", "SMYD3", 
                                                 "AURKA", "HOXB7", "DUSP12", "POLR2H")),
                  max.overlaps = 20,
                  aes(label = gene),
                  color = "black",
                  size = 3.5,
                  fontface = "bold",
                  box.padding = 0.6,
                  point.padding = 0.3,
                  segment.color = "black",   
                  segment.size = 1,          
                  show.legend = FALSE) +
  labs(
    x = "log2FC",
    y = "-log10(P.Val)",
    title = "GSE20347",
    color = "Expression"
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.position = "right",
    axis.line = element_line(linewidth = 0.8),
    panel.grid.major = element_line(color = "gray95")
  )


ggplot(DEG, aes(logFC, -log10(P.Value), colour = regulate)) +
  geom_point(size =3, alpha = 0.8) +
  scale_color_manual(
    values = c("Down" = "green", 
               "NoSig" = "gray95", 
               "Up" = "red")) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "#999999", linewidth = 0.6) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "#999999", linewidth = 0.6) +
  geom_text_repel(data = filter(DEG, gene %in% c("KAT2B", "GPD1L", "PPP1R3C", "SASH1", "UBL3", 
                                                 "NUCB2", "ADIRF", "HPGD", "CFD", "FUT6", "ECT2", 
                                                 "CKS1B", "RFC4", "CBX3", "MFAP2", "MMP1", "COL1A1", 
                                                 "MCM2", "KIF14", "KIF4A","LAMB1")),
                  max.overlaps = 20,
                  aes(label = gene),
                  color = "black",
                  size = 3.5,
                  fontface = "bold",
                  box.padding = 0.6,
                  point.padding = 0.3,
                  segment.color = "black",  
                  segment.size = 1,          
                  show.legend = FALSE) +
  labs(
    x = "log2FC",
    y = "-log10(P.Val)",
    title = "GSE23400",
    color = "Expression"
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.position = "right",
    axis.line = element_line(linewidth = 0.8),
    panel.grid.major = element_line(color = "gray95")
  )
