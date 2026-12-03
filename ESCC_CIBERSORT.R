# install.packages('devtools')
# library(devtools)
 devtools::install_github('shenorrlab/bseqsc')
library(bseqsc) 
library(CIBERSORT)
library(ggplot2)
library(pheatmap)
library(ComplexHeatmap)
source("")
 result <- CIBERSORT("", 
                    "", perm = 1000, QN = T) 
write.csv(result, "GSE23400-CIBERSORT.csv")

library(ggpubr)
library(pheatmap)
library(tidyverse)
result<-read.csv(file.choose(),row.names = 1,header = T)
group<-read.delim(file.choose(),row.names = 1,header = T)
data<-cbind(result,group)
data2<-pivot_longer(data = data,cols = 1:22,names_to = "celltype",values_to = "proportion")
ggboxplot(data = data2,
          x="celltype",
          y="proportion",
          combine = TRUE,
          merge = FALSE,
          color = "black",
          fill = "group",
          palette = c("#263e88","red2"),
          title = NULL,
          xlab = FALSE,
          ylab = "Expression",
          bxp.errorbar = FALSE,
          bxp.errorbar.width = 0.2,
          facet.by = NULL,
          panel.labs = NULL,
          short.panel.labs = TRUE,
          linetype = "solid",
          size = NULL,
          width = 0.8,
          notch = FALSE,
          outlier.shape = 20,
          select = NULL,
          remove = NULL,
          order = NULL,
          error.plot = "pointrange",
          label = NULL,
          font.label = list(size=10,color="red"),
          label.select = NULL,
          repel = TRUE,
          label.rectangle = TRUE,ggtheme = theme_pubr())+
  theme(axis.text.x = element_text(angle = 45,size=10,hjust = 1,vjust = 1))+
  stat_compare_means(label = "p.signif",method = "t.test",aes(group=group),symnum.args = list(cutpoints=c(0,0.001,0.01,0.05,1),
                                                                                              symbols=c("***","**","*","ns")))

