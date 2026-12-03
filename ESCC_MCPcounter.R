install.packages(c("devtools","curl"))
library(devtools)
install_github("ebecht/MCPcounter",ref="master", subdir="Source")
TPM<-read.delim(file.choose(),header = T,row.names = 1)
library(MCPcounter)

probesets <- read.table("",
                        sep="\t",
                        stringsAsFactors=FALSE,
                        colClasses="character")

genes <- read.table("",
                    sep="\t",
                    stringsAsFactors=FALSE,
                    header=TRUE,
                    colClasses="character",
                    check.names=FALSE)
res<- MCPcounter.estimate(TPM,
                          featuresType="HUGO_symbols",
                          probesets=probesets,
                          genes=genes)
write.csv(res,"GSE20347-MCPcounter.csv")

library(ggpubr)
library(pheatmap)
library(tidyverse)
result<-read.csv(file.choose(),row.names = 1,header = T)
group<-read.delim(file.choose(),row.names = 1,header = T)
result1<-as.data.frame(t(result))
data<-cbind(result1,group)
data2<-pivot_longer(data = data,cols = 1:9,names_to = "celltype",values_to = "proportion")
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
