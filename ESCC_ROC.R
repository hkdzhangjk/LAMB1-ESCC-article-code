library(pROC)
library(ggplot2)
roc<-read.delim(file.choose(),header = T,row.names = 1)
roc1 <-roc(group ~ LAMB1,data = roc)
roc2 <-roc(group ~ LAMB3,data = roc)
roc3 <-roc(group ~ LAMC2,data = roc)
roc4 <-roc(group ~ CDC25B,data = roc)

plot.roc(roc1,legacy.axes=T,col="darkorange",print.auc=F,
     max.auc.polygon=T,print.auc.x=0.8,print.auc.y=0.5,
     grid=c(0.1,0.2),main="TCGA-ESCC")
lines.roc(roc2, col= "forestgreen")
lines.roc(roc3, col= "#546de5")
lines.roc(roc4, col= "darkorchid2")

auc(roc1)
auc(roc2)
auc(roc3)
auc(roc4)

legend(x = 0.6, y = 0.3,
       legend = c("LAMB1 (AUC:0.9273)","LAMB3 (AUC:0.955)","LAMC3 (AUC:0.9412)","CDC25B (AUC:0.9585)"),
       fill = c("darkorange", "forestgreen","#546de5","darkorchid2"),
       cex = 0.6)
legend(x = 0.6, y = 0.3,
       legend = c("LAMB1 (AUC:0.8234)","LAMB3 (AUC:0.9274)","LAMC3 (AUC:0.9064)","CDC25B (AUC:0.9252)"),
       fill = c("darkorange", "forestgreen","#546de5","darkorchid2"),
       cex = 0.6)
legend(x = 0.6, y = 0.3,
       legend = c("LAMB1 (AUC:0.8837)","LAMB3 (AUC:0.9501)","LAMC3 (AUC:0.9584)","CDC25B (AUC:0.9584)"),
       fill = c("darkorange", "forestgreen","#546de5","darkorchid2"),
       cex = 0.6)
legend(x = 0.6, y = 0.3,
       legend = c("LAMB1 (AUC:0.6567)","LAMB3 (AUC:0.8826)","LAMC3 (AUC:0.902)","CDC25B (AUC:0.9506)"),
       fill = c("darkorange", "forestgreen","#546de5","darkorchid2"),
       cex = 0.6)
#x = 0.35, y = 0.29：
# legend = c("s100b","ndka")
#fill = c("green", "red")
#cex = 0.8，
title(main = "")