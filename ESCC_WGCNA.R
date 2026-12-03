library(WGCNA)
setwd("")
mydata<-read.csv(file.choose(),row.names = 1)
mydata <- mydata[order(apply(mydata,1,mad), decreasing = T)[1:5000],]
mydata <- mydata[order(apply(mydata,1,mad), decreasing = T),]
datExpr0 = data.frame(t(mydata))
colnames(datExpr0) <- rownames(mydata)
rownames(datExpr0) <- colnames(mydata)

gsg = goodSamplesGenes(datExpr0, verbose = 3);
gsg$allOK

if (!gsg$allOK){
  # Optionally, print the gene and sample names that were removed:
  if (sum(!gsg$goodGenes)>0) 
    printFlush(paste("Removing genes:", paste(names(datExpr0)[!gsg$goodGenes], collapse = ", ")));
  if (sum(!gsg$goodSamples)>0) 
    printFlush(paste("Removing samples:", paste(rownames(datExpr1)[!gsg$goodSamples], collapse = ", ")));
  # Remove the offending genes and samples from the data:
  datExpr0 = datExpr0[gsg$goodSamples, gsg$goodGenes]
}

sampleTree = hclust(dist(datExpr0), method = "average")
par(cex = 0.6);
par(mar = c(0,4,2,0))
plot(sampleTree, main = "Sample clustering to detect outliers", sub="", xlab="", cex.lab = 1.5,
     cex.axis = 1.5, cex.main = 2)

plot(sampleTree, main = "Sample clustering to detect outliers", sub="", xlab="", cex.lab = 1.5, cex.axis = 1.5, cex.main = 2) +
  
  abline(h = 165, col = "red") 
clust = cutreeStatic(sampleTree, cutHeight = 165, minSize = 10)
keepSamples = (clust==1)
datExpr = datExpr0[keepSamples, ]
nGenes = ncol(datExpr)
nSamples = nrow(datExpr)
dim(datExpr)

datExpr = as.data.frame(datExpr0)
nGenes = ncol(datExpr)
nSamples = nrow(datExpr)


powers = c(c(1:10), seq(from = 12, to=20, by=2))

sft = pickSoftThreshold(datExpr, powerVector = powers, verbose = 5)
pdf("1Threshold.pdf",width = 10, height = 5)
par(mfrow = c(1,2))
cex1 = 0.8
plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     xlab="Soft Threshold (power)",ylab="Scale Free Topology Model Fit,signed R^2",type="n",
     main = paste("Scale independence")) +
  text(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
       labels=powers,cex=cex1,col="red")+
  abline(h=0.80,col="red")
plot(sft$fitIndices[,1], sft$fitIndices[,5],
     xlab="Soft Threshold (power)",ylab="Mean Connectivity", type="n",
     main = paste("Mean connectivity")) +
  text(sft$fitIndices[,1], sft$fitIndices[,5], labels=powers, cex=cex1,col="red")
dev.off()

sft$powerEstimate
net = blockwiseModules(datExpr, power = 5,maxBlockSize = nGenes,
                       TOMType = "unsigned", minModuleSize = 30,
                       reassignThreshold = 0, mergeCutHeight = 0.25,
                       numericLabels = TRUE, pamRespectsDendro = FALSE,
                       saveTOMs = TRUE,
                       #saveTOMFileBase = "MyTOM",
                       verbose = 3)
saveRDS(net,"net.RDS")
table(net$colors)
mergedColors = labels2colors(net$colors)

pdf("2module.pdf",width = 10, height = 5)
plotDendroAndColors(net$dendrograms[[1]], mergedColors[net$blockGenes[[1]]], "Module colors",
                    dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05)
dev.off()
moduleLabels = net$colors
moduleColors = labels2colors(net$colors)
MEs = net$MEs;
geneTree = net$dendrograms[[1]]

text <- unique(moduleColors)
for (i  in 1:length(text)) {
  y=t(assign(paste(text[i],"expr",sep = "."),datExpr[moduleColors==text[i]]))
  write.csv(y,paste(text[i],"csv",sep = "."),quote = F)
}

library(writexl)
library(dplyr)
library(tidyr)
library(tibble)
data<-rownames_to_column(MEsWW,var = "ID")
write_xlsx(data,'.xlsx')

sample=read.delim(file.choose(),header = T,row.names = 1)
datExpr1 = data.frame(t(sample))
colnames(datExpr1) <- rownames(sample)
rownames(datExpr1) <- colnames(sample)

moduleLabelsAutomatic = net$colors
moduleColorsAutomatic = labels2colors(moduleLabelsAutomatic)
moduleColorsWW = moduleColorsAutomatic
MEs0 = moduleEigengenes(datExpr, moduleColorsWW)$eigengenes
MEsWW = orderMEs(MEs0)
modTraitCor = cor( MEsWW, datExpr1, use = "p")
colnames(MEsWW)
modlues=MEsWW

modTraitP = corPvalueStudent(modTraitCor, nSamples)
textMatrix = paste(signif(modTraitCor, 2), "\n(", signif(modTraitP, 1), ")", sep = "")
dim(textMatrix) = dim(modTraitCor)

pdf("3Module-trait.pdf",width = 10, height = 10)
labeledHeatmap(Matrix = modTraitCor, xLabels = colnames(datExpr1), yLabels = names(MEsWW), cex.lab = 0.5,
               yColorWidth=0.01, 
               xColorWidth = 0.01,
               ySymbols = colnames(modlues), colorLabels = FALSE, colors = blueWhiteRed(50), 
               textMatrix = textMatrix, setStdMargins = FALSE, cex.text = 0.5, 
               zlim = c(-1,1), main = paste("Module-trait relationships"))
dev.off()

InterestedModule = datExpr1$Tumor
InterestedModule =as.data.frame(InterestedModule)
names(InterestedModule)="InterestedModule"
module<-"cyan"
modNames = substring(names(MEsWW),3)

geneModuleMembership=as.data.frame(cor(datExpr,MEsWW,use = "p"))
MMPvalue=as.data.frame(corPvalueStudent(as.matrix(geneModuleMembership),nSamples))

names(geneModuleMembership)=paste("MM",modNames,sep = "")
names(MMPvalue)=paste("p.MM",modNames,sep = "")

genesignificance=as.data.frame(cor(datExpr,InterestedModule,use = "p"))
GSPvalue=as.data.frame(corPvalueStudent(as.matrix(genesignificance),nSamples))

names(genesignificance)=paste("GS",names(InterestedModule),sep = "")
names(MMPvalue)=paste("p.GS",names(InterestedModule),sep = "")

datExpr<-as.data.frame(datExpr)
names(datExpr)
names(datExpr)[moduleColors==module]
table(moduleColors==module)
column= match(module,modNames)
moduleColors<-mergedColors
moduleGenes<-moduleColors==module

pdf("MM/GScyan.pdf",width = 10, height = 10)
par(mfrow=c(1,1))
verboseScatterplot(abs(geneModuleMembership[moduleGenes,column]),
                   abs(genesignificance[moduleGenes,1]),
                   xlab = paste("Module Membership in",module,"module"),
                   ylab = "Gene significance for pathological type",
                   main = paste("Module membership vs. gene significance\n"),
                   cex.main = 1.2,
                   cex.lab = 1.2,
                   cex.axis = 1.2,
                   col = "skyblue",
                   abline = FALSE,
                   lmFnc = lm,
                   pch = 1)
abline(h=0.50,v=0.6,col="red",lty=1)
dev.off()
MM<-abs(geneModuleMembership[moduleGenes,column])
GS<-abs(genesignificance[moduleGenes,1])
grey_MM_GS<-as.data.frame(cbind(MM,GS))
grey_module<-as.data.frame(dimnames(data.frame(datExpr))[[2]][moduleGenes])
names(grey_module)<-"genename"
rownames(grey_MM_GS)<-grey_module$genename

grey_MM_GS$group[abs(grey_MM_GS$GS)>=0.4 & abs(grey_MM_GS$MM)>=0.5]<-"hub-Genes"
grey_MM_GS$group[abs(grey_MM_GS$GS)<=0.4 & abs(grey_MM_GS$MM)<0.5]<-"else"
table(grey_MM_GS$group)

library(ggplot2)
pdf("MM/GS2cyan.pdf",width = 10, height = 10)
ggplot(data = grey_MM_GS,aes(x=MM,y=GS,color=group))+
  geom_point(size=1.5)+scale_colour_manual(values = c("#999999","#ea2c2a"))+
  theme_bw()+theme(panel.grid.major = element_blank(),panel.grid.minor = element_blank())+
  labs(x="Module membership and Gene significance",y="Gene significance for pathological type",title = "Module membership and Gene significance")+
  theme(axis.title.x = element_text(size = 14),axis.title.y = element_text(size = 14),axis.text = element_text(size=12),
        axis.text.x = element_text(colour = "black"),axis.text.y = element_text(colour = "black"),plot.title = element_text(hjust = 0.5,size = 16,face = "bold"),
        plot.margin = unit(rep(2,4),'lines'))+
  theme(legend.position = 'none')+
  geom_hline(aes(yintercept=0.4),colour="#ea2c2a",lwd=0.5,linetype=1)+
  geom_vline(aes(xintercept=0.5),colour="#ea2c2a",lwd=0.5,linetype=1)
dev.off()
grey_MM_GS1<-rownames_to_column(grey_MM_GS,var = "ID")
write_xlsx(grey_MM_GS1,'4cyan.xlsx')

