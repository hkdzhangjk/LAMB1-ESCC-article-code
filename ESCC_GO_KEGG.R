BiocManager::install("pathview")
library(Rgraphviz)
library(org.Hs.eg.db)
BiocManager::install("org.Mm.eg.db")
library(org.Mm.eg.db)
library(topGO)
library(clusterProfiler)
library(pathview)
library(DOSE)
datas<-data.markers[,6:7]
datas<-split(datas,datas$cluster)
gene_id<-datas[["9"]]
#
gene_id<-read.delim(file.choose(),header = T)
gene_id<-gene_id[,2]
gene_id<-as.matrix(gene_id)
DEG.gene_symbol =as.character(gene_id)
DEG.entrez_id = mapIds(x= org.Hs.eg.db,keys=DEG.gene_symbol,keytype="SYMBOL",column="ENTREZID")
DEG.entrez_id = na.omit(DEG.entrez_id)
# molecular function
MF<- enrichGO(gene=DEG.entrez_id, "org.Hs.eg.db", keyType="ENTREZID", ont="MF", pvalueCutoff=0.05, pAdjustMethod="BH", qvalueCutoff=0.05)
MF <- setReadable(MF, OrgDb=org.Hs.eg.db)
pdf(file=".pdf", bg="transparent")
dotplot(MF,x ="Count",showCategory=10, font.size=10, title="GSE87466")
barplot(MF, showCategory=20, font.size=8, title="xxxx")
plotGOgraph(MF)
dim(MF)
dev.off()

# cellular component
CC <-enrichGO(gene=DEG.entrez_id,"org.Hs.eg.db",keyType="ENTREZID",ont="CC",pvalueCutoff=0.05,pAdjustMethod="BH",qvalueCutoff=0.05)
CC <- setReadable(CC, OrgDb=org.Hs.eg.db)
dim(CC)
pdf(file=".pdf", bg="transparent")
dotplot(CC,x ="Count", showCategory=10, font.size=10,title="GSE87466")
barplot(CC, showCategory=20, font.size=8, title="xxxx")
plotGOgraph(CC)
dev.off()

# biological process
BP <- enrichGO(gene=DEG.entrez_id,"org.Hs.eg.db",keyType="ENTREZID",ont="BP",pvalueCutoff=0.05,pAdjustMethod="BH",qvalueCutoff=0.05)
BP <- setReadable(BP, OrgDb=org.Hs.eg.db)
dim(BP)
pdf(file=".pdf", bg="transparent")
dotplot(BP, x ="Count",showCategory=10, font.size=10, title="GSE87466")
barplot(BP, showCategory=20, font.size=8, title="xxxx")
plotGOgraph(BP)
dev.off()
#GO
GO <- enrichGO(gene=DEG.entrez_id,OrgDb=org.Hs.eg.db,keyType="ENTREZID",ont="all",pvalueCutoff=0.05,pAdjustMethod="BH",qvalueCutoff=0.05)
dim(GO)
pdf(file=".pdf", bg="transparent")
a1<-dotplot(GO, showCategory=10,font.size=8,split="ONTOLOGY",title="GSE162335-GO")+
  facet_grid(ONTOLOGY~.,scale="free")
barplot(GO, showCategory=20, font.size=8, title="xxxx")
plotGOgraph(GO)
dev.off()
# kegg
options(timeout=600)
kegg <- enrichKEGG(gene=DEG.entrez_id, organism="hsa", pvalueCutoff=0.05, pAdjustMethod="BH", qvalueCutoff=0.05)
pdf(file=".pdf", bg="transparent")
dotplot(kegg, showCategory=20, font.size=8,title="")
a<-barplot(kegg, showCategory=20, font.size=8, title="GSE162335-KEGG")
dev.off()

dir.create("/MAP")
kegg_df = as.data.frame(kegg)
GO_df = as.data.frame(GO)
for(i in kegg_df$ID){
  pathview(gene.data=DEG.entrez_id,
           pathway.id=i,
           species="human",
           kegg.native=TRUE,
           kegg.dir="/MAP"
  )
}

kegg <- setReadable(kegg, 
                           OrgDb = org.Hs.eg.db, 
                           keyType = "ENTREZID")
GO <- setReadable(GO, 
                    OrgDb = org.Hs.eg.db, 
                    keyType = "ENTREZID")

write.csv(kegg_df,"kegg_df310.csv")
write.csv(GO_df,"GO_df310.csv")
#
library(GOplot)
GO<-read.csv(file.choose(),row.names = 1,header = T)
BPplotIn<-GO[1:10,c(1,2,3,10,12)]
BPplotIn<-GO[c(4,5,7,9,14,15,23,24,27,28),c(1,2,3,10,12)]
CCplotIn<-GO[3367:3377,c(1,2,3,10,12)]
MFplotIn<-GO[c(3703:3705,3707:3713),c(1,2,3,10,12)]
BPplotIn<-data.frame(category=BPplotIn$ONTOLOGY,ID=BPplotIn$ID, genes=BPplotIn$geneID, Term=BPplotIn$Description,adj_pval=BPplotIn$p.adjust)
CCplotIn<-data.frame(category=CCplotIn$ONTOLOGY,ID=CCplotIn$ID, genes=CCplotIn$geneID, Term=CCplotIn$Description,adj_pval=CCplotIn$p.adjust)
MFplotIn<-data.frame(category=MFplotIn$ONTOLOGY,ID=MFplotIn$ID, genes=MFplotIn$geneID, Term=MFplotIn$Description,adj_pval=MFplotIn$p.adjust)
info<-read.delim(file.choose(),header = T)
genedata<-data.frame(ID=info$gene_symbol,logFC=info$logFC)
circ<-GOplot::circle_dat(BPplotIn,genedata)
circ<-GOplot::circle_dat(CCplotIn,genedata)
circ<-GOplot::circle_dat(MFplotIn,genedata)
GOCircle(circ) 

kegg<-read.csv(file.choose(),row.names = 1,header = T)
keggplotIn<-kegg[c(2,3,4,7,9,10,11,14,15,16),c(1,4,5,12,14)]
keggplotIn<-data.frame(category=keggplotIn$ONTOLOGY,ID=keggplotIn$ID, genes=keggplotIn$geneID, Term=keggplotIn$Description,adj_pval=keggplotIn$p.adjust)
circ<-GOplot::circle_dat(keggplotIn,genedata)
GOCircle(circ) 
