#GOKEGG
library(clusterProfiler)
library(org.Hs.eg.db) ## org.Mm.eg.db


gene_ids = bitr(geneID = gene_list, fromType = "SYMBOL", 
                toType = "ENTREZID", OrgDb = "org.Hs.eg.db")

ego <- enrichGO(gene = gene_ids$ENTREZID, OrgDb = "org.Hs.eg.db", 
                keyType = "ENTREZID", ont = "BP")

#### enrichKEGG(gene = gene_ids$ENTREZID, organism = "hsa", keyType = "ENTREZID")

### dot plot
dotplot(ego)

### cnet plot
cnetplot(ego)


#GSEA¸»¼¯
library(clusterProfiler)
library(org.Hs.eg.db) ## org.Mm.eg.db
library(msigdbr)

data <- read.table("~/file.txt", header = T)
gene_ids = bitr(geneID = data$id, fromType = "SYMBOL", 
                toType = "ENTREZID", OrgDb = "org.Hs.eg.db")
gene_ids <- gene_ids[!duplicated(gene_ids$SYMBOL),]
tmp <- merge(gene_ids, data, by.x = "SYMBOL", by.y = "id")
geneList <- tmp$value
names(geneList) <- tmp$ENTREZID
geneList <- sort(geneList, decreasing = T)
geneSet <- msigdbr(species = "Homo sapiens", category = "C2") 
geneSet <- geneSet[, c("gs_name", "entrez_gene")]

set.seed(2021)
gsea <- GSEA(geneList = geneList, 
             TERM2GENE = geneSet, 
             pvalueCutoff = 0.3,
             seed = T)

