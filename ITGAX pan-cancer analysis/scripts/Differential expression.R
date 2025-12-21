# 泛癌-分组比较
library(tidyverse)
library(ggplot2)
library(reshape2)
library(car)
library(rstatix)

set.seed(100)
data <- data.frame(x = rnorm(100, 2, 1), y = rnorm(100, 1, 1))
data2 <- melt(data)

ggplot(data2, aes(x = variable, y = value, color = variable, fill = variable)) +
  geom_violin(alpha = 0.1) +
  geom_boxplot(alpha = 0.1) +
  geom_point(position = position_jitter(0.3)) +
  theme_bw()

# 差异分析limma
library(GEOquery)
library(limma)
library(umap)
library(tidyverse)
library(ggplot2)
library(factoextra)

# 1. expr
gse <- getGEO("GSE17353")
dat_expr <- data.frame(exprs(gset))
qx <- as.numeric(quantile(dat_expr, c(0., 0.25, 0.5, 0.75, 0.99, 1.0), na.rm=T))
LogC <- (qx[5] > 100) || (qx[6]-qx[1] > 50 && qx[2] > 0)
if(LogC){ 
  dat_expr[which(dat_expr <= 0)] <- NaN
  dat_expr <- log2(dat_expr) 
}
dat_expr = normalizeBetweenArrays(object = dat_expr)

# 2. metadata
metadata <- read.table("metadata.txt", header = T)
rownames(metadata) <- metadata$sample

# 3. anno
gpl <- getGEO("GPL570")
dat_anno <- gpl@dataTable@table
rownames(dat_anno) <- dat_anno$ID
common_id <- intersect(dat_anno$ID, rownames(dat_expr))
dat_anno <- dat_anno[common_id,]
dat_anno <- dat_anno[dat_anno$`Gene symbol` != "",]
dat_anno <- dat_anno[!grepl("///", dat_anno$`Gene symbol`),]
# remove duplicate
dat_anno <- merge(dat_anno, data.frame("id" = rownames(dat_expr),
                                       "mean" = rowMeans(dat_expr)), by.x = "ID", by.y = "id", all.x = T)
dat_anno <- dat_anno[order(dat_anno$mean, decreasing = T), ]
dat_anno <- dat_anno[!duplicated(dat_anno$`Gene symbol`), ]
dat_expr <- dat_expr[dat_anno$ID, ]

# boxplot
boxplot(dat_expr)

# pca
pca = prcomp(t(dat_expr))
dat_plot <- as.data.frame(pca$x)
dat_plot$sample = rownames(dat_plot)
ggplot(data = dat_plot, aes(x = PC1, y = PC2)) +
  geom_point() +
  geom_text(aes(label = sample))

fviz_pca_ind(pca, mean.point=F, addEllipses = T)

# diff
design = model.matrix(~metadata$group+0)
colnames(design) <- c('group1','group2')
fit <- lmFit(dat_expr, design)
contrast.matrix <- makeContrasts("group2-group1", levels=design) ### logFC是group2高
fit <- contrasts.fit(fit, contrast.matrix)
fit <- eBayes(fit)
dat_diff = topTable(fit, adjust.method="fdr", coef=1, number=100000, sort.by = 'logFC')
# anno
dat_diff$id <- rownames(dat_diff)
dat_diff <- merge(dat_diff, dat_anno, by.x = "id", by.y = "ID", all.x = T)

sum(abs(dat_diff$logFC) > 1 & dat_diff$adj.P.Val < 0.05)
