#GEO数据
library(GEOquery)
library(pROC)
library(ggplot2)
library(ggpubr)


target_file <- "GSE压缩文件"
if(file.exists(target_file)){
  message(">>> 正在读取本地文件")
  gset <- getGEO(filename = target_file, getGPL = FALSE)
  eset <- gset
} else {
  message(">>> 正在联网下载")
  gset <- getGEO("GSE号", destdir = ".", AnnotGPL = TRUE, getGPL = TRUE)
  eset <- gset[[1]]
}
expr_mat <- exprs(eset)
pdata <- pData(eset)
qx <- as.numeric(quantile(expr_mat, c(0., 0.25, 0.5, 0.75, 0.99, 1.0), na.rm=T))
LogC <- (qx[5] > 100) || (qx[6]-qx[1] > 50 && qx[2] > 0)
if (LogC) { expr_mat <- log2(expr_mat + 1) }


target_probe <- "基因号" 
if(!target_probe %in% rownames(expr_mat)) stop("报错：矩阵里找不到探针，请检查数据。")
tgfb2_values <- as.numeric(expr_mat[target_probe, ])


groups <- ifelse(grepl("分组1名称", pdata$title, ignore.case = TRUE), 
                 "对照组", "实验组")
roc_df <- data.frame(
  Sample = colnames(expr_mat),
  Expression = tgfb2_values,
  Group = groups,
  Label = ifelse(groups == "实验组", 1, 0))
roc_obj <- roc(response = roc_df$Group, 
               predictor = roc_df$Expression, 
               levels = c("Control", "HF"), 
               direction = "<",
               smooth = FALSE, 
               ci = TRUE)
auc_value <- round(auc(roc_obj), 3)
conf_int  <- ci.auc(roc_obj)
ci_str    <- paste0("95% CI: ", round(conf_int[1],3), "-", round(conf_int[3],3))
message(paste0("AUC: ", auc_value, " (", ci_str, ")"))
best_coords <- coords(roc_obj, "best", best.method="youden", 
                      ret=c("threshold", "sensitivity", "specificity"))
best_threshold <- round(best_coords$threshold, 3)
message(paste0("最佳诊断阈值 (Log2): ", best_threshold))
message(paste0("敏感度: ", round(best_coords$sensitivity, 3)))
message(paste0("特异度: ", round(best_coords$specificity, 3)))


final_data <- data.frame(
  outcome = groups,
  TGFB2 = tgfb2_values)
final_data <- final_data[order(final_data$outcome), ]
