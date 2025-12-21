#log2£¨tpm+1£©
library(dplyr)
library(clusterProfiler)
library(org.Hs.eg.db)
library(biomaRt)


counts_df <- read.csv("GSE_readCountÎÄ¼þ.csv", 
                      header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
counts_df[,1] <- as.character(counts_df[,1])
colnames(counts_df)[1] <- "ENTREZID"


human_mart <- useMart("ensembl", dataset = "hsapiens_gene_ensembl", host = "https://asia.ensembl.org")
input_ids <- counts_df$ENTREZID
gene_coords <- getBM(attributes = c("entrezgene_id", "transcript_length", "external_gene_name"),
                     filters = "entrezgene_id",
                     values = input_ids,
                     mart = human_mart)


gene_lengths <- gene_coords %>%
  group_by(entrezgene_id) %>%
  summarise(
    Length = max(transcript_length),
    SYMBOL = dplyr::first(external_gene_name)
  ) %>%
  rename(ENTREZID = entrezgene_id) %>%
  mutate(ENTREZID = as.character(ENTREZID))
data_for_tpm <- inner_join(counts_df, gene_lengths, by = "ENTREZID")
data_for_tpm <- data_for_tpm %>%
  arrange(desc(Length)) %>%
  distinct(SYMBOL, .keep_all = TRUE)
rownames(data_for_tpm) <- data_for_tpm$SYMBOL


count_matrix_raw <- data_for_tpm[, colnames(counts_df)[-1]]
count_matrix <- as.matrix(count_matrix_raw)
gene_len_kb <- data_for_tpm$Length / 1000
calculate_tpm <- function(counts, lengths) {
  rpk <- counts / lengths
  pm_scaling <- colSums(rpk) / 1e6
  tpm <- t(t(rpk) / pm_scaling)
  return(tpm)
}
tpm_matrix <- calculate_tpm(count_matrix, gene_len_kb)
log2_tpm_matrix <- log2(tpm_matrix + 1)


output_filename <- "log2(TPM+1).csv"
write.csv(as.data.frame(log2_tpm_matrix), file = output_filename, row.names = TRUE)


