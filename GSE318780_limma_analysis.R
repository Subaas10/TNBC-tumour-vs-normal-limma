#############################################################
# Differential Expression Analysis — GSE318780
# Breast tumour vs. adjacent normal tissue
# Method: limma (appropriate for pre-normalized log2RPKM data)
#############################################################

## ---- 0. Install/load packages (run once) ----
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install(c("limma"), update = FALSE, ask = FALSE)
install.packages(c("ggplot2", "pheatmap", "dplyr", "ggrepel", "tibble"))

library(limma)
library(ggplot2)
library(pheatmap)
library(dplyr)
library(ggrepel)
library(tibble)

#############################################################
## ---- 1. Load the expression matrix ----
#############################################################

# EDIT THIS PATH to wherever you saved the unzipped file
expr_raw <- read.csv("GSE318780_bcc92_log2RPKM_annot2.csv", check.names = FALSE)

# First columns are gene annotation; sample columns start after that.
# Adjust if your file structure differs (check colnames(expr_raw) to confirm).
gene_info <- expr_raw[, c("Ensembl.id", "Gene.name", "Gene.description",
                          "Chromosome.scaffold.name", "Gene.type")]

# Everything else = expression values (log2RPKM), one column per sample
expr_mat <- expr_raw %>% select(-c(Ensembl.id, Gene.name, Gene.description,
                                   Chromosome.scaffold.name, Gene.type))
rownames(expr_mat) <- expr_raw$Ensembl.id
expr_mat <- as.matrix(expr_mat)

cat("Expression matrix dimensions:", dim(expr_mat), "\n")
cat("Sample columns:\n")
print(colnames(expr_mat))

#############################################################
## ---- 2. Load sample metadata (column_name -> condition) ----
#############################################################

# EDIT THIS PATH to wherever you saved the mapping file
metadata <- read.csv("GSE318780_column_to_GSM_mapping.csv")

# Order metadata to exactly match the column order of expr_mat
metadata <- metadata[match(colnames(expr_mat), metadata$column_name), ]

# CRITICAL CHECK — do not proceed unless this prints TRUE
stopifnot(all(colnames(expr_mat) == metadata$column_name))
cat("Sample alignment check passed: TRUE\n")

condition <- factor(metadata$condition, levels = c("adjacent", "tumour"))
table(condition)   # should show 6 adjacent, 34 tumour

#############################################################
## ---- 3. Filter low-expression genes ----
#############################################################

# Keep genes with reasonably detectable expression across most samples
# (log2RPKM > 1 in at least 25% of samples, matching GEO's own processing note)
keep <- rowSums(expr_mat > 1) >= (0.25 * ncol(expr_mat))
expr_filt <- expr_mat[keep, ]
cat("Genes retained after filtering:", nrow(expr_filt), "out of", nrow(expr_mat), "\n")

#############################################################
## ---- 4. Build design matrix and fit limma model ----
#############################################################

design <- model.matrix(~ condition)
colnames(design) <- c("Intercept", "tumour_vs_adjacent")

fit <- lmFit(expr_filt, design)
fit <- eBayes(fit)

# Extract results for the tumour vs. adjacent comparison
res <- topTable(fit, coef = "tumour_vs_adjacent", number = Inf, sort.by = "P")

res_df <- res %>%
  rownames_to_column("Ensembl.id") %>%
  left_join(gene_info, by = "Ensembl.id") %>%
  arrange(adj.P.Val)

write.csv(res_df, "GSE318780_DGE_results_full.csv", row.names = FALSE)

#############################################################
## ---- 5. Extract upregulated / downregulated gene lists ----
#############################################################

padj_cutoff <- 0.05
lfc_cutoff  <- 1

upregulated <- res_df %>%
  filter(adj.P.Val < padj_cutoff, logFC > lfc_cutoff) %>%
  arrange(desc(logFC))

downregulated <- res_df %>%
  filter(adj.P.Val < padj_cutoff, logFC < -lfc_cutoff) %>%
  arrange(logFC)

write.csv(upregulated,   "GSE318780_upregulated_genes.csv",   row.names = FALSE)
write.csv(downregulated, "GSE318780_downregulated_genes.csv", row.names = FALSE)

cat("Upregulated in tumour:",   nrow(upregulated),   "genes\n")
cat("Downregulated in tumour:", nrow(downregulated), "genes\n")

#############################################################
## ---- 6. Visualization ----
#############################################################

## -- Volcano plot --
res_df$sig <- "NS"
res_df$sig[res_df$adj.P.Val < padj_cutoff & res_df$logFC >  lfc_cutoff] <- "Up"
res_df$sig[res_df$adj.P.Val < padj_cutoff & res_df$logFC < -lfc_cutoff] <- "Down"

volcano <- ggplot(res_df, aes(x = logFC, y = -log10(adj.P.Val), color = sig)) +
  geom_point(alpha = 0.6, size = 1.2) +
  scale_color_manual(values = c("Up" = "firebrick", "Down" = "steelblue", "NS" = "grey70")) +
  geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = "dashed") +
  geom_hline(yintercept = -log10(padj_cutoff), linetype = "dashed") +
  theme_minimal() +
  labs(title = "Tumour vs. Adjacent Normal (GSE318780)",
       x = "log2 Fold Change", y = "-log10(adj p-value)", color = "")

ggsave("volcano_plot.png", volcano, width = 7, height = 6, dpi = 300)

## -- PCA plot (sample-level QC) --
pca <- prcomp(t(expr_filt), scale. = TRUE)
pca_df <- data.frame(PC1 = pca$x[,1], PC2 = pca$x[,2], condition = condition)

pca_plot <- ggplot(pca_df, aes(PC1, PC2, color = condition)) +
  geom_point(size = 3, alpha = 0.8) +
  theme_minimal() +
  labs(title = "PCA — GSE318780 samples")

ggsave("pca_plot.png", pca_plot, width = 6, height = 5, dpi = 300)

## -- Heatmap of top 30 DE genes --
top_genes <- res_df$Ensembl.id[1:min(30, nrow(res_df))]
mat <- expr_filt[top_genes, ]
mat <- t(scale(t(mat)))  # z-score per gene across samples

# Use gene symbols as row labels where available
gene_labels <- gene_info$Gene.name[match(top_genes, gene_info$Ensembl.id)]
rownames(mat) <- ifelse(is.na(gene_labels) | gene_labels == "", top_genes, gene_labels)

annotation_col <- data.frame(condition = condition, row.names = colnames(expr_filt))

pheatmap(mat,
         annotation_col = annotation_col,
         filename = "heatmap_top_genes.png",
         width = 9, height = 8)

#############################################################
## Done
#############################################################
cat("\nDone. Key outputs:\n",
    "- GSE318780_DGE_results_full.csv (all genes)\n",
    "- GSE318780_upregulated_genes.csv / GSE318780_downregulated_genes.csv\n",
    "- volcano_plot.png, pca_plot.png, heatmap_top_genes.png\n")