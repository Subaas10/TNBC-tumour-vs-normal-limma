# TNBC Tumour vs. Normal — Differential Gene Expression Analysis

Differential gene expression (DGE) analysis comparing triple-negative breast cancer (TNBC) tumour tissue against adjacent normal tissue, using publicly available RNA-seq data from NCBI GEO.

## Data Source

- **GEO Accession:** [GSE318780](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE318780)
- **Organism:** Homo sapiens
- **Platform:** Illumina NovaSeq 6000
- **Design:** Tumour (n = 34) and non-tumour/adjacent normal (n = 6) tissue samples (≥2cm from tumour) from patients with localised or locally advanced TNBC
- **Submitting lab:** Barts Cancer Institute, Queen Mary University of London

## Method

The data deposited on GEO was provided as **pre-normalized log2RPKM** values rather than raw counts. Because of this, **limma** was used instead of count-based tools such as DESeq2 or edgeR, which require raw integer counts for their internal normalization.

**Pipeline:**
1. Loaded expression matrix and sample metadata
2. Verified sample-to-condition mapping (cross-referenced GEO sample titles, "Library name" fields, and expression matrix column headers)
3. Filtered low-expression genes (log2RPKM > 1 in at least 25% of samples)
4. Fit a linear model with `limma::lmFit()`, applied empirical Bayes moderation (`eBayes()`)
5. Extracted differential expression statistics (log2FC, adjusted p-value) via `topTable()`
6. Thresholded results: adjusted p-value < 0.05, |log2FC| > 1

## Results

- **Upregulated in tumour:** genes listed in `GSE318780_upregulated_genes.csv`
- **Downregulated in tumour:** genes listed in `GSE318780_downregulated_genes.csv`
- **Full results (all genes tested):** `GSE318780_DGE_results_full.csv`

### Key findings

- **Cell-cycle / proliferation genes** (e.g., *BUB1*, *CCNB2*, *CDC25C*, *KIF23*, *ORC6*) were consistently upregulated in tumour tissue — consistent with increased proliferative activity, a hallmark of cancer.
- **Differentiation / normal tissue-function markers** (e.g., *ALB*, *HLF*, *EGR1*, *FOSB*, *JUND*) were downregulated in tumour tissue — consistent with tumour dedifferentiation.
- PCA showed adjacent normal samples clustering tightly together, while tumour samples were more widely dispersed, reflecting known inter-patient tumour heterogeneity in TNBC.

## Repository Contents

| File | Description |
|---|---|
| `GSE318780_limma_analysis.R` | Full analysis script (load → filter → model → results → plots) |
| `GSE318780_column_to_GSM_mapping.csv` | Sample metadata: maps expression matrix column names to GEO sample IDs (GSM) and condition (tumour/adjacent) |
| `GSE318780_DGE_results_full.csv` | Differential expression statistics for all tested genes |
| `GSE318780_upregulated_genes.csv` | Significantly upregulated genes in tumour (padj < 0.05, log2FC > 1) |
| `GSE318780_downregulated_genes.csv` | Significantly downregulated genes in tumour (padj < 0.05, log2FC < -1) |
| `volcano_plot.png` | Volcano plot of log2FC vs. -log10(adjusted p-value) |
| `pca_plot.png` | PCA of all 40 samples, colored by condition |
| `heatmap_top_genes.png` | Heatmap of top 30 differentially expressed genes across all samples |

## Reproducing this analysis

1. Download the supplementary expression file from GEO ([GSE318780_bcc92_log2RPKM_annot2.csv.gz](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE318780)) and unzip it
2. Place it in the same folder as `GSE318780_limma_analysis.R` and `GSE318780_column_to_GSM_mapping.csv`
3. Install required R packages: `limma`, `ggplot2`, `pheatmap`, `dplyr`, `ggrepel`, `tibble`
4. Run the script

## Limitations

- Adjacent normal group (n = 6) is considerably smaller than the tumour group (n = 34), which may reduce power to detect subtler differences and could bias variance estimation toward the larger group.
- Analysis is based on pre-normalized log2RPKM values rather than raw counts, since raw counts were not deposited for this series (raw sequencing reads are available in SRA if re-processing from scratch is desired).
- Results are specific to triple-negative breast cancer and should not be generalized to other breast cancer subtypes.

## Next steps

- Pathway / GO enrichment analysis on the upregulated and downregulated gene sets
