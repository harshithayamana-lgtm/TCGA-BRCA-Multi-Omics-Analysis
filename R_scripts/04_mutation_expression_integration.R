# ============================================================
# TCGA-BRCA INTEGRATIVE MULTI-OMICS ANALYSIS
# Script: 04_mutation_expression_integration.R
# Purpose: Investigating transcriptional differences associated with 
# somatic mutations.
# ============================================================

# Note: The expression dataset contains 790 columns, whereas the selected 
# common cohort consists of 780 unique patients. This indicates that some patients 
# have multiple expression samples. To ensure one expression sample per patient, 
# repeated patient entries are excluded. This prevents patients with multiple samples 
# from being counted more than once in downstream analyses.

# ============================================================

# ------------------------------------------------------------
# 1. Expression data preparation
# ------------------------------------------------------------

# 1.1 Duplicate removal

# Identify unique patient IDs
exp_all_ids <- substr(colnames(exp_matrix), 1, 12)

# Retain the first occurrence of each patient
keep_samples <- !duplicated(exp_all_ids)

# Generate filtered expression matrix
exp_matrix_filtered <- exp_matrix[, keep_samples, drop = FALSE]

# Check dimensions
dim(exp_matrix_filtered)

# Check unique patient count
length(unique(substr(colnames(exp_matrix_filtered), 1, 12)))

# Confirm no duplicate patients remain
anyDuplicated(substr(colnames(exp_matrix_filtered), 1, 12))


# 1.2 Low-count gene filtering

# Retain genes with counts greater than 10 in more than 200 samples
keep_genes <- rowSums(exp_matrix_filtered > 10) > 200

exp_matrix_filtered <- exp_matrix_filtered[keep_genes, , drop = FALSE]

# Check dimensions after filtering
dim(exp_matrix_filtered)

# ------------------------------------------------------------
# 2. Mutation status classification
# ------------------------------------------------------------

# 2.1 TP53 mutation status

# Identify patients carrying TP53 mutations
tp53_mutated_patients <- unique(
  mut_data_selected$Patient_ID[
    mut_data_selected$Hugo_Symbol == "TP53"
  ]
)

# Classify patients based on TP53 mutation status
tp53_mutation_status <- ifelse(
  exp_patients %in% tp53_mutated_patients,
  "TP53_Mutated",
  "TP53_WT"
)

table(tp53_mutation_status)


# 2.2 PIK3CA mutation status

# Identify patients carrying PIK3CA mutations
pik3ca_mutated_patients <- unique(
  mut_data_selected$Patient_ID[
    mut_data_selected$Hugo_Symbol == "PIK3CA"
  ]
)

# Classify patients based on PIK3CA mutation status
pik3ca_mutation_status <- ifelse(
  exp_patients %in% pik3ca_mutated_patients,
  "PIK3CA_Mutated",
  "PIK3CA_WT"
)

table(pik3ca_mutation_status)


# 2.3 Sample metadata preparation

# Create metadata containing mutation status for each expression sample
metadata <- data.frame(
  TP53_Mutation_Status = tp53_mutation_status,
  PIK3CA_Mutation_Status = pik3ca_mutation_status,
  row.names = colnames(exp_matrix_filtered)
)

# Convert mutation status columns into factors
metadata$TP53_Mutation_Status <- factor(
  metadata$TP53_Mutation_Status,
  levels = c("TP53_WT", "TP53_Mutated")
)

metadata$PIK3CA_Mutation_Status <- factor(
  metadata$PIK3CA_Mutation_Status,
  levels = c("PIK3CA_WT", "PIK3CA_Mutated")
)

# Check metadata
head(metadata)

# Confirm sample names match
identical(rownames(metadata), colnames(exp_matrix_filtered))

# ------------------------------------------------------------
# 3. Exploratory expression analysis
# ------------------------------------------------------------

# 3.1 DESeq2 object creation and transformation

dds <- DESeqDataSetFromMatrix(
  countData = exp_matrix_filtered,
  colData = metadata,
  design = ~ 1
)

# Perform variance stabilisation for exploratory analysis
vsd <- vst(dds, blind = TRUE)

# 3.2 PCA plots

# 3.2.1 PCA based on TP53 mutation status

# Perform PCA using variance-stabilised expression data
pca_tp53 <- plotPCA(
  vsd,
  intgroup = "TP53_Mutation_Status",
  returnData = TRUE
)

# Calculate percentage of variance explained
percentVar <- round(100 * attr(pca_tp53, "percentVar"))

# Plot PCA
ggplot(pca_tp53, aes(PC1, PC2, color = TP53_Mutation_Status)) +
  geom_point(size = 2, alpha = 0.7) +
  labs(
    title = "PCA of Samples Based on TP53 Mutation Status",
    x = paste0("PC1: ", percentVar[1], "% variance"),
    y = paste0("PC2: ", percentVar[2], "% variance"),
    color = "TP53 Status"
  ) +
  theme_minimal()

# 3.2.2 PCA based on PIK3CA mutation status

# Perform PCA using PIK3CA mutation status
pca_pik3ca <- plotPCA(
  vsd,
  intgroup = "PIK3CA_Mutation_Status",
  returnData = TRUE
)

# Calculate percentage of variance explained
percentVar <- round(100 * attr(pca_pik3ca, "percentVar"))

# Plot PCA
ggplot(pca_pik3ca, aes(PC1, PC2, color = PIK3CA_Mutation_Status)) +
  geom_point(size = 2, alpha = 0.7) +
  labs(
    title = "PCA of Samples Based on PIK3CA Mutation Status",
    x = paste0("PC1: ", percentVar[1], "% variance"),
    y = paste0("PC2: ", percentVar[2], "% variance"),
    color = "PIK3CA Status"
  ) +
  theme_minimal()

library(pheatmap)

# 3.3 Sample-to-sample distance heatmap

# Calculate sample-to-sample distances
sample_dists <- dist(t(assay(vsd)))

# Convert distances into a matrix
sample_dist_matrix <- as.matrix(sample_dists)

# Generate TP53 heatmap
pheatmap(
  sample_dist_matrix,
  annotation_col = metadata["TP53_Mutation_Status"],
  annotation_row = metadata["TP53_Mutation_Status"],
  show_rownames = FALSE,
  show_colnames = FALSE,
  main = "Sample-to-Sample Distance: TP53 Mutation Status",
  width = 10,
  height = 10
)

# Generate PIK3CA heatmap
pheatmap(
  sample_dist_matrix,
  annotation_col = metadata["PIK3CA_Mutation_Status"],
  annotation_row = metadata["PIK3CA_Mutation_Status"],
  show_rownames = FALSE,
  show_colnames = FALSE,
  main = "Sample-to-Sample Distance: PIK3CA Mutation Status",
  width = 10,
  height = 10
)

# ------------------------------------------------------------
# 4. Differential gene expression analysis
# ------------------------------------------------------------

# 4.1 TP53 mutation-associated DGE

# Set WT as the reference group
metadata$TP53_Mutation_Status <- relevel(
  metadata$TP53_Mutation_Status,
  ref = "TP53_WT"
)

# Create DESeq2 dataset
dds_tp53 <- DESeqDataSetFromMatrix(
  countData = exp_matrix_filtered,
  colData = metadata,
  design = ~ TP53_Mutation_Status
)

# Run differential expression analysis
dds_tp53 <- DESeq(dds_tp53)

# Extract results
results_tp53 <- results(
  dds_tp53,
  contrast = c("TP53_Mutation_Status", "TP53_Mutated", "TP53_WT"),
  alpha = 0.05
)

# Convert results to data frame
results_tp53 <- as.data.frame(results_tp53)

# Use given the metadata to map the Gene Symbols for readability

# Extract the metadata as a data frame
exp_metadata <- as.data.frame(elementMetadata(exp_data))

# Add Ensembl IDs as a column
results_tp53$ENSEMBL <- rownames(results_tp53)

# Map gene symbols using exp_metadata
results_tp53$Gene_Symbol <- exp_metadata$gene_name[
  match(results_tp53$ENSEMBL,exp_metadata$gene_id)
]


# Identify significantly differentially expressed genes
sig_dge_tp53 <- subset(
  results_tp53,
  !is.na(padj) &
    abs(log2FoldChange) > 1 &
    padj < 0.05
)


# Separate upregulated and downregulated genes
upreg_tp53 <- subset(
  sig_dge_tp53,
  log2FoldChange > 0
)

downreg_tp53 <- subset(
  sig_dge_tp53,
  log2FoldChange < 0
)

# Summarise results

cat("Total significant DEGs:", nrow(sig_dge_tp53), "\n")
cat("Upregulated genes:", nrow(upreg_tp53), "\n")
cat("Downregulated genes:", nrow(downreg_tp53), "\n")

sig_dge_tp53 <- sig_dge_tp53[
  order(sig_dge_tp53$padj),
]

# TP53: Top 10 upregulated genes
top10_up_tp53 <- head(
  upreg_tp53[order(upreg_tp53$padj), ],
  10
)

# TP53: Top 10 downregulated genes
top10_down_tp53 <- head(
  downreg_tp53[order(downreg_tp53$padj), ],
  10
)

# 4.2 PIK3CA mutation-associated DGE

# Set WT as the reference group
metadata$PIK3CA_Mutation_Status <- relevel(
  metadata$PIK3CA_Mutation_Status,
  ref = "PIK3CA_WT"
)

# Create DESeq2 dataset
dds_pik3ca <- DESeqDataSetFromMatrix(
  countData = exp_matrix_filtered,
  colData = metadata,
  design = ~ PIK3CA_Mutation_Status
)

# Run differential expression analysis
dds_pik3ca <- DESeq(dds_pik3ca)

# Extract results
results_pik3ca <- results(
  dds_pik3ca,
  contrast = c("PIK3CA_Mutation_Status", "PIK3CA_Mutated", "PIK3CA_WT"),
  alpha = 0.05
)

results_pik3ca <- as.data.frame(results_pik3ca)

# Use the given metadata to map the Gene Symbols for readability

# Add Ensembl IDs as a column
results_pik3ca$ENSEMBL <- rownames(results_pik3ca)

# Map gene symbols using exp_metadata
results_pik3ca$Gene_Symbol <- exp_metadata$gene_name[
  match(results_pik3ca$ENSEMBL,exp_metadata$gene_id)
]

# Identify significant DEGs
sig_dge_pik3ca <- subset(
  results_pik3ca,
  !is.na(padj) &
    abs(log2FoldChange) > 1 &
    padj < 0.05
)


# Separate upregulated and downregulated genes
upreg_pik3ca <- subset(
  sig_dge_pik3ca,
  log2FoldChange > 0
)

downreg_pik3ca <- subset(
  sig_dge_pik3ca,
  log2FoldChange < 0
)

# Summarise results
cat("Total significant DEGs:", nrow(sig_dge_pik3ca), "\n")
cat("Upregulated genes:", nrow(upreg_pik3ca), "\n")
cat("Downregulated genes:", nrow(downreg_pik3ca), "\n")

# PIK3CA: Top 10 upregulated genes
top10_up_pik3ca <- head(
  upreg_pik3ca[order(upreg_pik3ca$padj), ],
  10
)

# PIK3CA: Top 10 downregulated genes
top10_down_pik3ca <- head(
  downreg_pik3ca[order(downreg_pik3ca$padj), ],
  10
)

# ------------------------------------------------------------
# 5. Visualization of Differential Gene Expression
# ------------------------------------------------------------

# 5.1 Volcano Plot - TP53 

# Add a column to classify genes based on differential expression
results_tp53$Significance <- "Not Significant"

results_tp53$Significance[
  results_tp53$padj < 0.05 &
    results_tp53$log2FoldChange > 1
] <- "Upregulated"

results_tp53$Significance[
  results_tp53$padj < 0.05 &
    results_tp53$log2FoldChange < -1
] <- "Downregulated"

# Remove genes with missing adjusted p-values
volcano_tp53 <- results_tp53[
  !is.na(results_tp53$padj) &
    !is.na(results_tp53$log2FoldChange),
]

# Create volcano plot
ggplot(
  volcano_tp53,
  aes(
    x = log2FoldChange,
    y = -log10(padj),
    color = Significance
  )
) +
  geom_point(alpha = 0.7, size = 1.5) +
  scale_color_manual(values = c(
    "Upregulated" = "firebrick",
    "Downregulated" = "royalblue",
    "Not Significant" = "grey70"
  )) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  labs(
    title = "Volcano Plot - TP53 Mutation",
    x = "Log2 Fold Change",
    y = "-Log10 Adjusted P-value",
    color = "Differential Expression"
  ) +
  theme_minimal()



# 5.2 Heatmap - TP53 

# Select the top 30 significant DEGs based on adjusted p-value
top_30_tp53_genes <- head(
  sig_dge_tp53[order(sig_dge_tp53$padj), ],
  30
)

# Extract VST expression values for the selected genes
heatmap_tp53 <- assay(vsd)[top_30_tp53_genes$ENSEMBL, ]

# Create sample annotation based on TP53 mutation status
annotation_tp53 <- data.frame(
  TP53_Status = metadata$TP53_Mutation_Status
)
rownames(annotation_tp53) <- rownames(metadata)

# Generate heatmap
pheatmap(
  heatmap_tp53,
  scale = "row",
  annotation_col = annotation_tp53,
  show_rownames = FALSE,
  show_colnames = FALSE,
  cluster_cols = TRUE,
  cluster_rows = TRUE,
  main = "Top DEGs - TP53 Mutation"
)

# 5.3 Volcano Plot - PIK3CA 

# Classify genes based on differential expression
results_pik3ca$Significance <- "Not Significant"

results_pik3ca$Significance[
  results_pik3ca$padj < 0.05 &
    results_pik3ca$log2FoldChange > 1
] <- "Upregulated"

results_pik3ca$Significance[
  results_pik3ca$padj < 0.05 &
    results_pik3ca$log2FoldChange < -1
] <- "Downregulated"

# Remove genes with missing adjusted p-values
volcano_pik3ca <- results_pik3ca[
  !is.na(results_pik3ca$padj) &
    !is.na(results_pik3ca$log2FoldChange),
]

# Create volcano plot
volcano_pik3ca_plot <- ggplot(
  volcano_pik3ca,
  aes(
    x = log2FoldChange,
    y = -log10(padj),
    color = Significance
  )
) +
  geom_point(alpha = 0.7, size = 1.5) +
  scale_color_manual(values = c(
    "Upregulated" = "firebrick",
    "Downregulated" = "royalblue",
    "Not Significant" = "grey70"
  )) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  labs(
    title = "Volcano Plot - PIK3CA Mutation",
    x = "Log2 Fold Change",
    y = "-Log10 Adjusted P-value",
    color = "Differential Expression"
  ) +
  theme_minimal()


# 5.4 Heatmap - PIK3CA 

# Select the top 30 significant DEGs based on adjusted p-value
top_30_pik3ca_genes <- head(
  sig_dge_tp53[order(sig_dge_pik3ca$padj), ],
  30
)

# Extract VST expression values for the selected genes
heatmap_pik3ca <- assay(vsd)[top_30_pik3ca_genes$ENSEMBL, ]

# Create sample annotation based on PIK3CA mutation status
annotation_pik3ca <- data.frame(
  PIK3CA_Status = metadata$PIK3CA_Mutation_Status
)
rownames(annotation_pik3ca) <- rownames(metadata)

# Generate heatmap
pheatmap(
  heatmap_pik3ca,
  scale = "row",
  annotation_col = annotation_pik3ca,
  show_rownames = FALSE,
  show_colnames = FALSE,
  cluster_cols = TRUE,
  cluster_rows = TRUE,
  main = "Top DEGs - PIK3CA Mutation"
)

# -----------------------------------------------------------------------
# 6.Examining Cis Association between Mutation status and Gene expression. 
# -----------------------------------------------------------------------


# Extract TP53 expression results from the TP53 DGE analysis
tp53_expression <- results_tp53[
  results_tp53$Gene_Symbol == "TP53",
]

# Extract PIK3CA expression results from the PIK3CA DGE analysis
pik3ca_expression <- results_pik3ca[
  results_pik3ca$Gene_Symbol == "PIK3CA",
]

# Combine the expression results for both genes
cis_expression_results <- rbind(
  TP53 = tp53_expression,
  PIK3CA = pik3ca_expression
)

# Display the relevant differential expression statistics
cis_expression_results[, c(
  "baseMean",
  "log2FoldChange",
  "lfcSE",
  "stat",
  "pvalue",
  "padj"
)]

# ------------------------------------------------------------
# 7. Pathway Enrichment Analysis  
# ------------------------------------------------------------

# Note: Since the gene ids are ENSEMBL IDs we convert it to Entrez id 
# because many functional enrichment databases and annotation tools 
# use Entrez IDs as identifiers.


# Extract background Ensembl IDs
background_ensembl <- rownames(exp_matrix_filtered)

# Remove Ensembl version numbers
background_ensembl <- sub("\\..*", "", background_ensembl)

# Convert to Entrez IDs
background_entrez <- bitr(
  background_ensembl,
  fromType = "ENSEMBL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

# Remove duplicate Entrez IDs
background_entrez_ids <- unique(background_entrez$ENTREZID)


# TP53 upregulated genes
tp53_up_entrez <- bitr(
  sub("\\..*", "", upreg_tp53$ENSEMBL),
  fromType = "ENSEMBL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

# TP53 downregulated genes
tp53_down_entrez <- bitr(
  sub("\\..*", "", downreg_tp53$ENSEMBL),
  fromType = "ENSEMBL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

# GO enrichment: TP53 upregulated genes
ego_tp53_up <- enrichGO(
  gene = unique(tp53_up_entrez$ENTREZID),
  universe = background_entrez_ids,
  keyType = "ENTREZID",
  OrgDb = org.Hs.eg.db,
  ont = "BP",
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH"
)

# GO enrichment: TP53 downregulated genes
ego_tp53_down <- enrichGO(
  gene = unique(tp53_down_entrez$ENTREZID),
  universe = background_entrez_ids,
  keyType = "ENTREZID",
  OrgDb = org.Hs.eg.db,
  ont = "BP",
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH"
)

# PIK3CA upregulated genes
pik3ca_up_entrez <- bitr(
  sub("\\..*", "", rownames(upreg_pik3ca)),
  fromType = "ENSEMBL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

# PIK3CA downregulated genes
pik3ca_down_entrez <- bitr(
  sub("\\..*", "", rownames(downreg_pik3ca)),
  fromType = "ENSEMBL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

# GO enrichment: PIK3CA upregulated genes
ego_pik3ca_up <- enrichGO(
  gene = unique(pik3ca_up_entrez$ENTREZID),
  universe = background_entrez_ids,
  keyType = "ENTREZID",
  OrgDb = org.Hs.eg.db,
  ont = "BP",
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH"
)

# GO enrichment: PIK3CA downregulated genes
ego_pik3ca_down <- enrichGO(
  gene = unique(pik3ca_down_entrez$ENTREZID),
  universe = background_entrez_ids,
  keyType = "ENTREZID",
  OrgDb = org.Hs.eg.db,
  ont = "BP",
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH"
)

# TP53 enrichment plots
dotplot(ego_tp53_up, showCategory = 10, label_format = 50) +
  ggtitle("GO Biological Processes: TP53 Upregulated Genes")

dotplot(ego_tp53_down, showCategory = 10, label_format = 50) +
  ggtitle("GO Biological Processes: TP53 Downregulated Genes")


# PIK3CA enrichment plots
dotplot(ego_pik3ca_up, showCategory = 10, label_format = 50) +
  ggtitle("GO Biological Processes: PIK3CA Upregulated Genes")

dotplot(ego_pik3ca_down, showCategory = 10, label_format = 50) +
  ggtitle("GO Biological Processes: PIK3CA Downregulated Genes")



# Inspect enrichment results: TP53
head(as.data.frame(ego_tp53_up), 10)
head(as.data.frame(ego_tp53_down), 10)

# Inspect enrichment results: PIK3CA
head(as.data.frame(ego_pik3ca_up), 10)
head(as.data.frame(ego_pik3ca_down), 10)

# Check number of enriched terms identified: TP53
nrow(as.data.frame(ego_tp53_up))
nrow(as.data.frame(ego_tp53_down))

# Check number of enriched terms identified: PIK3CA
nrow(as.data.frame(ego_pik3ca_up))
nrow(as.data.frame(ego_pik3ca_down))
