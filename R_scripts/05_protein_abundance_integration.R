# ============================================================
# TCGA-BRCA INTEGRATIVE MULTI-OMICS ANALYSIS
# Script: 05_protein-abundance_integration.R
# Purpose: Investigating transcriptional differences associated with 
# somatic mutations.
# ============================================================


# ----------------------------------------------------------------
# 1. Calculating the Gene expression–protein abundance correlation
# ----------------------------------------------------------------

# 1.1 Prepare the protein abundance data 

# Identify RPPA targets that match gene symbols in RNA-seq metadata
rppa_data_mapped <- rppa_data[
  rppa_data$peptide_target %in% exp_metadata$gene_name,]

# Check the number of mapped protein targets
nrow(rppa_data_mapped)

# Check for duplicate gene symbols
sum(duplicated(rppa_data_mapped$peptide_target))

# Extract patient IDs from RNA-seq sample barcodes
exp_patient_ids <- substr(colnames(assay(vsd)), 1, 12)

# Identify sample columns in RPPA data
rppa_sample_cols <- names(rppa_data)[
  grepl("^TCGA-", names(rppa_data))
]

# Extract patient IDs from RPPA sample barcodes
rppa_patient_ids <- substr(rppa_sample_cols, 1, 12)

# Check for duplicate patients in RPPA data
sum(duplicated(rppa_patient_ids))

# Identify patients present in both datasets
common_patients <- intersect(
  exp_patient_ids,
  rppa_patient_ids
)

# Check the number of matched patients
length(common_patients)

# Identify RPPA sample columns corresponding to matched patients
matched_rppa_cols <- rppa_sample_cols[
  match(common_patients, rppa_patient_ids)
]

# 1.2 Prepare the protein abundance matrix

# Extract protein abundance values
protein_matrix <- as.matrix(
  rppa_data_mapped[, matched_rppa_cols, drop = FALSE]
)

# Assign gene symbols as row names
rownames(protein_matrix) <- rppa_data_mapped$peptide_target

# Convert Column names to Patient Identifiers
colnames(protein_matrix) <- substr(colnames(protein_matrix),1,12)


# Check dimensions
dim(protein_matrix)

# 1.3 Prepare the gene expression matrix

# Extract VST-transformed gene expression values
expr_vst <- assay(vsd)

# Ensure expression metadata follows the same gene order
metadata_index <- match(
  rownames(expr_vst),
  exp_metadata$gene_id
)

exp_metadata <- exp_metadata[metadata_index, ]

# Extract gene symbols
gene_symbols <- as.character(exp_metadata$gene_name)

# Remove genes without valid gene symbols
keep_symbols <- !is.na(gene_symbols) & gene_symbols != ""

expr_vst <- expr_vst[keep_symbols, , drop = FALSE]
gene_symbols <- gene_symbols[keep_symbols]


# Retain only samples belonging to the matched patient cohort
matched_exp_cols <- match(
  common_patients,
  exp_patient_ids
)

expression_matrix <- expr_vst[
  ,
  matched_exp_cols,
  drop = FALSE
]

# Map the ENSEMBL IDS  to matching Gene Symbols 
rownames(expression_matrix) <- exp_metadata$gene_name[match(rownames(expression_matrix),exp_metadata$gene_id)]

# Convert the Column names to match Patient Identifier
colnames(expression_matrix) <- substr(colnames(expression_matrix),1,12)

# Check dimensions
dim(expression_matrix)


# 1.4 Ensure both matrices have identical ordering

# Identify genes present in both matrices
common_genes <- intersect(
  rownames(expression_matrix),
  rownames(protein_matrix)
)

# Retain common genes in both matrices
expression_matrix <- expression_matrix[
  common_genes,
  ,
  drop = FALSE
]

protein_matrix <- protein_matrix[
  common_genes,
  ,
  drop = FALSE
]

# Check whether row and column names match
identical(
  rownames(expression_matrix),
  rownames(protein_matrix)
)

identical(
  colnames(expression_matrix),
  colnames(protein_matrix)
)

# Check dimensions
dim(expression_matrix)
dim(protein_matrix)

# 1.5 Check Missing Values

# Identify genes with at least one available protein abundance value
genes_with_protein <- rowSums(!is.na(protein_matrix)) > 0

# Filter both matrices using the same genes
protein_matrix <- protein_matrix[genes_with_protein, ]
expression_matrix <- expression_matrix[genes_with_protein, ]

# Check dimensions after filtering
dim(expression_matrix)
dim(protein_matrix)

# Count missing values in the expression matrix
sum(is.na(expression_matrix))

# Count missing values in the protein abundance matrix
sum(is.na(protein_matrix))

# Count missing values for each protein target
na_per_gene <- rowSums(is.na(protein_matrix))

# Display genes with missing protein abundance values
na_per_gene[na_per_gene > 0]

# Count available protein abundance values for each gene
available_samples <- rowSums(!is.na(protein_matrix))

# Summarise the number of available observations
summary(available_samples)


# Note: We only filtered genes with no abundance values accross all the samples 
# There will still be gene with missing values in some samples.
# We need to handle these missing values while correlation itself.

# 1.6 Calculate Spearman correlation for each gene

# Create an empty data frame to store correlation results
correlation_results <- data.frame(
  Gene = rownames(expression_matrix),
  N = NA_integer_,
  Spearman_Rho = NA_real_,
  P_value = NA_real_
)

# Calculate Spearman correlation for each gene
for (i in seq_len(nrow(expression_matrix))) {
  
  # Extract expression and protein abundance values
  expression_values <- as.numeric(expression_matrix[i, ])
  protein_values <- as.numeric(protein_matrix[i, ])
  
  # Retain patients with values available in both datasets
  valid_samples <- complete.cases(
    expression_values,
    protein_values
  )
  
  expression_values <- expression_values[valid_samples]
  protein_values <- protein_values[valid_samples]
  
  # Record the number of matched observations
  correlation_results$N[i] <- length(expression_values)
  
  # Calculate Spearman correlation
  if (length(expression_values) >= 3) {
    
    test <- cor.test(
      expression_values,
      protein_values,
      method = "spearman",
      exact = FALSE
    )
    
    correlation_results$Spearman_Rho[i] <- test$estimate
    correlation_results$P_value[i] <- test$p.value
  }
}

# Adjust p-values using the Benjamini-Hochberg method
correlation_results$Adjusted_P_value <- p.adjust(
  correlation_results$P_value,
  method = "BH"
)

# Sort results by adjusted p-value
correlation_results <- correlation_results[
  order(correlation_results$Adjusted_P_value),
]

# Display correlation results
head(correlation_results,10)


# Identify statistically significant correlations
significant_correlations <- correlation_results[
  !is.na(correlation_results$Adjusted_P_value) &
    correlation_results$Adjusted_P_value < 0.05,
]

# Count significant positive correlations
sum(significant_correlations$Spearman_Rho > 0)

# Count significant negative correlations
sum(significant_correlations$Spearman_Rho < 0)

# Total number of significant correlations
nrow(significant_correlations)


# ---------------------------------------
# 2. Plotting the Correlation Results
# ---------------------------------------

# 2.1 Plotting the Top 10 mRNA–protein correlations

# Select the top 10 significant correlations
top10_correlations <- significant_correlations %>%
  arrange(Adjusted_P_value) %>%
  slice_head(n = 10)

# Order genes based on correlation coefficient
top10_correlations$Gene <- factor(
  top10_correlations$Gene,
  levels = top10_correlations$Gene[
    order(top10_correlations$Spearman_Rho)
  ]
)

# Create horizontal bar plot
ggplot(
  top10_correlations,
  aes(x = Gene, y = Spearman_Rho, fill = Spearman_Rho > 0)
) +
  geom_col() +
  coord_flip() +
  scale_fill_manual(
    values = c("TRUE" = "steelblue", "FALSE" = "tomato"),
    labels = c("TRUE" = "Positive", "FALSE" = "Negative")
  ) +
  labs(
    title = "Top 10 mRNA–Protein Correlations",
    x = "Gene",
    y = "Spearman Correlation Coefficient",
    fill = "Correlation"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5),
    legend.position = "bottom")


# 2.2 Plotting the Top 10 mRNA–protein correlations

# Create an empty data frame
scatter_data <- data.frame()

# Extract data for each gene
for (gene in top10_correlations$Gene) {
  
  temp_data <- data.frame(
    Gene = gene,
    Expression = expression_matrix[gene, ],
    Protein = protein_matrix[gene, ]
  )
  
  # Combine data
  scatter_data <- rbind(scatter_data, temp_data)
}

# Remove missing values
scatter_data <- na.omit(scatter_data)

# Create scatter plots
ggplot(
  scatter_data,
  aes(x = Expression, y = Protein)
) +
  geom_point(alpha = 0.5) +
  geom_smooth(method = "loess", se = FALSE) +
  facet_wrap(~Gene, scales = "free", ncol = 2) +
  labs(
    title = "mRNA Expression vs Protein Abundance",
    x = "mRNA Expression (VST)",
    y = "Protein Abundance (RPPA)"
  ) +
  theme_minimal()


# ----------------------------------------------------------
# 3. Mutation status association with protein abundance
# ----------------------------------------------------------

# Investigate whether TP53 or PIK3CA mutation status is associated with 
# changes in the abundance of measured proteins.

# 3.1 Prepare and verify the data

# Create Metadata
protein_metadata <- annotation_col

#Create a column with matching Patient identifiers
protein_metadata$Patient_ID <- rownames(protein_metadata)
protein_metadata$Patient_ID <- substr(protein_metadata$Patient_ID,1,12)

#Convert labels for easier downstream analyisis
protein_metadata$TP53_Mutation_Status <- ifelse(
  protein_metadata$TP53_Mutation_Status == 'TP53_WT','WT','M'
)

protein_metadata$PIK3CA_Mutation_Status <- ifelse(
  protein_metadata$PIK3CA_Mutation_Status == 'PIK3CA_WT','WT','M'
)

# Match metadata order to protein matrix columns
protein_metadata_aligned <- protein_metadata[
  match(colnames(protein_matrix), protein_metadata$Patient_ID),
]

# Check whether patient IDs match
identical(
  colnames(protein_matrix),
  protein_metadata$Patient_ID
  )

# Check mutation status distribution
table(protein_metadata$TP53_Mutation_Status, useNA = "ifany")

table(protein_metadata$PIK3CA_Mutation_Status, useNA = "ifany")



# 3.2 Create a Function to compare abundance between Mutated and WT groups

compare_protein_abundance <- function(status_column) {
  
  status <- protein_metadata[[status_column]]
  
  results <- data.frame()
  
  for (protein in rownames(protein_matrix)) {
    
    values <- as.numeric(protein_matrix[protein, ])
    
    mutated <- values[status == "M" & !is.na(values)]
    wt <- values[status == "WT" & !is.na(values)]
    
    n_mutated <- length(mutated)
    n_wt <- length(wt)
    
    if (n_mutated >= 3 && n_wt >= 3) {
      
      median_mutated <- median(mutated)
      median_wt <- median(wt)
      median_difference <- median_mutated - median_wt
      
      p_value <- wilcox.test(
        mutated,
        wt,
        exact = FALSE
      )$p.value
      
    } else {
      
      median_mutated <- NA
      median_wt <- NA
      median_difference <- NA
      p_value <- NA
    }
    
    results <- rbind(
      results,
      data.frame(
        Protein = protein,
        N_Mutated = n_mutated,
        N_WT = n_wt,
        Median_Mutated = median_mutated,
        Median_WT = median_wt,
        Median_Difference = median_difference,
        P_value = p_value
      )
    )
  }
  
  return(results)
}


# TP53 mutation vs protein abundance
tp53_protein_results <- compare_protein_abundance(
  "TP53_Mutation_Status"
)
# PIK3CA mutation vs protein abundance
pik3ca_protein_results <- compare_protein_abundance(
  "PIK3CA_Mutation_Status"
)


# Adjust p-values for multiple testing
tp53_protein_results$Adjusted_P_value <- p.adjust(
  tp53_protein_results$P_value,
  method = "BH"
)

pik3ca_protein_results$Adjusted_P_value <- p.adjust(
  pik3ca_protein_results$P_value,
  method = "BH"
)


# Sort by adjusted p-value
tp53_protein_results <- tp53_protein_results %>%
  arrange(Adjusted_P_value)

pik3ca_protein_results <- pik3ca_protein_results %>%
  arrange(Adjusted_P_value)

# Significant proteins associated with TP53 mutation
significant_tp53_proteins <- tp53_protein_results %>%
  filter(Adjusted_P_value < 0.05)

# Significant proteins associated with PIK3CA mutation
significant_pik3ca_proteins <- pik3ca_protein_results %>%
  filter(Adjusted_P_value < 0.05)

# Count significant proteins
nrow(significant_tp53_proteins)
nrow(significant_pik3ca_proteins)

#Top 10 most significant proteins
top_tp53_protiens <- head(tp53_protein_results,10)
top_pik3ca_protiens <- head(pik3ca_protein_results,10)

# Percentage of significant proteins
(nrow(significant_tp53_proteins) / nrow(protein_matrix)) * 100
(nrow(significant_pik3ca_proteins) / nrow(protein_matrix)) * 100

  