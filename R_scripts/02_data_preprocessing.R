# ============================================================
# TCGA-BRCA INTEGRATIVE MULTI-OMICS ANALYSIS
# Script: 02_data_preprocessing.R
# Purpose: Prepare downloaded datasets for downstream analysis
# ============================================================


# ------------------------------------------------------------
# 1. PREPARE DOWNLOADED DATASETS
# ------------------------------------------------------------

# Convert downloaded GDC files into R data objects.

# Somatic mutation data
mut_data <- GDCprepare(query_mut_filtered)

# Gene expression data
exp_data <- GDCprepare(query_exp_filtered)

# Protein expression data
rppa_data <- GDCprepare(query_rppa_filtered)

# Patient-level clinical information
clin_data <- GDCprepare_clinic(
  query_clin_filtered,
  clinical.info = "patient"
)


# ------------------------------------------------------------
# 2. INITIAL DATA INSPECTION
# ------------------------------------------------------------

# Examine the structure and dimensions of the prepared datasets.

dim(mut_data)
dim(exp_data)
dim(rppa_data)
dim(clin_data)

str(mut_data)
str(exp_data)
str(rppa_data)
str(clin_data)