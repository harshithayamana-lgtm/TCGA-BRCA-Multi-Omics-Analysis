# ============================================================
# TCGA-BRCA INTEGRATIVE MULTI-OMICS ANALYSIS
# Script: 01_data_acquisition.R
# Purpose: Retrieve and prepare molecular and clinical datasets
# ============================================================


# ------------------------------------------------------------
# 1. PACKAGE INSTALLATION
# ------------------------------------------------------------

# Run this installation block only when setting up the
# project environment or when installing missing packages.

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

required_packages <- c(
  "TCGAbiolinks",
  "DESeq2",
  "survival",
  "ggplot2",
  "EnhancedVolcano",
  "clusterProfiler",
  "org.Hs.eg.db",
  "pheatmap",
  "maftools",
  "dplyr",
  "SummarizedExperiment",
  "enrichplot"
) 

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0) {
  BiocManager::install(missing_packages, ask = FALSE)
}


# ------------------------------------------------------------
# 2. LOAD REQUIRED PACKAGES
# ------------------------------------------------------------

library(TCGAbiolinks)
library(DESeq2)
library(survival)
library(ggplot2)
library(EnhancedVolcano)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(pheatmap)
library(maftools)
library(dplyr)
library(SummarizedExperiment)

# ------------------------------------------------------------
# 3. DATA ACQUISITION: GDC QUERIES
# ------------------------------------------------------------

# Define the TCGA project
project_id <- "TCGA-BRCA"


# 3.1 Somatic mutation data
# Retrieve masked somatic mutation files using the selected
# Aliquot Ensemble variant merging and masking workflow.

query_mut <- GDCquery(
  project = project_id,
  data.category = "Simple Nucleotide Variation",
  data.type = "Masked Somatic Mutation",
  workflow.type = "Aliquot Ensemble Somatic Variant Merging and Masking"
)


# 3.2 Gene expression data
# Retrieve RNA-seq gene expression counts generated using
# the STAR - Counts workflow.

query_exp <- GDCquery(
  project = project_id,
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts"
)


# 3.3 Clinical data
# Retrieve clinical information for TCGA-BRCA patients.

query_clin <- GDCquery(
  project = project_id,
  data.category = "Clinical"
)


# 3.4 Protein expression data
# Retrieve reverse-phase protein array (RPPA) data.

query_rppa <- GDCquery(
  project = project_id,
  data.category = "Proteome Profiling",
  data.type = "Protein Expression Quantification"
)

# ------------------------------------------------------------
# 4. EXTRACT AND INSPECT QUERY RESULTS
# ------------------------------------------------------------

# Extract file-level metadata from each GDC query.

file_metadata <- list(
  mutation = getResults(query_mut),
  expression = getResults(query_exp),
  clinical = getResults(query_clin),
  protein = getResults(query_rppa)
)


# Display the number of available files for each data type.

file_counts <- sapply(file_metadata, nrow)

print(file_counts)


# Inspect the metadata structure for each dataset.

str(file_metadata$mutation)
str(file_metadata$expression)
str(file_metadata$clinical)
str(file_metadata$protein)

# ------------------------------------------------------------
# 5. PATIENT IDENTIFICATION AND MATCHING
# ------------------------------------------------------------

# 5.1 Extract unique TCGA patient IDs
# TCGA patient identifiers consist of the first 12 characters
# of a standard TCGA sample/case barcode.

#Each mutation file contains 2 cases

# Check whether the cases associated with each mutation file
# belong to the same patient

mut_cases_split <- strsplit(mut_files$cases, ",")

mut_patient_check <- lapply(
  mut_cases_split,
  function(x) unique(substr(trimws(x), 1, 12))
)

# Count the number of unique patient IDs per mutation file.

table(lengths(mut_patient_check)) 

# A value of 1 appears here thus indicating the same patient per file.


# 5.2 Filter datasets based on sample type and data format.

# Retain only primary tumour samples for expression and RPPA.

exp_files_filtered <- exp_files[
  exp_files$sample_type == "Primary Tumor",
]

rppa_files_filtered <- rppa_files[
  rppa_files$sample_type == "Primary Tumor",
]

# Retain non-PDF clinical files.

clin_files_filtered <- clin_files[
  is.na(clin_files$data_format) |
    clin_files$data_format != "PDF",
]

# 5.3 Extract unique patient IDs from all four filtered datasets.

extract_patient_ids <- function(x) {
  unique(substr(x, 1, 12))
}

mut_patients <- extract_patient_ids(mut_files$cases)

clin_patients <- extract_patient_ids(clin_files_filtered$cases)

rppa_patients <- extract_patient_ids(rppa_files_filtered$cases)

exp_patients <- extract_patient_ids(exp_files_filtered$cases)

# 5.4 Identify patients represented across all four datasets.

common_patients <- Reduce(
  intersect,
  list(
    mut_patients,
    exp_patients,
    rppa_patients,
    clin_patients
  )
)

# Check the number of common patients.
length(common_patients)

# ------------------------------------------------------------
# 6. FILTER FILES BASED ON COMMON PATIENTS
# ------------------------------------------------------------

# 6.1 Important: This works because the mutation file represents
# same patient per file/row.

mut_files_filtered <- mut_files[
  extract_patient_ids(mut_files$cases) %in% common_patients,]

clin_files_filtered <- clin_files_filtered[
  extract_patient_ids(clin_files_filtered$cases) %in% common_patients,]

rppa_files_filtered <- rppa_files_filtered[
  extract_patient_ids(rppa_files_filtered$cases) %in% common_patients,]

exp_files_filtered <- exp_files_filtered[
  extract_patient_ids(exp_files_filtered$cases) %in% common_patients,]

# 6.2 Validate patient matching after file filtering.

sapply(
  list(
    Common = common_patients,
    Mutation = extract_patient_ids(mut_files_filtered$cases),
    Expression = extract_patient_ids(exp_files_filtered$cases),
    RPPA = extract_patient_ids(rppa_files_filtered$cases),
    Clinical = extract_patient_ids(clin_files_filtered$cases)
  ),
  function(x) length(unique(x))
)

# All five numbers should be equal

# ------------------------------------------------------------
# 7. DOWNLOAD FILTERED DATASETS
# ------------------------------------------------------------

# Function to update the query with filtered information.

filter_query <- function(query, filtered_files) {
  query$results[[1]] <- filtered_files
  query
}

query_mut_filtered <- filter_query(query_mut, mut_files_filtered)
query_clin_filtered <- filter_query(query_clin,clin_files_filtered)
query_rppa_filtered <- filter_query(query_rppa,rppa_files_filtered)
query_exp_filtered <- filter_query(query_exp,exp_files_filtered)


GDCdownload(query_mut_filtered , files.per.chunk = 50)
GDCdownload(query_clin_filtered,files.per.chunk = 50)
GDCdownload(query_rppa_filtered,files.per.chunk = 50)
GDCdownload(query_exp_filtered,files.per.chunk = 50)


# ------------------------------------------------------------
# 8. DOWNLOAD VERIFICATION
# ------------------------------------------------------------

# Function to check whether all requested files have been downloaded.

check_downloads <- function(files) {
  
  downloaded_ids <- basename(
    list.dirs("GDCdata", recursive = TRUE, full.names = TRUE)
  )
  
  missing_files <- setdiff(files$file_id, downloaded_ids)
  
  c(
    Requested = nrow(files),
    Downloaded = nrow(files) - length(missing_files),
    Missing = length(missing_files)
  )
}

sapply(
  list(
    Mutation = mut_files_filtered,
    Expression = exp_files_filtered,
    RPPA = rppa_files_filtered,
    Clinical = clin_files_filtered
  ),
  check_downloads
)




