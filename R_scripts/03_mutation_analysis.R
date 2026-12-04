# ============================================================
# TCGA-BRCA INTEGRATIVE MULTI-OMICS ANALYSIS
# Script: 03_mutation_analysis.R
# Purpose: Explore somatic mutations in selected breast cancer genes
# ============================================================


# ------------------------------------------------------------
# 1. SELECT GENES OF INTEREST
# ------------------------------------------------------------

# Select genes commonly associated with breast cancer biology
# for an initial exploratory mutation analysis.

selected_genes <- c(
  "TP53",
  "PIK3CA",
  "BRCA1",
  "BRCA2",
  "PTEN"
)

# ------------------------------------------------------------
# 2. FILTER MUTATION DATA
# ------------------------------------------------------------

# Retain mutations belonging to the selected genes 
# Create a TCGA patient identifier column

mut_data_selected <- mut_data[
  mut_data$Hugo_Symbol %in% selected_genes,
]
mut_data_selected$Patient_ID <- substr(
  mut_data_selected$Tumor_Sample_Barcode,
  1,
  12
)


# Extract the TCGA sample type code from the tumour barcode.

mut_data_selected$Sample_Type <- substr(
  mut_data_selected$Tumor_Sample_Barcode,
  14,
  15
)


# Retain only patients belonging to the common multi-omics cohort 
# and mutations obtained from primary tumour samples.
# Code "01" represents Primary Solid Tumour.

mut_data_selected <- mut_data_selected[
  mut_data_selected$Patient_ID %in% common_patients &
    mut_data_selected$Sample_Type == "01",
]


# Remove records without a valid gene symbol or patient ID.

mut_data_selected <- mut_data_selected[
  !is.na(mut_data_selected$Hugo_Symbol) &
    !is.na(mut_data_selected$Patient_ID),
]

# ------------------------------------------------------------
# 3. MUTATION FREQUENCY PER GENE
# ------------------------------------------------------------

# Count the number of mutation records for each selected gene.
# A mutation record represents an individual variant entry,
# not necessarily a unique patient.

mutation_frequency <- table(
  factor(
    mut_data_selected$Hugo_Symbol,
    levels = selected_genes
  )
)


# Convert the frequency table into a data frame for plotting.

mutation_frequency_df <- data.frame(
  Hugo_Symbol = names(mutation_frequency),
  Mutation_Records = as.integer(mutation_frequency)
)


# Visualize mutation record frequency across selected genes.

ggplot(
  mutation_frequency_df,
  aes(
    x = reorder(Hugo_Symbol, Mutation_Records),
    y = Mutation_Records
  )
) +
  geom_col(
    fill = "#4C78A8",
    width = 0.7
  ) +
  geom_text(
    aes(label = Mutation_Records),
    hjust = -0.3,
    size = 3.8
  ) +
  coord_flip() +
  labs(
    title = "Mutation Frequency of Selected Genes",
    subtitle = "Number of mutation records in primary tumour samples",
    x = NULL,
    y = "Number of Mutation Records"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(face = "bold"),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(face = "bold", size = 12)
  )

# ------------------------------------------------------------
# 4. NUMBER OF MUTATED PATIENTS PER GENE
# ------------------------------------------------------------

# Identify unique gene-patient combinations.
# This ensures that a patient with multiple mutations in
# the same gene is counted only once.

unique_mutated_patients <- unique(
  mut_data_selected[
    ,
    c("Hugo_Symbol", "Patient_ID")
  ]
)


# Count the number of distinct mutated patients per gene.

mutation_patients <- aggregate(
  Patient_ID ~ Hugo_Symbol,
  data = unique_mutated_patients,
  FUN = length
)


# Rename the resulting count column.

colnames(mutation_patients)[2] <- "Mutated_Patients"


# Include all selected genes, even those with zero mutations.

mutation_patients <- merge(
  data.frame(Hugo_Symbol = selected_genes),
  mutation_patients,
  by = "Hugo_Symbol",
  all.x = TRUE,
  sort = FALSE
)

mutation_patients$Mutated_Patients[
  is.na(mutation_patients$Mutated_Patients)
] <- 0


# Visualize the number of patients carrying mutations per gene.

ggplot(
  mutation_patients,
  aes(
    x = reorder(Hugo_Symbol, Mutated_Patients),
    y = Mutated_Patients
  )
) +
  geom_col(
    fill = "#DA70D6",
    width = 0.7
  ) +
  geom_text(
    aes(label = Mutated_Patients),
    hjust = -0.3,
    size = 3.8
  ) +
  coord_flip() +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.15))
  ) +
  labs(
    title = "Number of Mutated Patients per Gene",
    subtitle = "Each patient is counted only once per gene",
    x = NULL,
    y = "Number of Patients"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(face = "bold",size = 12)
  )
