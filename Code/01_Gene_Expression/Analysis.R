# Gene Counts Matrix, Normalization, and Log2 Fold Change
# dpf - Days post fertilization


# Step 1: Load required packages
library(DESeq2)
library(Rsubread)

# Step 2: Set project directory
project_dir <- "/stor/work/Hofmann/Shared/Undergraduate_Students/FRI_BigData_Flounder_gene_conservation"

# Step 3: Generate gene counts matrix from filtered BAM files

# Locate the 153 filtered BAM files
bam_files <- list.files(
  file.path(project_dir, "filtering/prepped_files"),
  pattern = "_filtered\\.bam$",
  full.names = TRUE
)

# Check that all 153 BAM files are present
stopifnot(length(bam_files) == 153)

# Extract sample IDs from BAM filenames
# Example: A1-101_filtered.bam becomes 101
sample_ids <- sub(
  "^.*-([0-9]+)_filtered\\.bam$",
  "\\1",
  basename(bam_files)
)

# Verify sample IDs are unique
stopifnot(!anyDuplicated(sample_ids))

# Locate Olive flounder gene annotation
gtf_file <- file.path(
  project_dir,
  "reference_genome/ncbi_dataset/data/GCF_024713975.1/genomic.gtf"
)

stopifnot(file.exists(gtf_file))

# Counting settings
# 0 = unstranded
# 1 = forward-stranded
# 2 = reverse-stranded
# Forward-stranded counting was strongly supported by testing
# Some genes overlap on opposite DNA strands. Correct strandedness 
# helps assign reads to the appropriate genes rather than incorrectly counting reads from overlapping regions.
strand_mode <- 1

# Count reads assigned to genes
# Uses exon features grouped by gene_id
# Includes Picard-marked duplicates
# featureCounts counted how many reads were assigned to each gene in each sample.
fc <- featureCounts(
  files = bam_files,
  annot.ext = gtf_file,
  isGTFAnnotationFile = TRUE,
  GTF.featureType = "exon",
  GTF.attrType = "gene_id",
  isPairedEnd = FALSE, # Need to verify
  strandSpecific = strand_mode,
  ignoreDup = FALSE,
  countMultiMappingReads = FALSE,
  allowMultiOverlap = FALSE,
  nthreads = 4
)

# Extract raw gene counts
count_matrix <- fc$counts

# Replace BAM filenames with sample IDs
colnames(count_matrix) <- sample_ids

# Verify matrix dimensions and raw counts
stopifnot(
  ncol(count_matrix) == 153,
  is.numeric(count_matrix),
  all(is.finite(count_matrix)),
  all(count_matrix >= 0),
  all(count_matrix == round(count_matrix))
)

# Check matrix dimensions
print(dim(count_matrix))

# Save new gene counts matrix
write.csv(
  count_matrix,
  file.path(project_dir, "data/flounder_gene_counts_new.csv"),
  row.names = TRUE
)

# Save featureCounts assignment summary
# fc$stat contains a summary of how reads were assigned or why they were not assigned.
write.csv(
  fc$stat,
  file.path(project_dir, "data/featurecounts_summary_new.csv"),
  row.names = TRUE
)

# Step 4: Import sample metadata
metadata <- read.csv(
  file.path(project_dir, "data/metadata.csv")
)

# Step 5: Convert counts to a matrix
count_matrix <- as.matrix(count_matrix)

# Check matrix dimensions
print(dim(count_matrix))

# Step 6: Match metadata order to count matrix columns
metadata_ordered <- metadata[
  match(
    colnames(count_matrix),
    as.character(metadata$Sample.vial)
  ),
  ,
  drop = FALSE
]

# Verify sample IDs match
stopifnot(
  !anyNA(metadata_ordered$Sample.vial),
  !anyDuplicated(as.character(metadata$Sample.vial)),
  identical(
    colnames(count_matrix),
    as.character(metadata_ordered$Sample.vial)
  )
)

# Step 7: Convert developmental age to a factor
metadata_ordered$Age <- factor(metadata_ordered$Age)

# Check that all eight developmental stages are present
stopifnot(
  setequal(
    levels(metadata_ordered$Age),
    c("6", "13", "20", "27", "34", "41", "48", "55")
  )
)

# Set 6 dpf as reference stage
metadata_ordered$Age <- relevel(
  metadata_ordered$Age,
  ref = "6"
)

# Step 8: Create DESeq2 dataset
# Analyze gene expression differences based on developmental age
dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData = metadata_ordered,
  design = ~ Age
)

# Step 9: Run DESeq2 analysis
dds <- DESeq(dds)

# Step 10: Extract normalized gene counts
normalized_counts <- counts(dds, normalized = TRUE)

# Save normalized counts
write.csv(
  normalized_counts,
  file.path(project_dir, "data/normalized_gene_counts_new.csv"),
  row.names = TRUE
)

# Step 11: Calculate log2 fold changes
# Compare each developmental stage against 6 dpf
ages <- c("13", "20", "27", "34", "41", "48", "55")

# Create log2FC matrix with gene IDs
log2fc_matrix <- data.frame(
  gene = rownames(count_matrix)
)

# Calculate log2FC for each developmental stage
for (age in ages) {
  
  res <- results(
    dds,
    contrast = c("Age", age, "6")
  )
  
  log2fc_matrix[[paste0(age, "_vs_6")]] <- res$log2FoldChange
}

# Step 12: Save log2FC matrix
write.csv(
  log2fc_matrix,
  file.path(project_dir, "data/log2fc_matrix_new.csv"),
  row.names = FALSE
)

# Step 13: Verify output dimensions
print(dim(normalized_counts))
print(dim(log2fc_matrix))

# Step 14: Calculate all pairwise developmental-stage contrasts

# Get the eight developmental stages
ages <- levels(metadata_ordered$Age)

# Generate all 28 unique pairs
contrasts <- combn(ages, 2, simplify = FALSE)

# Store results from each comparison
all_results <- list()

for (pair in contrasts) {
  
  # Compare the second developmental stage against the first
  res <- results(
    dds,
    contrast = c("Age", pair[2], pair[1])
  )
  
  # Convert DESeq2 results into a data frame
  res_df <- as.data.frame(res)
  
  # Add gene IDs and comparison labels
  res_df$gene <- rownames(res_df)
  
  comparison <- paste0(pair[2], "_vs_", pair[1])
  res_df$contrast <- comparison
  
  # Keep all DESeq2 statistics
  res_df <- res_df[, c(
    "gene",
    "contrast",
    "baseMean",
    "log2FoldChange",
    "lfcSE",
    "stat",
    "pvalue",
    "padj"
  )]
  
  # Store results
  all_results[[comparison]] <- res_df
}

# Combine all 28 contrasts into one table
combined_results <- do.call(rbind, all_results)

# Save combined contrast results
write.csv(
  combined_results,
  file.path(project_dir, "data/all_contrasts_results_new.csv"),
  row.names = FALSE
)

# Verify final results
print(dim(combined_results))
print(length(unique(combined_results$contrast)))
print(colnames(combined_results))

# Preview results
print(head(combined_results))

cat(
  "\nAnalysis finished.\n",
  "Output files saved in:\n",
  file.path(project_dir, "data"),
  "\n"
)



# ==========================================================
# Step 15: DEG Summary Table for 7 Contrasts
# ==========================================================

# Select the seven contrasts against 6 dpf
selected_contrasts <- c(
  "13_vs_6",
  "20_vs_6",
  "27_vs_6",
  "34_vs_6",
  "41_vs_6",
  "48_vs_6",
  "55_vs_6"
)

# Select only these contrasts
results_7 <- subset(
  combined_results,
  contrast %in% selected_contrasts
)

# Verify all seven contrasts are present
stopifnot(
  setequal(unique(results_7$contrast), selected_contrasts)
)

# Define significance thresholds
padj_cutoff <- 0.05
log2fc_cutoff <- 1

# Create summary table
deg_table <- data.frame(
  contrast = selected_contrasts,
  upregulated = integer(7),
  downregulated = integer(7)
)

# Count significant genes for each contrast
for (i in seq_along(selected_contrasts)) {
  
  res <- results_7[
    results_7$contrast == selected_contrasts[i] &
      !is.na(results_7$padj) &
      !is.na(results_7$log2FoldChange),
  ]
  
  deg_table$upregulated[i] <- sum(
    res$padj < padj_cutoff &
      res$log2FoldChange > log2fc_cutoff
  )
  
  deg_table$downregulated[i] <- sum(
    res$padj < padj_cutoff &
      res$log2FoldChange < -log2fc_cutoff
  )
}

# Calculate total DEGs
deg_table$total_DEGs <- (
  deg_table$upregulated +
    deg_table$downregulated
)

# Display results
print(deg_table)

# Save CSV
write.csv(
  deg_table,
  file.path(project_dir, "data/DEG_summary_7_contrasts.csv"),
  row.names = FALSE
)




# ==========================================================
# Step 16: UpSet Plots for Upregulated and Downregulated DEGs
# ==========================================================

# Load UpSetR package
library(UpSetR)

# Select seven contrasts against 6 dpf
selected_contrasts <- c(
  "13_vs_6",
  "20_vs_6",
  "27_vs_6",
  "34_vs_6",
  "41_vs_6",
  "48_vs_6",
  "55_vs_6"
)

# Define significance thresholds
padj_cutoff <- 0.05
log2fc_cutoff <- 1

# Select results for the seven contrasts
results_7 <- subset(
  combined_results,
  contrast %in% selected_contrasts
)

# Verify all seven contrasts are present
stopifnot(
  setequal(unique(results_7$contrast), selected_contrasts)
)

# Create lists of significant genes for each contrast
up_gene_lists <- list()
down_gene_lists <- list()

for (contrast_name in selected_contrasts) {
  
  # Select results for this contrast
  res <- results_7[
    results_7$contrast == contrast_name &
      !is.na(results_7$padj) &
      !is.na(results_7$log2FoldChange),
  ]
  
  # Identify significantly upregulated genes
  up_gene_lists[[contrast_name]] <- unique(
    res$gene[
      res$padj < padj_cutoff &
        res$log2FoldChange > log2fc_cutoff
    ]
  )
  
  # Identify significantly downregulated genes
  down_gene_lists[[contrast_name]] <- unique(
    res$gene[
      res$padj < padj_cutoff &
        res$log2FoldChange < -log2fc_cutoff
    ]
  )
}

# Convert gene lists into UpSetR membership matrices
up_matrix <- UpSetR::fromList(up_gene_lists)
down_matrix <- UpSetR::fromList(down_gene_lists)

# ==========================================================
# Plot 1: Upregulated Genes
# ==========================================================

png(
  file.path(project_dir, "data/UpSet_Upregulated_top20.png"),
  width = 2400,
  height = 1500,
  res = 200
)

UpSetR::upset(
  up_matrix,
  sets = rev(selected_contrasts),
  keep.order = TRUE,
  nsets = 7,
  nintersects = 20,
  order.by = "freq",
  decreasing = TRUE,
  text.scale = 1.5,
  point.size = 3,
  line.size = 1,
  mb.ratio = c(0.60, 0.40),
  mainbar.y.label = "Shared Upregulated Genes",
  sets.x.label = "Upregulated Genes per Contrast",
  set_size.show = TRUE
)

dev.off()

# ==========================================================
# Plot 2: Downregulated Genes
# ==========================================================

png(
  file.path(project_dir, "data/UpSet_Downregulated_top20.png"),
  width = 2400,
  height = 1500,
  res = 200
)

UpSetR::upset(
  down_matrix,
  sets = rev(selected_contrasts),
  keep.order = TRUE,
  nsets = 7,
  nintersects = 20,
  order.by = "freq",
  decreasing = TRUE,
  text.scale = 1.5,
  point.size = 3,
  line.size = 1,
  mb.ratio = c(0.60, 0.40),
  mainbar.y.label = "Shared Downregulated Genes",
  sets.x.label = "Downregulated Genes per Contrast",
  set_size.show = TRUE
)

dev.off()

# ==========================================================
# Verify Output Files
# ==========================================================

file.exists(
  file.path(project_dir, "data/UpSet_Upregulated_top20.png")
)

file.exists(
  file.path(project_dir, "data/UpSet_Downregulated_top20.png")
)





# Load the original gene counts
original_counts <- read.csv(
  file.path(project_dir, "data/rnaseqcounts/flounder_gene_counts.csv"),
  check.names = FALSE
)

# Check the dimensions
dim(original_counts)

# Look at the first few rows and columns
head(original_counts[, 1:6])

# Check column names
colnames(original_counts)[1:10]



# =====================================================
# STEP 3: DESeq2 Analysis Using Original Gene Counts
# =====================================================

library(DESeq2)

# Set project directory
project_dir <- "/stor/work/Hofmann/Shared/Undergraduate_Students/FRI_BigData_Flounder_gene_conservation"

# 1. Load original gene counts
original_counts <- read.csv(
  file.path(project_dir, "data/rnaseqcounts/flounder_gene_counts.csv"),
  check.names = FALSE
)

# 2. Create gene counts matrix
count_matrix_original <- as.matrix(original_counts[, -1])

# Set gene IDs as row names
rownames(count_matrix_original) <- original_counts[[1]]

# Verify counts are valid nonnegative integers
stopifnot(
  all(!is.na(count_matrix_original)),
  all(count_matrix_original >= 0),
  all(count_matrix_original == floor(count_matrix_original))
)

storage.mode(count_matrix_original) <- "integer"

# 3. Prepare metadata
metadata_original <- as.data.frame(metadata)

# Convert sample IDs to character strings
metadata_original$Sample.vial <- as.character(
  metadata_original$Sample.vial
)

# Check for duplicate sample IDs
stopifnot(!anyDuplicated(metadata_original$Sample.vial))

# 4. Match metadata to the count matrix
matching_rows <- match(
  colnames(count_matrix_original),
  metadata_original$Sample.vial
)

# Stop if any samples are missing
if (anyNA(matching_rows)) {
  print(colnames(count_matrix_original)[is.na(matching_rows)])
  stop("Some sample IDs are missing from metadata.")
}

# 5. Reorder metadata to match count matrix
metadata_original <- metadata_original[
  matching_rows,
  ,
  drop = FALSE
]

# Set row names to the matching sample IDs
rownames(metadata_original) <- colnames(count_matrix_original)

# 6. Set developmental stages
metadata_original$Age <- factor(
  metadata_original$Age,
  levels = c(6, 13, 20, 27, 34, 41, 48, 55)
)

# 7. Verify sample alignment
stopifnot(
  identical(
    colnames(count_matrix_original),
    rownames(metadata_original)
  )
)

stopifnot(!anyNA(metadata_original$Age))

cat("Sample alignment successful!\n")

# Display samples per developmental stage
print(table(metadata_original$Age))

# 8. Create DESeq2 dataset
dds_original <- DESeqDataSetFromMatrix(
  countData = count_matrix_original,
  colData = metadata_original,
  design = ~ Age
)

# 9. Filter low-count genes
# Match this cutoff to your BAM-based analysis
dds_original <- dds_original[
  rowSums(counts(dds_original)) >= 10,
]

# 10. Set 6 dpf as reference
dds_original$Age <- relevel(
  dds_original$Age,
  ref = "6"
)

# 11. Run DESeq2
dds_original <- DESeq(dds_original)

# 12. Display available results
resultsNames(dds_original)

# 13. Check how many genes remain
cat(
  "Genes remaining after filtering:",
  nrow(dds_original),
  "\n"
)

# Extract normalized counts from original-count analysis
normalized_counts_original <- counts(
  dds_original,
  normalized = TRUE
)

# Save as a separate CSV
write.csv(
  normalized_counts_original,
  file.path(project_dir, "data/normalized_gene_counts_original.csv"),
  row.names = TRUE
)

# Verify dimensions
dim(normalized_counts_original)


# =====================================================
# Step 5: Log2 Fold Change Matrix - Original Gene Counts
# =====================================================

# Define developmental stages
ages <- c("13", "20", "27", "34", "41", "48", "55")

# Create an empty log2FC matrix with gene IDs
log2fc_matrix_original <- data.frame(
  gene = rownames(dds_original)
)

# Calculate log2FC for each age compared with 6 dpf
for (age in ages) {
  
  res <- results(
    dds_original,
    contrast = c("Age", age, "6")
  )
  
  log2fc_matrix_original[[paste0(age, "_vs_6")]] <-
    res$log2FoldChange
}

# Check dimensions
dim(log2fc_matrix_original)

# Preview matrix
head(log2fc_matrix_original)

# Save matrix
write.csv(
  log2fc_matrix_original,
  file.path(project_dir, "data/log2fc_matrix_original.csv"),
  row.names = FALSE
)

# Confirm file was saved
file.exists(
  file.path(project_dir, "data/log2fc_matrix_original.csv")
)


# ==========================================================
# Step 6: DEG Summary Table - Original Gene Counts
# ==========================================================

library(DESeq2)

# Seven developmental stages compared with 6 dpf
ages <- c("13", "20", "27", "34", "41", "48", "55")

# Define significance thresholds
padj_cutoff <- 0.05
log2fc_cutoff <- 1

# Create a list to store DESeq2 results
original_results_list <- list()

# Create the DEG summary table
deg_table_original <- data.frame(
  contrast = paste0(ages, "_vs_6"),
  upregulated = integer(length(ages)),
  downregulated = integer(length(ages))
)

# Analyze each developmental-stage comparison
for (i in seq_along(ages)) {
  
  age <- ages[i]
  
  # Extract DESeq2 results
  res <- results(
    dds_original,
    contrast = c("Age", age, "6")
  )
  
  # Convert results to a data frame
  res_df <- as.data.frame(res)
  
  # Add gene IDs and comparison name
  res_df$gene <- rownames(res_df)
  res_df$contrast <- paste0(age, "_vs_6")
  
  # Store results for UpSet plots
  original_results_list[[age]] <- res_df
  
  # Count significantly upregulated genes
  deg_table_original$upregulated[i] <- sum(
    res_df$padj < padj_cutoff &
      res_df$log2FoldChange > log2fc_cutoff,
    na.rm = TRUE
  )
  
  # Count significantly downregulated genes
  deg_table_original$downregulated[i] <- sum(
    res_df$padj < padj_cutoff &
      res_df$log2FoldChange < -log2fc_cutoff,
    na.rm = TRUE
  )
}

# Calculate total DEGs
deg_table_original$total_DEGs <-
  deg_table_original$upregulated +
  deg_table_original$downregulated

# Display DEG summary table
print(deg_table_original)

# Save DEG summary table
write.csv(
  deg_table_original,
  file.path(project_dir, "data/DEG_summary_original_counts.csv"),
  row.names = FALSE
)

# Combine all gene-level results
combined_results_original <- do.call(
  rbind,
  original_results_list
)

# Save gene-level results
write.csv(
  combined_results_original,
  file.path(project_dir, "data/DEG_results_original_counts.csv"),
  row.names = FALSE
)

# Verify the files were saved
file.exists(
  file.path(project_dir, "data/DEG_summary_original_counts.csv")
)

file.exists(
  file.path(project_dir, "data/DEG_results_original_counts.csv")
)




# ==========================================================
# Step 7: UpSet Plots Using Original Gene Counts
# FIXED: Larger numbers, readable labels, no cutoff
# ==========================================================

library(UpSetR)

# Define the seven developmental-stage comparisons
selected_contrasts <- c(
  "13_vs_6",
  "20_vs_6",
  "27_vs_6",
  "34_vs_6",
  "41_vs_6",
  "48_vs_6",
  "55_vs_6"
)

# Define DEG thresholds
padj_cutoff <- 0.05
log2fc_cutoff <- 1

# Confirm original DESeq2 results are available
stopifnot(exists("combined_results_original"))

# Create lists for upregulated and downregulated genes
up_gene_lists_original <- list()
down_gene_lists_original <- list()

# Identify significant genes in each comparison
for (contrast_name in selected_contrasts) {
  
  res <- combined_results_original[
    combined_results_original$contrast == contrast_name &
      !is.na(combined_results_original$padj) &
      !is.na(combined_results_original$log2FoldChange),
  ]
  
  # Upregulated genes
  up_gene_lists_original[[contrast_name]] <- unique(
    res$gene[
      res$padj < padj_cutoff &
        res$log2FoldChange > log2fc_cutoff
    ]
  )
  
  # Downregulated genes
  down_gene_lists_original[[contrast_name]] <- unique(
    res$gene[
      res$padj < padj_cutoff &
        res$log2FoldChange < -log2fc_cutoff
    ]
  )
}

# Convert gene lists into UpSet matrices
up_matrix_original <- UpSetR::fromList(
  up_gene_lists_original
)

down_matrix_original <- UpSetR::fromList(
  down_gene_lists_original
)

# Calculate space for horizontal bar labels
up_max <- max(
  vapply(up_gene_lists_original, length, integer(1))
)

down_max <- max(
  vapply(down_gene_lists_original, length, integer(1))
)


# ==========================================================
# Plot 1: Upregulated Genes - LARGE READABLE TEXT
# ==========================================================

png(
  file.path(project_dir, "data/UpSet_Upregulated_original.png"),
  width = 2400,
  height = 1500,
  res = 150
)

UpSetR::upset(
  up_matrix_original,
  sets = rev(selected_contrasts),
  keep.order = TRUE,
  nsets = 7,
  nintersects = 20,
  order.by = "freq",
  decreasing = TRUE,
  
  # Increase individual text sizes
  text.scale = c(1.8, 1.8, 1.8, 1.8, 2.2, 2.5),
  
  # Larger dots and connecting lines
  point.size = 4,
  line.size = 1.5,
  
  mb.ratio = c(0.55, 0.45),
  
  mainbar.y.label = "Shared Upregulated Genes",
  sets.x.label = "Upregulated Genes per Contrast",
  
  # Larger horizontal bar numbers
  set_size.show = TRUE,
  set_size.numbers_size = 7,
  
  # Preserve extra space for labels
  set_size.scale_max = ceiling(up_max * 1.4)
)

dev.off()


# ==========================================================
# Plot 2: Downregulated Genes - LARGE READABLE TEXT
# ==========================================================

png(
  file.path(project_dir, "data/UpSet_Downregulated_original.png"),
  width = 2400,
  height = 1500,
  res = 150
)

UpSetR::upset(
  down_matrix_original,
  sets = rev(selected_contrasts),
  keep.order = TRUE,
  nsets = 7,
  nintersects = 20,
  order.by = "freq",
  decreasing = TRUE,
  
  # Increase individual text sizes
  text.scale = c(1.8, 1.8, 1.8, 1.8, 2.2, 2.5),
  
  # Larger dots and connecting lines
  point.size = 4,
  line.size = 1.5,
  
  mb.ratio = c(0.55, 0.45),
  
  mainbar.y.label = "Shared Downregulated Genes",
  sets.x.label = "Downregulated Genes per Contrast",
  
  # Larger horizontal bar numbers
  set_size.show = TRUE,
  set_size.numbers_size = 7,
  
  # Preserve extra space for labels
  set_size.scale_max = ceiling(down_max * 1.4)
)

dev.off()


# ==========================================================
# Verify Output Files
# ==========================================================

file.exists(
  file.path(project_dir, "data/UpSet_Upregulated_original.png")
)

file.exists(
  file.path(project_dir, "data/UpSet_Downregulated_original.png")
)


# ==========================================
# Fix sample_name in the NEW metadata file
# ==========================================

# 1. Extract sample names from fileName
# Example: B1-108_trim.sorted.count.txt -> B1-108
metadata$sample_name <- sub(
  "_trim\\.sorted\\.count\\.txt$",
  "",
  as.character(metadata$fileName)
)

# 2. Keep sample_name directly after Sample.vial
column_names <- names(metadata)
column_names <- column_names[column_names != "sample_name"]

new_column_order <- append(
  column_names,
  "sample_name",
  after = match("Sample.vial", column_names)
)

metadata <- metadata[, new_column_order, drop = FALSE]

# 3. Verify all sample names were shortened
head(metadata[, c("Sample.vial", "sample_name", "fileName")], 17)

# Check for any filenames that were not shortened
sum(grepl("_trim.sorted.count.txt", metadata$sample_name, fixed = TRUE))

# 4. Save ONLY the new metadata file
write.csv(
  metadata,
  file.path(project_dir, "data/metadata_with_sample_names.csv"),
  row.names = FALSE
)

# 5. View results
View(metadata)

# Comparing the two analyses 

# ==========================================================
# Step 8: Compare Original Counts vs. BAM-Derived Counts
# ==========================================================

library(ggplot2)

# ----------------------------------------------------------
# 1. Load DEG summaries from both approaches
# ----------------------------------------------------------

deg_bam <- read.csv(
  file.path(project_dir, "data/DEG_summary_7_contrasts.csv")
)

deg_original <- read.csv(
  file.path(project_dir, "data/DEG_summary_original_counts.csv")
)

# Define the seven contrasts
selected_contrasts <- c(
  "13_vs_6", "20_vs_6", "27_vs_6",
  "34_vs_6", "41_vs_6", "48_vs_6", "55_vs_6"
)

# Verify the required columns exist
required_cols <- c(
  "contrast", "upregulated", "downregulated"
)

stopifnot(
  all(required_cols %in% names(deg_bam)),
  all(required_cols %in% names(deg_original)),
  !anyDuplicated(deg_bam$contrast),
  !anyDuplicated(deg_original$contrast),
  setequal(deg_bam$contrast, selected_contrasts),
  setequal(deg_original$contrast, selected_contrasts)
)

# ----------------------------------------------------------
# 2. Create comparison table
# ----------------------------------------------------------

# Arrange both tables in the same contrast order
deg_bam <- deg_bam[
  match(selected_contrasts, deg_bam$contrast),
]

deg_original <- deg_original[
  match(selected_contrasts, deg_original$contrast),
]

comparison_table <- data.frame(
  contrast = selected_contrasts,
  
  BAM_Up = deg_bam$upregulated,
  Original_Up = deg_original$upregulated,
  
  BAM_Down = deg_bam$downregulated,
  Original_Down = deg_original$downregulated
)

# Calculate total DEGs
comparison_table$BAM_Total <-
  comparison_table$BAM_Up +
  comparison_table$BAM_Down

comparison_table$Original_Total <-
  comparison_table$Original_Up +
  comparison_table$Original_Down

# Calculate differences (Original minus BAM)
comparison_table$Up_Difference <-
  comparison_table$Original_Up -
  comparison_table$BAM_Up

comparison_table$Down_Difference <-
  comparison_table$Original_Down -
  comparison_table$BAM_Down

comparison_table$Total_Difference <-
  comparison_table$Original_Total -
  comparison_table$BAM_Total

# Display comparison
print(comparison_table)

# Save comparison table
write.csv(
  comparison_table,
  file.path(
    project_dir,
    "data/DEG_BAM_vs_Original_comparison.csv"
  ),
  row.names = FALSE
)

# ----------------------------------------------------------
# 3. Prepare data for visualization
# ----------------------------------------------------------

plot_data <- rbind(
  data.frame(
    Age = as.numeric(sub("_vs_6", "", deg_bam$contrast)),
    Method = "BAM-derived",
    Upregulated = deg_bam$upregulated,
    Downregulated = deg_bam$downregulated
  ),
  data.frame(
    Age = as.numeric(sub("_vs_6", "", deg_original$contrast)),
    Method = "Original counts",
    Upregulated = deg_original$upregulated,
    Downregulated = deg_original$downregulated
  )
)

# Convert to long format
plot_long <- rbind(
  data.frame(
    Age = plot_data$Age,
    Method = plot_data$Method,
    Regulation = "Upregulated",
    DEG_Count = plot_data$Upregulated
  ),
  data.frame(
    Age = plot_data$Age,
    Method = plot_data$Method,
    Regulation = "Downregulated",
    DEG_Count = plot_data$Downregulated
  )
)

# ----------------------------------------------------------
# 4. Plot results from both approaches
# ----------------------------------------------------------

comparison_plot <- ggplot(
  plot_long,
  aes(
    x = Age,
    y = DEG_Count,
    color = Method,
    group = Method
  )
) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3) +
  facet_wrap(~ Regulation, ncol = 1) +
  scale_x_continuous(
    breaks = c(13, 20, 27, 34, 41, 48, 55)
  ) +
  labs(
    title = "DEG Comparison: BAM vs. Original Counts",
    subtitle = "Seven developmental stages compared with 6 dpf",
    x = "Developmental Age (dpf)",
    y = "Number of Significant DEGs",
    color = "Analysis Method"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "bottom",
    plot.title = element_text(face = "bold"),
    strip.text = element_text(face = "bold")
  )

# Display plot
print(comparison_plot)

# Save plot
ggsave(
  file.path(
    project_dir,
    "data/DEG_BAM_vs_Original_comparison.png"
  ),
  plot = comparison_plot,
  width = 11,
  height = 8,
  dpi = 300
)

# ----------------------------------------------------------
# 5. Verify output files
# ----------------------------------------------------------

file.exists(
  file.path(
    project_dir,
    "data/DEG_BAM_vs_Original_comparison.csv"
  )
)

file.exists(
  file.path(
    project_dir,
    "data/DEG_BAM_vs_Original_comparison.png"
  )
)

