
# ============================================================
# FINAL PRESENTATION - GENE EXPRESSION ANALYSIS
# Southern Flounder Gene Conservation Project
# ============================================================

# PURPOSE:
# Create updated gene expression figures for the
# final research presentation.
#
# All new outputs will be saved separately from
# the original analysis.

# ------------------------------------------------------------
# SECTION 1: PROJECT PATHS
# ------------------------------------------------------------

project_dir <- paste0(
  "/stor/work/Hofmann/Shared/Undergraduate_Students/",
  "FRI_BigData_Flounder_gene_conservation"
)

data_dir <- file.path(project_dir, "data")

mapping_dir <- file.path(
  data_dir,
  "Essential_Gene_Mapping"
)

revision_dir <- file.path(
  data_dir,
  "Final_Presentation_Revisions"
)

figures_dir <- file.path(revision_dir, "Figures")
results_dir <- file.path(revision_dir, "Results")

dir.create(figures_dir, recursive = TRUE,
           showWarnings = FALSE)

dir.create(results_dir, recursive = TRUE,
           showWarnings = FALSE)

# ------------------------------------------------------------
# SECTION 2: INPUT FILE PATHS
# ------------------------------------------------------------

expression_file <- file.path(
  data_dir,
  "Original_Gene_Expression",
  "normalized_gene_counts_original.csv"
)

metadata_file <- file.path(
  data_dir,
  "metadata.csv"
)

candidate_file <- file.path(
  mapping_dir,
  "Candidate_genes_development_NCBI_search.csv"
)

nonannotated_mapping_file <- file.path(
  data_dir,
  "Updated_Essential_Gene_Figures",
  "Nonannotated_Gene_Mapping.csv"
)

# Verify that the required files exist.
input_files <- c(
  expression_file,
  metadata_file,
  candidate_file,
  nonannotated_mapping_file
)

print(
  data.frame(
    File = basename(input_files),
    Exists = file.exists(input_files)
  )
)

cat("\nFinal presentation directories ready!\n")


# ============================================================
# SECTION 3: LOAD GENE EXPRESSION AND MAPPING DATA
# ============================================================

# Load normalized gene expression data
expression_data <- read.csv(
  expression_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# Load sample metadata
metadata <- read.csv(
  metadata_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# Load lab-provided developmental candidate genes
candidates <- read.csv(
  candidate_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# Load non-annotated gene mapping
nonannotated_mapping <- read.csv(
  nonannotated_mapping_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# ------------------------------------------------------------
# CHECK DATASET STRUCTURES
# ------------------------------------------------------------

cat("\nDATASET DIMENSIONS\n")

cat("Expression data:",
    nrow(expression_data), "genes,",
    ncol(expression_data) - 1, "sample columns\n")

cat("Metadata:",
    nrow(metadata), "rows\n")

cat("Lab candidate list:",
    nrow(candidates), "rows\n")

cat("Non-annotated mapping:",
    nrow(nonannotated_mapping), "rows\n")


cat("\nCOLUMN NAMES\n")

cat("\nExpression data:\n")
print(head(names(expression_data), 6))

cat("\nMetadata:\n")
print(names(metadata))

cat("\nLab candidate genes:\n")
print(names(candidates))

cat("\nNon-annotated mapping:\n")
print(names(nonannotated_mapping))


# ============================================================
# SECTION 4: MATCH DEVELOPMENTAL CANDIDATE AND
# NON-ANNOTATED GENES
# ============================================================

# Standardize gene symbols for matching
clean_symbols <- function(x) {
  x <- tolower(trimws(as.character(x)))
  x[x %in% c("", "na", "n/a", "null")] <- NA_character_
  return(x)
}

# Gene symbols are in the first column of
# the normalized expression dataset
flounder_symbols <- clean_symbols(expression_data[[1]])

# ------------------------------------------------------------
# 4A: LAB DEVELOPMENTAL CANDIDATE GENES
# ------------------------------------------------------------

# Use both symbol columns, matching the original analysis
candidate_symbols <- unique(
  na.omit(
    c(
      clean_symbols(candidates$Symbol),
      clean_symbols(candidates$Display_symbol)
    )
  )
)

is_candidate <- (
  !is.na(flounder_symbols) &
    flounder_symbols %in% candidate_symbols
)

# ------------------------------------------------------------
# 4B: NON-ANNOTATED REFERENCE GENES
# ------------------------------------------------------------

nonannotated_symbols <- unique(
  na.omit(
    clean_symbols(
      nonannotated_mapping$human_gene_symbol
    )
  )
)

is_nonannotated <- (
  !is.na(flounder_symbols) &
    flounder_symbols %in% nonannotated_symbols
)

# Remove any overlap with developmental candidates

# ------------------------------------------------------------
# EXCLUDE ESSENTIAL GENES FROM REFERENCE GROUP
# ------------------------------------------------------------

# Load the expanded preliminary essential-gene list
essential_matches <- read.csv(
  file.path(
    mapping_dir,
    "Improved_Preliminary_Flounder_Essential_Matches.csv"
  ),
  stringsAsFactors = FALSE
)

# Extract and standardize human gene symbols
essential_symbols <- unique(
  na.omit(
    clean_symbols(essential_matches$human_gene_symbol)
  )
)

# Identify the original essential-gene matches
is_essential <- (
  !is.na(flounder_symbols) &
    flounder_symbols %in% essential_symbols
)

# Exclude both essential genes and developmental candidates
# from the non-annotated reference group.
reference_group <- (
  is_nonannotated &
    !is_essential &
    !is_candidate
)

# Check the revised group counts
cat("Developmental candidates:",
    sum(is_candidate), "\n")

cat("Essential genes excluded:",
    sum(is_nonannotated & is_essential), "\n")

cat("Final non-annotated reference:",
    sum(reference_group), "\n")

cat("Matches original reference count:",
    sum(reference_group) == 4358, "\n")

# ------------------------------------------------------------
# 4C: VERIFY GENE COUNTS
# ------------------------------------------------------------

cat("\nGENE MATCHING RESULTS\n")

cat(
  "Developmental candidate genes matched:",
  sum(is_candidate), "\n"
)

cat(
  "Non-annotated reference genes matched:",
  sum(reference_group), "\n"
)

cat(
  "Overlap removed:",
  sum(is_candidate & is_nonannotated), "\n"
)

# Check that groups do not overlap
stopifnot(
  !any(is_candidate & reference_group)
)

# Report whether the counts match the earlier figures
cat(
  "Matches previous candidate count:",
  sum(is_candidate) == 63, "\n"
)

cat(
  "Matches previous reference count:",
  sum(reference_group) == 4358, "\n"
)

# ------------------------------------------------------------
# 4D: SAVE THE MATCHED GENE LISTS
# ------------------------------------------------------------

write.csv(
  data.frame(
    gene_symbol = flounder_symbols[is_candidate]
  ),
  file.path(
    results_dir,
    "Matched_Developmental_Candidate_Genes.csv"
  ),
  row.names = FALSE
)

write.csv(
  data.frame(
    gene_symbol = flounder_symbols[reference_group]
  ),
  file.path(
    results_dir,
    "Matched_Nonannotated_Reference_Genes.csv"
  ),
  row.names = FALSE
)

cat("\nGene matching complete!\n")


# ============================================================
# SECTION 5: CALCULATE PERCENTAGE OF GENES EXPRESSED
# ============================================================

# Identify sample columns in the expression matrix
sample_names <- names(expression_data)[-1]

# Standardize sample identifiers for matching
clean_sample_id <- function(x) {
  x <- tolower(trimws(as.character(x)))
  x <- basename(x)
  x <- sub("_trim.sorted.count.txt$", "", x)
  x <- sub("\\.bam$", "", x)
  x <- sub("\\.csv$", "", x)
  x <- gsub("[^a-z0-9]", "", x)
  x
}

# Try available metadata identifier columns
possible_id_columns <- intersect(
  c("Sample.vial", "sample_name", "fileName"),
  names(metadata)
)

stopifnot(
  "Age" %in% names(metadata),
  length(possible_id_columns) > 0
)

# Find which identifier best matches expression columns
matches <- lapply(possible_id_columns, function(column) {
  match(
    clean_sample_id(sample_names),
    clean_sample_id(metadata[[column]])
  )
})

match_counts <- sapply(matches, function(x) sum(!is.na(x)))

best_match <- which.max(match_counts)
matched_rows <- matches[[best_match]]

cat(
  "Metadata column used:",
  possible_id_columns[best_match], "\n"
)

cat(
  "Samples matched:",
  sum(!is.na(matched_rows)),
  "of", length(sample_names), "\n"
)

# Stop if any expression sample is unmatched
stopifnot(
  length(sample_names) == 153,
  all(!is.na(matched_rows)),
  !anyDuplicated(matched_rows)
)

# Assign developmental age to each sample
sample_ages <- as.numeric(
  gsub("[^0-9.]", "", as.character(metadata$Age[matched_rows]))
)

ages <- c(6, 13, 20, 27, 34, 41, 48, 55)

stopifnot(
  !anyNA(sample_ages),
  setequal(unique(sample_ages), ages)
)

cat("\nSamples per developmental stage:\n")
print(table(sample_ages))

# Convert expression data to a numeric matrix
counts <- as.matrix(expression_data[, -1, drop = FALSE])
storage.mode(counts) <- "numeric"

stopifnot(
  nrow(counts) == length(is_candidate),
  nrow(counts) == length(reference_group),
  !anyNA(counts),
  all(counts >= 0)
)

# Calculate percentage expressed at each stage
candidate_percent_results <- data.frame()

for (age in ages) {
  
  stage_counts <- counts[
    ,
    sample_ages == age,
    drop = FALSE
  ]
  
  # Median normalized count for each gene
  gene_medians <- apply(stage_counts, 1, median)
  
  # Same expression threshold as Figure 11B
  expressed <- gene_medians >= 1
  
  candidate_percent <- 100 * sum(
    expressed & is_candidate
  ) / sum(is_candidate)
  
  reference_percent <- 100 * sum(
    expressed & reference_group
  ) / sum(reference_group)
  
  candidate_percent_results <- rbind(
    candidate_percent_results,
    data.frame(
      Age = age,
      Candidate_Percent = candidate_percent,
      Nonannotated_Percent = reference_percent
    )
  )
}

cat("\nPERCENTAGE EXPRESSED RESULTS\n")
print(candidate_percent_results)

# Save numerical results
write.csv(
  candidate_percent_results,
  file.path(
    results_dir,
    "Developmental_Candidates_Percent_Expressed.csv"
  ),
  row.names = FALSE
)

cat("\nPercentage calculations complete!\n")



# ============================================================
# SECTION 6: FINAL PERCENTAGE EXPRESSED FIGURE
# Developmental Candidate vs. Non-annotated Genes
# ============================================================

# Verify that the correct gene groups are being used
stopifnot(
  sum(is_candidate) == 63,
  sum(reference_group) == 4358,
  !any(is_candidate & reference_group)
)

# Save the updated graph in our revisions folder
output_file <- file.path(
  figures_dir,
  "Developmental_Candidates_Percent_Expressed_Final.png"
)

png(
  output_file,
  width = 1800,
  height = 1100,
  res = 180
)

# Adjust margins for the final presentation
par(mar = c(5, 5, 4, 2) + 0.1)

# Plot developmental candidate genes
plot(
  candidate_percent_results$Age,
  candidate_percent_results$Candidate_Percent,
  type = "b",
  pch = 17,
  col = "firebrick",
  lwd = 3,
  cex = 1.4,
  ylim = c(65, 100),
  xlab = "Developmental age (dpf)",
  ylab = "Genes expressed (%)",
  main = "Percentage of Developmental Candidate and Non-annotated Genes Expressed",
  xaxt = "n",
  yaxt = "n",
  cex.main = 1.1
)

# Developmental stage labels
axis(
  1,
  at = candidate_percent_results$Age
)

# Percentage labels
axis(
  2,
  at = seq(65, 100, by = 5),
  las = 1
)

# Add non-annotated reference genes
lines(
  candidate_percent_results$Age,
  candidate_percent_results$Nonannotated_Percent,
  type = "b",
  pch = 16,
  col = "black",
  lwd = 3,
  cex = 1.3
)

# Final, consistent legend labels
legend(
  "bottomleft",
  legend = c(
    "Developmental candidate genes (n=63)",
    "Non-annotated reference genes (n=4358)"
  ),
  col = c("firebrick", "black"),
  pch = c(17, 16),
  lty = 1,
  bty = "n",
  cex = 0.9
)

# Finish and save the figure
dev.off()

cat("\nFinal percentage-expressed figure saved!\n")
cat("Location:", output_file, "\n")


# ============================================================
# SECTION 7: MEDIAN EXPRESSION ACROSS DEVELOPMENT
# Developmental Candidates vs. Non-annotated Reference Genes
# ============================================================

# Confirm groups are consistent with Section 6
stopifnot(
  sum(is_candidate) == 63,
  sum(reference_group) == 4358,
  !any(is_candidate & reference_group)
)

# Use the same normalized expression matrix from Section 5
# Transform the counts to log2(count + 1)

# Calculate the median expression of each gene at each stage,
# then calculate the median across genes within each group.
median_expression_results <- data.frame(
  Age = sort(unique(sample_ages)),
  Candidate_Median = NA_real_,
  Nonannotated_Median = NA_real_
)

for (i in seq_len(nrow(median_expression_results))) {
  age <- median_expression_results$Age[i]
  
  # One median per gene across samples at this developmental age
  gene_medians <- log2(
    apply(
      counts[, sample_ages == age, drop = FALSE],
      1,
      median,
      na.rm = TRUE
    ) + 1
  )
  
  median_expression_results$Candidate_Median[i] <-
    median(gene_medians[is_candidate], na.rm = TRUE)
  
  median_expression_results$Nonannotated_Median[i] <-
    median(gene_medians[reference_group], na.rm = TRUE)
}

# Save results for reproducibility
write.csv(
  median_expression_results,
  file.path(
    results_dir,
    "Developmental_Candidates_Median_Expression.csv"
  ),
  row.names = FALSE
)

# Create final presentation graph
output_file <- file.path(
  figures_dir,
  "Developmental_Candidates_Median_Expression_Final.png"
)

png(output_file, width = 1800, height = 1100, res = 180)

par(mar = c(5, 5, 4, 2) + 0.1)

plot(
  median_expression_results$Age,
  median_expression_results$Candidate_Median,
  type = "b",
  pch = 17,
  col = "firebrick",
  lwd = 3,
  cex = 1.4,
  ylim = range(
    c(
      median_expression_results$Candidate_Median,
      median_expression_results$Nonannotated_Median
    ),
    finite = TRUE
  ),
  xlab = "Developmental age (dpf)",
  ylab = "Median log2(normalized count + 1)",
  main = "Median Gene Expression Across Development",
  xaxt = "n",
  cex.main = 1.2
)

axis(1, at = median_expression_results$Age)

lines(
  median_expression_results$Age,
  median_expression_results$Nonannotated_Median,
  type = "b",
  pch = 16,
  col = "black",
  lwd = 3,
  cex = 1.3
)

legend(
  "bottomright",
  legend = c(
    "Developmental candidate genes (n=63)",
    "Non-annotated reference genes (n=4358)"
  ),
  col = c("firebrick", "black"),
  pch = c(17, 16),
  lty = 1,
  bty = "n",
  cex = 0.9
)

dev.off()

cat("\nMedian expression results:\n")
print(median_expression_results)

cat("\nFigure saved to:\n", output_file, "\n")




# ============================================================
# SECTION 8: DIFFERENCE IN MEDIAN GENE EXPRESSION
# Developmental Candidates vs. Non-annotated Reference Genes
# Same permutation method as original Figure 12B
# ============================================================

# Confirm correct groups
stopifnot(
  sum(is_candidate) == 63,
  sum(reference_group) == 4358,
  !any(is_candidate & reference_group)
)

set.seed(123)
n_permutations <- 500

ages <- sort(unique(sample_ages))

# Calculate stage-level expression using the original method
stage_expression <- lapply(ages, function(age) {
  stage_counts <- counts[
    , sample_ages == age, drop = FALSE
  ]
  
  log2(apply(stage_counts, 1, median) + 1)
})

# Prepare results
median_difference_results <- data.frame(
  Age = ages,
  Difference = NA_real_,
  Lower_95 = NA_real_,
  Upper_95 = NA_real_
)

for (i in seq_along(ages)) {
  
  values <- stage_expression[[i]]
  
  # Observed median difference: candidates minus reference
  median_difference_results$Difference[i] <-
    median(values[is_candidate]) -
    median(values[reference_group])
  
  # Randomly reassign genes within the combined group
  pool <- values[is_candidate | reference_group]
  n1 <- sum(is_candidate)
  
  null_differences <- replicate(
    n_permutations,
    {
      selected <- sample.int(length(pool), size = n1)
      
      median(pool[selected]) -
        median(pool[-selected])
    }
  )
  
  median_difference_results$Lower_95[i] <-
    unname(quantile(null_differences, 0.025))
  
  median_difference_results$Upper_95[i] <-
    unname(quantile(null_differences, 0.975))
}

# Spearman correlation between age and median difference
spearman <- suppressWarnings(
  cor.test(
    median_difference_results$Age,
    median_difference_results$Difference,
    method = "spearman",
    exact = FALSE
  )
)

median_difference_results$Spearman_Rho <-
  unname(spearman$estimate)

median_difference_results$Spearman_P <-
  spearman$p.value

# Verify the observed differences match Section 7
stopifnot(
  isTRUE(all.equal(
    median_difference_results$Difference,
    median_expression_results$Candidate_Median -
      median_expression_results$Nonannotated_Median,
    tolerance = 1e-8
  ))
)

# Save numerical results
write.csv(
  median_difference_results,
  file.path(
    results_dir,
    "Developmental_Candidates_Median_Difference.csv"
  ),
  row.names = FALSE
)

# Create final figure
output_file <- file.path(
  figures_dir,
  "Developmental_Candidates_Median_Difference_Final.png"
)

png(
  output_file,
  width = 1800,
  height = 1100,
  res = 180
)

par(mar = c(5, 5, 5, 2) + 0.1)

y_limits <- range(c(
  median_difference_results$Difference,
  median_difference_results$Lower_95,
  median_difference_results$Upper_95,
  0
))

y_padding <- max(diff(y_limits) * 0.12, 0.05)

plot(
  median_difference_results$Age,
  median_difference_results$Difference,
  type = "b",
  pch = 19,
  col = "black",
  lwd = 3,
  cex = 1.2,
  ylim = y_limits + c(-y_padding, y_padding),
  xlab = "Developmental age (dpf)",
  ylab = "Difference in median log2 expression",
  main = "Difference in Median Expression: Developmental Candidates vs. Non-annotated",
  xaxt = "n",
  cex.main = 1.05
)

axis(1, at = ages)

# Zero means equal median expression
abline(h = 0, col = "gray60", lty = 3)

# 95% permutation reference limits
lines(
  ages,
  median_difference_results$Lower_95,
  col = "steelblue",
  lty = 2,
  lwd = 2
)

lines(
  ages,
  median_difference_results$Upper_95,
  col = "steelblue",
  lty = 2,
  lwd = 2
)

legend(
  "topright",
  legend = c(
    "Observed median difference",
    "95% permutation limits"
  ),
  col = c("black", "steelblue"),
  lty = c(1, 2),
  pch = c(19, NA),
  bty = "n",
  cex = 0.9
)

mtext(
  paste0(
    "Spearman rho = ",
    round(unname(spearman$estimate), 3),
    "   p = ",
    signif(spearman$p.value, 3)
  ),
  side = 3,
  line = 0.3,
  cex = 0.8
)

dev.off()

cat("\nFinal median difference results:\n")
print(median_difference_results)

cat("\nFigure saved to:\n", output_file, "\n")

# ============================================================
# END OF SECTION 8
# ============================================================
