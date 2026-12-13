setwd("/stor/work/Hofmann/Shared/Undergraduate_Students/FRI_BigData_Flounder_gene_conservation")
library(tidyverse)

expression_data_new = read.csv("data/Gene_Expression /all_contrasts_results_new.csv")

#variants_table = read.delim("variant_calling_bcf/snps_indels/genotype_table_with_genes.tsv")
variants_table = read.delim("variant_calling_bcf/snps_indels/genotype_table_with_genes_vaf10.tsv")

old_header = read.delim("variant_calling_bcf/snps_indels/genotype_table_with_genes.tsv", nrows = 1)

# Checking the columns match
stopifnot(ncol(variants_table) == ncol(old_header))
colnames(variants_table) = colnames(old_header)

# Filtering variants, only keeping variant with confidence of 1 error every million
variants_table_filtered = variants_table[variants_table$X.5.QUAL >= 60, ]


# How many variants are left after each step
nrow(variants_table)
nrow(variants_table_filtered)
summary(variants_table$X.5.QUAL)

# Variants with a gene, and with a gene found in the expression data
sum(variants_table_filtered$X.6.GENE != ".")
sum(variants_table_filtered$X.6.GENE %in% expression_data_new$gene)

# Gene names in the variants table that are not in the expression data
head(setdiff(unique(variants_table_filtered$X.6.GENE), expression_data_new$gene), 20)

# Number of variants per gene, not averaged over samples
variants_per_gene = table(variants_table_filtered$X.6.GENE[variants_table_filtered$X.6.GENE %in% expression_data_new$gene])
summary(as.numeric(variants_per_gene))


meta = read.csv("data/metadata.csv")

# Removing end and putting a dot instead of dash
meta$sample_id = sub("_.*", "", meta$fileName)
meta$sample_id = gsub("-", ".", meta$sample_id)


# Extracting first and second number
flipped = expression_data_new
flipped$age = sub(".*_vs_", "", flipped$contrast)
flipped$log2FoldChange = -flipped$log2FoldChange
expression_data_new$age = sub("_vs_.*", "", expression_data_new$contrast)
expression_data_new = rbind(expression_data_new, flipped)

# Each age should have the same number of rows
table(expression_data_new$age)

# Creating variant column
expression_data_new$variant_count = NA

unique_ages = unique(expression_data_new$age)

# List for the variants per sample
sample_variants = list()

# Looping through sample number then count variants per gene
for (x in unique_ages) {
  
  # Sample IDs for that age
  samples_for_age = meta$sample_id[meta$Age == x]
  
  # Find the columns for samples, exact match only
  samples_escaped = gsub(".", "\\.", samples_for_age, fixed = TRUE)
  pattern = paste0("(^|[^A-Za-z0-9])(", paste(samples_escaped, collapse = "|"), ")([^A-Za-z0-9]|$)")
  col_indices = grep(pattern, colnames(variants_table_filtered))
  stopifnot(length(col_indices) > 0)
  
  # Count variants for all samples of this age
  #row_variant_counts = rowSums(variants_table_filtered[, col_indices] != ".")

  # Average variants per sample for this age
  mat = variants_table_filtered[, col_indices, drop = FALSE]
  is_variant = mat != "0/0" & mat != "." & mat != "./." & !is.na(mat)
  row_variant_counts = rowSums(is_variant) / length(col_indices)
  
  # Variants per sample for this age
  sample_variants[[x]] = colSums(is_variant)

  # Only annotated gene
  valid_genes = variants_table_filtered$X.6.GENE != "."
  
  # Variant counts per gene
  gene_counts = tapply(row_variant_counts[valid_genes], variants_table_filtered$X.6.GENE[valid_genes], sum)
  
  # Gene counts for that age, genes without variants get 0
  c_rows = which(expression_data_new$age == x)
  matched_counts = gene_counts[expression_data_new$gene[c_rows]]
  matched_counts[is.na(matched_counts)] = 0
  
  expression_data_new$variant_count[c_rows] = as.numeric(matched_counts)
}

summary(expression_data_new)
head(expression_data_new)


write.csv(expression_data_new, "variant_calling_bcf/snps_indels/expression_variants_count_filtered.csv", row.names = FALSE)

# Reading table that was created
expression_all_table = read.csv("variant_calling_bcf/snps_indels/expression_variants_count_filtered.csv")

# Removing genes with low expression, variants can't be called without reads
expression_all_table = expression_all_table[!is.na(expression_all_table$baseMean) & expression_all_table$baseMean >= 10, ]

expression_all_table$age_num = as.numeric(expression_all_table$age)

# Only genes with variants
expression_variant_table = expression_all_table[expression_all_table$variant_count > 0 & !is.na(expression_all_table$variant_count), ]

unique_gene_age = distinct(expression_variant_table, gene, age_num, .keep_all = TRUE)

# Variants per sample for each age
sample_variants_table = data.frame(
  age = as.numeric(rep(names(sample_variants), sapply(sample_variants, length))),
  variants = unlist(sample_variants),
  row.names = NULL
)

png("variant_sites_per_sample.png", width = 1800, height = 1800, res = 300)
boxplot(variants ~ age, data = sample_variants_table, main = "Variant sites per sample", xlab = "Age in days", ylab = "Sites with a variant")
dev.off()

# Histogram of the variants counts
png("variant_histogram.png", width = 1800, height = 1800, res = 300)
hist(log(unique_gene_age$variant_count), breaks = 30, main = "All variants counts per gene logged, VAF 10, Q >= 60",  xlab = "Average variants per sample logged")
dev.off()

# Box plot of the variants count per different developemental stages, no outliers so the boxes can be seen
png("variant_boxplot.png", width = 1800, height = 1800, res = 300)
boxplot(variant_count ~ age_num, data = unique_gene_age, outline = FALSE, main = "All variants counts by age, VAF 10, Q >= 60",  xlab = "Age in days",  ylab = "Average variants per sample")
dev.off()

'''
# Subset of data for over expressed and under expressed genes
over = expression_variant_table[!is.na(expression_variant_table$padj) & expression_variant_table$log2FoldChange > 0 & expression_variant_table$padj < 0.05, ]
under = expression_variant_table[!is.na(expression_variant_table$padj) & expression_variant_table$log2FoldChange < 0 & expression_variant_table$padj < 0.05, ]

# One row per gene and age
over = distinct(over, gene, age_num, .keep_all = TRUE)
under = distinct(under, gene, age_num, .keep_all = TRUE)

# Median variants count for both
over_medians = tapply(over$variant_count, over$age_num, median, na.rm = TRUE)
under_medians = tapply(under$variant_count, under$age_num, median, na.rm = TRUE)

'''

# AI fix

gene_age = expression_variant_table %>%
  group_by(gene, age_num) %>%
  summarise(mean_lfc = mean(log2FoldChange, na.rm = TRUE),
            any_sig = any(!is.na(padj) & padj < 0.05),
            variant_count = first(variant_count), .groups = "drop")

over  = filter(gene_age, any_sig, mean_lfc > 0)
under = filter(gene_age, any_sig, mean_lfc < 0)

over_medians  = tapply(over$variant_count, over$age_num, median, na.rm = TRUE)
under_medians = tapply(under$variant_count, under$age_num, median, na.rm = TRUE)
all_medians   = tapply(unique_gene_age$variant_count, unique_gene_age$age_num, median, na.rm = TRUE)

rbind(all_med = round(all_medians, 2), over_n = table(over$age_num), over_med = round(over_medians, 2), under_n = table(under$age_num), under_med = round(under_medians, 2))



c(over = nrow(over), under = nrow(under))
c(over_unique = n_distinct(over$gene), under_unique = n_distinct(under$gene))


# Line plots of median counts of variants over developemental stages
png("overexpressed_medians.png", width = 1800, height = 1800, res = 300)
plot(as.numeric(names(over_medians)), over_medians, type = "b", main = "Overexpressed Genes", xlab = "Age in days", ylab = "Median of average variants per sample")
dev.off()

png("underexpressed_medians.png", width = 1800, height = 1800, res = 300)
plot(as.numeric(names(under_medians)), under_medians, type = "b", main = "Underexpressed Genes", xlab = "Age in days", ylab = "Median of average variants per sample")
dev.off()



# Plotting the expression levels and number of variants for each gene
plot = expression_variant_table %>%
  filter(!is.na(log2FoldChange), !is.na(variant_count)) %>%
  ggplot(aes(x = variant_count, y = log2FoldChange)) +
  geom_point(color = "blue", alpha = 0.1) +
  geom_smooth(method = "lm", color = "red") +
  scale_x_log10() +
  facet_wrap(~ age) +
  labs(
    title = "Gene expression against number of variants",
    x = "Average variants per sample",
    y = "log2FoldChange"
  )


ggsave("expression_by_variant_count.png", plot = plot, dpi = 300, width = 10, height = 8)




