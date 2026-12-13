setwd("/stor/work/Hofmann/Shared/Undergraduate_Students/FRI_BigData_Flounder_gene_conservation")

# install.packages("vcfppR")
library(vcfppR)
library(data.table)

vcf = vcftable("filtering/variant_filtered/final_flounder_annotated.vcf.gz")

# Retreving info value after BCSQ for each variant
bcsq = sub(".*BCSQ=", "", grep("BCSQ=", vcf$info, value = TRUE))

# Creating dataframe of gene and csq values
gene_csq_df = setNames(as.data.frame(tstrsplit(bcsq, "\\|", keep = 1:2)), c("consequence", "gene"))

# Keeping only those with missense and synonymous
gene_csq_df = gene_csq_df[gene_csq_df$consequence %in% c("missense", "synonymous"), ]

# Ratio, by gene, of missense/synonymous
gene_ratios = as.data.frame.matrix(table(gene_csq_df$gene, gene_csq_df$consequence))
gene_ratios$ratio = gene_ratios$missense / gene_ratios$synonymous

# Investigating data
summary(gene_ratios$ratio[is.finite(gene_ratios$ratio)])
table(zero_missense = gene_ratios$missense == 0, zero_syn = gene_ratios$synonymous == 0)





# Missense by synonymous counts per gene 
plot(
  gene_ratios$synonymous, gene_ratios$missense,
  xlab = "Synonymous variants", ylab = "Missense variants",
  main = "Missense by synonymous variants per gene"
)

# Distribution of ms ratios per gene
hist(
  gene_ratios$ratio,
  xlab = "M/S ratio",
  main = "M/S ratio per gene"
)




# Getting the age
meta = read.csv("data/metadata.csv")
ages = meta$Age[match(sub("_.*", "", vcf$samples), sub("_.*", "", meta$fileName))]

# Finding cosnequences and keeping all variants
cqs  = sub("\\|.*", "", sub(".*BCSQ=", "", vcf$info))
variants = vcf$gt > 0

# Calculating ratio for each age
sample_ratios = data.frame(
  age   = ages,
  ratio = colSums(variants[cqs == "missense", ], na.rm = TRUE) /
          colSums(variants[cqs == "synonymous", ], na.rm = TRUE)
)

# Boxplots of developmental stages by M/S ratio.
boxplot(ratio ~ age, main = "ns/s ratio by Age", data = sample_ratios, xlab = "Age in days", ylab = "ns/s ratio")






