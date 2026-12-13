cd "/stor/work/Hofmann/Shared/Undergraduate_Students/FRI_BigData_Flounder_gene_conservation/"

mkdir -p variant_calling_bcf/snps_indels


# Comparing sample files against reference genome to find genetic mutations
bcftools mpileup --threads 8 -f reference_genome/ncbi_dataset/data/GCF_024713975.1/GCF_024713975.1_ASM2471397v2_genomic.fna \
  filtering/prepped_files/*.bam | \
  bcftools call --threads 8 -mv -Ob -o variant_calling_bcf/snps_indels/samples_snps-indels.bcf

# -f FASTA reference genome file
# -m multiple alternate alleles
# -v variant only output
# -Ob   output type to binary BCF
# -o output file



# Annotating the variants

# Filtering/preparing the data for the annotate function
awk -F'[\t"]' -v OFS='\t' '$3 == "gene" {sub("Name=", "", $10); print $1, $4, $5, $10}' \
  reference_genome/ncbi_dataset/data/GCF_024713975.1/genomic.gtf | \
  sort -k1,1 -k2,2n | \
  bgzip > variant_calling_bcf/snps_indels/genes.tsv.gz

# -F [\t"]: split by tab AND quotes: column 1 through 8 are columns and 9 through 10 are columns and values together
# - Output field separater: output table separated by tabs
# - $3 == "gene": keep only gene lines (skip exons and cds) (should be already accounted for)
# sub("Name=", "", $10): removes the columns name and keeps only the value
# print $1, $4, $5, $10}: print columns: chromosone, start, end, gene name
# sort -k1,1 -k2,2n: sort table: by chromosone name, then by start numerically
# bgzip compress into right formart for indexing

# Table indexing the data
tabix -s 1 -b 2 -e 3 variant_calling_bcf/snps_indels/genes.tsv.gz

# -s : sequence name in col 1
# -b: begin in start in col 2
# -e: end in end in col 3

# Creating the header gene, following bcf files strict tag rules
echo '##INFO=<ID=GENE,Number=.,Type=String,Description="Gene name">' > variant_calling_bcf/snps_indels/header.txt

# ID=GENE: name
# Number=.: variant overlap any number of genes
# Type=String: gene name is text
# Description="Gene name": description

# Annotating each variant
bcftools annotate --threads 16 \
  -a variant_calling_bcf/snps_indels/genes.tsv.gz \
  -h variant_calling_bcf/snps_indels/header.txt \
  -c CHROM,FROM,TO,INFO/GENE \
  -Ob -o variant_calling_bcf/snps_indels/samples_snps-indels_annotated.bcf \
  variant_calling_bcf/snps_indels/samples_snps-indels.bcf

# -a: annotation file
# -h: header file, adds the additional header
# -c: what the columns are and "INFO/GENE" info column under gene tag
# -Ob -o: binary file bcf, and output file

# Creating a tsv table so we can look at the data easily with gene names
bcftools query -H -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%INFO/GENE[\t%GT]\n' variant_calling_bcf/snps_indels/samples_snps-indels_annotated.bcf > variant_calling_bcf/snps_indels/genotype_table_with_genes.tsv
# -h header, the flag: chrom, pos, ref, alt, qual, all genotypes... (brackets are a loop)
# -f format to apply to every single row


# Summary of gene names for variants
awk 'NR > 1 {
  if ($6 == ".") dot++
  else if ($6 ~ /^LOC/) loc++
  else named++
} END {
  print "Named genes: ", named
  print "LOC:", loc
  print "No gene: ", dot
}' variant_calling_bcf/snps_indels/genotype_table_with_genes.tsv

# Named genes:  1 949 799
# LOC: 779 647
# No gene:  42 424

# NR > 1: skips first column
# $6 == ".": outside a gene
# $6 ~ /^LOC/: starts with loc



# Creating a tsv table so we can look at the data easily without gene names
bcftools query -H -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL[\t%GT]\n' variant_calling_bcf/snps_indels/samples_snps-indels.bcf > variant_calling_bcf/snps_indels/genotype_table.tsv
# -h header, the flag: chrom, pos, ref, alt, qual, all genotypes... (brackets are a loop)
# -f format to apply to every single row

# bcftools view file.bcf | less


# Different tries at filtering and the number of variants remaining. 

# 10% MAF
bcftools view -H -q 0.10:minor variant_calling_bcf/snps_indels/samples_snps-indels.bcf | wc -l
# 340 027

# 25% MAF
bcftools view -H -q 0.25:minor variant_calling_bcf/snps_indels/samples_snps-indels.bcf | wc -l
# 75 389

# One error in one million allowed, score >= 60 AND 10% MAF
bcftools view -H -i "QUAL>=60 && MAF>=0.10" variant_calling_bcf/snps_indels/samples_snps-indels.bcf | wc -l
# 177 180

# One error in one million allowed, score >= 60 AND 10% VAF
bcftools view -H -i "QUAL>=60 && (DP4[0]+DP4[1]+DP4[2]+DP4[3]) >= 20 && (DP4[2]+DP4[3])/(DP4[0]+DP4[1]+DP4[2]+DP4[3]) >= 0.10 && (DP4[2]+DP4[3])/(DP4[0]+DP4[1]+DP4[2]+DP4[3]) <= 0.90" variant_calling_bcf/snps_indels/samples_snps-indels.bcf | wc -l
# 178 164

# DP4[0] = Reference allele reads on the Forward strand
# DP4[1] = Reference allele reads on the Reverse strand
# DP4[2] = Alternate allele reads on the Forward strand
# DP4[3] = Alternate allele reads on the Reverse strand



# Creating a per sample count tsv table and plots to visualise results.

# Creating full stats file
bcftools stats -s - variant_calling_bcf/snps_indels/samples_snps-indels.bcf > variant_calling_bcf/snps_indels/stats.vchk
# -s, stats for individual samples
# - include all samples
# VCF check

# Per sample count of snps, indels, number of het, number of hom alt, hom ref, N/A, Ts/Tv ratio, singleton
grep "^PSC" variant_calling_bcf/snps_indels/stats.vchk > variant_calling_bcf/snps_indels/per_sample_counts.tsv

# Generate plots from the stats.vchk/ a full pdf breakdown of every stat in bcf results.
plot-vcfstats -p variant_calling_bcf/snps_indels/bcf_plots variant_calling_bcf/snps_indels/stats.vchk
# -p output folder



# Creating variants table for qual of at least 60 and VAF of 10
bcftools query -i "QUAL>=60 && (DP4[0]+DP4[1]+DP4[2]+DP4[3]) >= 20 && (DP4[2]+DP4[3])/(DP4[0]+DP4[1]+DP4[2]+DP4[3]) >= 0.10 && (DP4[2]+DP4[3])/(DP4[0]+DP4[1]+DP4[2]+DP4[3]) <= 0.90 && N_MISSING=0" -H \
  -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%INFO/GENE[\t%GT]\n' \
  variant_calling_bcf/snps_indels/samples_snps-indels_annotated.bcf > variant_calling_bcf/snps_indels/genotype_table_with_genes_vaf10.tsv

