#!/bin/bash

cd /stor/work/Hofmann/Shared/Undergraduate_Students/FRI_BigData_Flounder_gene_conservation/ 

#This is where my HaplotypeCaller files are store /filtering/variant_calling

mkdir -p filtering/variant_filtered
mkdir -p filtering/tmp

MAP_FILE="filtering/variant_filtered/cohort_sample_map.txt" #makes mapping file

for file in filtering/variant_calling/*.vcf.gz; do
    filename=$(basename "$file")
    sample_name="${filename%%.*}"
    printf "%s\t%s\n" "$sample_name" "$file" >> "$MAP_FILE"
done

echo "Generated sample map with $(wc -l < "$MAP_FILE") samples."

# 2. Consolidate all 153 GVCF files into an  GenomicsDB database
# NOTE: We use -L to supply the genome fasta directly, telling it to import all intervals.
echo "Starting GenomicsDBImport"
gatk --java-options "-Xmx32g -Xms32g" GenomicsDBImport \
  --genomicsdb-workspace-path filtering/variant_filtered/flounder_cohort_db \
  -R reference_genome/ncbi_dataset/data/GCF_024713975.1/GCF_024713975.1_ASM2471397v2_genomic.fna \
  --sample-name-map "$MAP_FILE" \
  -L filtering/variant_filtered/scaffolds.list \
  --batch-size 0 \
  --reader-threads 8 \
  --tmp-dir filtering/tmp

# 3. Perform joint genotyping across your population and strip out reference block bloat
echo "Starting GenotypeGVCFs"
gatk --java-options "-Xmx32g" GenotypeGVCFs \
  -R reference_genome/ncbi_dataset/data/GCF_024713975.1/GCF_024713975.1_ASM2471397v2_genomic.fna \
  -V gendb://filtering/variant_filtered/flounder_cohort_db \
  -O filtering/variant_filtered/flounder_cohort_raw.vcf.gz