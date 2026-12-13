#!/bin/bash
cd /stor/work/Hofmann/Shared/Undergraduate_Students/FRI_BigData_Flounder_gene_conservation

mkdir -p filtering/cigar_reads

for file in filtering/prepped_files/*_filtered.bam; do

    filename=$(basename "$file")
    sample_name="${filename%_filtered.bam}"

    echo "Starting $sample_name"

    gatk SplitNCigarReads \
        -R reference_genome/ncbi_dataset/data/GCF_024713975.1/GCF_024713975.1_ASM2471397v2_genomic.fna \
        -I "$file" \
        -O "filtering/cigar_reads/${sample_name}_split.bam"

    echo "Finished $sample_name"

done