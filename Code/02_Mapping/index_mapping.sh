#!/bin/bash

cd /stor/work/Hofmann/Shared/Undergraduate_Students/FRI_BigData_Flounder_gene_conservation/mapping

# p flag is incase it already exists
mkdir -p index_for_map


# Creating reference genome index for mapping efficiency
STAR --runThreadN 32 \
     --runMode genomeGenerate \
     --genomeDir index_for_map \
     --genomeFastaFiles /stor/work/Hofmann/Shared/Undergraduate_Students/FRI_BigData_Flounder_gene_conservation/reference_genome/ncbi_dataset/data/GCF_024713975.1/GCF_024713975.1_ASM2471397v2_genomic.fna \
     --sjdbGTFfile /stor/work/Hofmann/Shared/Undergraduate_Students/FRI_BigData_Flounder_gene_conservation/reference_genome/ncbi_dataset/data/GCF_024713975.1/genomic.gtf \
     --sjdbOverhang 100 \
     --genomeSAindexNbases 13 \
     --limitGenomeGenerateRAM 200000000000




# Finding optimal overhang value.

# 4 lines per reads
# FNR is an awk function for current line, resets at each file
# length is awk function that gives length of a string

# Finding the max read across all samples
#N=$(awk 'FNR % 4 == 2 {if (length > m) m = length} END {print m - 1}' data/fastq/*.trim)

# Max value of 95 so optimal overhang is of 94.


