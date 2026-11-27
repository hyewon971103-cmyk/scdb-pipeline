# Documentation example: run in the prepared analysis session; see README.md.
# Bash
cellranger count \
--id=sample_ID \
--create-bam=false \
--sample=sample_prefix \
--fastqs=/path/to/fastq_data \
--transcriptome=/path/to/reference \
--localcores=6 --localmem=24 \
--nosecondary
