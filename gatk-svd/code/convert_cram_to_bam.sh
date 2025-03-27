#!/bin/bash
#SBATCH --job-name=cram_to_bam
#SBATCH --output=/home/clonevo-cgrasso/biobank/biobank_release_12092024/biobank_20240912/cram_to_bam_output.log
#SBATCH --error=/home/clonevo-cgrasso/biobank/biobank_release_12092024/biobank_20240912/cram_to_bam_error.log
#SBATCH --time=48:00:00  # Adjust time based on your expected runtime
#SBATCH --mem=250G         # Adjust memory based on your requirements
#SBATCH --cpus-per-task=10 # Adjust CPU count based on your requirements



singularity shell --bind  /project/,/home/clonevo-cgrasso/,/scratch/ /home/clonevo-cgrasso/images/gatk_latest.sif

cd  /home/clonevo-cgrasso/biobank/biobank_release_12092024/biobank_20240912

for file in *.cram; do
    samtools view -b -T /project/clonevo/Share/cgrasso/ref_genomes/GRCh38_gencode_v37_CTAT_lib_Mar012021.plug-n-play/ctat_genome_lib_build_dir/ref_genome.fa -o "${file%.cram}.bam" "$file"
done

