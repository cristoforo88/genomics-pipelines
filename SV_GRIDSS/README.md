# SV_GRIDSS – Structural Variant Detection with GRIDSS

This pipeline runs GRIDSS to detect structural variants from short-read WGS data.
It is designed for germline or somatic SV discovery from BAM/CRAM files and is
optimized for HPC execution using Nextflow.

## Inputs
- BAM or CRAM file (with index)
- Reference genome (FASTA + index)
- GRIDSS reference cache

## Usage
```bash
nextflow run SV_GRIDSS/main.nf -profile slurm
