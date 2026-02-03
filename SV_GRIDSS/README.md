# SV_GRIDSS – Structural Variant Detection with GRIDSS

`SV_GRIDSS` is a Nextflow pipeline for **structural variant (SV) detection from short-read whole-genome sequencing (WGS)** data using **GRIDSS2**.

The pipeline supports:
- **Tumor–normal paired analysis** (normal first, tumor second – per GRIDSS best practice)
- **Tumor-only analysis**
- BAM or CRAM inputs
- Scalable execution on **HPC systems (SLURM)** using **Apptainer/Singularity**

The pipeline is designed to be reproducible, portable, and easy to use by collaborators in an **nf-core–like fashion**.

---

## Features

- GRIDSS v2.13.2 SV calling
- Automatic CRAM → sorted BAM conversion
- Tumor-only and paired tumor–normal workflows
- Apptainer/Singularity container support
- HPC-safe temporary directory handling
- One GRIDSS run per sample (fully parallelized by Nextflow)

---

## Repository structure

This pipeline lives inside a monorepo:


genomics-pipelines/
└── SV_GRIDSS/
├── main.nf
├── nextflow.config
├── README.md


You must therefore use `-main-script SV_GRIDSS/main.nf` when launching from GitHub.

---

## Inputs

### Required
- **Samplesheet** (TSV)
- **Reference genome** (FASTA + index)
- **BAM or CRAM files** (with index)

### Optional
- Blacklist BED file (e.g. ENCODE blacklist)

---

## Samplesheet format

`samples.tsv` (tab-separated):

```tsv
case_id	tumor_cram	normal_cram
PMABM000IDZ	/path/to/tumor.cram	/path/to/normal.cram
PMABM000ABC	/path/to/tumor_only.cram	NA


#Usage (nf-core style)
#Run from GitHub (recommended)


nextflow run cristoforo88/genomics-pipelines \
  -r main \
  -main-script SV_GRIDSS/main.nf \
  -profile slurm,apptainer \
  --samples samples.tsv \
  --outdir results \
  --ref /path/to/hg38.fa \
  -resume

#Local execution


nextflow run cristoforo88/genomics-pipelines \
  -r main \
  -main-script SV_GRIDSS/main.nf \
  -profile local,apptainer \
  --samples samples.tsv \
  --outdir results \
  --ref /path/to/hg38.fa
