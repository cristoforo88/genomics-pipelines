# CRAM to Reheadered BAM Conversion Pipeline

This repository provides a set of scripts to convert CRAM files to BAM, sort the BAMs, and update their headers using `samtools`. These steps are part of a preprocessing pipeline for downstream analysis (e.g., mutation calling, fusion detection, etc.).

---

## 📁 Scripts Overview

The pipeline consists of three main scripts:

### 1️⃣ `1_convert_cram_to_bam.sh`

- **Purpose**: Converts `.cram` files to `.bam` format using `samtools view`.
- **Environment**: Runs inside a Singularity container (`gatk_latest.sif`) with the appropriate reference genome.
- **Output**: `<sample>.bam` files

### 2️⃣ `2_sort_bam_files.sh`

- **Purpose**: Sorts all BAM files that are not already sorted.
- **Tool**: `samtools sort`
- **Output**: `<sample>.sorted.bam` files
- **Note**: Skips files that already end in `.sorted.bam`.

### 3️⃣ `3_reheader_bams.sh`

- **Purpose**: Extracts the header from each sorted BAM file and applies it back to the BAM using `samtools reheader`.
- **Output**: `<sample>_updated.bam` files

---

## 🚀 Execution Order

Run the scripts in the following order:

```bash
# Step 1: Convert CRAM to BAM
sbatch 1_convert_cram_to_bam.sh

# Step 2: Sort the resulting BAM files
bash 2_sort_bam_files.sh

# Step 3: Reheader sorted BAM files
bash 3_reheader_bams.sh
