## About the SNP-demux pipeline
Nextflow pipeline to demultiplex single cell data based on known SNPs. The pipeline has been tested on 10x genomics **scRNA**, **scATAC**, **scMultiome** and MissionBio Tapestri **scDNA** data. For scMultiome, SNPs in the scRNA and scATAC part are detected separately, considering UMIs in scRNA and raw reads in the scATAC. Next, SNP matrices are concatenated by barcode and the joint matrix is demultiplexed using VireoSNP. The SNPs that characterize a certain donor can be obtained from another (bulk) sequencing source (known as the *reference*,  obtained e.g. from WXS, WGS or bulk RNA-seq). It is also possible to demultiplex donors without a reference. In that case, cells can be assigned to different donors, but the identity of those donors remains unknown.

## Pulling the pipeline from Gitlab
```bash
nextflow pull https://github.com/cristoforo88/genomics-pipelines.git
```

# Samplesheets
To run the pipeline, a samplesheet with single cell libraries `samplesheet_sc` is needed. A samplesheet with reference samples `samplesheet_bulk` is optional, but recommended to annotate donors.
* `samplesheet_sc`: contains the single cell libraries and information about which samples were pooled. Not every sample in the library needs to have a matching reference. In this case, remaining samples are assigned to anonymous donors (i.e. donor0, donor1 etc.)
* `samplesheet_bulk` (optional): contains information about bulk reference files (BAM) for the single cell libraries.  If no `samplesheet_bulk` is provided, cells will be assigned to anonymous donors (i.e., donor0, donor1 etc.).

The two files are matched by the column `library_name`, which represents a library of *pooled* samples. In the case that a single cell library does not have a matching "bulk" library, the vireo pipeline will run without references.


# Running the pipeline
The parameter `project_dir` should point to the NF folder in your project. Do not use `.` to indicate current directory, because that will not work.

## Parameters
* `assay`: the assay you want to demultiplex. Choose from {scRNA, scATAC, scMultiome, scDNA}. scDNA refers to the scDNA part of a MissionBio Tapestri library.
* `samplesheet_sc`: the samplesheet for single cell data with the following 6 columns, in this order:
  - **process**: Process the sample (process=1) or not (process=0). Typically set this to **1**.
  - **library_name**: The library_name of the multiplexed samples.
  - **bam_file_rna**: The location of the single cell RNA BAM/CRAM file **and their index** (scRNA or GEX part of scMultiome), relative to the `project_dir`.
  - **bam_file_dna**: The location of the single cell DNA BAM/CRAM file **and their index** (Tapestri scDNA, scATAC or scATAC part of scMultiome), relative to the `project_dir`.
  - **barcode_file**: The path to the barcode file (barcodes.tsv) for this library, relative to the `project_dir`.
  - **n_donors**: The location of the single cell BAM or CRAM file, relative to the `project_dir`.
* `samplesheet_bulk`: the samplesheet for (bulk) reference data with the following 4 columns, in this order:
  - **process**: Process the sample (process=1) or not (process=0). Typically set this to **1**.
  - **library_name**: The single cell *library_name* that this bulk sample serves as a reference for.
  - **sample_id**: The sample_id of of the reference BAM/CRAM file. This will be the **donor_id** in the final result.
  - **bam_file**: The location of bulk BAM files **and their index**, relative to `bam_directory_bulk`.
* `known_snps`: a VCF with known SNPs. Default: `/hpc/pmc_stunnenberg/wout/nf_gatk/CNV/gnomAD_HG38.PASS.SNPSonly.AF1e-02.vcf.gz`
* `reference_file_sc`: The indexed FASTA file used for mapping the single cell data. E.g. for scMultiome this is `/hpc/pmc_stunnenberg/wout/ref_genomes/cellranger/sc-multiome/refdata-cellranger-arc-GRCh38-2020-A-2.0.0/fasta/genome.fa`
* `reference_file_bulk`: The indexed FASTA file used for mapping bulk (reference) data. E.g. for bulk RNA-seq this is `/hpc/pmc_stunnenberg/wout/nf_gatk/GRCh38_gencode_v37_CTAT_lib_Mar012021.plug-n-play/ctat_genome_lib_build_dir/ref_genome.fa`
* `bam_directory_bulk`: The directory that contains the BAM/CRAM files listed in **samplesheet_bulk**.
* `-N`: Sends a notification e-mail to this mail address when the pipeline finished.

**Important**:
`bam_file_rna` runs *cellsnp-lite* in a mode that counts UMIs, while `bam_file_dna` counts reads. Therefore, be careful to put your libraries in the right column.

## Example samplesheets
You can find example samplesheets in the repo under **example_samplesheets**. You will find example samplesheets for the following assays:

* **scRNA**: Contains a *samplesheet_sc* for 12 scRNA 10x  libraries. In each library 2 donors were pooled. *samplesheet_bulk* contains a bulk RNA-seq reference for 1 of the 2 donors, or no reference at all.
* **scDNA**: Contains a *samplesheet_sc* for 2 MissionBio tapestri libraries. In each library 2 donors were pooled. *samplesheet_bulk* contains WXS references to demultiplex all 4 samples.
* **scMultiome**: Contains a *samplesheet_sc* for 7 donors that were multiplexed into a single library.  *samplesheet_bulk* contains WGS references for 6 of the 7 donors. Therefore the identity of the remaining donor is also known.

## Example 1: Demultiplexing 10x multiomics data with a bulk RNA-seq reference
```bash
nextflow run nf-pipelines/snp-demux -r main \
--assay scMultiome \
--samplesheet_sc samplesheet_sc.tsv \
--samplesheet_bulk samplesheet_bulk.tsv \
--project_dir /hpc/pmc_stunnenberg/wout/projects/stephanie/NF \
--known_snps /hpc/pmc_stunnenberg/wout/nf_gatk/CNV/gnomAD_HG38.PASS.SNPSonly.AF1e-02.vcf.gz \
--reference_file_sc /hpc/pmc_stunnenberg/wout/ref_genomes/cellranger/sc-multiome/refdata-cellranger-arc-GRCh38-2020-A-2.0.0/fasta/genome.fa \
--reference_file_bulk /hpc/pmc_stunnenberg/wout/nf_gatk/GRCh38_gencode_v37_CTAT_lib_Mar012021.plug-n-play/ctat_genome_lib_build_dir/ref_genome.fa \
--bam_directory_bulk /hpc/pmc_stunnenberg/wout/projects/stephanie/cram \
-N wmegchelenbrink@gmail.com
```

## Example 2: Demultiplexing MissionBio tapestri data without a reference
```bash
nextflow run nf-pipelines/snp-demux -r main \
--assay scDNA \
--samplesheet_sc samplesheet_sc.tsv \
--project_dir /hpc/pmc_stunnenberg/wout/projects/drama2/tapestri/NF \
--known_snps /hpc/pmc_stunnenberg/wout/nf_gatk/CNV/gnomAD_HG38.PASS.SNPSonly.AF1e-02.vcf.gz \
--reference_file_sc /hpc/pmc_stunnenberg/wout/ref_genomes/tapestri/hg19/ucsc_hg19.fa \
-N wmegchelenbrink@gmail.com
```

## Output files
When the pipeline finishes, a number of folders will be generated in your **project_dir**. Nextflow generates a **work** directory in your **project_dir** with all the intermediate files. Please remove this **work** directory after a successful run (`rm -rf work`), since they can rapidly become huge.

### Output folders
* **cellSNP_RNA**: contains the VCF and count matrices of SNPs per cell (scRNA and scMultiome only)
* **cellSNP_DNA**: contains the VCF and count matrices of SNPs per cell (scDNA/scATAC and scMultiome only)
* **cellSNP_Multiome**: contains the concatenated VCF and count matrices of scRNA and scDNA (scMultiome only)
* **bulk_VCF**: contains the VCF with germline variants detected in the (bulk) reference
* **vireo**: **main output folder** with the vireo demultiplexing results:
  - a **summary.tsv** file: this contains the number of cells per donor, as well as the number of *doublets* and *unassigned* cells
  - a **donor_ids.tsv** file: this contains the donor identity, nr of detected SNPs and singlet/doublet likelihood for each cell.
