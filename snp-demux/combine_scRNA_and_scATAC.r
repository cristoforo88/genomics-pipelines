#########################################################################################################################
#
# Cristoforo Grasso
# July 11, 2025
#
# Merge cellSNP GEX and ATAC output into a single output for SNP deconvolution
#########################################################################################################################

# Load optparse
suppressPackageStartupMessages(library(optparse))

option_list = list( make_option(c("--scRNA_VCF"), type="character", help="scRNA VCF file"),
                    make_option(c("--scRNA_matrices"), type="character", help="scRNA matrices, in order [AD, DP and OTH]"),
                    make_option(c("--scATAC_VCF"), type="character", help="scATAC VCF file"),
                    make_option(c("--scATAC_matrices"), type="character", help="scATAC matrices, in order [AD, DP and OTH]"),
                    make_option(c("--out_dir"), type="character", help="Directory for the merged output files"));

opt_parser <- OptionParser(option_list=option_list, add_help_option = T,
                           description = "Takes scRNA and scATAC cellSNP output and merges them into a single output for SNP deconvolution");
opts <- parse_args(opt_parser);

suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(stringr))
suppressPackageStartupMessages(library(Matrix))


combine.vcf <- function(scRNA_vcf_file, scATAC_vcf_file, out_dir)
{
  # Read the scRNA VCF
  scRNA.vcf <- fread(scRNA_vcf_file)
  scRNA.vcf[, INFO:=sprintf("%s;src=GEX", INFO)]

  # Read the scATAC VCF
  scATAC.vcf <- fread(scATAC_vcf_file)
  scATAC.vcf[, INFO:=sprintf("%s;src=ATAC", INFO)]

  # Combine and reorder
  combined.vcf <- rbind(scRNA.vcf, scATAC.vcf)
  combined.vcf[, unorderedID:=.I]
  setorder(combined.vcf, `#CHROM`, POS)
  combined.vcf[, orderedID:=.I]

  # Write merged VCF (without ordering IDs)
  file.name <- sprintf("%s/cellSNP.base.vcf", out_dir)
  conn <- file(file.name)
  writeLines("##fileformat=VCFv4.2", conn)
  close(conn)

  fwrite(combined.vcf[, 1:8], file=file.name, sep = "\t", append=T, col.names = T)
  system(sprintf("gzip %s", file.name))

  return(combined.vcf)
}

combine.matrix <- function(combined.vcf, scRNA.mtx, scATAC.mtx, out_dir, type)
{
  # Concatenate and re-order the AD, DP and OTH matrices
  # Read the AD, DP and OTH matrices
  scRNA <-  readMM(scRNA.mtx)
  scATAC <- readMM(scATAC.mtx)

  # Concat the GEX and ATAC and reorder so that they match the ordered VCF
  mat <- rbind(scRNA, scATAC)[combined.vcf$unorderedID,]

  # Write merged matrix back to file
  writeMM(mat, file=sprintf("%s/cellSNP.tag.%s.mtx", out_dir, type))
}

scRNA_matrices <- strsplit(opts$scRNA_matrices, ",")[[1]]
scATAC_matrices <- strsplit(opts$scATAC_matrices, ",")[[1]]

# create directory
if(!dir.exists(opts$out_dir))
  dir.create(opts$out_dir)

combined.vcf <- combine.vcf(opts$scRNA_VCF, opts$scATAC_VCF, opts$out_dir)

combine.matrix(combined.vcf, scRNA_matrices[1], scATAC_matrices[1], opts$out_dir, type="AD")
combine.matrix(combined.vcf, scRNA_matrices[2], scATAC_matrices[2], opts$out_dir, type="DP")
combine.matrix(combined.vcf, scRNA_matrices[3], scATAC_matrices[3], opts$out_dir, type="OTH")
