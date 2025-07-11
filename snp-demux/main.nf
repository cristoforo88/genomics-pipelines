/*
   Cristoforo Grasso
   Nextflow script to demultiplex single cell libraries
   == Changelog ==:
   - removed conda dependency
   - add support to run with or without reference
   - added simple input validation
   - added support for scARC
   - added support for MissionBio Tapestri
  - removed conda dependency
 */

nextflow.enable.dsl = 2


/*
  Run cellsnp-lite
*/
process cellsnp_lite_sc_rna
{
  cpus 20
  time '18 h'

  publishDir "${params.project_dir}/cellSNP_RNA/sc_VCF", mode: 'copy', overwrite: true, saveAs: { if(file(it).getExtension() in ['gz']) { "${library_name}_${file(it).getName()}" }}
  publishDir "${params.project_dir}/cellSNP_RNA/sc_matrix", mode: 'copy', overwrite: true, saveAs: { if(file(it).getExtension() in ['mtx', 'tsv']) { "${library_name}_${file(it).getName()}" }}

  input:
    tuple val(library_name), val(library)

  output:
    tuple val(library_name), val(library),
    path("cellSNP.base.vcf.gz"), path("cellSNP.samples.tsv"), path("cellSNP.tag.AD.mtx"), path("cellSNP.tag.DP.mtx"), path("cellSNP.tag.OTH.mtx")

  script:
    """
    cellsnp-lite \
    --samFile ${params.project_dir}/${library.bam_file_rna} \
    --barcodeFile ${params.project_dir}/${library.barcode_file} \
    --genotype \
    --gzip \
    --nproc ${task.cpus} \
    --refseq ${params.reference_file_sc} \
    --regionsVCF ${params.known_snps} \
    --outDir .
    """
}



process cellsnp_lite_sc_dna
{
  cpus 20
  time '18 h'

  publishDir "${params.project_dir}/cellSNP_DNA/sc_VCF", mode: 'copy', overwrite: true, saveAs: { if(file(it).getExtension() in ['gz']) { "${library_name}_${file(it).getName()}" }}
  publishDir "${params.project_dir}/cellSNP_DNA/sc_matrix", mode: 'copy', overwrite: true, saveAs: { if(file(it).getExtension() in ['mtx', 'tsv']) { "${library_name}_${file(it).getName()}" }}

  input:
    tuple val(library_name), val(library)

  output:
    tuple val(library_name), val(library),
    path("cellSNP.base.vcf.gz"), path("cellSNP.samples.tsv"), path("cellSNP.tag.AD.mtx"), path("cellSNP.tag.DP.mtx"), path("cellSNP.tag.OTH.mtx")

  script:
    """
    cellsnp-lite \
    --samFile ${params.project_dir}/${library.bam_file_dna} \
    --barcodeFile ${params.project_dir}/${library.barcode_file} \
    --genotype \
    --gzip \
    --nproc ${task.cpus} \
    --refseq ${params.reference_file_sc} \
    --regionsVCF ${params.known_snps} \
    --cellTAG ${params.assay == "scDNA" ? "RG" : "CB"} \
    --UMItag None \
    --outDir .
    """
}



/*
  Run cellsnp-lite on ALL reference samples from the same library
  This generates one VCF per reference library, with multiple sampleIDs
*/
process cellsnp_lite_bulk {

  cpus 20
  time '18 h'
  publishDir "${params.project_dir}/bulk_VCF", mode: 'copy', overwrite: true, saveAs: { if(file(it).getExtension() in ['gz']) { "${library_name}_${file(it).getName()}" }}

  input:
    tuple val(library_name), val(libraries)

  output:
    tuple val(library_name), path("cellSNP.cells.vcf.gz")

  exec:
    bamFiles = ""
    sampleIDs = ""
    for(lib in libraries)
    {
      bamFiles+= params.bam_directory_bulk + "/" + lib.bam_file + ","
      sampleIDs+= lib.sample_id + ","
    }
    bamFiles = bamFiles[0..-2]
    sampleIDs = sampleIDs[0..-2]

  script:
    """
    cellsnp-lite \
    --samFile $bamFiles \
    --sampleIDs $sampleIDs \
    --genotype \
    --gzip \
    --nproc ${task.cpus} \
    --refseq ${params.reference_file_bulk} \
    --regionsVCF ${params.known_snps} \
    --outDir .
     ${params.cellSNP_countORPHAN == "true" ? "--countORPHAN " : ""} \
    """
}


process combine_multiome_rna_and_atac {

 // run the Rscript code
 cpus 2
 time '8 h'
 // conda '/hpc/pmc_stunnenberg/wout/software/miniconda3/envs/r'

 publishDir "${params.project_dir}/cellSNP_Multiome/sc_VCF", mode: 'copy', overwrite: true, saveAs: { if(file(it).getExtension() in ['gz']) { "${library_name}_${file(it).getName()}" }}
 publishDir "${params.project_dir}/cellSNP_Multiome/sc_matrix", mode: 'copy', overwrite: true, saveAs: { if(file(it).getExtension() in ['mtx', 'tsv']) { "${library_name}_${file(it).getName()}" }}


 input:
   tuple val(library_name), val(library), path(barcodes), val(scRNA), val(scATAC)

 output:
    tuple val(library_name), val(library), path("cellsnp_combined/cellSNP.base.vcf.gz"), path(barcodes),
      path("cellsnp_combined/cellSNP.tag.AD.mtx"), path("cellsnp_combined/cellSNP.tag.DP.mtx"), path("cellsnp_combined/cellSNP.tag.OTH.mtx")


 script:
  """
  Rscript ${baseDir}/combine_scRNA_and_scATAC.R \
    --scRNA_VCF ${scRNA.vcf} \
    --scATAC_VCF ${scATAC.vcf} \
    --scRNA_matrices ${scRNA.AD},${scRNA.DP},${scRNA.OTH} \
    --scATAC_matrices ${scATAC.AD},${scATAC.DP},${scATAC.OTH} \
    --out_dir cellsnp_combined
  """
}




process run_vireo_with_reference {

  cpus 8
  time '8 h'

  publishDir "${params.project_dir}/vireo", mode: 'copy', overwrite: true, saveAs: { "${library_name}_${file(it).getName()}" }

  input:
    tuple val(library_name), val(sc_library), path(sc_vcf), path(sc_samples), path(sc_mtx_ad), path(sc_mtx_dp), path(sc_mtx_oth), val(bulk_vcf)

  output:
    tuple val(library_name), path("vireo_out/*")

  script:
    """
    vireo -c . \
    -N ${sc_library.n_donors} \
    -o vireo_out \
   ${bulk_vcf ? "--donorFile ${bulk_vcf} \\" : "\\"}
    --callAmbientRNAs \
    -p ${task.cpus}
    """
}


process run_vireo_without_reference {

  cpus 8
  time '8 h'

  publishDir "${params.project_dir}/vireo", mode: 'copy', overwrite: true, saveAs: { "${library_name}_${file(it).getName()}" }

  input:
    tuple val(library_name), val(sc_library), path(sc_vcf), path(sc_samples), path(sc_mtx_ad), path(sc_mtx_dp), path(sc_mtx_oth)

  output:
    tuple val(library_name), path("vireo_out/*")

  script:
    """
    vireo -c . \
    -N ${sc_library.n_donors} \
    -o vireo_out \
     --callAmbientRNAs \
    -p ${task.cpus}
    """
}



/**
  Simple input validation
*/
def validate(params)
{
  // turn on red color notice
  println "\u001B[31m"

  validated = true

  // STEP 1, parameter validation
  // Project directory not found
  if(!file(params.project_dir).isDirectory()) {
    println "Project directory: '$params.project_dir' not found"
    validated = false
  }

  // Not a valid assay
  if(params.assay !in ['scRNA', 'scATAC', 'scMultiome', 'scDNA']) {
    println "Invalid assay: '$params.assay' not in 'scRNA', 'scATAC', 'scDNA' or 'scMultiome'"
    validated = false
  }

  // Single cell reference is not a file
  if(!file(params.reference_file_sc).isFile()) {
    println "Single cell reference: '$params.reference_file_sc' not found"
    validated = false
  }

  // Bulk reference is provided, but not a file
  if(params.reference_file_bulk && !file(params.reference_file_bulk).isFile()) {
    println "Bulk reference: '$params.reference_file_bulk' not found"
    validated = false
  }

  // sc_samplesheet is not a file
  if(!file(params.samplesheet_sc).isFile()) {
    println "Single cell samplesheet: '$params.samplesheet_sc' not found"
    validated = false
  }

  // bulk_samplesheet is provided, but not a file
  if(params.samplesheet_bulk && !file(params.samplesheet_bulk).isFile()) {
    println "Bulk samplesheet: '$params.samplesheet_bulk' not found"
    validated = false
  }

  // known_snps is not a file
  if(!file(params.known_snps).isFile()) {
    println "Known SNPs file: '$params.known_snps' not found"
    validated = false
  }

  // BAM directory bulk provided, but not a valid directory
  if(params.bam_directory_bulk && !file(params.bam_directory_bulk).isDirectory()) {
    println "BAM directory: '$params.bam_directory_bulk' not found"
    validated = false
  }


  // STEP 2 check files in samplesheet_sc and samplesheet_bulk
  libraries_sc = file(params.samplesheet_sc)
  rows = libraries_sc.readLines()*.split("\t")

  // check bam files
  for(i=1; i < rows.size(); i++) {
    row = rows[i]

    if(row[0] == "1" && row[2]?.trim() != "" && !(file(row[2]).isFile()))
      println "Error in '$params.samplesheet_sc': bam_file_rna '${row[2]}' not found (row ${i+1})"
  }

  // check barcodes
  for(i=1; i < rows.size(); i++)
  {
    row = rows[i]
    if(row[0] == "1" && row[3]?.trim() != "" && !(file(row[3]).isFile()))
      println "Error in '$params.samplesheet_sc': bam_file_dna '${row[3]}' not found (row ${i+1})"
  }

  // check barcodes
  for(i=1; i < rows.size(); i++)
  {
    row = rows[i]
    if(row[0] == "1" && !(file(row[4]).isFile()))
      println "Error in '$params.samplesheet_sc': barcode_file '${row[4]}' not found (row ${i+1})"
  }

  // check BULK bam files
  if(params.samplesheet_bulk)
  {
    libraries_bulk = file(params.samplesheet_bulk)
    rows = libraries_bulk.readLines()*.split("\t")
    if(rows.size() > 1)
    {
      for(i=1; i < rows.size(); i++)
      {
        row = rows[i]
        bam_file = "$params.bam_directory_bulk/${row[3]}"
        if(row[0] == "1" && !(file(bam_file).isFile())) {
          println "Error in '$params.samplesheet_bulk': bam_file '${row[2]}' not found in '$params.bam_directory_bulk' (line ${i+1})"
        }
      }
    }
  }


  // turn off red color notice
  println "\u001b[0m"

  return validated
}


workflow {

  println "============================================ SNP DEMULTIPLEXING PIPELINE ============================================"
  println "Project directory: \t" + params.project_dir
  println "Known SNPs file: \t" + params.known_snps
  println "--- SINGLE CELL PARAMETERS ---"
  println "Assay: \t\t\t" + params.assay
  println "Samplesheet: \t\t" + params.samplesheet_sc
  println "Reference genome:\t" + params.reference_file_sc
  println "--- BULK PARAMETERS ---"
  if(params.samplesheet_bulk)
  {
    println "Samplesheet: \t\t" + params.samplesheet_bulk
    println "Reference genome: \t" + params.reference_file_bulk
    println "BAM directory: \t\t" + params.bam_directory_bulk
  } else
  {
    println "No samplesheet bulk provided; clustering donors without reference"
  }
  println "====================================================================================================================="


  if(validate(params))
  {

    libraries_sc = Channel
    .fromPath(params.samplesheet_sc)
    .splitCsv(header:true, sep:'\t')
    .map{row -> [row.library_name,   ['process': row.process,
                                    'library_name': row.library_name,
                                    'bam_file_rna': row.bam_file_rna,
                                    'bam_file_dna': row.bam_file_dna,
                                    'barcode_file' : row.barcode_file,
                                    'n_donors' : row.n_donors]]}
    .filter{library_name, library -> library.process == "1"}
    .view{library_name, library -> "SC for library $library.library_name == $library.process"}


    // If there is a bulk reference, use it, otherwise ignore
    if(params.samplesheet_bulk)
    {
      libraries_bulk = Channel
      .fromPath(params.samplesheet_bulk)
      .splitCsv(header:true, sep:'\t')
      .map{row -> [row.library_name,   ['process': row.process,
                                      'library_name': row.library_name,
                                      'sample_id': row.sample_id,
                                      'bam_file': row.bam_file]]}
      .filter{library_name, library -> library.process == "1"}
      .view{library_name, library -> "Bulk for library $library.library_name == $library.process"}
    }

    if(params.assay == "scRNA")
    {
      cellsnp_sc = cellsnp_lite_sc_rna(libraries_sc)

    } else if(params.assay in ["scATAC", "scDNA"])
    {
      cellsnp_sc = cellsnp_lite_sc_dna(libraries_sc)
    }
    else if(params.assay == "scMultiome")
    {
      cellsnp_sc_rna = cellsnp_lite_sc_rna(libraries_sc)
      cellsnp_sc_dna = cellsnp_lite_sc_dna(libraries_sc)
      cellsnp_sc = cellsnp_sc_rna.join(cellsnp_sc_dna, by: [0,1])
      .map{id -> [id[0],
                  id[1],
                 id[3],
                 ['vcf': id[2],
                          'AD': id[4],
                          'DP': id[5],
                          'OTH': id[6]],
                 ['vcf': id[7],
                          'AD': id[9],
                          'DP': id[10],
                          'OTH': id[11]]]} | combine_multiome_rna_and_atac
    }

    if(params.samplesheet_bulk)
    {
      cellsnp_bulk = cellsnp_lite_bulk(libraries_bulk.groupTuple()).view()
      run_vireo_with_reference(cellsnp_sc.join(cellsnp_bulk, remainder: true))
    } else
    {
      run_vireo_without_reference(cellsnp_sc)
    }
  }
}
