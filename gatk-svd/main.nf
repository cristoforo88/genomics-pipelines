/*
GATK short variant discovery (SNPs and INDELs) workflow for WXS and WGS, following the GATK4 best practices
*/

nextflow.enable.dsl=2

process gatk_mutect2 {

  cpus = 10
  time '48 h'

  publishDir "${params.project_dir}/${params.results_dir}/${params.unfiltered_vcf_directory}", pattern: "*_unfiltered.vcf.gz", mode: 'copy', overwrite: true
  publishDir "${params.project_dir}/${params.results_dir}/${params.unfiltered_vcf_directory}", pattern: "*_unfiltered.vcf.gz.tbi", mode: 'copy', overwrite: true

  input:
    tuple val(patient_id), val(patient_libs)

   output:
    tuple val(patient_id), path("*_f1r2.tar.gz"), emit: f1r2
    tuple val(patient_id), path("*.vcf.gz.stats"), path("*_unfiltered.vcf.gz"), path("*_unfiltered.vcf.gz.tbi"), emit: vcf

   exec:
    bam_files = ""
    normal_sample_names = ""

    for(library in patient_libs)
    {
      bam_files +=" -I ${params.project_dir}/" + library.bam_file

      if(library.type == "normal" && params.include_normal == true)
        normal_sample_names += " -normal " + library.library_id
    }

  script:
    """
    gatk Mutect2 -R ${params.gatk_ref_genome} \
                  ${params.mitochondrial_mode ? " -L chrM --mitochondria-mode " : ""} \
                  ${bam_files} \
                  ${normal_sample_names} \
                 --panel-of-normals ${params.gatk_pon} \
                 --germline-resource ${params.gatk_gnomad_vcf} \
                 --f1r2-tar-gz ${patient_id}_f1r2.tar.gz \
                 --tmp-dir . \
                 -O ${patient_id}_unfiltered.vcf.gz
     """
}


// execute for every BAM file
process gatk_get_pileup_summaries {

  cpus 1
  time '12 h'
  publishDir "${params.project_dir}/${params.results_dir}/${params.pileup_summaries_directory}", pattern: "*.pilus", mode: 'copy', overwrite: true

  input:
    tuple val(patient_id), val(library)

  output:
    tuple val(patient_id), val(library.library_id), val(library.type), path("*.pilus")

  script:
    """
    gatk GetPileupSummaries -I ${params.project_dir}/${library.bam_file} -V ${params.gatk_pileup_summaries} -L ${params.gatk_pileup_summaries} -O ${library.library_id}.pilus
    """


}


process gatk_calculate_contamination {

  cpus 1
  time '12 h'

  input:
    tuple val(patient_id), val(library_id), val(X)

  exec:
    matched = ""
    if(X.size() == 7)
      matched = " -matched " + X[6]

  output:
    tuple val(patient_id), val(library_id), path("*_contamination.tbl")

  script:
    """
    gatk CalculateContamination -I ${X[3]} ${matched} -O ${library_id}_contamination.tbl
    """
}


process gatk_learn_read_orientation_model {

  cpus  1
  time '12 h'

  input:
    tuple val(patient_id), path(f1r2_file)

  output:
    tuple val(patient_id), path("*_read_orientation_model.tar.gz")

  script:
    """
    gatk LearnReadOrientationModel  -I ${f1r2_file} -O ${patient_id}_read_orientation_model.tar.gz --num-em-iterations 100
    """
}


process gatk_filter_mutect_calls {

  cpus 1
  time '12 h'

  publishDir "${params.project_dir}/${params.results_dir}/${params.filtered_vcf_directory}", pattern: "*_filtered.vcf", mode: 'copy', overwrite: true

  input:
    tuple val(patient_id), path(mutect2_stats), path(unfiltered_vcf), path(unfiltered_vcf_index), val(contamination_tbls), path(read_orientation)

  output:
    tuple val(patient_id), path("*_filtered.vcf")

  exec:
      contam_tables = ""
      for(ct in contamination_tbls)
        contam_tables += " --contamination-table " + ct

  script:
    """
    gatk FilterMutectCalls -R ${params.gatk_ref_genome} \
                           -V ${unfiltered_vcf} \
                           ${contam_tables} \
                           --orientation-bias-artifact-priors ${read_orientation} \
                           --stats ${mutect2_stats} \
                           -O ${patient_id}_filtered.vcf
    """
}



process vep_annotate {


  cpus 4
  time '8 h'

  publishDir "${params.project_dir}/${params.results_dir}/${params.vep_directory}", pattern: "*vep.vcf", mode: 'copy', overwrite: true

  input:
    tuple val(patient_id), path(vcf)

  output:
    tuple val(patient_id), path("*.vep.vcf")

  script:
    """
    vep --species ${params.species}  \
    --assembly  ${params.ncbi_build} \
    --no_progress \
    --buffer_size 25000 \
    --sift b \
    --ccds \
    --uniprot \
    --hgvs \
    --symbol \
    --numbers \
    --domains \
    --gene_phenotype \
    --canonical \
    --protein \
    --biotype \
    --uniprot \
    --tsl \
    --variant_class \
    --shift_hgvs 1 \
    --check_existing \
    --total_length \
    --allele_number \
    --no_escape \
    --xref_refseq \
    --failed 1 \
    --vcf \
    --flag_pick_allele \
    --pick_order canonical,tsl,biotype,rank,ccds,length \
    --dir ${params.vep_data} \
    --fasta ${params.gatk_ref_genome} \
    --format vcf \
    --input_file ${vcf} \
    --output_file ${patient_id}.vep.vcf \
    --offline \
    --pubmed \
    --fork ${params.vep_forks} \
    --polyphen b \
    --af \
    --af_1kg \
    --af_esp \
    --af_gnomad \
    --regulatory
    """
}


process vcf2maf {

  cpus 1
  time '8 h'
  publishDir "${params.project_dir}/${params.results_dir}/${params.maf_directory}", pattern: "*vep.maf", mode: 'copy', overwrite: true

  input:
     val(library)

  output:
     tuple val(library), path("*.vep.maf")

  script:
      """
      vcf2maf.pl \
       --input-vcf ${library.vcf} \
       --output-maf ${library.tumor_id}.vep.maf \
       --tmp-dir . \
       --tumor-id ${library.tumor_id} \
       ${library.normal_id ? "--normal-id ${library.normal_id} \\" : "\\"}
       --inhibit-vep \
       --ref-fasta ${params.gatk_ref_genome} \
       --species ${params.species}  \
       --ncbi-build ${params.ncbi_build}
      """
}



workflow {

  /*
  read in the libraries from a TSV
  can run Mutect2 in "tumor_vs_normal" mode (n tumors, 1 normal) or
  in "tumor_only" mode, also treating any normal libraries as tumor. This can
  be useful, e.g. to treat complete remission as normal or tumor and compare
  changes in the observed allele frequencies
  */
  libraries = Channel
      .fromPath(params.samplesheet,   checkIfExists:true)
      .splitCsv(header:true, sep:'\t')
      .map{row -> tuple(row.patient_id, ['patient_id': row.patient_id,
                                          'library_id': row.library_id,
                                          'bam_file': row.bam_file,
                                          'type': params.include_normal ? row.type : "tumor",
                                          'process': row.process])}
      .filter{a,b -> b.process == "1"}
      .view{a,b -> "Running GATK for patient=${b.patient_id} with lib=${b.library_id} and type=${b.type}"}

  // group the libraries per patient_id
  patient_libraries = libraries.groupTuple()

  /*
   run gatk mutect for all tumors and 1 normal (optional) library per patient
   something like: Mutect2 -I tumor1 -I tumor2 -I tumor3 -I control1 --normal control1
  */
  mt2 = gatk_mutect2(patient_libraries) //===> VCF file at patient level

  /*
   get the pileup summaries and split into "tumor" and "normal" pileups
   using the "branch" operator
  */
  pilus = gatk_get_pileup_summaries(libraries)
        .branch{patient_id, lib, type, pilup -> tumor: type == "tumor"
                                                normal: type == "normal"}

  /*
   get the tumor pilups and combine (cartesian product) them with the patient-matching normal pilups
   concat the tumors agani and make unique, such that tumor vs normal (if present) and tumor-only pileups are submited
  */
  pilus = pilus.tumor.combine(pilus.normal, by:0).concat(pilus.tumor)
  .map{x -> [x[0], x[1], x]}
  .unique{[it[0], it[1]]}

  // calculate contamination
  contamination = gatk_calculate_contamination(pilus)

  // calculate read orientation bias
  read_orient = gatk_learn_read_orientation_model(mt2.f1r2)

  // group the contamination tables per patient
  contamination = contamination.groupTuple()
                .map{patient_id, library_ids, contam_tables -> tuple(patient_id, contam_tables)}

  // join the mutect VCF, VCF index and VCF stats (per patient) with the contamination tables (per patient)
  vcf_and_contamination_tables = mt2.vcf
                              .join(contamination)
                              .join(read_orient)

  // filter the mutect2 calls
  vcf_filtered = gatk_filter_mutect_calls(vcf_and_contamination_tables)

  // run the VEP annotator per VCF (patient_id)
  vep = vep_annotate(vcf_filtered)

  /*
  MAF files can only handle 1 tumor and 1 normal (optional) per patient
  if there are multiple tumor calls per patient, we split that here
  and attach the normal to each of the tumor libs
  */
  vep_pairs = pilus.combine(vep, by:0)
                      .map{x -> ['patient_id': x[2][0],
                                 'tumor_id': x[2][1],
                                 'normal_id': x[2][4],
                                'vcf': x[3]]}
                      .view()

  // run VCF to MAF, the MAF files can be processed in R or
  // exported to Excel
  vcf2maf(vep_pairs)
}
