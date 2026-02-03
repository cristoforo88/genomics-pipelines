#!/usr/bin/env nextflow
nextflow.enable.dsl=2

// -----------------------------
// Params
// -----------------------------
params.samples   = params.samples  ?: "samples.tsv"
params.outdir    = params.outdir   ?: "results"
params.ref       = params.ref      ?: null
params.threads   = params.threads  ?: 8
params.jvmheap   = params.jvmheap  ?: "64g"
params.otherheap = params.otherheap ?: "8g"
params.blacklist = params.blacklist ?: null

// IMPORTANT: your temp root (host path, bind-mounted in container)
params.tmpdir    = params.tmpdir   ?: "/project/clonevo/Share/cgrasso/tmp/gridss_tmp"

// GRIDSS jar inside container (adjust if your image differs)
params.gridss_jar = params.gridss_jar ?: "/opt/gridss/gridss-2.13.2-gridss-jar-with-dependencies.jar"

if (!params.ref) error "Missing --ref (reference fasta). Set params.ref in config or pass --ref"

// -----------------------------
// Helpers
// -----------------------------
def isEmptyVal(x) {
  if (x == null) return true
  def s = x.toString().trim()
  return (s.size() == 0 || s in ["NA","na","."])
}

// -----------------------------
// Input channel: (case_id, tumor_cram, normal_cram_or_null)
// -----------------------------
Channel
  .fromPath(params.samples)
  .splitCsv(header:true, sep:'\t')
  .map { row ->
    def case_id = (row.case_id ?: "").toString()
    if (!case_id) error "samples.tsv: missing case_id in a row"

    def tumor = file(row.tumor_cram)
    def normal = (!row.containsKey('normal_cram') || isEmptyVal(row.normal_cram)) ? null : file(row.normal_cram)

    tuple(case_id, tumor, normal)
  }
  .set { pairs_ch }

// -----------------------------
// Processes
// -----------------------------

process CRAM_TO_BAM {
  tag "${case_id}:${label}"
  publishDir "${params.outdir}/${case_id}/bam", mode: 'copy'

  cpus params.threads

  input:
    tuple val(case_id), path(cram), val(label)

  output:
    tuple val(case_id), val(label),
      path("${case_id}.${label}.sorted.bam"),
      path("${case_id}.${label}.sorted.bam.bai")

  script:
  """
  set -euo pipefail

  # Temp/work for samtools (optional but consistent)
  mkdir -p ${params.tmpdir}/${case_id}/samtools_${label}
  export TMPDIR=${params.tmpdir}/${case_id}/samtools_${label}
  export TMP=${params.tmpdir}/${case_id}/samtools_${label}
  export TEMP=${params.tmpdir}/${case_id}/samtools_${label}

  samtools view -@ ${task.cpus} -T ${params.ref} -b ${cram} \\
    | samtools sort -@ ${task.cpus} -T ${params.tmpdir}/${case_id}/samtools_${label}/sorttmp \\
      -o ${case_id}.${label}.sorted.bam -

  samtools index -@ ${task.cpus} ${case_id}.${label}.sorted.bam
  """
}

/*
 * GRIDSS paired: NORMAL first, then TUMOR (per QuickStart)
 */
process GRIDSS_PAIRED {
  tag "${case_id}"
  publishDir "${params.outdir}/${case_id}/gridss", mode: 'copy'

  cpus params.threads

  input:
    tuple val(case_id),
      path(normal_bam), path(normal_bai),
      path(tumor_bam),  path(tumor_bai)

  output:
    tuple val(case_id),
      path("${case_id}.gridss.vcf.gz"),
      path("${case_id}.gridss.vcf.gz.tbi"),
      path("${case_id}.gridss.assembly.bam")

  script:
  def blacklist_arg = params.blacklist ? "--blacklist ${params.blacklist}" : ""
  def workdir = "${params.tmpdir}/${case_id}/gridss_work"

  """
  set -euo pipefail

  mkdir -p ${workdir}

  export TMPDIR=${workdir}
  export TMP=${workdir}
  export TEMP=${workdir}
  export JAVA_TOOL_OPTIONS="-Djava.io.tmpdir=${workdir}"

  /opt/gridss/gridss \\
    --jar ${params.gridss_jar} \\
    --reference ${params.ref} \\
    --output ${case_id}.gridss.vcf.gz \\
    --assembly ${case_id}.gridss.assembly.bam \\
    --workingdir ${workdir} \\
    --threads ${task.cpus} \\
    --jvmheap ${params.jvmheap} \\
    --otherjvmheap ${params.otherheap} \\
    ${blacklist_arg} \\
    ${normal_bam} ${tumor_bam}
  """
}

/*
 * GRIDSS tumor-only: single BAM input
 */
process GRIDSS_TUMOR_ONLY {
  tag "${case_id}"
  publishDir "${params.outdir}/${case_id}/gridss", mode: 'copy'

  cpus params.threads

  input:
    tuple val(case_id),
      path(tumor_bam), path(tumor_bai)

  output:
    tuple val(case_id),
      path("${case_id}.gridss.vcf.gz"),
      path("${case_id}.gridss.vcf.gz.tbi"),
      path("${case_id}.gridss.assembly.bam")

  script:
  def blacklist_arg = params.blacklist ? "--blacklist ${params.blacklist}" : ""
  def workdir = "${params.tmpdir}/${case_id}/gridss_work"

  """
  set -euo pipefail

  mkdir -p ${workdir}

  export TMPDIR=${workdir}
  export TMP=${workdir}
  export TEMP=${workdir}
  export JAVA_TOOL_OPTIONS="-Djava.io.tmpdir=${workdir}"

  /opt/gridss/gridss \\
    --jar ${params.gridss_jar} \\
    --reference ${params.ref} \\
    --output ${case_id}.gridss.vcf.gz \\
    --assembly ${case_id}.gridss.assembly.bam \\
    --workingdir ${workdir} \\
    --threads ${task.cpus} \\
    --jvmheap ${params.jvmheap} \\
    --otherjvmheap ${params.otherheap} \\
    ${blacklist_arg} \\
    ${tumor_bam}
  """
}

// -----------------------------
// Wiring
// -----------------------------

// Convert tumor always
tumor_bams_ch = pairs_ch
  .map { case_id, tumor_cram, normal_cram -> tuple(case_id, tumor_cram, "tumor") }
  | CRAM_TO_BAM

// Convert normals only when present
normal_bams_ch = pairs_ch
  .filter { case_id, tumor_cram, normal_cram -> normal_cram != null }
  .map { case_id, tumor_cram, normal_cram -> tuple(case_id, normal_cram, "normal") }
  | CRAM_TO_BAM

// Tumor-only cases
pairs_ch
  .filter { case_id, tumor_cram, normal_cram -> normal_cram == null }
  .join(tumor_bams_ch, by: 0)
  .map { case_id, tumor_cram, normal_cram, tumor_rec ->
    def tumor_bam = tumor_rec[2]
    def tumor_bai = tumor_rec[3]
    tuple(case_id, tumor_bam, tumor_bai)
  }
  | GRIDSS_TUMOR_ONLY

// Paired cases (NORMAL first, then TUMOR)
pairs_ch
  .filter { case_id, tumor_cram, normal_cram -> normal_cram != null }
  .join(normal_bams_ch, by: 0)
  .join(tumor_bams_ch, by: 0)
  .map { case_id, tumor_cram, normal_cram, normal_rec, tumor_rec ->
    def normal_bam = normal_rec[2]
    def normal_bai = normal_rec[3]
    def tumor_bam  = tumor_rec[2]
    def tumor_bai  = tumor_rec[3]
    tuple(case_id, normal_bam, normal_bai, tumor_bam, tumor_bai)
  }
  | GRIDSS_PAIRED

workflow.onComplete {
  println "\nDone. Results in: ${params.outdir}\n"
  println "Temp/work root used: ${params.tmpdir}\n"
}
