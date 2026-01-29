#!/usr/bin/env nextflow
nextflow.enable.dsl=2

params.samples  = params.samples ?: "samples.tsv"
params.outdir   = params.outdir  ?: "results"
params.ref      = params.ref     ?: null

if (!params.ref) error "Missing --ref (reference fasta). Set params.ref in config or pass --ref"

def isEmptyVal(x) {
  if (x == null) return true
  def s = x.toString().trim()
  return (s.size() == 0 || s in ["NA","na","."])
}

Channel
  .fromPath(params.samples)
  .splitCsv(header:true, sep:'\t')
  .map { row ->
    def case_id = row.case_id as String
    def tumor   = file(row.tumor_cram)
    def normal  = (!row.containsKey('normal_cram') || isEmptyVal(row.normal_cram)) ? null : file(row.normal_cram)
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

  samtools view -@ ${task.cpus} -T ${params.ref} -b ${cram} \
    | samtools sort -@ ${task.cpus} -o ${case_id}.${label}.sorted.bam -

  samtools index -@ ${task.cpus} ${case_id}.${label}.sorted.bam
  """
}

process GRIDSS_CALL {
  tag "${case_id}"
  publishDir "${params.outdir}/${case_id}/gridss", mode: 'copy'

  cpus params.threads

  input:
    tuple val(case_id), val(mode),
      path(tumor_bam), path(tumor_bai),
      path(normal_bam), path(normal_bai)

  output:
    tuple val(case_id),
      path("${case_id}.gridss.vcf.gz"),
      path("${case_id}.gridss.assembly.bam")

  script:
  def blacklist_arg = params.blacklist ? "--blacklist ${params.blacklist}" : ""
  def inputs = (mode == "tumor_only") ? "${tumor_bam}" : "${tumor_bam} ${normal_bam}"

  """
  set -euo pipefail

  /opt/gridss/gridss \
    --reference ${params.ref} \
    --output ${case_id}.gridss.vcf.gz \
    --assembly ${case_id}.gridss.assembly.bam \
    --workingdir . \
    --threads ${task.cpus} \
    --jvmheap ${params.jvmheap} \
    --otherjvmheap ${params.otherheap} \
    ${blacklist_arg} \
    ${inputs}
  """
}

// -----------------------------
// Wiring
// -----------------------------

// 1) Convert tumor always
tumor_bams_ch = pairs_ch
  .map { case_id, tumor_cram, normal_cram -> tuple(case_id, tumor_cram, "tumor") }
  | CRAM_TO_BAM

// 2) Convert normals only when present
normal_bams_ch = pairs_ch
  .filter { case_id, tumor_cram, normal_cram -> normal_cram != null }
  .map { case_id, tumor_cram, normal_cram -> tuple(case_id, normal_cram, "normal") }
  | CRAM_TO_BAM

// 3) Run GRIDSS tumor-only cases
pairs_ch
  .filter { case_id, tumor_cram, normal_cram -> normal_cram == null }
  .join(tumor_bams_ch, by: 0)
  .map { case_id, tumor_cram, normal_cram, tumor_rec ->
    // tumor_rec = [case_id,label,bam,bai]
    def tumor_bam = tumor_rec[2]
    def tumor_bai = tumor_rec[3]
    tuple(case_id, "tumor_only", tumor_bam, tumor_bai, file("NA"), file("NA"))
  }
  | GRIDSS_CALL

// 4) Run GRIDSS tumor+normal cases
pairs_ch
  .filter { case_id, tumor_cram, normal_cram -> normal_cram != null }
  .join(tumor_bams_ch, by: 0)
  .join(normal_bams_ch, by: 0)
  .map { case_id, tumor_cram, normal_cram, tumor_rec, normal_rec ->
    def tumor_bam = tumor_rec[2]
    def tumor_bai = tumor_rec[3]
    def normal_bam = normal_rec[2]
    def normal_bai = normal_rec[3]
    tuple(case_id, "paired", tumor_bam, tumor_bai, normal_bam, normal_bai)
  }
  | GRIDSS_CALL

workflow.onComplete {
  println "\nDone. Results in: ${params.outdir}\n"
}
