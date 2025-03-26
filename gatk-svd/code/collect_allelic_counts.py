#!/home/woutm/software/miniconda3/bin/python
import os, glob, time, subprocess

bams = glob.glob("*q20_srt_mdup_RG_BSQR.bam")
loci_bed_file = "AML_drama1_variants_Nov15_2021.bed"


for bam in bams:
  
  # Set the script name
  name = bam.replace("_q20_srt_mdup_RG_BSQR.bam", "")
  sname = "allelic_counts_%s.sh" % name

  f = open(sname, "w+")

  f.write("#!/bin/bash\n")
  f.write("#SBATCH --job-name=collect_ac\n")
  f.write("#SBATCH --ntasks=1\n")
  f.write("#SBATCH --cpus-per-task=4\n")
  f.write("#SBATCH --time=2:00:00\n")
  f.write("#SBATCH --mem=60G\n\n")

  f.write("singularity exec /projects/0/einf381/wout/nf_gatk/singularity_images/variant_detection_oct14_2021.sif gatk CollectAllelicCounts \
	-I %s \
	-R /projects/0/einf381/wout/nf_gatk/bwa/hg38/hg38.fa \
	-L %s \
        -O %s\n" % (bam, loci_bed_file, bam.replace("_q20_srt_mdup_RG_BSQR.bam", "_allelic_counts_nov15.tsv")))
  f.close()  

  # Give it half a second to write the script file to disk
  time.sleep(.1)

  # Submit the script to the queue
  subprocess.Popen("sbatch %s" % sname, shell=True)
