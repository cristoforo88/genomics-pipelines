################################################
#
# Wout Megchelenbink
# VCF2MAF based on samplesheet
# January 5, 2022
################################################

import os, time, subprocess, sys
import pandas as pd
from optparse import OptionParser

parser = OptionParser()
parser.add_option("-s", "--samplesheet", dest="samplesheet", help="Input samplesheet", metavar="FILE")

(options, args) = parser.parse_args()

if options.samplesheet is None:
    raise ValueError("Please enter the samplesheet")

if not os.path.isfile(options.samplesheet):
    raise ValueError("Samplesheet not found")

samplesheet = options.samplesheet
nf_gatk_dir = "/hpc/pmc_stunnenberg/wout/nf_gatk"
container = "%s/singularity_images/variant_annotation.sif" % nf_gatk_dir

df = pd.read_csv(samplesheet, sep = "\t")

for i in range(df.shape[0]):
    input_vcf = '%s_filtered.filled.ad5.vaf5e-2.vcf' % df.loc[i, "vcf_output_file"]

    for tumor_id in df.loc[i, "tumor_sample_names"].split(" "):

        # Set the script name
        if pd.isna(df.loc[i, "normal_sample_names"]):
            include_normal = False
            maf = "%s.maf" % tumor_id
        else:
            include_normal = True
            normal_id = df.loc[i, "normal_sample_names"]
            maf = "%s_vs_%s.maf" % (tumor_id, normal_id)

        sname = "vcf2maf_%s" % maf.replace(".maf", ".sh")

        print("Generating script %s" % sname)

        # Open the write the script
        f = open(sname, "w+")
        f.write("#!/bin/bash\n")
        f.write("#SBATCH --job-name=vcf2maf\n")
        f.write("#SBATCH --ntasks=1\n")
        f.write("#SBATCH --cpus-per-task=1\n")
        f.write("#SBATCH --time=2:00:00\n")
        f.write("#SBATCH --mem=16G\n\n")


        f.write("singularity exec %s vcf2maf.pl \\\n" % container)
        f.write("  --input-vcf %s \\\n" % input_vcf)
        f.write("  --output-maf %s  \\\n" % maf)
        f.write("  --tmp-dir %s_tmp \\\n" % tumor_id)
        f.write("  --tumor-id %s \\\n" % tumor_id)

        if include_normal:
            f.write("  --normal-id %s \\\n" % normal_id)

        f.write("  --vep-path /opt/conda/bin \\\n")
        f.write("  --vep-data %s/ensembl_vep \\\n" % nf_gatk_dir)
        f.write("  --vep-forks 4 \\\n")
        f.write("  --buffer-size 25000 \\\n")
        f.write("  --ref-fasta %s/GATK_resource_bundle/hg38/Homo_sapiens_assembly38.fasta \\\n" % nf_gatk_dir)
        f.write("  --species homo_sapiens \\\n")
        f.write("  --ncbi-build GRCh38 \\\n")

        f.close()

        # Give it half a second to write the script file to disk
        time.sleep(.1)

        # Submit the script to the queue
        subprocess.Popen("sbatch %s" % sname, shell=True)
