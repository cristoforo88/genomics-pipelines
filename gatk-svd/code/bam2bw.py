#!/home/woutm/software/miniconda3/bin/python

import os, glob, time, subprocess
bams = glob.glob("*.bam")

for bam in bams:
  
  # Set the script name
  name = bam.replace(".bam", "")
  sname = "%s.sh" % name

  f = open(sname, "w+")
  f.write("#!/bin/bash\n")
  f.write("#SBATCH --job-name=bam2bw\n")
  f.write("#SBATCH --ntasks=1\n")
  f.write("#SBATCH --cpus-per-task=8\n")
  f.write("#SBATCH --time=4:00:00\n")
  f.write("#SBATCH --mem=32G\n\n")

  f.write("bamCoverage -b %s -p 8 -bs 50 -o %s\n\n" % (bam, bam.replace(".bam", ".bw")))
  f.close()  

  # Give it half a second to write the script file to disk
  time.sleep(.1)

  # Submit the script to the queue
  subprocess.Popen("sbatch %s" % sname, shell=True)
