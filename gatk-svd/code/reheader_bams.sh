#!/bin/bash

# Loop over all BAM files in the current directory
for bamfile in *.bam; do
  # Get the base filename without the extension
  base="${bamfile%.bam}"

  # Extract header
  samtools view -H "$bamfile" > "${base}_header.sam"

  # Reheader BAM file
  samtools reheader "${base}_header.sam" "$bamfile" > "${base}_updated.bam"

  echo "Processed $bamfile"
done
