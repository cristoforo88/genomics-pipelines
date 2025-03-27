# Loop over all BAM files in the current directory
for bamfile in *.bam; do

    # Check if the BAM file name does NOT already include "sorted.bam"
    if [[ $bamfile != *sorted.bam ]]; then

        # Print a message indicating that sorting is starting
        echo "Sorting $bamfile..."

        # Use samtools to sort the BAM file and save the output as "<originalname>.sorted.bam"
        samtools sort "$bamfile" -o "${bamfile%.bam}.sorted.bam"

        # Print a message indicating that sorting is complete
        echo "$bamfile sorted."
    fi

done
