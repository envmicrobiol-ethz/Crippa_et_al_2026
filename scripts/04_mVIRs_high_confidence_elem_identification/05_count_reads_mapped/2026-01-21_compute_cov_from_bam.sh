#!/bin/bash

#load modules
module load stack/2024-05 gcc/13.2.0 bedtools2/2.31.0 samtools/1.17-yhme7vv

BAM_DIR="/cluster/project/umbiol/projects/acetogens/Poehlein_Analysis/mVIRs/verification/03_map_reads_to_attP/out_bam_corrected_filtered_mapQ_mapQ"
COV_DIR="cov_out_corrected_attP_mapQ_mapQ"
SUMMARY_FILE="2026-02-11-attP_mapQ_mapQ_bam_mapped_reads_summary.txt"

mkdir -p "$COV_DIR" 

# Initialize summary file with header
echo -e "file\tMapped_Reads" > "$SUMMARY_FILE"

for bam in "$BAM_DIR"/*no_clp.bam; do
    # Skip if glob doesn't match anything
    [[ -e "$bam" ]] || continue

    # Extract sample name
    seq_id=$(basename "$bam" .bam)

    BAM="$bam"
    cov_file="${COV_DIR}/${seq_id}.txt"

    echo "Processing $seq_id"
    
    # 1) Compute per-base coverage
    bedtools genomecov -ibam "$BAM" -d > "$cov_file"
    
	 # 2) Count number of mapped reads
    mapped_reads=$(samtools view -c -F 4 "$BAM")

    # 3) Append to summary file
    echo -e "${seq_id}\t${mapped_reads}" >> "$SUMMARY_FILE"

done
