#!/usr/bin/env bash
#SBATCH --ntasks=1                 # Total number of tasks (processes)
#SBATCH --cpus-per-task=8         # CPUs per task (small number per process)
#SBATCH --time=8:00:00
#SBATCH --mem-per-cpu=15000
#SBATCH --tmp=1000                        # per node!!
#SBATCH --job-name=map_clp_reads
#SBATCH --output=map_clp_reads.out
#SBATCH --error=map_clp_reads.err

set -euo pipefail

module load stack/2024-06 gcc/12.2.0 seqtk/1.4 minimap2/2.26 samtools/1.17

reads_dir="/cluster/project/umbiol/projects/acetogens/Poehlein_Analysis/mVIRs/verification/02_extr_soft_clipped_reads/clipped_fastq_specific_corrected_mapQ"
ref_fa="/cluster/project/umbiol/projects/acetogens/Poehlein_Analysis/mVIRs/multifasta/2026-01-08_mVIRs_out_isolated_acetogens_SRA_cleaned_combined.fasta"

out_bam_dir="out_bam_corrected_filtered_mapQ_mapQ"
out_fasta_dir="out_fasta_corrected_filtered_mapQ_mapQ"

# Ensure output directories exist
mkdir -p "$out_bam_dir" "$out_fasta_dir"

# Loop through each fasta file in the folder
for fasta_file in "$reads_dir"/*.fasta; do

    # Extract seq_id from filename (remove directory and extension)
    seq_id="$(basename "$fasta_file" .fasta)"
    seq_id_fixed="${seq_id%_*}:${seq_id##*_}"

    echo "Processing: $seq_id"

    reads_fa="${reads_dir}/${seq_id}.fasta"
    out_bam="${out_bam_dir}/${seq_id}_attP.bam"
    out_bam_no_clipped="${out_bam_dir}/${seq_id}_attP_no_clp.bam"
    out_fasta="${out_fasta_dir}/${seq_id}_attP.fasta"
    #################################
    # Check for reads file
    #################################
    if [[ ! -f "$reads_fa" ]]; then
        echo "WARNING: Reads file not found for $seq_id: $reads_fa"
        echo "Skipping..."
        echo "-------------------------------"
        continue
    fi

    #################################
    # Extract full sequence
    #################################
    seqtk subseq "$ref_fa" <(echo "$seq_id_fixed") > tmp_full.fasta

    # Check if seqtk returned anything
    if [[ ! -s tmp_full.fasta ]]; then
        echo "WARNING: Reference sequence not found for $seq_id ($seq_id_fixed)"
        echo "Skipping..."
        echo "-------------------------------"
        rm -f tmp_full.fasta
        continue
    fi

    seq_len=$(awk 'NR==2 {print length($0)}' tmp_full.fasta)
    (( seq_len < 400 )) && { echo "Sequence too short ($seq_len bp). Skipping..."; rm -f tmp_full.fasta; continue; }

    #################################
    # Extract sequences ONLY (no headers)
    #################################
    awk 'NR==2 {print substr($0,1,200)}'              tmp_full.fasta > tmp_first200.seq
    awk 'NR==2 {print substr($0,length($0)-199,200)}' tmp_full.fasta > tmp_last200.seq

    #################################
    # Combine into one FASTA
    #################################
    echo ">${seq_id}_merged_attP" > "$out_fasta"
    cat tmp_last200.seq tmp_first200.seq >> "$out_fasta"

    #################################
    # Cleanup
    #################################
    rm tmp_first200.seq tmp_last200.seq tmp_full.fasta
    #################################

    #################################
    # 1) Map -> BAM (unsorted)
    minimap2 -ax sr "$out_fasta" "$reads_fa" \
      | samtools view -bS - \
      > "$out_bam"

    #################################
    # 2) Remove clipped reads -> sort -> index
    #################################
    JUNCTION=200
	MIN_BP=10
	MIN_MAPQ=30 
    
    samtools view -h "$out_bam" \
      | awk '($6 !~ /[SH]/ || $1 ~ /^@/)' \
      | samtools view -bS - \
      | samtools view -h -e "pos <= ($JUNCTION - $MIN_BP) && endpos >= ($JUNCTION + $MIN_BP)" \
      | samtools view -q $MIN_MAPQ -bS - \
      | samtools sort -o "$out_bam_no_clipped"
    samtools index "$out_bam_no_clipped"
    
    echo "Done"
    echo "Output:    $out_bam"
    echo "Output BAM no clp reads: $out_bam_no_clipped"
    echo "Output:    $out_fasta"
    echo "-------------------------------"
done