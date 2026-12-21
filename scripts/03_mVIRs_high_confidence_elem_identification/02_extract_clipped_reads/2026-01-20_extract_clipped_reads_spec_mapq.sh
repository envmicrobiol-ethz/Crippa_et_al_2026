#!/usr/bin/env bash
#SBATCH --ntasks=1                 # Total number of tasks (processes)
#SBATCH --cpus-per-task=8         # CPUs per task (small number per process)
#SBATCH --time=8:00:00
#SBATCH --mem-per-cpu=15000
#SBATCH --tmp=1000                        # per node!!
#SBATCH --job-name=extr_clipped_reads
#SBATCH --output=extr_clipped_reads.out
#SBATCH --error=extr_clipped_reads.err


shopt -s nullglob

#load modules
module load stack/2024-06 gcc/12.2.0 samtools/1.17 seqtk/1.4

csv="/cluster/project/umbiol/projects/acetogens/Poehlein_Analysis/mVIRs/verification/02_extr_soft_clipped_reads/2026-01-14_extr_clipped_reads_linkage_tbl.csv"
bam_dir="/cluster/project/umbiol/projects/acetogens/Poehlein_Analysis/mVIRs/coverage/temp"
fastq_root="/cluster/project/umbiol/projects/acetogens/Poehlein_Analysis/SRA/SRA_selection_download/sralite_downloads/fastq_out"
out_dir="clipped_fastq_specific_corrected_mapQ"
window=3

mkdir -p "$out_dir"

tail -n +2 "$csv" | while IFS=',' read -r prefix attL attR scaffold || [ -n "$prefix" ]; do

    # remove spaces or carriage returns
    prefix=$(echo "$prefix" | tr -d ' \r')
    attL=$(echo "$attL" | tr -d ' \r')
    attR=$(echo "$attR" | tr -d ' \r')
    scaffold=$(echo "$scaffold" | tr -d ' \r')

    
    bam="${bam_dir}/${prefix}.sorted.bam"
    fq_dir="${fastq_root}/${prefix}"

    # UNIQUE output FASTQ name
    out_fasta="${out_dir}/${prefix}_${scaffold}_${attL}-${attR}.fasta"

    echo "Processing $prefix (attL=$attL, attR=$attR)"

    # Get contig name from BAM header
    chrom="$scaffold"
    # Get chromosome length
    chrom_len=$(samtools view -H "$bam" \
      | grep -m1 "^@SQ.*SN:${scaffold}\b" \
      | sed -n 's/.*LN:\([0-9]\+\).*/\1/p')


    if [[ -z "$chrom_len" ]]; then
        echo "WARNING: Scaffold $scaffold not found in BAM header for $prefix"
        echo "Skipping..."
        continue
    fi

    # Define windows
    L_start=$((attL - window))
    L_end=$((attL + window))
    R_start=$((attR - window))
    R_end=$((attR + window))

    (( L_start < 1 )) && L_start=1
    (( L_end > chrom_len )) && L_end=$chrom_len
    (( R_start < 1 )) && R_start=1
    (( R_end > chrom_len )) && R_end=$chrom_len
    # Extract clipped read names near attL and attR, only extract if mapQ value is >=30 and it is mapped (-F 4)
    {
        samtools view -q 30 -F 4 "$bam" "${chrom}:${L_start}-${L_end}"
        samtools view -q 30 -F 4 "$bam" "${chrom}:${R_start}-${R_end}"
        
    } | awk '($6 ~ /S|H/){print $1}' | sort -u > "${prefix}.names.txt"

    # Split read names by mate and strip suffix
    grep '/R1$' "${prefix}.names.txt" | sed 's/\/R1$//' > "${prefix}.names.R1.txt"
    grep '/R2$' "${prefix}.names.txt" | sed 's/\/R2$//' > "${prefix}.names.R2.txt"


    # Collect FASTQ files
    fq_R1=("$fq_dir"/*1.fastq "$fq_dir"/*1.fastq.gz)
    fq_R2=("$fq_dir"/*2.fastq "$fq_dir"/*2.fastq.gz)

    echo "R1 FASTQ files:"
    printf '  %s\n' "${fq_R1[@]}"
    echo "R2 FASTQ files:"
    printf '  %s\n' "${fq_R2[@]}"

    # Safety checks
    if (( ${#fq_R1[@]} == 0 && ${#fq_R2[@]} == 0 )); then
        echo "WARNING: No FASTQ files found for $prefix" >&2
        rm "${prefix}.names.txt"
        continue
    fi

    # Initialize temp files
    > temp_R1.fasta
    > temp_R2.fasta

    # Extract R1 reads
    if [[ -s "${prefix}.names.R1.txt" ]]; then
        for fq in "${fq_R1[@]}"; do
            seqtk subseq "$fq" "${prefix}.names.R1.txt" \
              | seqtk seq -a - >> temp_R1.fasta
        done
    fi
    
    # Extract R2 reads
    if [[ -s "${prefix}.names.R2.txt" ]]; then
        for fq in "${fq_R2[@]}"; do
            seqtk subseq "$fq" "${prefix}.names.R2.txt" \
              | seqtk seq -a - >> temp_R2.fasta
        done
    fi

    # Combine
    cat temp_R1.fasta temp_R2.fasta > "$out_fasta"

    # Cleanup
    rm -f temp_R1.fasta temp_R2.fasta
    rm -f "${prefix}.names.txt" "${prefix}.names.R1.txt" "${prefix}.names.R2.txt"

done 