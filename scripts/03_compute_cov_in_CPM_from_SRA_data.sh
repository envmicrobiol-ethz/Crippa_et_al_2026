#!/bin/bash
#SBATCH --ntasks=1                 # Total number of tasks (processes)
#SBATCH --cpus-per-task=48           # CPUs per task (small number per process)
#SBATCH --time=72:00:00
#SBATCH --mem-per-cpu=15000
#SBATCH --tmp=1000                        # per node!!
#SBATCH --job-name=compute_cpm
#SBATCH --output=compute_cpm.out
#SBATCH --error=compute_cpm.err


#load modules
module load stack/2024-06 gcc/12.2.0 bedtools2/2.31.0 samtools/1.17

# Output folders
mkdir -p /cluster/project/umbiol/projects/acetogens/Poehlein_Analysis/mVIRs/coverage/coverage_out_cleaned


# Loop over all BAM files
for bam in /cluster/project/umbiol/projects/acetogens/Poehlein_Analysis/mVIRs/results/*.bam; do
    base_name=$(basename "${bam}" .bam)    # gets just 'sample' from '../results/sample.bam'
    sorted="temp/${base_name}.sorted.bam"  # temp/sample.sorted.bam

    # Sort and index
    samtools sort -o "$sorted" "$bam"
    samtools index "$sorted"

    # Count mapped reads (exclude unmapped/secondary/supplementary)
    total_mapped=$(samtools view -c -F 260 "$sorted")
    total_mapped_million=$(echo "scale=6; $total_mapped / 1000000" | bc)

    # Coverage and CPM normalization
    cov_file="coverage_out_cleaned/${base_name}.cov"
    cpm_file="coverage_out_cleaned/${base_name}.cpm.cov"

    bedtools genomecov -ibam "$sorted" -d > "$cov_file"

    awk -v cpm_scale="$total_mapped_million" '{
        norm_cov = $3 / cpm_scale;
        print $1, $2, norm_cov
    }' "$cov_file" > "$cpm_file"
done
