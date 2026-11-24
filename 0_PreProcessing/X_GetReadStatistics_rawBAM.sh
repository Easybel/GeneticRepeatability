#!/bin/bash
# -----------------------------Name of the job-------------------------
#SBATCH --job-name="GetRead_Statistics"
#-----------------------------Output files-----------------------------
#SBATCH --output=logs_slurm/output_%j.txt
#SBATCH --error=logs_slurm/error_output_%j.txt
#-----------------------------Other information------------------------
#SBATCH --comment='Extract alignment statistics across mapping stages'
#-----------------------------Required resources-----------------------
#SBATCH --time=04:00:00             # Reduced time: flagstat is much faster!
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=8           # Multi-threading for flagstat
#SBATCH --mem-per-cpu=4GB           # Low memory needed for statistics

set -eo pipefail

mkdir -p logs_slurm

# Define paths
BamFolderAll="/zfs/omics/projects/cevolution/5_SaltEvolExp_2026/3_Map/0_Map_temp_all"
BamFolderFiltered="/zfs/omics/projects/cevolution/5_SaltEvolExp_2026/3_Map"
outFolder="/zfs/omics/projects/cevolution/5_SaltEvolExp_2026/3_Map/ReadStat"
outName="Readstats_fromBam_20260802.txt"

mkdir -p "$outFolder"
outFile="$outFolder/$outName"

# Correct Bash Array syntax (space-separated, no commas)
IDlist=(
    "D00anc_c0_2CE_all"
    "HSm3_c6_2CE_all"
    "HSo5_c6_2CE_all"
    "LSm1_c6_2CE_all"
    "LSo3_c6_2CE_all"
)

# Write Header
echo -e "Sample_ID\tTotal_Alignments\tPrimary_Reads\tMapped_Reads\tUnMapped_Reads" > "$outFile"

echo "=== Starting Read Statistics Extraction ==="

for IDhere in "${IDlist[@]}"; do
    echo "Processing sample: $IDhere"
    
    # Define file paths
    raw_bam="$BamFolderAll/${IDhere}_sort.bam"

    # 1. Total Raw Alignments (using samtools view -c with threads)
    if [ -f "$raw_bam" ]; then
        line=$(samtools view -c -@ "$SLURM_CPUS_PER_TASK" "$raw_bam")
        # Primary reads (excluding secondary -F 256 and supplementary -F 2048)
        all=$(samtools view -c -F 2304 -@ "$SLURM_CPUS_PER_TASK" "$raw_bam")
	# count primary, mapped reads to reference
	mapped=$(samtools view -c -F 2308 -@ "$SLURM_CPUS_PER_TASK" "$raw_bam")
	# unmapped reads (to reference)
	unmapped=$(samtools view -c -f 4 -F 2304 -@ "$SLURM_CPUS_PER_TASK" "$raw_bam")
    else
        line="NA"; all="NA"
    fi
    
    # Append row to result table
    echo -e "${IDhere}\t${line}\t${all}\t${mapped}\t${unmapped}" >> "$outFile"

done

echo "=== Finished! Results saved to $outFile ==="
