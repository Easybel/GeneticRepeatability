#!/bin/bash
# -----------------------------Name of the job-------------------------
#SBATCH --job-name=SubsamplePairs_BAM
#-----------------------------Output files-----------------------------
#SBATCH --output=logs_slurm/output_%j.txt
#SBATCH --error=logs_slurm/error_output_%j.txt
#-----------------------------Other information------------------------
#SBATCH --comment='COMMENT'
#-----------------------------Required resources-----------------------
#SBATCH --time=12:00:00   # Adjust the time limit accordingly
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1  # Adjust this based on your system's configuration
#SBATCH --mem-per-cpu=40G  # Adjust this based on your memory requirements
#SBATCH --array=1-76%15    #adjust to amount of PAIRS of samples!  

i=$SLURM_ARRAY_TASK_ID

#Define input and output paths.
myDataBam="/zfs/omics/projects/cevolution/1_CnemEvol/3_CE_mapped/bam"
myOutPath="/zfs/omics/projects/cevolution/1_CnemEvol/3_CE_mapped/bam/subsample_perPAIR_Nov26" 

# Then safe to use them
set -euo pipefail
mkdir -p $myOutPath

## 0. decide what the number of reads is you want to sample down to:
### In this case, get that information from a file:
infoFile=$myOutPath/"List_perPAIRsubsample_finalReadNum.txt"

ID=$(sed -n "${i}p" $infoFile | cut -d' ' -f1)
targetNum=$(sed -n "${i}p" $infoFile | cut -d' ' -f2)

inBam="$myDataBam/${ID}_CE_2CE_sort_woDup_filt.bam"
outBamFinal="$myOutPath/${ID}_CE_2CE_sort_woDup_filt_SubPairs_sort.bam"

## 1. Get the number of reads in the BAM file
readNum=$(samtools view -c $inBam)
echo "Sample: $ID | reads in file: $readNum | target: $targetNum"

## 2. Calculate fraction
frac=$(awk -v a="$readNum" -v b="$targetNum" 'BEGIN{print b/a}')
echo "Fraction: $frac"

## 3. If frac >= 1, this sample is at or below target — skip downsampling
skip=$(awk -v f="$frac" 'BEGIN{print (f >= 1) ? "yes" : "no"}')

if [ "$skip" = "yes" ]; then
    echo "Sample $ID is at or below target read count — symlinking original file, skipping downsampling."
    ln -sf $inBam $outBamFinal
    ln -sf ${inBam}.bai ${outBamFinal}.bai
else
    ## 4. Downsample with Picard
    outBamRaw="$myOutPath/${ID}_CE_2CE_sort_woDup_filt_SubPairs.bam"

    /zfs/omics/software/bin/picard DownsampleSam \
        -I $inBam \
        -O $outBamRaw \
        -STRATEGY HighAccuracy -P $frac -ACCURACY 0.001

    ## 5. Sort and index
    samtools sort $outBamRaw -o $outBamFinal
    samtools index $outBamFinal

    ## 6. Remove unsorted intermediate BAM
    rm $outBamRaw
fi

echo "Done: $ID"
