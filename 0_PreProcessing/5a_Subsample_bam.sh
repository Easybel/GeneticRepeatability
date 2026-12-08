#!/bin/bash
# -----------------------------Name of the job-------------------------
#SBATCH --job-name=Subsample_BAM
#-----------------------------Output files-----------------------------
#SBATCH --output=logs_slurm/output_%j.txt
#SBATCH --error=logs_slurm/error_output_%j.txt
#-----------------------------Other information------------------------
#SBATCH --comment='COMMENT'
#-----------------------------Required resources-----------------------
#SBATCH --time=48:00:00     # Adjust the time limit accordingly
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1   # Adjust this based on your system's configuration
#SBATCH --mem-per-cpu=40G  # Adjust this based on your memory requirements
#SBATCH --array=1-93%10     #adjust to amount samples!  

i=$SLURM_ARRAY_TASK_ID

set -euo pipefail

#Define input and output paths.
myDataBam="/zfs/omics/projects/cevolution/1_CnemEvol/3_CE_mapped/bam"
myIdxPath="/zfs/omics/projects/cevolution/dictionaries/Celegans"
myOutPath="/zfs/omics/projects/cevolution/1_CnemEvol/3_CE_mapped/bam/subsample_35x_Nov26" 

# Then safe to use them
set -euo pipefail
mkdir -p $myOutPath

ID=$(ls -1 $myDataBam  | grep "_CE_2CE_sort_woDup_filt.bam" | grep -v "bai" | sed -n ''$i'p'| cut -d'_' -f1,2,3,4,5,6)

## 0. decide what the number of reads is you want to sample down to
targetNum=23000000
# this is the minimal number that will lead to coverage of around 35 that should keep most samples
# this will most like be too little to keep these 13 samples:
## ## ## Gent_iso_15_4_CE_2CE, NIOO_A00_1_4_CE_2CE, NIOO_A00_1_5_CE_2CE, NIOO_A00_15_1_CE_2CE, NIOO_A00_15_5_CE_2CE, NIOO_bb_1_4_CE_2CE, NIOO_bb_15_3_CE_2CE, NIOO_M00_1_1_CE_2CE, NIOO_M00_1_3_CE_2CE, NIOO_M00_1_4_CE_2CE, NIOO_M00_1_5_CE_2CE, VU_bb_15_2_CE_2CE, VU_bn5_15_3_CE_2CE

## 1. get the number of reads in the bam file that I want to subsample to calculate the fraction of reads I want to keep
readNum=$(samtools view -c $myDataBam/$ID"_sort_woDup_filt.bam")

## 2. Get the fraction of reads I want to keep
frac=$(awk -v a="$readNum" -v b="$targetNum" 'BEGIN{print b/a}')
echo "Sample $ID: $readNum reads → fraction $frac"


## Idea behind subsampling a bam:
# - You have a certain number of reads and select a fraction (or a fixed number of reads) randomly from there. This will still retain the coverage pattern across the genome, so really high-coverage regions will most likely still be covered a lot afterwards, but it will netto look as if they were sequenced to the same depth. 
# what does this mean for low covered samples: it will mean that low-covered regions are also downsampled. These regions will probably be filtered out in further analysis. This means we loose regions, so we maybe loose biological signal, but also we don't measure wrong signals. 

###########################################################################################################
## different options I found:
##
### 1. with samtools
#samtools view -h -s $frac $myDataBam/$ID"_sort_woDup_filt.bam" > $myOutPath/$ID"_sort_woDup_filt_Sub30XSAM.bam"

#sort bam files based on coordinates and index
#samtools sort $myOutPath/$ID"_sort_woDup_filt_Sub30XSAM.bam" -o $myOutPath/$ID"_sort_woDup_filt_Sub30XSAM_sort.bam"
#samtools index $myOutPath/$ID"_sort_woDup_filt_Sub30XSAM_sort.bam"


## DECISION: I will go with picard :) Because Neda mentioned it ######################################### 
 ##3. Subsample -- with picard (Neda Barghi suggested and also used this)
# Guard: if sample is already below target, just copy it as-is

if (( $(echo "$frac >= 1.0" | bc -l) )); then
    echo "Coverage already below target — copying without subsampling."
    cp $myDataBam/$ID"_sort_woDup_filt.bam" \
       $myOutPath/$ID"_sort_woDup_filt_Sub35x_sort.bam"
    samtools index $myOutPath/$ID"_sort_woDup_filt_Sub35x_sort.bam"
else
    /zfs/omics/software/bin/picard DownsampleSam \
		 -I $myDataBam/$ID"_sort_woDup_filt.bam" \
		 -O $myOutPath/$ID"_sort_woDup_filt_Sub35x.bam" \
		 -STRATEGY HighAccuracy -P $frac -ACCURACY 0.001

    #sort bam files based on coordinates and index
    samtools sort $myOutPath/$ID"_sort_woDup_filt_Sub35x.bam"   \
		 -o $myOutPath/$ID"_sort_woDup_filt_Sub35x_sort.bam"
    samtools index $myOutPath/$ID"_sort_woDup_filt_Sub35x_sort.bam"
    
    rm $myOutPath/$ID"_sort_woDup_filt_Sub35x.bam" 

fi


