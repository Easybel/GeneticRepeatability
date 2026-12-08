#!/bin/bash
# -----------------------------Name of the job-------------------------
#SBATCH --job-name=pi_sliwin
#-----------------------------Output files-----------------------------
#SBATCH --output=logs_slurm/pi_%A_%a.txt
#SBATCH --error=logs_slurm/pi_error_%A_%a.txt
#-----------------------------Required resources-----------------------
#SBATCH --time=24:00:00
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --array=1-93%20          # one task per sample (= number of lines in the COLUMNS file), max 20 at once
#SBATCH --nodelist=omics-cn003

set -e   # stop at the first error

## Sliding-window diversity (PoPoolation 1) per sample, on indel-masked data
## Each array task:
##   1. extracts one sample from the multi-sample mpileup (same settings as the sync: -B -q 20 -Q 0 -d 0)
##   2. removes the indel regions (same gtf as used for the sync -> identical masking in all samples)
##   3. optional: subsamples to a uniform coverage (subsampling=ON)
##   4. runs Variance-sliding.pl

# paths
myMpileupPath="/scratch/easy/Mpileup_sync_Dec26"           # where the multi-sample mpileup is
myTempPath="/scratch/easy"
myOutPath="/zfs/omics/projects/cevolution/1_CnemEvol/Project_GenDiversity/Res_Poop_Dec2026/Subsampled_pi"
myPoolPath="/zfs/omics/projects/cevolution/software/popoolation_1.2.2"   # PoPoolation 1 (CHECK this path)

IDnameOut="AllSamples_Dec26"
mpileup=$myMpileupPath/$IDnameOut".mpileup"
indelGtf=$myMpileupPath/$IDnameOut"_mc10_indelRegions.gtf"
colMap=$myMpileupPath/$IDnameOut"_mpileup_COLUMNS.txt"

# Variance-sliding settings (ADJUST to your data)
measure="pi"            # pi, theta or D
poolSize=1000           # number of chromosomes (2N)
window=10000
step=10000
minCount=2
minCov=15               # only used without subsampling; with subsampling targetCov is used
maxCov=400              # positions above this are discarded (also before subsampling)
minCovFrac=0.1
minQual=20

subsampling="ON"        # ON or OFF
targetCov=30            # coverage to subsample to (positions below this are discarded)

mkdir -p $myOutPath

# which sample is this task?
line=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $colMap)
sample=$(echo $line | cut -d' ' -f1)
cols=$(echo $line | cut -d' ' -f2)
echo "Task $SLURM_ARRAY_TASK_ID: $sample (columns $cols), subsampling=$subsampling"

tmp=$myTempPath/pi_tmp_$sample
mkdir -p $tmp

#1. extract this sample's pileup; drop positions where it has no coverage
cut -f $cols $mpileup | awk -F'\t' '$4 > 0' > $tmp/$sample".pileup"

#2. remove indel regions (same gtf for all samples)
perl $myPoolPath/basic-pipeline/filter-pileup-by-gtf.pl \
    --input $tmp/$sample".pileup" \
    --gtf $indelGtf \
    --output $tmp/$sample"_indelFilt.pileup"

#3. optional: subsample to uniform coverage
if [ "$subsampling" = "ON" ]; then
    perl $myPoolPath/basic-pipeline/subsample-pileup.pl \
        --input $tmp/$sample"_indelFilt.pileup" \
        --output $tmp/$sample"_indelFilt_subsampled"$targetCov"X.pileup" \
        --target-coverage $targetCov \
        --max-coverage $maxCov \
        --min-qual $minQual \
        --method withoutreplace \
        --fastq-type sanger

    piInput=$tmp/$sample"_indelFilt_subsampled"$targetCov"X.pileup"
    outName=$sample"_"$measure"_w"$window"_subsampled"$targetCov"X.txt"
    # after subsampling every position has exactly targetCov reads
    vsMinCov=$targetCov
    vsMaxCov=$targetCov
else
    piInput=$tmp/$sample"_indelFilt.pileup"
    outName=$sample"_"$measure"_w"$window".txt"
    vsMinCov=$minCov
    vsMaxCov=$maxCov
fi

#4. sliding-window diversity
perl $myPoolPath/Variance-sliding.pl \
    --measure $measure \
    --input $piInput \
    --output $myOutPath/$outName \
    --pool-size $poolSize \
    --fastq-type sanger \
    --min-qual $minQual \
    --min-count $minCount \
    --min-coverage $vsMinCov \
    --max-coverage $vsMaxCov \
    --min-covered-fraction $minCovFrac \
    --window-size $window \
    --step-size $step \
    --snp-output $myOutPath/${outName%.txt}"_SNPs.txt"

# at the end, replacing the current rm line:
if [ "$SLURM_ARRAY_TASK_ID" -eq "$keepTmpTask" ]; then
    echo "Keeping temp files of $sample in $tmp"
else
    rm -r $tmp
fi
echo "Done: $sample -> $myOutPath/$outName"
