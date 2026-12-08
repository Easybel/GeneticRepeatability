#!/bin/bash
# -----------------------------Name of the job-------------------------
#SBATCH --job-name=pi_sliwin_custom
#-----------------------------Output files-----------------------------
#SBATCH --output=logs_slurm/pi_%A_%a.txt
#SBATCH --error=logs_slurm/pi_error_%A_%a.txt
#-----------------------------Required resources-----------------------
#SBATCH --time=48:00:00
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --array=1-93%20          # one task per sample (= number of lines in the COLUMNS file), max 20 at once
#SBATCH --nodelist=omics-cn003

set -e   # stop at the first error

## Sliding-window diversity (PoPoolation 1) per sample, on indel-masked data
## Each array task:
##   1. extracts two samples from the multi-sample mpileup (same settings as the sync: -B -q 20 -Q 0 -d 0)
##      -- these samples are defined as the first column in a file that defines pairs
##   2. removes the indel regions (same gtf as used for the sync -> identical masking in all samples) for both
##   3. For each position, get the lowest coverage of both samples and save in a tsv file
##      -- do this with the python script:
##   4. runs Variance-sliding.pl

# paths
myMpileupPath="/scratch/easy/Mpileup_sync_Dec26"           # where the multi-sample mpileup is
myTempPath="/scratch/easy"

myTSVPath="/zfs/omics/projects/cevolution/1_CnemEvol/Project_GenDiversity/Res_Poop_Dec2026/customSubsampled_pi/cov_lowestTSV"
myOutPath="/zfs/omics/projects/cevolution/1_CnemEvol/Project_GenDiversity/Res_Poop_Dec2026/customSubsampled_pi"
myPoolPath="/zfs/omics/projects/cevolution/software/popoolation_1.2.2"   # PoPoolation 1 (CHECK this path)
scriptPath="/zfs/omics/projects/cevolution/1_CnemEvol/Project_GenDiversity/Res_Poop_Dec2026/scripts"
PairFile=$myOutPath/"PairsBBw1_BBw15_CustomSubsampling.txt"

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

keepTmpTask=1           # keep all temp files for this array task only (add next to the other settings)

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

#3. Get the tsv files that define the position-wise lowerst coverage between the pair of samples:
/zfs/omics/projects/cevolution/software/miniconda3/bin/python3 $scriptPath"/GetPairLowestCov_vibecode_IR.py" \
    --pairs $PairFile \
    --pileup-dir $myMpileupPath \
    --outdir $myTSVPath \
    --suffix _indelFilt.pileup \
    --min-qual 20 --fastq-type sanger --max-coverage 400 --min-coverage 15

#4. Do the subsampling for both samples with tsv files
perl $myPoolPath/basic-pipeline/subsample-pileup-by-position_vibeIR.pl \
    --input $IDPile \
    --target-file $IDTargetCov \
    --output $OutName \
    --max-coverage $maxCov --min-qual $minQual \
    --method withoutreplace --fastq-type sanger --seed 42

#5. Do the sliding-window diversity for both samples on the custom subsampled data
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

