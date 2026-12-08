#!/bin/bash
#SBATCH --job-name=mincov
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=24:00:00
#SBATCH --output=mincov_%j.log


scriptPath="/zfs/omics/projects/cevolution/1_CnemEvol/Project_GenDiversity/CustomSubsample_122026/scripts"
PairFile="/zfs/omics/projects/cevolution/1_CnemEvol/Project_GenDiversity/CustomSubsample_122026/PairsGlobalAncw0_BBw1_CustomSubsampling.txt"
pileupPath="/scratch/easy"
outPath="/zfs/omics/projects/cevolution/1_CnemEvol/Project_GenDiversity/CustomSubsample_122026/pileup_customSubsampled"

/zfs/omics/projects/cevolution/software/miniconda3/bin/python3 $scriptPath"/GetPairLowestCov_vibecode_IR.py" \
    --pairs $PairFile \
    --pileup-dir $pileupPath \
    --outdir $outPath \
    --suffix _CUTtemp.pileup \
    --min-qual 20 --fastq-type sanger --max-coverage 400 --min-coverage 10


## I took min-coverage of 10 mainly to make the files smaller that came out! Anyway, all pos below 10 I want to kick out and with the remaining samples I can still check the distribution of coverage. 
