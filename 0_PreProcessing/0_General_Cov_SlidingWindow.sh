#!/bin/bash
#SBATCH --job-name=cov_SliWin
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=12:00:00
#SBATCH --output=mincov_%j.log

## before running he script, activate the python environment that has pandas!
source /zfs/omics/projects/cevolution/software/normal_env/bin/activate

scriptPath="/zfs/omics/projects/cevolution/1_CnemEvol/scripts"
myCovPath="/zfs/omics/projects/cevolution/1_CnemEvol/3_CE_mapped/coverage/cov_raw"
outPath="/zfs/omics/projects/cevolution/1_CnemEvol/3_CE_mapped/coverage/cov_SliWin"

python $scriptPath"/Coverage_Window_fcn.py" \
	-w 10000 \
	-i $myCovPath \
	-o $outPath

