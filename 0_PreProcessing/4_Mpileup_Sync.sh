#!/bin/bash
# -----------------------------Name of the job-------------------------
#SBATCH --job-name=snp_sync
#-----------------------------Output files-----------------------------
#SBATCH --output=logs_slurm/output_%j.txt
#SBATCH --error=logs_slurm/error_output_%j.txt
#-----------------------------Other information------------------------
#SBATCH --comment='DK angsd'
#-----------------------------Required resources-----------------------
#SBATCH --time=84:00:00
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --nodelist=omics-cn003
set -e

## Basic pipeline for SNP identification
# set Condition paths
myIdxPath="/zfs/omics/projects/cevolution/dictionaries/Celegans"
myBamPath="/zfs/omics/projects/cevolution/1_CnemEvol/3_CE_mapped/bam"
myPileInfoPath="/zfs/omics/projects/cevolution/1_CnemEvol/3_CE_mapped/pileup_sync_Dec26"
myOutPath="/scratch/easy/Mpileup_sync_Dec26"

mkdir -p $myOutPath $myPileInfoPath

## software path
myPopPath="/zfs/omics/projects/cevolution/software/popoolation2_1201"

# set file names
ref_index="WBcel235_ref"
IDnameOut="AllSamples_Dec26"

####################
# file preparation #
####################


#1. The raw reads for each sample of population were trimmed as described before
#   Raw reads were mapped to C. elegans to remove bacterial sequences and then converted back to reads
#   Sequences were again mapped. Quality filtering has not been done 

#2. A multi-sample mpileup was made for all samples (samtools 1.23.1):
#   samtools mpileup -B -q 20 -Q 0 -d 0 (no BAQ, min mapping quality 20, no max depth, overlapping read pairs counted once)
#   and converted to a sync file with PoPoolation2 mpileup2sync (--min-qual 20).
#   Positions within 5 bp of an indel (seen in >= 10 reads) were removed with PoPoolation2
#   identify-indel-regions.pl and filter-sync-by-gtf.pl.
#   PoPoolation2: Kofler R, Pandey RV, Schlötterer C. Bioinformatics. 2011;27(24):3435–6.

#2a. Make Bamlist
BamList="$myBamPath/Gent_bb_1_1_CE_2CE_sort_woDup_filt.bam $myBamPath/Gent_bb_1_2_CE_2CE_sort_woDup_filt.bam \
$myBamPath/Gent_bb_1_3_CE_2CE_sort_woDup_filt.bam $myBamPath/Gent_bb_1_4_CE_2CE_sort_woDup_filt.bam \
$myBamPath/Gent_bb_15_1_CE_2CE_sort_woDup_filt.bam $myBamPath/Gent_bb_15_2_CE_2CE_sort_woDup_filt.bam \
$myBamPath/Gent_bb_15_3_CE_2CE_sort_woDup_filt.bam $myBamPath/Gent_bb_15_4_CE_2CE_sort_woDup_filt.bam \
$myBamPath/Gent_bb_15_5_CE_2CE_sort_woDup_filt.bam $myBamPath/Gent_iso_15_1_CE_2CE_sort_woDup_filt.bam \
$myBamPath/Gent_iso_15_2_CE_2CE_sort_woDup_filt.bam $myBamPath/Gent_iso_15_3_CE_2CE_sort_woDup_filt.bam \
$myBamPath/Gent_iso_15_4_CE_2CE_sort_woDup_filt.bam $myBamPath/NIOO_A00_1_1_CE_2CE_sort_woDup_filt.bam \
$myBamPath/NIOO_A00_1_2_CE_2CE_sort_woDup_filt.bam $myBamPath/NIOO_A00_1_3_CE_2CE_sort_woDup_filt.bam \
$myBamPath/NIOO_A00_1_4_CE_2CE_sort_woDup_filt.bam $myBamPath/NIOO_A00_1_5_CE_2CE_sort_woDup_filt.bam \
$myBamPath/NIOO_A00_15_1_CE_2CE_sort_woDup_filt.bam $myBamPath/NIOO_A00_15_2_CE_2CE_sort_woDup_filt.bam \
$myBamPath/NIOO_A00_15_3_CE_2CE_sort_woDup_filt.bam $myBamPath/NIOO_A00_15_4_CE_2CE_sort_woDup_filt.bam \
$myBamPath/NIOO_A00_15_5_CE_2CE_sort_woDup_filt.bam $myBamPath/NIOO_bb_1_1_CE_2CE_sort_woDup_filt.bam \
$myBamPath/NIOO_bb_1_3_CE_2CE_sort_woDup_filt.bam $myBamPath/NIOO_bb_1_4_CE_2CE_sort_woDup_filt.bam \
$myBamPath/NIOO_bb_15_1_CE_2CE_sort_woDup_filt.bam $myBamPath/NIOO_bb_15_3_CE_2CE_sort_woDup_filt.bam \
$myBamPath/NIOO_bb_15_4_CE_2CE_sort_woDup_filt.bam $myBamPath/NIOO_M00_1_1_CE_2CE_sort_woDup_filt.bam \
$myBamPath/NIOO_M00_1_3_CE_2CE_sort_woDup_filt.bam $myBamPath/NIOO_M00_1_4_CE_2CE_sort_woDup_filt.bam \
$myBamPath/NIOO_M00_1_5_CE_2CE_sort_woDup_filt.bam $myBamPath/NIOO_M00_15_1_CE_2CE_sort_woDup_filt.bam \
$myBamPath/NIOO_M00_15_3_CE_2CE_sort_woDup_filt.bam $myBamPath/NIOO_M00_15_4_CE_2CE_sort_woDup_filt.bam \
$myBamPath/NIOO_M00_15_5_CE_2CE_sort_woDup_filt.bam $myBamPath/RUG_bb_1_1_CE_2CE_sort_woDup_filt.bam \
$myBamPath/RUG_bb_1_2_CE_2CE_sort_woDup_filt.bam $myBamPath/RUG_bb_1_4_CE_2CE_sort_woDup_filt.bam \
$myBamPath/RUG_bb_1_5_CE_2CE_sort_woDup_filt.bam $myBamPath/RUG_bb_15_1_CE_2CE_sort_woDup_filt.bam \
$myBamPath/RUG_bb_15_2_CE_2CE_sort_woDup_filt.bam $myBamPath/RUG_bb_15_3_CE_2CE_sort_woDup_filt.bam \
$myBamPath/RUG_bb_15_4_CE_2CE_sort_woDup_filt.bam $myBamPath/RUG_bb_15_5_CE_2CE_sort_woDup_filt.bam \
$myBamPath/UVA_anc_0_1_CE_2CE_sort_woDup_filt.bam $myBamPath/UVA_anc_0_2_CE_2CE_sort_woDup_filt.bam \
$myBamPath/UVA_anc_0_3_CE_2CE_sort_woDup_filt.bam $myBamPath/UVA_bb_0_1_CE_2CE_sort_woDup_filt.bam \
$myBamPath/VU_bb_0_1_CE_2CE_sort_woDup_filt.bam $myBamPath/VU_bb_0_2_CE_2CE_sort_woDup_filt.bam \
$myBamPath/VU_bb_0_3_CE_2CE_sort_woDup_filt.bam $myBamPath/VU_bb_0_4_CE_2CE_sort_woDup_filt.bam \
$myBamPath/VU_bb_0_5_CE_2CE_sort_woDup_filt.bam $myBamPath/VU_bb_1_1_CE_2CE_sort_woDup_filt.bam \
$myBamPath/VU_bb_1_2_CE_2CE_sort_woDup_filt.bam $myBamPath/VU_bb_1_3_CE_2CE_sort_woDup_filt.bam \
$myBamPath/VU_bb_1_4_CE_2CE_sort_woDup_filt.bam $myBamPath/VU_bb_1_5_CE_2CE_sort_woDup_filt.bam \
$myBamPath/VU_bb_15_1_CE_2CE_sort_woDup_filt.bam $myBamPath/VU_bb_15_2_CE_2CE_sort_woDup_filt.bam \
$myBamPath/VU_bb_15_3_CE_2CE_sort_woDup_filt.bam $myBamPath/VU_bb_15_4_CE_2CE_sort_woDup_filt.bam \
$myBamPath/VU_bb_15_5_CE_2CE_sort_woDup_filt.bam $myBamPath/VU_bn50_0_1_CE_2CE_sort_woDup_filt.bam \
$myBamPath/VU_bn50_0_2_CE_2CE_sort_woDup_filt.bam $myBamPath/VU_bn50_0_3_CE_2CE_sort_woDup_filt.bam \
$myBamPath/VU_bn50_0_4_CE_2CE_sort_woDup_filt.bam $myBamPath/VU_bn50_0_5_CE_2CE_sort_woDup_filt.bam \
$myBamPath/VU_bn50_15_1_CE_2CE_sort_woDup_filt.bam $myBamPath/VU_bn50_15_2_CE_2CE_sort_woDup_filt.bam \
$myBamPath/VU_bn50_15_3_CE_2CE_sort_woDup_filt.bam $myBamPath/VU_bn50_15_4_CE_2CE_sort_woDup_filt.bam \
$myBamPath/VU_bn50_15_5_CE_2CE_sort_woDup_filt.bam $myBamPath/VU_bn5_0_1_CE_2CE_sort_woDup_filt.bam \
$myBamPath/VU_bn5_0_2_CE_2CE_sort_woDup_filt.bam $myBamPath/VU_bn5_0_3_CE_2CE_sort_woDup_filt.bam \
$myBamPath/VU_bn5_0_4_CE_2CE_sort_woDup_filt.bam $myBamPath/VU_bn5_0_5_CE_2CE_sort_woDup_filt.bam \
$myBamPath/VU_bn5_15_1_CE_2CE_sort_woDup_filt.bam $myBamPath/VU_bn5_15_2_CE_2CE_sort_woDup_filt.bam \
$myBamPath/VU_bn5_15_3_CE_2CE_sort_woDup_filt.bam $myBamPath/VU_bn5_15_4_CE_2CE_sort_woDup_filt.bam \
$myBamPath/VU_bn5_15_5_CE_2CE_sort_woDup_filt.bam $myBamPath/WUR_bb_1_1_CE_2CE_sort_woDup_filt.bam \
$myBamPath/WUR_bb_1_2_CE_2CE_sort_woDup_filt.bam $myBamPath/WUR_bb_1_3_CE_2CE_sort_woDup_filt.bam \
$myBamPath/WUR_bb_15_1_CE_2CE_sort_woDup_filt.bam $myBamPath/WUR_bb_15_2_CE_2CE_sort_woDup_filt.bam \
$myBamPath/WUR_bb_15_3_CE_2CE_sort_woDup_filt.bam $myBamPath/WUR_bleach_15_1_CE_2CE_sort_woDup_filt.bam \
$myBamPath/WUR_bleach_15_2_CE_2CE_sort_woDup_filt.bam"


#2b. write the BAM list to a file (one path per line); this order = sample order in mpileup and sync
BamListFile=$myOutPath/$IDnameOut"_bamlist.txt"
printf '%s\n' $BamList > $BamListFile

#2c. write which columns belong to which sample
#   mpileup: col 1-3 = chromosome, position, ref; then 3 columns per sample (depth, bases, qualities)
#   sync:    col 1-3 = chromosome, position, ref; then 1 column per sample (A:T:C:G:N:del counts)
awk '{
    n = split($0, p, "/"); s = p[n]
    sub(/_CE_2CE_sort_woDup_filt\.bam$/, "", s)
    c = 4 + (NR - 1) * 3
    print s, "1,2,3," c "," c+1 "," c+2
}' $BamListFile > $myOutPath/$IDnameOut"_mpileup_COLUMNS.txt"

awk '{
    n = split($0, p, "/"); s = p[n]
    sub(/_CE_2CE_sort_woDup_filt\.bam$/, "", s)
    print s, "1,2,3," 3 + NR
}' $BamListFile > $myOutPath/$IDnameOut"_sync_COLUMNS.txt"

#2d. run samtools mpileup to actually make the mpileup file
#   -B   : no BAQ (indel artefacts are handled by the indel masking in step 4)
#   -q 20: only reads with mapping quality >= 20
#   -Q 0 : keep all bases here; mpileup2sync filters base quality (--min-qual 20)
#   -d 0 : no maximum depth
samtools mpileup -B -q 20 -Q 0 -d 0 \
    -f $myIdxPath/$ref_index".fasta" \
    -b $BamListFile \
    -o $myOutPath/$IDnameOut".mpileup"

echo "Finished with the pileup, starting the sync"

#3. do the sync
java -ea -Xmx150g -jar $myPopPath/mpileup2sync.jar \
    --input $myOutPath/$IDnameOut".mpileup" \
    --output $myOutPath/$IDnameOut".mpileup.sync" \
    --fastq-type sanger \
    --min-qual 20 \
    --threads 4
#
echo "Finished the sync, starting the indel filtering"

#4. PoPoolation2 indel filtering
#4a. find indels in the mpileup and write the regions around them (+/- 5 bp) to a gtf
#    --min-count 10: an indel must be seen in at least 10 reads (all samples together)
perl $myPopPath/indel_filtering/identify-indel-regions.pl \
    --input $myOutPath/$IDnameOut".mpileup" \
    --output $myOutPath/$IDnameOut"_mc10_indelRegions.gtf" \
    --indel-window 5 \
    --min-count 10 # because it looks across all samples, increase this from 2 to 10 (I tested this)

echo "Finished the gtf indel region search"

#4b. remove these regions from the sync file
perl $myPopPath/indel_filtering/filter-sync-by-gtf.pl \
    --input $myOutPath/$IDnameOut".mpileup.sync" \
    --gtf $myOutPath/$IDnameOut"_mc10_indelRegions.gtf" \
    --output $myOutPath/$IDnameOut"_mc10_indelFilt.sync"

echo "Finished the indel filtering"

## ## ## ## don't copy pileup because it is so large
## also get the info files to the home node:
cp $BamListFile $myPileInfoPath
cp $myOutPath/$IDnameOut"_mpileup_COLUMNS.txt" $myPileInfoPath
cp $myOutPath/$IDnameOut"_sync_COLUMNS.txt" $myPileInfoPath
cp $myOutPath/$IDnameOut"_indelRegions.gtf" $myPileInfoPath
cp $myOutPath/$IDnameOut"_mc10_indelRegions.gtf" $myPileInfoPath
cp $myOutPath/$IDnameOut"__mc10_indelFilt.sync" $myPileInfoPath

echo "All done!"
