#!/bin/bash

set -euo pipefail

usage()
{
cat << EOF
usage: $0 options

Map metagenomic reads against a custom-made reference
and extract unmapped reads.

OPTIONS:
   -t      Number of threads [REQUIRED]
   -i      Input forward read (.fastq or .fastq.gz) [REQUIRED]
   -n      Input reverse read (.fastq or .fastq.gz) [REQUIRED]
   -r      Reference database (.fa or .mmi) [REQUIRED]
   -o      Output prefix (include path) [REQUIRED]
   -c      Database type: "contigs" or "complete" [REQUIRED]
   -f 	   Refname lol
EOF
}

# variables
threads=""
ref=""
reads=""
reads2=""
outprefix=""
mode=""

while getopts "t:i:n:r:o:c:f:" OPTION
do
     case ${OPTION} in
         t) threads=${OPTARG} ;;
         i) reads=${OPTARG} ;;
         n) reads2=${OPTARG} ;;
         r) ref=${OPTARG} ;;
         o) outprefix=${OPTARG} ;;
         c) mode=${OPTARG} ;;
	 f) refname=${OPTARG} ;;
         ?) usage; exit 1 ;;
     esac
done

# check arguments
if [[ -z ${threads} || -z ${reads} || -z ${reads2} || -z ${ref} || -z ${outprefix} || -z ${mode} ]]; then
     echo "ERROR: Missing required arguments"
     usage
     exit 1
fi

timestamp() {
  date +"%H:%M:%S"
}

readname=$(basename "${outprefix}")
refix=${refname}

if [ "${threads}" -eq 1 ]; then
    threads_sam=1
else
    threads_sam=$((threads - 1))
fi

# =========================================================
# STEP 1: Mapping
# =========================================================
echo "$(timestamp) [ map2ref ] Running minimap2..."

rm -f ${outprefix}_${refix}*bam*

minimap2 -ax sr -t ${threads} ${ref} ${reads} ${reads2} \
| samtools view -@ ${threads_sam} -f 12 -F 256 -u \
| samtools sort -@ ${threads_sam} -o ${outprefix}_${refix}_unmapped.bam

samtools index -@ ${threads_sam} ${outprefix}_${refix}_unmapped.bam

# =========================================================
# DEBUG: Check reads
# =========================================================
echo "$(timestamp) [ DEBUG ] Unmapped read pairs:"
samtools view -c ${outprefix}_${refix}_unmapped.bam || true

# =========================================================
# STEP 2: BAM → FASTQ (KEEP EVERYTHING)
# =========================================================
echo "$(timestamp) [ map2ref ] Converting BAM to FASTQ..."

samtools fastq \
-1 >(gzip > ${outprefix}_${refix}_R1.fastq.gz) \
-2 >(gzip > ${outprefix}_${refix}_R2.fastq.gz) \
-0 >(gzip > ${outprefix}_${refix}_unpaired.fastq.gz) \
-s >(gzip > ${outprefix}_${refix}_singletons.fastq.gz) \
-n \
${outprefix}_${refix}_unmapped.bam

# =========================================================
# FINAL CHECK
# =========================================================
echo "$(timestamp) [ DEBUG ] Output FASTQs:"
ls -lh ${outprefix}_${refix}_*.fastq.gz || true

# =========================================================
# CLEANUP (disabled for now)
# =========================================================
echo "$(timestamp) [ map2ref ] Skipping cleanup (debug mode)..."

# Uncomment later if needed:
rm -f ${outprefix}_${refix}_unmapped.ba*
