#!/bin/bash

usage()
{
cat << EOF
usage: $0 options

Map metagenomic reads against a custom-made BWA reference
and output statistics to infer genome prevalence and abundance.

OPTIONS:
   -t      Number of threads [REQUIRED]
   -i      Input first or only read (.fastq or .fastq.gz format) [REQUIRED]
   -n      Input reverse read (.fastq or fastq.gz [REQUIRED]
   -r      Reference database (.fa or .fasta) [REQUIRED]
   -o      Output files prefix (include path) [REQUIRED]
   -c      Whether entries in ref database are "contigs" or "complete" genomes [REQUIRED]
EOF
}

# variables
threads=
ref=
reads=
reads2=
outprefix=
mode=

while getopts “t:m:i:n:r:o:c:” OPTION
do
     case ${OPTION} in
         t)
             threads=${OPTARG}
             ;;
         i)
             reads=${OPTARG}
             ;;
         n)
             reads2=${OPTARG}
             ;;
         r)
             ref=${OPTARG}
             ;;
         o)
             outprefix=${OPTARG}
             ;;
         c)
             mode=${OPTARG}
             ;;
         ?)
             usage
             exit
             ;;
     esac
done

# check arguments
if [[ -z ${threads} ]] || [[ -z ${reads} ]] || [[ -z ${ref} ]] || [[ -z ${outprefix} ]] || [[ -z ${mode} ]]
then
     echo "ERROR : Please supply correct arguments"
     usage
     exit 1
fi


timestamp() {
  date +"%H:%M:%S"
}

depth="100000 200000 300000 400000 500000 600000 700000 800000 900000 1000000"

readname=$(basename ${outprefix})
#tmp="tmp/${readname}-tmp"
refix=$(basename ${ref%%.fa*})
if [ ${threads} -eq 1 ]
then
    threads_sam=1
else
    threads_sam=$((${threads}-1))
fi

# initial mapping and sorting
echo "$(timestamp) [ map2ref pipeline ] Running BWA ..."
rm -f ${outprefix}_${refix}*bam*
minimap2 -ax sr -t ${threads} ${ref} ${reads} ${reads2} | samtools view -@ ${threads_sam} -F 256 -uS - | samtools sort -@ ${threads_sam} - -o ${outprefix}_${refix}_raw.bam
samtools index -@ ${threads_sam} ${outprefix}_${refix}_raw.bam
tools/bam_ani-filter.py ${outprefix}_${refix}_raw.bam 90 60 | samtools view -u - -o ${outprefix}_${refix}_sorted.bam

# extract unique counts
echo "$(timestamp) [ map2ref pipeline ] Extracting unique counts ..."
samtools view -@ ${threads_sam} -q 1 -f 2 -u ${outprefix}_${refix}_sorted.bam -o ${outprefix}_${refix}_unique_sorted.bam
samtools index -@ ${threads_sam} ${outprefix}_${refix}_unique_sorted.bam

# parse unique count output
echo "$(timestamp) [ map2ref pipeline ] Parsing results ..."
samtools idxstats ${outprefix}_${refix}_unique_sorted.bam > ${outprefix}_${refix}_unique_depth.tab
samtools depth ${outprefix}_${refix}_unique_sorted.bam > ${outprefix}_${refix}_unique_depth-pos.tab
tools/parse_bwa-depth.py ${outprefix}_${refix}_unique_depth.tab ${outprefix}_${refix}_unique_depth-pos.tab ${mode} _${refix} > ${outprefix}_${refix}_unique.tab

# parse total count output
samtools index -@ ${threads_sam} ${outprefix}_${refix}_sorted.bam
samtools idxstats ${outprefix}_${refix}_sorted.bam > ${outprefix}_${refix}_depth.tab
samtools depth ${outprefix}_${refix}_sorted.bam > ${outprefix}_${refix}_depth-pos.tab
tools/parse_bwa-depth.py ${outprefix}_${refix}_depth.tab ${outprefix}_${refix}_depth-pos.tab ${mode} _${refix} > ${outprefix}_${refix}_total.tab

#Make Rarefaction
for depth in $depth; do
    bam_sorted="${outprefix}_${refix}_sorted.bam"

if [ ! -f "$bam_sorted" ]; then
    echo "❌ Input BAM not found: $bam_sorted"
    exit 1
fi

total_reads=$(samtools view -c "$bam_sorted")

    echo "🔹 Processing depth: $depth"
    total_reads=$(samtools view -c "$bam_sorted")

    if [ "$total_reads" -lt "$depth" ]; then
        echo "⚠️ Not enough reads ($total_reads < $depth), creating dummy file"
        bash tools/make_dummy_tab.sh \
            "${outprefix}_${refix}_total.tab" \
            "${outprefix}_${refix}_${depth}.tab"
        continue  # Skip to next depth
    fi

    echo "✅ Subsampling to $depth reads..."
    # Subsample reads
    {
        samtools view -H "$bam_sorted"
        samtools view "$bam_sorted" | shuf | head -n $depth
    } | samtools view -bS - > "${outprefix}_${refix}_${depth}_unsorted.bam"

    # Sort by position
    samtools sort -@ "$threads_sam" -o "${outprefix}_${refix}_${depth}_sorted.bam" \
        "${outprefix}_${refix}_${depth}_unsorted.bam"
    rm "${outprefix}_${refix}_${depth}_unsorted.bam"

    # Index and compute depth
    samtools index -@ "$threads_sam" "${outprefix}_${refix}_${depth}_sorted.bam"
    samtools idxstats "${outprefix}_${refix}_${depth}_sorted.bam" > "${outprefix}_${refix}_${depth}_depth.tab"
    samtools depth "${outprefix}_${refix}_${depth}_sorted.bam" > "${outprefix}_${refix}_${depth}_depth-pos.tab"

    # Parse with Python script
    tools/parse_bwa-depth.py \
        "${outprefix}_${refix}_${depth}_depth.tab" \
        "${outprefix}_${refix}_${depth}_depth-pos.tab" \
        "$mode" "_${refix}" > "${outprefix}_${refix}_${depth}.tab"

    echo "✅ Depth $depth done!"

    #Clean the tmp files 
    rm ${outprefix}_${refix}_${depth}_depth.tab
    rm ${outprefix}_${refix}_${depth}_depth-pos.tab
    rm ${outprefix}_${refix}_${depth}_sorted.bam
    rm ${outprefix}_${refix}_${depth}_sorted.bam.bai

done

# clean tmp files
echo "$(timestamp) [ map2ref pipeline ] Cleaning tmp files ..."
rm -rf ${outprefix}_${refix}_unique_sorted.ba* ${outprefix}_${refix}_unique_depth*
rm -rf ${outprefix}_${refix}_raw.ba* ${outprefix}_${refix}_unsorted.bam ${outprefix}_${refix}_sorted.ba* ${outprefix}_${refix}_depth*
#rm -rf ${tmp}*.mpi
