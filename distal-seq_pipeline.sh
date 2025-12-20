#!/bin/bash

BASE_DIR=$(pwd)
R1="${BASE_DIR}/$1"
R2="${BASE_DIR}/$2"
NAME=$3
ARM1=$4
ARM2=$5
CUTOFF=$6  #5 #number of blund end reads used as threshold for raw data
FILTERCUTOFF=$7  #15 #Disco score cutoff to define high confidence hits in the processed filtered output
BOWTIETHREADS=$8
SAMTOOLSTHREADS=$9
FORCEBLENDER=${10} #Re-run blender even if output files exist (1) or do not run blender if output files exist (0)
FIGUREONLY=${11} #Re-run figure generation if forceblender is 0 and figureonly is 1
MODE=${12} #substitution or mismatches
WINDOW=${13} #search window for arms around cut site
BOWTIE_REF=${14} #"/mnt/data/genomes/Homo_sapiens/UCSC/hg38/Sequence/Bowtie2Index/genome"
FASTA_REF=${15} #"/mnt/data/genomes/Homo_sapiens/UCSC/hg38/Sequence/WholeGenomeFasta/genome.fa"

#create folders
[ ! -d ${NAME} ] && mkdir -p ${NAME}
cd ${NAME}

[ ! -d fastq ] && mkdir -p fastq
[ ! -d alignments ] && mkdir -p alignments
[ ! -d alignments_stats ] && mkdir -p alignments_stats
[ ! -d blender ] && mkdir -p blender
[ ! -d macs3 ] && mkdir -p macs3

#link fastqs
[ ! -f fastq/${NAME}_R1.fastq.gz ] && ln -s -f ${R1} fastq/${NAME}_R1.fastq.gz
[ ! -f fastq/${NAME}_R2.fastq.gz ] && ln -s -f ${R2} fastq/${NAME}_R2.fastq.gz

#align reads and mark and mark duplicates
if [ ! -f alignments/${NAME}.bam ]; then
	bowtie2 -p ${BOWTIETHREADS} -x ${BOWTIE_REF} -1 fastq/${NAME}_R1.fastq.gz -2 fastq/${NAME}_R2.fastq.gz | samtools collate -@ ${SAMTOOLSTHREADS} -O -u - | samtools fixmate -@ ${SAMTOOLSTHREADS} -m -u - - | samtools sort -@ ${SAMTOOLSTHREADS} -u - | samtools markdup -@ ${SAMTOOLSTHREADS} -S -d 2500 - alignments/${NAME}.bam
	samtools index alignments/${NAME}.bam
fi

#bamstats
[ ! -f alignments_stats/${NAME}.stats.txt ] && samtools stats alignments/${NAME}.bam > alignments_stats/${NAME}.stats.txt
[ ! -f alignments_stats/${NAME}.stats.html ] && plot-bamstats -p alignments_stats/${NAME}.stats alignments_stats/${NAME}.stats.txt

#run macs3
if [ ! -f macs3/${NAME}_macs_peaks_filtered.narrowPeak ]; then
	macs3 callpeak -t alignments/${NAME}.bam -f BAM -g hs --outdir macs3 -n ${NAME}_macs -B -q 0.01
	Rscript ${BASE_DIR}/src/filter_bl_piped.R -i macs3/${NAME}_macs_peaks.narrowPeak -o macs3/${NAME}_macs_peaks_filtered.narrowPeak
fi

#run pamless TALEN version of blender without indels
[ ! -f blender/${NAME}}_w${WINDOW}_c${CUTOFF}_${MODE}.txt ] || [ ${FORCEBLENDER} ] && perl ${BASE_DIR}/src/blender_talen.pl -arm1=${ARM1} -arm2=${ARM2} -c=${CUTOFF} -mmScoring=${MODE} -w=${WINDOW} ${FASTA_REF} alignments/${NAME}.bam > blender/${NAME}_w${WINDOW}_c${CUTOFF}_${MODE}.txt

#summarize results excluding indel annotation
[ ! -f blender/${NAME}_w${WINDOW}_c${CUTOFF}_${MODE}_clustered_macs_filtered.txt ] || [ ${FORCEBLENDER} ] && Rscript ${BASE_DIR}/src/summarize_hits.R -i blender/${NAME}_w${WINDOW}_c${CUTOFF}_${MODE}.txt -f blender -d ${MODE} -m macs3/${NAME}_macs_peaks_filtered.narrowPeak -n ${NAME} -o w${WINDOW}_c${CUTOFF}_${MODE}_clustered

#create result figure
[ ! -f blender/${NAME}_w${WINDOW}_c${CUTOFF}_${MODE}_clustered_macs_filtered.txt_LR.svg ] || [ ${FORCEBLENDER} ] || [ ${FIGUREONLY} ] && for i in LR L R; do python3 ${BASE_DIR}/src/draw_hits.py blender/${NAME}_w${WINDOW}_c${CUTOFF}_${MODE}_clustered_macs_filtered_processed.txt blender/${NAME}_w${WINDOW}_c${CUTOFF}_${MODE}_clustered_macs_filtered_processed_${i} ${ARM1} ${ARM2} ${i} ${MODE}; done

cd ${PWD}

exit 0

