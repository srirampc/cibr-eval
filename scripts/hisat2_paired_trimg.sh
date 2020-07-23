#!/bin/bash
#PBS -N hisat_trimg2
#PBS -l walltime=12:00:00
#PBS -l nodes=1:ppn=28
#PBS -q swarm 
#PBS -j oe


x=${SRR_NAME}
DATA_DIR=~/data2/scratch/
REF_DIR=~/data2/CIBR/data/ref/
SCRATCH_DIR=~/scratch/
IO_DIR=${DATA_DIR}/${x}/trimg2/

#/usr/bin/time -v hisat2 -x ${REF_DIR}/hisat2/TAIR10_r47 -U ${x}_1.fastq.gz \
#	-p 8 -t --new-summary -S ${SCRATCH_DIR}/${x}.sam 2>> ${IO_DIR}/hisat2_r1.log 
#
#/usr/bin/time -v samtools sort -@ 8 -o ${SCRATCH_DIR}/${x}.srt.bam \
#	${SCRATCH_DIR}/${x}.sam 2>>hisat2_r1.log 
#

#/usr/bin/time -v mv ${SCRATCH_DIR}/${x}.sam hisat2/     2>>hisat2_r1.log
#/usr/bin/time -v mv ${SCRATCH_DIR}/${x}.srt.bam hisat2/ 2>>hisat2_r1.log
#
echo  `pwd` $x $IO_DIR
echo /usr/bin/time -v hisat2 -x ${REF_DIR}/hisat2/TAIR10_r47 \
	-1 ${IO_DIR}/${x}_1_val_1.fq.gz \
	-2 ${IO_DIR}/${x}_2_val_2.fq.gz \
	--min-intronlen 30 --max-intronlen 6000 -p 12 \
	-t --new-summary 

echo /usr/bin/time -v samtools \
	sort -@ 8 -o ${SCRATCH_DIR}/${x}.srt.bam 

touch ${IO_DIR}/hisat2_r2.log

/usr/bin/time -v hisat2 -x ${REF_DIR}/hisat2/TAIR10_r47 \
	-1 ${IO_DIR}/${x}_1_val_1.fq.gz \
	-2 ${IO_DIR}/${x}_2_val_2.fq.gz \
	--min-intronlen 30 --max-intronlen 6000 -p 12 \
	-t --new-summary 2>>${IO_DIR}/hisat2_r2.log | /usr/bin/time -v samtools \
	sort -@ 8 -o ${SCRATCH_DIR}/${x}.srt.bam 2>>${IO_DIR}/hisat2_r2.log

/usr/bin/time -v mv ${SCRATCH_DIR}/${x}.srt.bam ${IO_DIR}/ 2>>${IO_DIR}/hisat2_r2.log
