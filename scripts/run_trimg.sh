#!/bin/bash
#PBS -N trimg_run
#PBS -l walltime=12:00:00
#PBS -l nodes=1:ppn=28
#PBS -q swarm 
#PBS -j oe

module load fastqc
module load trim_galore
. ~/init_conda


x=${SRR_NAME}
REF_DIR=~/data2/CIBR/data/ref/
DATA_DIR=~/data2/scratch/

echo /usr/bin/time -v trim_galore -q 20 --fastqc --illumina --gzip --length 30 \
	--path_to_cutadapt ~/.local/bin/cutadapt \
	--trim-n -o ${DATA_DIR}/${x}/trimg2 --paired \
	${DATA_DIR}/${x}/${x}_1.fastq.gz ${DATA_DIR}/${x}/${x}_2.fastq.gz

mkdir -p ${DATA_DIR}/${x}/trimg2

/usr/bin/time -v trim_galore -q 20 --fastqc --illumina --gzip --length 30 \
	--path_to_cutadapt ~/.local/bin/cutadapt \
	--trim-n -o ${DATA_DIR}/${x}/trimg2 --paired \
	${DATA_DIR}/${x}/${x}_1.fastq.gz ${DATA_DIR}/${x}/${x}_2.fastq.gz
