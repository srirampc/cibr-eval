
#!/bin/bash
#PBS -N stringtie_run
#PBS -l walltime=12:00:00
#PBS -l nodes=1:ppn=28
#PBS -q swarm 
#PBS -j oe

#x=$1
x=${SRR_NAME}
DATA_DIR=~/data2/scratch/

# mkdir -p ${DATA_DIR}/${x}/stringtie/hisat2
# 
# echo /usr/bin/time -v stringtie ${DATA_DIR}/${x}/hisat2/${x}.srt.bam \
# 	-G /nv/hswarm1/schockalingam6/data2/CIBR/data/ref/TAIR10_r47.gtf \
# 	-e -B -o ${DATA_DIR}/${x}/stringtie/hisat2/assemble.gtf
# 
# /usr/bin/time -v stringtie ${DATA_DIR}/${x}/hisat2/${x}.srt.bam \
# 	-G /nv/hswarm1/schockalingam6/data2/CIBR/data/ref/TAIR10_r47.gtf \
# 	-e -B -o ${DATA_DIR}/${x}/stringtie/hisat2/assemble.gtf
# 
# 
# echo /usr/bin/time -v stringtie ${DATA_DIR}/${x}/trimg/${x}.srt.bam \
# 	-G /nv/hswarm1/schockalingam6/data2/CIBR/data/ref/TAIR10_r47.gtf \
# 	-e -B -o ${DATA_DIR}/${x}/stringtie/trimg/assemble.gtf
# 
# /usr/bin/time -v stringtie ${DATA_DIR}/${x}/trimg/${x}.srt.bam \
# 	-G /nv/hswarm1/schockalingam6/data2/CIBR/data/ref/TAIR10_r47.gtf \
# 	-e -B -o ${DATA_DIR}/${x}/stringtie/trimg/assemble.gtf

mkdir -p ${DATA_DIR}/${x}/stringtie/trimg2

echo /usr/bin/time -v stringtie ${DATA_DIR}/${x}/trimg2/${x}.srt.bam \
 	-G /nv/hswarm1/schockalingam6/data2/CIBR/data/ref/TAIR10_r47.gtf \
 	-e -B -o ${DATA_DIR}/${x}/stringtie/trimg2/assemble.gtf
 
/usr/bin/time -v stringtie ${DATA_DIR}/${x}/trimg2/${x}.srt.bam \
 	-G /nv/hswarm1/schockalingam6/data2/CIBR/data/ref/TAIR10_r47.gtf \
 	-e -B -o ${DATA_DIR}/${x}/stringtie/trimg2/assemble.gtf
