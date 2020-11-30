import argparse
from mpi4py import MPI
import itertools
import subprocess
import os.path
import os
import sys
#from subprocess import Popen, PIPE

HISAT_INDEX   = "/nv/hswarm1/schockalingam6/data2/CIBR/data/ref/hisat2/TAIR10_r47"
STAR_INDEX    = "/nv/hswarm1/schockalingam6/data2/CIBR/data/ref/star/TAIR10_r47/"
SALMON_INDEX  = "/nv/hswarm1/schockalingam6/data2/CIBR/data/ref/athal_index"
GTF_FILE      = "/nv/hswarm1/schockalingam6/data2/CIBR/data/ref/TAIR10_r47.gtf"
VDB_SRA_DIR   = "/nv/hswarm1/schockalingam6/ncbi/sra/"
SCRATCH_DIR   = "/nv/hswarm1/schockalingam6/scratch/cibr/"
DEST_DIR      = "/nv/hswarm1/schockalingam6/data2/cibr/"

CUTADAPT_PATH = "/nv/hswarm1/schockalingam6/.local/bin/cutadapt" 
TRIMG_STATS_SCRIPT   = "/nv/hswarm1/schockalingam6/data2/CIBR/src/trim_stats.R"

MAX_ROUNDS    = 1
GROUP_SIZE    = 1
NUM_THREADS   = '16'
TIME_IT_FLAG  = True


FASTQ_DUMP_COMMAND_GZ  = "fastq-dump --gzip --split-files -I -O {} {}"
FASTQ_DUMP_COMMAND  = "fastq-dump --split-files -I -O {} {}"
TRIMG_COMMAND_GZ = "trim_galore -q 20 --fastqc --illumina \
        --gzip --length 30 \
	--path_to_cutadapt " + CUTADAPT_PATH + " \
	--trim-n -o {}  {}_1.fastq.gz  "
TRIMG_COMMAND = "trim_galore -q 20 --fastqc --illumina --length 30 \
	--path_to_cutadapt " + CUTADAPT_PATH + " \
	--trim-n -o {}  {}_1.fastq  "
TRIMG_COMMAND_PAIRS_GZ = "trim_galore -q 20 --fastqc --illumina \
        --gzip --length 30 \
	--path_to_cutadapt " + CUTADAPT_PATH + " \
	--trim-n -o {} --paired \
	{}_1.fastq.gz {}_2.fastq.gz "
TRIMG_COMMAND_PAIRS = "trim_galore -q 20 --fastqc --illumina --length 30 \
	--path_to_cutadapt " + CUTADAPT_PATH + " \
	--trim-n -o {} --paired  {}_1.fastq {}_2.fastq "
TRIMG_STATS_COMMAND_GZ = "Rscript " + TRIMG_STATS_SCRIPT + " \
        {} {}_1.fastq.gz {}_1.fastq.gz"
TRIMG_STATS_COMMAND = "Rscript " + TRIMG_STATS_SCRIPT + " \
        {} {}_1.fastq {}_1.fastq"
TRIMG_STATS_COMMAND_PAIRS_GZ = "Rscript " + TRIMG_STATS_SCRIPT + " \
        {} {}_1.fastq.gz {}_1.fastq.gz -r {}_2.fastq.gz -s {}_2.fastq.gz"
TRIMG_STATS_COMMAND_PAIRS = "Rscript " + TRIMG_STATS_SCRIPT + " \
        {} {}_1.fastq {}_1.fastq -r {}_2.fastq -s {}_2.fastq"
HISAT_COMMAND_GZ = "hisat2 -x " + HISAT_INDEX +  " \
    -U {}_1.fastq.gz \
    --min-intronlen 30 --max-intronlen 6000 \
    -p " + NUM_THREADS + " -t --new-summary \
    -S {}.sam"
HISAT_COMMAND = "hisat2 -x " + HISAT_INDEX +  " \
    -U {}_1.fastq --min-intronlen 30 --max-intronlen 6000 \
    -p " + NUM_THREADS + " -t --new-summary \
    -S {}.sam"
STAR_COMMAND_GZ  = "STAR --genomeDir " + STAR_INDEX + " \
    --readFilesIn {}_1.fastq.gz \
    --readFilesCommand gunzip -c \
    --runThreadN " + NUM_THREADS + " \
    --outSAMtype BAM SortedByCoordinate \
    --outFileNamePrefix {}"
STAR_COMMAND  = "STAR --genomeDir " + STAR_INDEX + " \
    --readFilesIn {}_1.fastq \
    --runThreadN " + NUM_THREADS + " \
    --outSAMtype BAM SortedByCoordinate \
    --outFileNamePrefix {}"
SAMTOOLS_COMMAND    = "samtools sort \
    -@ " + NUM_THREADS + " \
    -o {}.srt.bam {}.sam"
HISAT_COMMAND_PAIRS_GZ = "hisat2 -x " + HISAT_INDEX +  " \
    -1 {}_1.fastq.gz -2 {}_2.fastq.gz --min-intronlen 30 --max-intronlen 6000 \
    -p " + NUM_THREADS + " -t --new-summary -S {}.sam"
HISAT_COMMAND_PAIRS = "hisat2 -x " + HISAT_INDEX +  " \
    -1 {}_1.fastq -2 {}_2.fastq --min-intronlen 30 --max-intronlen 6000 \
    -p " + NUM_THREADS + " -t --new-summary -S {}.sam"
STAR_COMMAND_PAIRS_GZ = "STAR --genomeDir " + STAR_INDEX + " \
    --readFilesIn {}_1.fastq.gz {}_2.fastq.gz \
    --readFilesCommand gunzip -c \
    --runThreadN " + NUM_THREADS + " \
    --outSAMtype BAM SortedByCoordinate \
    --outFileNamePrefix {}"
STAR_COMMAND_PAIRS = "STAR --genomeDir " + STAR_INDEX + " \
    --readFilesIn {}_1.fastq {}_2.fastq --runThreadN " + NUM_THREADS + " \
    --outSAMtype BAM SortedByCoordinate --outFileNamePrefix {}"
STRINGTIE_COMMAND = "stringtie {}.bam -G " + GTF_FILE + " -e -B \
     -o {}/assemble.gtf"
CUFFQUANT_COMMMAD = "cuffquant " + GTF_FILE + " {}.bam -p " + NUM_THREADS + " \
    --no-update-check -v -q --library-type fr-firststrand -o {}"
SALMON_COMMAND_GZ = "salmon quant " + " -i " + SALMON_INDEX +  " -q -l A \
    -r {}_1.fastq.gz --validateMappings -o {} -p " + NUM_THREADS 
SALMON_COMMAND = "salmon quant " + " -i " + SALMON_INDEX +  " -q -l A \
    -r {}_1.fastq --validateMappings -o {} -p " + NUM_THREADS 
SALMON_COMMAND_PAIRS_GZ = "salmon quant " + " -i " + SALMON_INDEX +  " \
    -q -l A  -1 {}_1.fastq.gz -2 {}_2.fastq.gz \
    --validateMappings  -o {} -p " + NUM_THREADS
SALMON_COMMAND_PAIRS = "salmon quant " + " -i " + SALMON_INDEX +  " -q -l A \
    -1 {}_1.fastq -2 {}_2.fastq --validateMappings  -o {} -p " + NUM_THREADS

# from itertools
def grouper(iterable, n, fillvalue=None):
    "Collect data into fixed-length chunks or blocks"
    # grouper('ABCDEFG', 3, 'x') --> ABC DEF Gxx"
    args = [iter(iterable)] * n
    return itertools.zip_longest(*args, fillvalue=fillvalue)

def open_file(fx):
    try:
        rfx = open(fx, 'w')
    except:
        print("Failed to open ", fx)
        rfx = subprocess.PIPE
    return rfx

def close_file(fx):
    try:
        if fx.closed is False:
            fx.close()
    except:
        print("Failed to close ", fx, sys.exc_info()[0])
        pass

def start_process(cmd, sout=None, serr=None):
    if TIME_IT_FLAG:
        return subprocess.Popen(['/usr/bin/time', '-v'] + cmd, 
              stdout=sout,
              stderr=serr) 
    else:
        return subprocess.Popen(cmd, 
              stdout=sout,
              stderr=serr) 

def run_subproc_commands(cmd_list, sout_fnames=None, 
                         serr_fnames=None):
    # print(cmd_list, sout_fnames, serr_fnames)
    if sout_fnames is None:
        sout_buf = [subprocess.PIPE for _ in cmd_list]
    else:
        sout_buf = [open_file(fx) for fx in sout_fnames]
    if serr_fnames is None:
        serr_buf = [subprocess.PIPE for _ in cmd_list]
    elif sout_fnames is None: 
        serr_buf = [open_file(fx) for fx in serr_fnames]
    else:
        serr_buf = [sout_buf[ix] if fx == sout_fnames[ix] else open_file(fx)
                    for ix, fx in enumerate(serr_fnames)]
    proc_list = [start_process(cmd, sout, serr) 
                 for cmd, sout, serr in zip(cmd_list, sout_buf, serr_buf)]
    ret_code = [proc.wait() for proc in proc_list]
    if sout_fnames is not None:
        for sfx in sout_buf:
            close_file(sfx) 
    if serr_fnames is not None:
        for ix, sfx in enumerate(serr_buf):
            close_file(sfx) 
    return [str(x) for x in ret_code]

def run_flag_stat(bam_fnames, log_fnames):
    cmd_list = [["samtools", "flagstat", bfx] for bfx in bam_fnames]
    return run_subproc_commands(cmd_list, log_fnames, log_fnames)

def sra_path(srr_name):
    return VDB_SRA_DIR + "/" + srr_name + ".sra"

def scratch_path(srr_name, sub_dir=None, sub_fname=None):
    rpath = SCRATCH_DIR + "/" + srr_name
    if sub_dir is not None:
        rpath = rpath + "/" + sub_dir 
    if sub_fname is not None:
        rpath = rpath + "/" + sub_fname
    return rpath

def dest_path(srr_name, sub_dir=None, sub_fname=None):
    rpath = DEST_DIR + "/" + srr_name
    if sub_dir is not None:
        rpath = rpath + "/" + sub_dir 
    if sub_fname is not None:
        rpath = rpath + "/" + sub_fname
    return rpath

def make_scratch_dirs(srr_lx, suffix=None): 
    return run_subproc_commands(
        [['mkdir', '-p', scratch_path(srr_name, suffix)]
          for srr_name in srr_lx])

def make_dest_dirs(srr_lx, suffix=None): 
    return run_subproc_commands(
        [['mkdir', '-p', dest_path(srr_name, suffix)]
          for srr_name in srr_lx])

def remove_scratch_files(srr_lx, pattern, suffix=None): 
    cmd_lst = [['rm', '-rf', scratch_path(srr_name, suffix, pattern)]
                for srr_name in srr_lx]
    print(cmd_lst)
    return run_subproc_commands(cmd_lst)

def copy_dest_dir(srr_lx, file_suffix):
    return run_subproc_commands([
        ['cp', '-r', scratch_path(srr_name, file_suffix), dest_path(srr_name)]
          for srr_name in srr_lx])

def fastq_exists(srr_lx, paired_flag, gz_flag):
    fq1_suffix = "_1.fastq" if gz_flag is False else "_1.fastq.gz"
    fq2_suffix = "_2.fastq" if gz_flag is False else "_2.fastq.gz"
    srr_fn1 = [scratch_path(srr_name, ".",  srr_name + fq1_suffix) 
               for srr_name in srr_lx]
    srr_fn2 = [scratch_path(srr_name, ".",  srr_name + fq2_suffix) 
               for srr_name in srr_lx]
    srr_fl1 = [os.path.isfile(fx) for fx in srr_fn1]
    srr_fl2 = [os.path.isfile(fx) for fx in srr_fn2]
    if (paired_flag is False) and all(srr_fl1):
        return True
    if (paired_flag is True) and all(srr_fl1) and all(srr_fl2):
        return True
    return False


def download_fastq(srr_lx, paired_flag, force_flag, gz_flag=False):
    nround = 0
    retcodes = ['0' for _ in srr_lx]
    log_fnames = [scratch_path(srr_name, "log", "download_fastq.log") 
                    for srr_name in srr_lx]
    if force_flag is False:
        if fastq_exists(srr_lx, paired_flag, gz_flag) is True:
            return ['N' for _ in srr_lx]
    while nround < MAX_ROUNDS: 
        cmd_list = [FASTQ_DUMP_COMMAND.format(scratch_path(srr_name), 
                                              sra_path(srr_name)).split() 
                        for srr_name in srr_lx]
        print(cmd_list, log_fnames)
        retcodes = run_subproc_commands(cmd_list, log_fnames, log_fnames)
        # if max([int(x) for x in retcodes]) == 0:
        #    break
        if fastq_exists(srr_lx, paired_flag, gz_flag) is True:
            return retcodes
        nround += 1
    return retcodes

def run_hisat2_flagstat(srr_lx):
    log_fnames = [scratch_path(srr_name, "log", "hisat2_flagstat.log")
                  for srr_name in srr_lx]
    bam_fnames = [scratch_path(srr_name, "hisat2", srr_name + ".srt.bam")
                  for srr_name in srr_lx]
    run_flag_stat(bam_fnames, log_fnames)

def run_star_flagstat(srr_lx):
    log_fnames = [scratch_path(srr_name, "log", "star_flagstat.log")
                  for srr_name in srr_lx]
    bam_fnames = [scratch_path(srr_name, "star", "Aligned.sortedByCoord.out.bam")
                  for srr_name in srr_lx]
    run_flag_stat(bam_fnames, log_fnames)

def run_hisat2_flagstat_trimg(srr_lx):
    log_fnames = [scratch_path(srr_name, "trimg/log", "hisat2_flagstat.log")
                  for srr_name in srr_lx]
    bam_fnames = [scratch_path(srr_name, "trimg/hisat2", srr_name + ".srt.bam")
                  for srr_name in srr_lx]
    run_flag_stat(bam_fnames, log_fnames)

def run_star_flagstat_trimg(srr_lx):
    log_fnames = [scratch_path(srr_name, "trimg/log", "star_flagstat.log")
                  for srr_name in srr_lx]
    bam_fnames = [scratch_path(srr_name, "trimg/star", "Aligned.sortedByCoord.out.bam")
                  for srr_name in srr_lx]
    run_flag_stat(bam_fnames, log_fnames)

def run_trimg(srr_lx):
    make_scratch_dirs(srr_lx, "trimg")
    log_fnames = [scratch_path(srr_name, "log", "trimg_run.log")
                  for srr_name in srr_lx]
    cmd_list = [
        TRIMG_COMMAND.format(
            scratch_path(srr_name, "trimg"),
            scratch_path(srr_name, srr_name),
             ).split() for srr_name in srr_lx]
    ret_codes = run_subproc_commands(cmd_list, log_fnames, log_fnames)
    return ret_codes

def update_trimg_links(srr_lx,paired_flag,gz_flag=None):
    fastq1_suffix = "_1.fastq" if gz_flag is None else "_1.fastq.gz"
    fastq2_suffix = "_2.fastq" if gz_flag is None else "_2.fastq.gz"
    if paired_flag:
        valfq1_suffix = "_1_val_1.fq" if gz_flag is None else "_1_val_1.fq.gz"
        valfq2_suffix = "_2_val_2.fq" if gz_flag is None else "_2_val_2.fq.gz"
        cmd_list = [["ln", "-f", "-s",
            scratch_path(srr_name, "trimg", srr_name + valfq1_suffix),
            scratch_path(srr_name, "trimg", srr_name + fastq1_suffix)]
            for srr_name in srr_lx]
        ret_codes = run_subproc_commands(cmd_list)
        cmd_list = [["ln", "-f", "-s",
            scratch_path(srr_name, "trimg", srr_name + valfq2_suffix),
            scratch_path(srr_name, "trimg", srr_name + fastq2_suffix)]
            for srr_name in srr_lx]
        ret_codes2 = run_subproc_commands(cmd_list)
        return [x + ',' + y for x,y in zip(ret_codes, ret_codes2)]
    else:
        trimmed_fq_suffix = "_1_trimmed.fq" if gz_flag is None else "_1_trimmed.fq.gz"
        cmd_list = [["ln", "-f", "-s",
              scratch_path(srr_name, "trimg", srr_name + trimmed_fq_suffix),
              scratch_path(srr_name, "trimg", srr_name + fastq1_suffix)]
              for srr_name in srr_lx]
        ret_codes = run_subproc_commands(cmd_list)
        return ret_codes

def run_trimg_stats(srr_lx):
    log_fnames = [scratch_path(srr_name, "log", "trimg_stats_run.log")
                  for srr_name in srr_lx]
    cmd_list = [
        TRIMG_STATS_COMMAND.format( srr_name,
            scratch_path(srr_name, srr_name),
            scratch_path(srr_name, "trimg", srr_name)
             ).split() for srr_name in srr_lx]
    ret_codes = run_subproc_commands(cmd_list, log_fnames, log_fnames)
    return ret_codes

def run_trimg_stats_paired(srr_lx):
    log_fnames = [scratch_path(srr_name, "log", "trimg_stats_run.log")
                  for srr_name in srr_lx]
    cmd_list = [
        TRIMG_STATS_COMMAND_PAIRS.format( srr_name,
            scratch_path(srr_name, srr_name),
            scratch_path(srr_name, "trimg", srr_name),
            scratch_path(srr_name, srr_name),
            scratch_path(srr_name, "trimg", srr_name)
             ).split() for srr_name in srr_lx]
    ret_codes = run_subproc_commands(cmd_list, log_fnames, log_fnames)
    return ret_codes
            
def run_trimg_paired(srr_lx):
    make_scratch_dirs(srr_lx, "trimg")
    log_fnames = [scratch_path(srr_name, "log", "trimg_run.log")
                  for srr_name in srr_lx]
    cmd_list = [
        TRIMG_COMMAND_PAIRS.format(
            scratch_path(srr_name, "trimg"),
            scratch_path(srr_name, srr_name),
            scratch_path(srr_name, srr_name)
             ).split() for srr_name in srr_lx]
    ret_codes = run_subproc_commands(cmd_list, log_fnames, log_fnames)
    return ret_codes

def run_hisat2(srr_lx):
    make_scratch_dirs(srr_lx, "hisat2")
    log_fnames = [scratch_path(srr_name, "log", "hisat2_run.log")
                  for srr_name in srr_lx]
    cmd_list = [
        HISAT_COMMAND.format(
            scratch_path(srr_name, srr_name), 
            scratch_path(srr_name, "hisat2", srr_name) 
            ).split() for srr_name in srr_lx]
    ret_codes = run_subproc_commands(cmd_list, log_fnames, log_fnames)
    log_fnames = [scratch_path(srr_name, "log", "hisat2_samtools.log")
                  for srr_name in srr_lx]
    cmd_list = [
        SAMTOOLS_COMMAND.format(
            scratch_path(srr_name, "hisat2", srr_name),
            scratch_path(srr_name, "hisat2", srr_name)
        ).split() for srr_name in srr_lx ]
    ret_codes2 = run_subproc_commands(cmd_list, log_fnames, log_fnames) 
    run_hisat2_flagstat(srr_lx)
    return [x + ',' + y for x,y in zip(ret_codes, ret_codes2)]

def run_hisat2_trimg(srr_lx):
    make_scratch_dirs(srr_lx, "trimg/hisat2")
    log_fnames = [scratch_path(srr_name, "trimg/log", "hisat2_run.log")
                  for srr_name in srr_lx]
    cmd_list = [
        HISAT_COMMAND.format(
            scratch_path(srr_name, "trimg", srr_name), 
            scratch_path(srr_name, "trimg/hisat2", srr_name) 
            ).split() for srr_name in srr_lx]
    ret_codes = run_subproc_commands(cmd_list, log_fnames, log_fnames)
    log_fnames = [scratch_path(srr_name, "trimg/log", "hisat2_samtools.log")
                  for srr_name in srr_lx]
    cmd_list = [
        SAMTOOLS_COMMAND.format(
            scratch_path(srr_name, "trimg/hisat2", srr_name),
            scratch_path(srr_name, "trimg/hisat2", srr_name)
        ).split() for srr_name in srr_lx ]
    ret_codes2 = run_subproc_commands(cmd_list, log_fnames, log_fnames) 
    run_hisat2_flagstat_trimg(srr_lx)
    return [x + ',' + y for x,y in zip(ret_codes, ret_codes2)]

def run_star(srr_lx):
    make_scratch_dirs(srr_lx, "star")
    log_fnames = [scratch_path(srr_name, "log", "star_run.log") 
                  for srr_name in srr_lx]
    cmd_list = [
        STAR_COMMAND.format(
            scratch_path(srr_name, srr_name) ,
            scratch_path(srr_name, "star/") 
            ).split() for srr_name in srr_lx]
    ret_codes = run_subproc_commands(cmd_list, log_fnames, log_fnames)
    run_star_flagstat(srr_lx)
    return ret_codes

def run_star_trimg(srr_lx):
    make_scratch_dirs(srr_lx, "trimg/star")
    log_fnames = [scratch_path(srr_name, "trimg/log", "star_run.log") 
                  for srr_name in srr_lx]
    cmd_list = [
        STAR_COMMAND.format(
            scratch_path(srr_name, "trimg", srr_name),
            scratch_path(srr_name, "trimg", "star/") 
            ).split() for srr_name in srr_lx]
    ret_codes = run_subproc_commands(cmd_list, log_fnames, log_fnames)
    run_star_flagstat_trimg(srr_lx)
    return ret_codes

def run_hisat2_paired(srr_lx):
    make_scratch_dirs(srr_lx, "hisat2")
    log_fnames = [scratch_path(srr_name, "log", "hisat2_run.log")
                  for srr_name in srr_lx]
    cmd_list = [
        HISAT_COMMAND_PAIRS.format(
            scratch_path(srr_name, srr_name) ,
            scratch_path(srr_name, srr_name) ,
            scratch_path(srr_name, "hisat2", srr_name) 
            ).split() for srr_name in srr_lx]
    ret_codes = run_subproc_commands(cmd_list, log_fnames, log_fnames)
    log_fnames = [scratch_path(srr_name,  "log", "hisat2_samtools.log")
                  for srr_name in srr_lx]
    cmd_list = [
        SAMTOOLS_COMMAND.format(
            scratch_path(srr_name, "hisat2", srr_name),
            scratch_path(srr_name, "hisat2", srr_name)
        ).split() for srr_name in srr_lx ]
    ret_codes2 = run_subproc_commands(cmd_list, log_fnames, log_fnames)
    run_hisat2_flagstat(srr_lx)
    return [x + ',' + y for x,y in zip(ret_codes, ret_codes2)]


def run_hisat2_paired_trimg(srr_lx):
    make_scratch_dirs(srr_lx, "trimg/hisat2")
    log_fnames = [scratch_path(srr_name, "trimg/log", "hisat2_run.log")
                  for srr_name in srr_lx]
    cmd_list = [
        HISAT_COMMAND_PAIRS.format(
            scratch_path(srr_name, "trimg", srr_name) ,
            scratch_path(srr_name, "trimg", srr_name) ,
            scratch_path(srr_name, "trimg/hisat2", srr_name) 
            ).split() for srr_name in srr_lx]
    ret_codes = run_subproc_commands(cmd_list, log_fnames, log_fnames)
    log_fnames = [scratch_path(srr_name,  "trimg/log", "hisat2_samtools.log")
                  for srr_name in srr_lx]
    cmd_list = [
        SAMTOOLS_COMMAND.format(
            scratch_path(srr_name, "trimg/hisat2", srr_name),
            scratch_path(srr_name, "trimg/hisat2", srr_name)
        ).split() for srr_name in srr_lx ]
    ret_codes2 = run_subproc_commands(cmd_list, log_fnames, log_fnames)
    run_hisat2_flagstat_trimg(srr_lx)
    return [x + ',' + y for x,y in zip(ret_codes, ret_codes2)]

def run_star_paired(srr_lx):
    make_scratch_dirs(srr_lx, "star")
    log_fnames = [scratch_path(srr_name, "log", "star_run.log") 
                  for srr_name in srr_lx]
    cmd_list = [
        STAR_COMMAND_PAIRS.format(
            scratch_path(srr_name, srr_name) ,
            scratch_path(srr_name, srr_name) ,
            scratch_path(srr_name, "star/") 
            ).split() for srr_name in srr_lx]
    ret_codes = run_subproc_commands(cmd_list, log_fnames, log_fnames)
    run_star_flagstat(srr_lx)
    return ret_codes

def run_star_paired_trimg(srr_lx):
    make_scratch_dirs(srr_lx, "trimg/star")
    log_fnames = [scratch_path(srr_name, "trimg/log", "star_run.log") 
                  for srr_name in srr_lx]
    cmd_list = [
        STAR_COMMAND_PAIRS.format(
            scratch_path(srr_name, "trimg", srr_name) ,
            scratch_path(srr_name, "trimg", srr_name) ,
            scratch_path(srr_name, "trimg", "star/") 
            ).split() for srr_name in srr_lx]
    ret_codes = run_subproc_commands(cmd_list, log_fnames, log_fnames)
    run_star_flagstat_trimg(srr_lx)
    return ret_codes

def run_cufflinks_hisat2(srr_lx):
    make_scratch_dirs(srr_lx, "cufflinks/hisat2/")
    log_fnames = [scratch_path(srr_name, "log", "cuffquant_hisat2.log")  
                  for srr_name in srr_lx]
    cmd_list = [
        CUFFQUANT_COMMMAD.format(
            scratch_path(srr_name,  "hisat2",  srr_name + ".srt"),
            scratch_path(srr_name,  "cufflinks/hisat2/" )
        ).split() for srr_name in srr_lx]
    return run_subproc_commands(cmd_list, log_fnames, log_fnames)

def run_cufflinks_hisat2_trimg(srr_lx):
    make_scratch_dirs(srr_lx, "trimg/cufflinks/hisat2/")
    log_fnames = [scratch_path(srr_name, "trimg/log", "cuffquant_hisat2.log")  
                  for srr_name in srr_lx]
    cmd_list = [
        CUFFQUANT_COMMMAD.format(
            scratch_path(srr_name,  "trimg/hisat2",  srr_name + ".srt"),
            scratch_path(srr_name,  "trimg/cufflinks/hisat2/" )
        ).split() for srr_name in srr_lx]
    return run_subproc_commands(cmd_list, log_fnames, log_fnames)

def run_cufflinks_star(srr_lx):
    make_scratch_dirs(srr_lx, "cufflinks/star/")
    log_fnames = [scratch_path(srr_name, "log", "cuffquant_star.log")  
                  for srr_name in srr_lx]
    cmd_list = [
        CUFFQUANT_COMMMAD.format(
            scratch_path(srr_name,  "star", "Aligned.sortedByCoord.out"),
            scratch_path(srr_name,  "cufflinks/star/" )
        ).split() for srr_name in srr_lx]
    return run_subproc_commands(cmd_list, log_fnames, log_fnames)

def run_cufflinks_star_trimg(srr_lx):
    make_scratch_dirs(srr_lx, "trimg/cufflinks/star/")
    log_fnames = [scratch_path(srr_name, "trimg/log", "cuffquant_star.log")  
                  for srr_name in srr_lx]
    cmd_list = [
        CUFFQUANT_COMMMAD.format(
            scratch_path(srr_name,  "trimg/star", "Aligned.sortedByCoord.out"),
            scratch_path(srr_name,  "trimg/cufflinks/star/" )
        ).split() for srr_name in srr_lx]
    return run_subproc_commands(cmd_list, log_fnames, log_fnames)

def run_stringtie_hisat2(srr_lx):
    make_scratch_dirs(srr_lx, "stringtie/hisat2/")
    log_fnames = [scratch_path(srr_name, "log", "stringtie_hisat2.log")  
                  for srr_name in srr_lx]
    cmd_list = [
        STRINGTIE_COMMAND.format(
            scratch_path(srr_name,  "hisat2",  srr_name + ".srt"),
            scratch_path(srr_name,  "stringtie/hisat2/" )
        ).split() for srr_name in srr_lx]
    return run_subproc_commands(cmd_list, log_fnames, log_fnames)

def run_stringtie_hisat2_trimg(srr_lx):
    make_scratch_dirs(srr_lx, "trimg/stringtie/hisat2/")
    log_fnames = [scratch_path(srr_name, "trimg/log", "stringtie_hisat2.log")  
                  for srr_name in srr_lx]
    cmd_list = [
        STRINGTIE_COMMAND.format(
            scratch_path(srr_name,  "trimg/hisat2",  srr_name + ".srt"),
            scratch_path(srr_name,  "trimg/stringtie/hisat2/" )
        ).split() for srr_name in srr_lx]
    return run_subproc_commands(cmd_list, log_fnames, log_fnames)

def run_stringtie_star(srr_lx):
    make_scratch_dirs(srr_lx, "stringtie/star/")
    log_fnames = [scratch_path(srr_name, "log", "stringtie_star.log") 
                  for srr_name in srr_lx]
    cmd_list = [
        STRINGTIE_COMMAND.format(
            scratch_path(srr_name,  "star", "Aligned.sortedByCoord.out"),
            scratch_path(srr_name,  "stringtie/star/" )
        ).split() for srr_name in srr_lx]
    return run_subproc_commands(cmd_list, log_fnames, log_fnames)

def run_stringtie_star_trimg(srr_lx):
    make_scratch_dirs(srr_lx, "trimg/stringtie/star/")
    log_fnames = [scratch_path(srr_name, "trimg/log", "stringtie_star.log") 
                  for srr_name in srr_lx]
    cmd_list = [
        STRINGTIE_COMMAND.format(
            scratch_path(srr_name,  "trimg/star", "Aligned.sortedByCoord.out"),
            scratch_path(srr_name,  "trimg/stringtie/star/" )
        ).split() for srr_name in srr_lx]
    return run_subproc_commands(cmd_list, log_fnames, log_fnames)

def run_salmon(srr_lx):
    log_fnames = [scratch_path(srr_name, "log", "salmon_run.log") 
                  for srr_name in srr_lx]
    cmd_list = [
        SALMON_COMMAND.format(
            scratch_path(srr_name, srr_name),
            scratch_path(srr_name, "salmon/")
        ).split() for srr_name in srr_lx]
    return run_subproc_commands(cmd_list, log_fnames, log_fnames)

def run_salmon_trimg(srr_lx):
    log_fnames = [scratch_path(srr_name, "trimg/log", "salmon_run.log") 
                  for srr_name in srr_lx]
    cmd_list = [
        SALMON_COMMAND.format(
            scratch_path(srr_name, "trimg", srr_name),
            scratch_path(srr_name, "trimg", "salmon/")
        ).split() for srr_name in srr_lx]
    return run_subproc_commands(cmd_list, log_fnames, log_fnames)

def run_salmon_paired(srr_lx):
    make_scratch_dirs(srr_lx, "salmon/")
    log_fnames = [scratch_path(srr_name, "log", "salmon_run.log")
                  for srr_name in srr_lx]
    cmd_list = [
        SALMON_COMMAND_PAIRS.format(
            scratch_path(srr_name, srr_name),
            scratch_path(srr_name, srr_name),
            scratch_path(srr_name, "salmon/")
        ).split() for srr_name in srr_lx]
    return run_subproc_commands(cmd_list, log_fnames, log_fnames)

def run_salmon_paired_trimg(srr_lx):
    make_scratch_dirs(srr_lx, "trimg/salmon/")
    log_fnames = [scratch_path(srr_name, "trimg/log", "salmon_run.log")
                  for srr_name in srr_lx]
    cmd_list = [
        SALMON_COMMAND_PAIRS.format(
            scratch_path(srr_name, "trimg", srr_name),
            scratch_path(srr_name, "trimg", srr_name),
            scratch_path(srr_name, "trimg", "salmon/")
        ).split() for srr_name in srr_lx]
    return run_subproc_commands(cmd_list, log_fnames, log_fnames)

def copy_results(srr_lx):
    make_dest_dirs(srr_lx)
    r1 = copy_dest_dir(srr_lx, "/cufflinks/")
    r2 = copy_dest_dir(srr_lx, "/stringtie/")
    r3 = copy_dest_dir(srr_lx, "/salmon/")
    r4 = copy_dest_dir(srr_lx, "/log/")
    return [x + ',' + y + ',' + z for x,y,z in zip(r1, r2, r3)]

def copy_results_trimg(srr_lx):
    make_dest_dirs(srr_lx, "trimg")
    copy_dest_dir(srr_lx, "log/")
    r1 = copy_dest_dir(srr_lx, "trimg/cufflinks/")
    r2 = copy_dest_dir(srr_lx, "trimg/stringtie/")
    r3 = copy_dest_dir(srr_lx, "trimg/salmon/")
    r4 = copy_dest_dir(srr_lx, "trimg/log/")
    return [x + ',' + y + ',' + z for x,y,z in zip(r1, r2, r3)]

def delete_scratch(srr_lx, star_flag, trimg_flag, gz_flag=False):
    if gz_flag is True:
        r1 = remove_scratch_files(srr_lx, "*.fastq.gz")
    else:
        r1 = remove_scratch_files(srr_lx, "*.fastq")
    if trimg_flag is True:
        remove_scratch_files(srr_lx, "*.fastq", "trimg")
        r2 = remove_scratch_files(srr_lx, "*.bam", "trimg/hisat2")
    else:
        r2 = remove_scratch_files(srr_lx, "*.bam", "hisat2")
    if star_flag is True:
        if trimg_flag is True:
            r3 = remove_scratch_files(srr_lx, "*.bam", "trimg/star")
        else:
            r3 = remove_scratch_files(srr_lx, "*.bam", "star")
    else:
        r3 = ['X' for _ in srr_lx]
    r3 = remove_scratch_files(srr_lx, "", "")
    return [x + ',' + y + ',' + z for x,y,z in zip(r1, r2, r3)] 

def run_trimg_workflow(srr_lx, paired_flag, star_flag, rx):
    make_scratch_dirs(srr_lx, "trimg")
    make_scratch_dirs(srr_lx, "trimg/log")
    if paired_flag:
        rx += run_trimg_paired(srr_lx)
        run_trimg_stats_paired(srr_lx)
    else:
        rx += run_trimg(srr_lx)
        run_trimg_stats(srr_lx)
    update_trimg_links(srr_lx, paired_flag)
    if paired_flag:
        rx += run_salmon_paired_trimg(srr_lx)
    else:
        rx += run_salmon_trimg(srr_lx)
    if paired_flag:
        rx += run_hisat2_paired_trimg(srr_lx)
    else:
        rx += run_hisat2_trimg(srr_lx)
    rx += run_cufflinks_hisat2_trimg(srr_lx)
    rx += run_stringtie_hisat2_trimg(srr_lx)
    if star_flag:
        if paired_flag:
            rx += run_star_paired_trimg(srr_lx)
        else:
            rx += run_star_trimg(srr_lx)
        rx += run_cufflinks_star_trimg(srr_lx)
        rx += run_stringtie_star_trimg(srr_lx)
    rx += copy_results_trimg(srr_lx)
    return rx

def run_workflow(srr_lx, paired_flag, star_flag, rx):
    if paired_flag:
        rx += run_salmon_paired(srr_lx)
    else:
        rx += run_salmon(srr_lx)
    if paired_flag:
        rx += run_hisat2_paired(srr_lx)
    else:
        rx += run_hisat2(srr_lx)
    rx += run_cufflinks_hisat2(srr_lx)
    rx += run_stringtie_hisat2(srr_lx)
    if star_flag:
        if paired_flag:
            rx += run_star_paired(srr_lx)
        else:
            rx += run_star(srr_lx)
        rx += run_cufflinks_star(srr_lx)
        rx += run_stringtie_star(srr_lx)
    rx += copy_results(srr_lx)
    return rx

def run_gene_expr(srr_lx, paired_flag, trimg_flag,
                  star_flag, down_flag, force_flag):
    make_scratch_dirs(srr_lx)
    make_scratch_dirs(srr_lx, "log")
    rx = []
    if down_flag:
        rx += download_fastq(srr_lx, paired_flag, force_flag)
    if trimg_flag:
        rx = run_trimg_workflow(srr_lx, paired_flag, star_flag, rx) 
    else:
        rx = run_workflow(srr_lx, paired_flag, star_flag, rx) 
    rx += delete_scratch(srr_lx, star_flag, trimg_flag)
    srr_size = len(srr_lx)
    return [[srr_lx[ix]] + 
            list(itertools.islice(rx, ix, 
                    None, srr_size))
                for ix in range(srr_size)]

def run_trimg_stats_only_mpi(input_file, output_file, paired_flag):
    comm = MPI.COMM_WORLD
    rank = comm.Get_rank()
    size = comm.Get_size()
    if rank == 0:
        print(input_file, output_file, paired_flag)
    with open(input_file) as fx:
        srr_lines = [l.strip() for l in fx.readlines()]
    srr_list = list(itertools.islice(srr_lines, rank, None, size))
    grp_srr = [list(x) for x in grouper(srr_list, GROUP_SIZE)]
    ret_codes = ""
    for srr_lx in grp_srr:
        srr_lx = [x for x in srr_lx if x is not None]
        if paired_flag:
            r_codes = run_trimg_stats_paired(srr_lx)
        else:
            r_codes = run_trimg_stats(srr_lx)
        copy_dest_dir(srr_lx, "log/")
        ret_codes += "".join(["\t".join(rx) + "\n" for rx in r_codes])
    rx_all = comm.gather(ret_codes, root=0)
    if rank == 0:
        header = ['STATS']
        head_str = '\t'.join(header) + '\n'
        out_str = ''.join([''.join(x) for x in rx_all])
        print(head_str)
        print(out_str)
        with open(output_file, 'w') as ofx:
            ofx.write(head_str)
            ofx.write(out_str)

def run_mpi(input_file, output_file, paired_flag, trimg_flag, 
            run_star_flag, download_flag, force_flag):
    comm = MPI.COMM_WORLD
    rank = comm.Get_rank()
    size = comm.Get_size()
    if rank == 0:
        print("\n",
              "Input File    : ", input_file, "\n",
              "Output File   : ", output_file, "\n",
              "Paired Flag   : ", paired_flag, "\n", 
              "Trimg Flag    : ", trimg_flag, "\n",
              "Run STAR      : ", run_star_flag, "\n",
              "Download Flag : ", download_flag, "\n",
              "Force Flag    : ", force_flag, "\n")
    with open(input_file) as fx:
        srr_lines = [l.strip() for l in fx.readlines()]
    srr_list = list(itertools.islice(srr_lines, rank, None, size))
    grp_srr = [list(x) for x in grouper(srr_list, GROUP_SIZE)]
    ret_codes = ""
    for srr_lx in grp_srr:
        srr_lx = [x for x in srr_lx if x is not None]
        r_codes = run_gene_expr(srr_lx, paired_flag, trimg_flag, 
                                run_star_flag, download_flag, force_flag)
        ret_codes += "".join(["\t".join(rx) + "\n" for rx in r_codes])
    rx_all = comm.gather(ret_codes, root=0)
    if rank == 0:
        header = ['DOWN', 'SALMN', 'HISAT', 'CUFFH', 'CUFFS', 
                  'STAR', 'STRGH', 'STRGS', 'SALMN', 
                  'COPY', 'REMV'] if run_star_flag else [
                           'DOWN', 'SALMN', 'HISAT', 'CUFFH', 'CUFFS', 
                           'COPY', 'REMV']
        head_str = '\t'.join(header) + '\n'
        out_str = ''.join([''.join(x) for x in rx_all])
        print(head_str)
        print(out_str)
        with open(output_file, 'w') as ofx:
            ofx.write(head_str)
            ofx.write(out_str)
    

def run_trimg_with_stats(input_file, output_file, paired_flag):
    print("\n",
          "Input File    : ", input_file, "\n",
          "Output File   : ", output_file, "\n",
          "Paired Flag   : ", paired_flag, "\n")
    with open(input_file) as fx:
        srr_list = [l.strip() for l in fx.readlines()]
    grp_srr = [list(x) for x in grouper(srr_list, GROUP_SIZE)]
    ret_codes = ""
    header = ['TRIMG', 'STATS']
    head_str = '\t'.join(header) + '\n'
    ofx = open(output_file, 'w+', buffering=1) 
    print(head_str)
    ofx.write(head_str)
    ofx.flush()
    for srr_lx in grp_srr:
        srr_lx = [x for x in srr_lx if x is not None]
        if paired_flag:
            r_code_tg = run_trimg_paired(srr_lx)
            r_code_st = run_trimg_stats_paired(srr_lx)
        else:
            r_code_tg = run_trimg(srr_lx)
            r_code_st = run_trimg_stats(srr_lx)
        copy_dest_dir(srr_lx, "log/")
        r_codes = [[x, y, z] for x, y, z in zip(srr_lx, r_code_tg, r_code_st)]
        ret_codes = "".join(["\t".join(rx) + "\n" for rx in r_codes])
        ofx.write(ret_codes)
        ofx.flush()
    ofx.close()

def run(input_file, output_file, paired_flag, trimg_flag, 
        run_star_flag, download_flag, force_flag):
    print("\n",
          "Input File    : ", input_file, "\n",
          "Output File   : ", output_file, "\n",
          "Paired Flag   : ", paired_flag, "\n", 
          "Trimg Flag    : ", trimg_flag, "\n",
          "Run STAR      : ", run_star_flag, "\n",
          "Download Flag : ", download_flag, "\n",
          "Force Flag    : ", force_flag, "\n")
    with open(input_file) as fx:
        srr_list = [l.strip() for l in fx.readlines()]
    grp_srr = [list(x) for x in grouper(srr_list, GROUP_SIZE)]
    ret_codes = ""
    header = ['DOWN', 'SALMN', 'HISAT', 'CUFFH', 'CUFFS', 
              'STAR', 'STRGH', 'STRGS', 'SALMN', 
              'COPY', 'REMV'] if run_star_flag else [
                       'DOWN', 'SALMN', 'HISAT', 'CUFFH', 'CUFFS', 
                       'COPY', 'REMV']
    head_str = '\t'.join(header) + '\n'
    ofx = open(output_file, 'w+', buffering=1)
    print(head_str)
    ofx.write(head_str)
    ofx.flush()
    for srr_lx in grp_srr:
        srr_lx = [x for x in srr_lx if x is not None]
        r_codes = run_gene_expr(srr_lx, paired_flag, trimg_flag, 
                                run_star_flag, download_flag, force_flag)
        ret_codes = "".join(["\t".join(rx) + "\n" for rx in r_codes])
        ofx.write(ret_codes)
        ofx.flush()
    ofx.close()
    

def main():
    global NUM_THREADS
    DESC   = "Run RNA-seq gene expression workflow in paralle using MPI"
    parser = argparse.ArgumentParser(description=DESC)
    parser.add_argument("input_file",
                        help="Input List of SRRs file")
    parser.add_argument("output_file", 
                        help="Output status file")
    parser.add_argument('-p', '--paired', action='store_true')
    parser.add_argument('-n', '--no_download', action='store_true')
    parser.add_argument('-f', '--force_download', action='store_true')
    parser.add_argument('-g', '--trimg', action='store_true')
    parser.add_argument('-s', '--skip_star', action='store_false')
    parser.add_argument('-y', '--stats_only', action='store_true')
    parser.add_argument('-m', '--no_mpi', action='store_false')
    parser.add_argument('-t', '--threads', default='1')
    args = parser.parse_args()
    NUM_THREADS = args.threads 
    if args.no_mpi is True:
            run(args.input_file, args.output_file, args.paired, args.trimg, 
               args.skip_star, args.no_download is False, args.force_download)
    else:
        if args.stats_only is True:
            run_trimg_stats_only(args.input_file, args.output_file,
                                 args.paired)
        else:
            run_mpi(args.input_file, args.output_file, args.paired, args.trimg, 
               args.skip_star, args.no_download is False, args.force_download)

if __name__ == '__main__':
    main()


