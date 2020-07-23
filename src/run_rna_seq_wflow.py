import argparse
from mpi4py import MPI
import itertools
import subprocess
import os.path
#from subprocess import Popen, PIPE

HISAT_INDEX   = "/nv/hswarm1/schockalingam6/data2/CIBR/data/ref/hisat2/TAIR10_r47"
STAR_INDEX    = "/nv/hswarm1/schockalingam6/data2/CIBR/data/ref/star/TAIR10_r47/"
SALMON_INDEX  = "/nv/hswarm1/schockalingam6/data2/CIBR/data/ref/athal_index"
GTF_FILE      = "/nv/hswarm1/schockalingam6/data2/CIBR/data/ref/TAIR10_r47.gtf"

SCRATCH_DIR   = "/nv/hswarm1/schockalingam6/data2/scratch/"
DEST_DIR      = "/nv/hswarm1/schockalingam6/data2/rna_seq/"
GROUP_SIZE    = 1
NUM_THREADS   = '1'

FASTQ_DUMP_COMMAND  = "fastq-dump --gzip --split-files -I -O {} {}"
HISAT_COMMAND = "hisat2 -x " + HISAT_INDEX +  " \
    -U {}_1.fastq.gz \
    -p " + NUM_THREADS + " -t --new-summary \
    -S {}.sam"
STAR_COMMAND  = "STAR --genomeDir " + STAR_INDEX + " \
    --readFilesIn {}_1.fastq.gz \
    --readFilesCommand gunzip -c \
    --runThreadN " + NUM_THREADS + " \
    --outSAMtype BAM SortedByCoordinate \
    --outFileNamePrefix {}"
SAMTOOLS_COMMAND    = "samtools sort \
    -@ " + NUM_THREADS + " \
    -o {}.srt.bam {}.sam"
HISAT_COMMAND_PAIRS = "hisat2 -x " + HISAT_INDEX +  " \
    -1 {}_1.fastq.gz -2 {}_2.fastq.gz \
    -p " + NUM_THREADS + " -t --new-summary \
    -S {}.sam"
STAR_COMMAND_PAIRS = "STAR --genomeDir " + STAR_INDEX + " \
    --readFilesIn {}_1.fastq.gz {}_2.fastq.gz \
    --readFilesCommand gunzip -c \
    --runThreadN " + NUM_THREADS + " \
    --outSAMtype BAM SortedByCoordinate \
    --outFileNamePrefix {}"
STRINGTIE_COMMAND = "stringtie {}.bam \
     -G " + GTF_FILE + " -e -B \
     -o {}/assemble.gtf"
CUFFQUANT_COMMMAD = "cuffquant " + GTF_FILE + " \
    {}.bam -p " + NUM_THREADS + " \
    --no-update-check -q \
    --library-type fr-firststrand -o {}"
SALMON_COMMAND = "salmon quant " + " \
    -i " + SALMON_INDEX +  " -q -l A \
    -r {}_1.fastq.gz --validateMappings \
    -o {} -p " + NUM_THREADS 
SALMON_COMMAND_PAIRS = "salmon quant " + " \
    -i " + SALMON_INDEX +  " -q -l A \
    -1 {}_1.fastq.gz -2 {}_2.fastq.gz \
    --validateMappings \
    -o {} -p " + NUM_THREADS

# from itertools
def grouper(iterable, n, fillvalue=None):
    "Collect data into fixed-length chunks or blocks"
    # grouper('ABCDEFG', 3, 'x') --> ABC DEF Gxx"
    args = [iter(iterable)] * n
    return itertools.zip_longest(*args, fillvalue=fillvalue)

def open_file(fx):
    try:
        rfx = open(fx)
    except:
        rfx = subprocess.PIPE
    return rfx

def close_file(fx):
    try:
        close(fx)
    except:
        pass

def start_process(cmd, sout=None, serr=None, time_it=False):
    if time_it:
        return subprocess.Popen(['/usr/bin/time', '-v'] + cmd, 
              stdout=sout,
              stderr=serr) 
    else:
        return subprocess.Popen(cmd, 
              stdout=sout,
              stderr=serr) 

def run_subproc_commands(cmd_list, sout_fnames=None, 
                         serr_fnames=None, time_it=False):
    if sout_fnames is None:
        sout_buf = [subprocess.PIPE for _ in cmd_list]
    else:
        sout_buf = [open_file(fx) for fx in sout_fnames]
    if serr_fnames is None:
        serr_buf = [subprocess.PIPE for _ in cmd_list]
    else:
        serr_buf = [None for _ in serr_fnames]
        for ix, fx in enumerate(serr_fnames):
            if sout_fnames is None or fx != sout_fnames[ix]:
                serr_buf[ix] = open_file(fx)
            else:
                serr_buf[ix] = sout_buf[ix]
    proc_list = [start_process(cmd, sout, serr, time_it) 
                 for cmd, sout, serr in zip(cmd_list, sout_buf, serr_buf)]
    ret_code = [proc.wait() for proc in proc_list]
    if sout_fnames is not None:
        for sfx in sout_buf:
          close_file(sfx) 
    if serr_fnames is not None:
        for sfx in serr_buf:
          close_file(sfx) 
    return [str(x) for x in ret_code]

def run_flag_stat(bam_fnames, log_fnames):
    cmd_list = [["samtools", "flagstat", bfx] for bfx in bam_fnames]
    return run_subproc_commands(cmd_list, log_fnames)

def make_scratch_dirs(srr_lx, suffix=None): 
    if suffix is None:
        file_suffix = ""
    else:
        file_suffix = "/" + suffix
    return run_subproc_commands(
        [['mkdir', '-p', 
         SCRATCH_DIR + srr_name + file_suffix] 
          for srr_name in srr_lx])

def make_dest_dirs(srr_lx, suffix=None): 
    if suffix is None:
        file_suffix = ""
    else:
        file_suffix = "/" + suffix
    return run_subproc_commands(
        [['mkdir', '-p', 
         DEST_DIR + srr_name + file_suffix] 
          for srr_name in srr_lx])

def remove_scratch_files(srr_lx, pattern, suffix=None): 
    if suffix is None:
        file_suffix = ""
    else:
        file_suffix = "/" + suffix + "/"
    return run_subproc_commands([
        ['rm', '-rf', 
         SCRATCH_DIR + '/' + srr_name + '/' + file_suffix + pattern]
          for srr_name in srr_lx])

def copy_dest_dir(srr_lx, file_suffix):
    return run_subproc_commands([
        ['cp', '-r', 
         SCRATCH_DIR + srr_name + file_suffix,
         DEST_DIR + srr_name ]
          for srr_name in srr_lx])

def download_fastq(srr_lx):
    srr_fn = [SCRATCH_DIR + srr_name + "/" + srr_name + "_1.fastq.gz" 
              for srr_name in srr_lx]
    srr_fl = [os.path.isfile(fx) for fx in srr_fn]
    log_fnames = [SCRATCH_DIR + srr_name + "/log/" + "download_fastq.log"
                  for srr_name in srr_lx]
    cmd_list = [
        FASTQ_DUMP_COMMAND.format(
            SCRATCH_DIR + srr_name, 
            srr_name).split() 
         if srr_fl[ix] is False else ["ls", srr_fn[ix]] 
          for ix, srr_name in enumerate(srr_lx)]
    return run_subproc_commands(cmd_list, log_fnames)

def run_hisat2_flagstat(srr_lx):
    log_fnames = [SCRATCH_DIR + srr_name + "/log/" + "hisat2_flagstat.log"
                  for srr_name in srr_lx]
    bam_fnames = [SCRATCH_DIR + srr_name + "/hisat2/" + srr_name + ".srt.bam"
                  for srr_name in srr_lx]
    run_flag_stat(bam_fnames, log_fnames)

def run_star_flagstat(srr_lx):
    log_fnames = [SCRATCH_DIR + srr_name + "/log/" + "star_flagstat.log"
                  for srr_name in srr_lx]
    bam_fnames = [SCRATCH_DIR + srr_name + "/star/Aligned.sortedByCoord.out.bam"
                  for srr_name in srr_lx]
    run_flag_stat(bam_fnames, log_fnames)

def run_hisat2(srr_lx):
# /usr/bin/time -v hisat2 -x ../ref/hisat2/TAIR10_r47 -U ${x}_1.fastq.gz \
#         -p 8 -t --new-summary -S /scratch/${x}.sam 2>>hisat2_r1.log
#
# /usr/bin/time -v samtools sort -@ 8 -o /scratch/${x}.srt.bam \
#         /scratch/${x}.sam 2>>hisat2_r1.log
    make_scratch_dirs(srr_lx, "hisat2")
    log_fnames = [SCRATCH_DIR + srr_name + "/log/" + "hisat2_run.log"
                  for srr_name in srr_lx]
    cmd_list = [
        HISAT_COMMAND.format(
            SCRATCH_DIR + srr_name + "/" + srr_name, 
            SCRATCH_DIR + srr_name + "/hisat2/" + srr_name).split() for srr_name in srr_lx]
    ret_codes = run_subproc_commands(cmd_list, log_fnames)
    log_fnames = [SCRATCH_DIR + srr_name + "/log/" + "hisat2_samtools.log"
                  for srr_name in srr_lx]
    cmd_list = [
        SAMTOOLS_COMMAND.format(
            SCRATCH_DIR + srr_name + "/hisat2/" + srr_name,
            SCRATCH_DIR + srr_name + "/hisat2/" + srr_name
        ).split() for srr_name in srr_lx ]
    ret_codes2 = run_subproc_commands(cmd_list, log_fnames) 
    run_hisat2_flagstat(srr_lx)
    return [x + ',' + y for x,y in zip(ret_codes, ret_codes2)]

def run_star(srr_lx):
# /usr/bin/time -v STAR --genomeDir ../ref/star/TAIR10_r47/ \
#         --readFilesIn ${x}_1.fastq.gz \
#         --readFilesCommand gunzip -c \
#         --runThreadN 8 --outSAMtype BAM SortedByCoordinate \
#         --outFileNamePrefix /scratch/${x}/ >>star_r1.log 2>&1
# rm -rf star/${x}/
# /usr/bin/time -v mv /scratch/${x} star/  >>star_r1.log 2>&1
    make_scratch_dirs(srr_lx, "star")
    log_fnames = [SCRATCH_DIR + srr_name + "/log/" + "star_run.log"
                  for srr_name in srr_lx]
    cmd_list = [
        STAR_COMMAND.format(
            SCRATCH_DIR + srr_name + "/" + srr_name, 
            SCRATCH_DIR + srr_name + "/star/" ).split() for srr_name in srr_lx]
    ret_codes = run_subproc_commands(cmd_list, log_fnames)
    run_star_flagstat(srr_lx)
    return ret_codes

def run_hisat2_paired(srr_lx):
    make_scratch_dirs(srr_lx, "hisat2")
    log_fnames = [SCRATCH_DIR + srr_name + "/log/" + "hisat_run.log"
                  for srr_name in srr_lx]
    cmd_list = [
        HISAT_COMMAND_PAIRS.format(
            SCRATCH_DIR + srr_name + "/" + srr_name,
            SCRATCH_DIR + srr_name + "/" + srr_name,
            SCRATCH_DIR + srr_name + "/hisat2/" + srr_name).split() for srr_name in srr_lx]
    ret_codes = run_subproc_commands(cmd_list, log_fnames)
    log_fnames = [SCRATCH_DIR + srr_name + "/log/" + "hisat2_samtools.log"
                  for srr_name in srr_lx]
    cmd_list = [
        SAMTOOLS_COMMAND.format(
            SCRATCH_DIR + srr_name + "/hisat2/" + srr_name,
            SCRATCH_DIR + srr_name + "/hisat2/" + srr_name
        ).split() for srr_name in srr_lx ]
    ret_codes2 = run_subproc_commands(cmd_list, log_fnames)
    run_hisat2_flagstat(srr_lx)
    return [x + ',' + y for x,y in zip(ret_codes, ret_codes2)]

def run_star_paired(srr_lx):
    make_scratch_dirs(srr_lx, "star")
    log_fnames = [SCRATCH_DIR + srr_name + "/log/" + "star_run.log"
                  for srr_name in srr_lx]
    cmd_list = [
        STAR_COMMAND_PAIRS.format(
            SCRATCH_DIR + srr_name + "/" + srr_name, 
            SCRATCH_DIR + srr_name + "/" + srr_name, 
            SCRATCH_DIR + srr_name + "/star/" ).split() for srr_name in srr_lx]
    ret_codes = run_subproc_commands(cmd_list, log_fnames)
    run_star_flagstat(srr_lx)
    return ret_codes


def run_cufflinks_hisat2(srr_lx):
# mkdir -p cufflinks/hisat2/${x}/
# /usr/bin/time -v cuffquant ../ref/TAIR10_r47.gtf \
#         {}.bam -p 8 --library-type fr-firststrand \
#         -o cufflinks/hisat2/${x}/ >> cuff_rall.log 2>&1
    make_scratch_dirs(srr_lx, "cufflinks/hisat2/")
    log_fnames = [SCRATCH_DIR + srr_name + "/log/" + "cuffquant_hisat2.log"
                  for srr_name in srr_lx]
    cmd_list = [
        CUFFQUANT_COMMMAD.format(
            SCRATCH_DIR + srr_name + "/hisat2/" + srr_name + ".srt",
            SCRATCH_DIR + srr_name + "/cufflinks/hisat2/"
        ).split() for srr_name in srr_lx]
    return run_subproc_commands(cmd_list, log_fnames)

def run_cufflinks_star(srr_lx):
# mkdir -p cufflinks/star/${x}/
# /usr/bin/time -v cuffquant ../ref/TAIR10_r47.gtf \
#         {}.bam -p 8 \
#         --library-type fr-firststrand \
#         -o cufflinks/star/${x}/ >> cuff_rall.log 2>&1
    make_scratch_dirs(srr_lx, "cufflinks/star/")
    log_fnames = [SCRATCH_DIR + srr_name + "/log/" + "cuffquant_star.log"
                  for srr_name in srr_lx]
    cmd_list = [
        CUFFQUANT_COMMMAD.format(
            SCRATCH_DIR + srr_name + "/star/Aligned.sortedByCoord.out",
            SCRATCH_DIR + srr_name + "/cufflinks/star/"
        ).split() for srr_name in srr_lx]
    return run_subproc_commands(cmd_list, log_fnames)

def run_stringtie_hisat2(srr_lx):
    # stringtie hisat2/SRR6767635.srt.bam -G ../ref/TAIR10_r47.gtf -e -B -o stringtie/hisat2/SRR6767635/assemble.gtf
    make_scratch_dirs(srr_lx, "stringtie/hisat2/")
    log_fnames = [SCRATCH_DIR + srr_name + "/log/" + "stringtie_hisat2.log"
                  for srr_name in srr_lx]
    cmd_list = [
        STRINGTIE_COMMAND.format(
            SCRATCH_DIR + srr_name + "/hisat2/" + srr_name + ".srt",
            SCRATCH_DIR + srr_name + "/stringtie/hisat2/"
        ).split() for srr_name in srr_lx]
    return run_subproc_commands(cmd_list, log_fnames)

def run_stringtie_star(srr_lx):
    # stringtie star/SRR6767637/Aligned.sortedByCoord.out.bam -G ../ref/TAIR10_r47.gtf -e -B -o stringtie/star/SRR6767637/assemble.gtf
    make_scratch_dirs(srr_lx, "stringtie/star/")
    log_fnames = [SCRATCH_DIR + srr_name + "/log/" + "stringtie_star.log"
                  for srr_name in srr_lx]
    cmd_list = [
        STRINGTIE_COMMAND.format(
            SCRATCH_DIR + srr_name + "/star/Aligned.sortedByCoord.out",
            SCRATCH_DIR + srr_name + "/stringtie/star/"
        ).split() for srr_name in srr_lx]
    return run_subproc_commands(cmd_list, log_fnames)

def run_salmon(srr_lx):
    # salmon quant -i ../ref/athal_index -l A -r SRR847501_1.fastq.gz --validateMappings -o salmon/SRR847501_quant -p 8
    make_scratch_dirs(srr_lx, "salmon/")
    log_fnames = [SCRATCH_DIR + srr_name + "/log/" + "salmon_run.log"
                  for srr_name in srr_lx]
    cmd_list = [
        SALMON_COMMAND.format(
            SCRATCH_DIR + srr_name + "/" + srr_name,
            SCRATCH_DIR + srr_name + "/salmon/"
        ).split() for srr_name in srr_lx]
    return run_subproc_commands(cmd_list, log_fnames)

def run_salmon_paired(srr_lx):
    # salmon quant -i ../ref/athal_index -l A 
    # -r SRR847501_1.fastq.gz --validateMappings 
    # -o salmon/SRR847501_quant -p 8
    make_scratch_dirs(srr_lx, "salmon/")
    log_fnames = [SCRATCH_DIR + srr_name + "/log/" + "salmon_run.log"
                  for srr_name in srr_lx]
    cmd_list = [
        SALMON_COMMAND_PAIRS.format(
            SCRATCH_DIR + srr_name + "/" + srr_name,
            SCRATCH_DIR + srr_name + "/" + srr_name,
            SCRATCH_DIR + srr_name + "/salmon/"
        ).split() for srr_name in srr_lx]
    return run_subproc_commands(cmd_list, log_fnames)

def copy_results(srr_lx):
    make_dest_dirs(srr_lx)
    r1 = copy_dest_dir(srr_lx, "/cufflinks/")
    r2 = copy_dest_dir(srr_lx, "/stringtie/")
    r3 = copy_dest_dir(srr_lx, "/salmon/")
    r4 = copy_dest_dir(srr_lx, "/log/")
    return [x + ',' + y + ',' + z for x,y,z in zip(r1, r2, r3)]

def delete_scratch(srr_lx):
    r1 = remove_scratch_files(srr_lx, "*.fastq.gz")
    r2 = remove_scratch_files(srr_lx, "", "")
    return [x + ',' + y for x,y in zip(r1, r2)]

def run_gene_expr(srr_lx, paired_flag, down_flag):
    make_scratch_dirs(srr_lx)
    make_scratch_dirs(srr_lx, "log")
    rx = []
    if down_flag:
        rx += download_fastq(srr_lx)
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
    if paired_flag:
        rx += run_star_paired(srr_lx)
    else:
        rx += run_star(srr_lx)
    rx += run_cufflinks_star(srr_lx)
    rx += run_stringtie_star(srr_lx)
    rx += copy_results(srr_lx)
    rx += delete_scratch(srr_lx)
    srr_size = len(srr_lx)
    return [[srr_lx[ix]] + 
            list(itertools.islice(rx, ix, 
                    None, srr_size))
                for ix in range(srr_size)]

def run(input_file, output_file, paired_flag, download_flag):
    comm = MPI.COMM_WORLD
    rank = comm.Get_rank()
    size = comm.Get_size()
    if rank == 0:
        print(input_file, output_file, paired_flag, download_flag)
    with open(input_file) as fx:
        srr_lines = [l.strip() for l in fx.readlines()]
    srr_list = list(itertools.islice(srr_lines, rank, None, size))
    grp_srr = [list(x) for x in grouper(srr_list, GROUP_SIZE)]
    ret_codes = ""
    for srr_lx in grp_srr:
        srr_lx = [x for x in srr_lx if x is not None]
        r_codes = run_gene_expr(srr_lx, paired_flag, download_flag)
        ret_codes += "".join(["\t".join(rx) + "\n" for rx in r_codes])
    rx_all = comm.gather(ret_codes, root=0)
    if rank == 0:
        header = ['DOWN', 'HISAT', 'STAR',
                   'CUFFH', 'CUFFS', 'STRGH',
                   'STRGS', 'SALMN', 'COPY', 'REMV']
        head_str = '\t'.join(header) + '\n'
        out_str = ''.join([''.join(x) for x in rx_all])
        print(head_str)
        print(out_str)
        with open(output_file, 'w') as ofx:
            ofx.write(head_str)
            ofx.write(out_str)
    

def main():
    DESC   = "Run RNA-seq gene expression workflow in paralle using MPI"
    parser = argparse.ArgumentParser(description=DESC)
    parser.add_argument("input_file",
                        help="Input List of SRRs file")
    parser.add_argument("output_file", 
                        help="Output status file")
    parser.add_argument('-p', '--paired', action='store_true')
    parser.add_argument('-n', '--no_download', action='store_true')
    args = parser.parse_args()
    run(args.input_file, args.output_file, args.paired, args.no_download is False)

if __name__ == '__main__':
    main()


