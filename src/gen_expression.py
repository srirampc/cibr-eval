import argparse
import mpi4py import MPI
import itertools
import subprocess
#from subprocess import Popen, PIPE

HISAT_INDEX   = "../ref/hisat2/TAIR10_r47"
STAR_INDEX    = "../ref/star/TAIR10_r47/"
SCRATCH_DIR   = "/scratch/"

FASTQ_DUMP_COMMAND  = "fastq_dump --gzip --split-files -I -O {} {}"
HISAT_COMMAND = "hisat2 -x " + HISAT_INDEX +  " \
    -U {}_1.fastq.gz \
    -p 8 -t --new-summary \
    -S {}.sam"
STAR_COMMAND  = "STAR --genomeDir " + STAR_INDEX + " \
    --readFilesIn {}_1.fastq.gz \
    --readFilesCommand gunzip -c \
    --runThreadN 8 --outSAMtype BAM SortedByCoordinate \
    --outFileNamePrefix {}"
SAMTOOLS_COMMAND    = "samtools sort -@ 8 -o {}.srt.bam {}.sam"
HISAT_COMMAND_PAIRS = "hisat2 -x " + HISAT_INDEX +  " \
    -1 {}_1.fastq.gz -2 {}_2.fastq.gz \
    -p 8 -t --new-summary \
    -S {}.sam"
STAR_COMMAND_PAIRS = "STAR --genomeDir " + STAR_INDEX + " \
    --readFilesIn {}_1.fastq.gz,{}_2.fastq.gz \
    --readFilesCommand gunzip -c \
    --runThreadN 8 --outSAMtype BAM SortedByCoordinate \
    --outFileNamePrefix {}"

# from itertools
def grouper(iterable, n, fillvalue=None):
    "Collect data into fixed-length chunks or blocks"
    # grouper('ABCDEFG', 3, 'x') --> ABC DEF Gxx"
    args = [iter(iterable)] * n
    return itertools.zip_longest(*args, fillvalue=fillvalue)

def run_subproc_commands(cmd_list):
    proc_list = [
        subprocess.Popen(cmd, 
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE) for cmd in cmd_list]
    ret_code = [proc.wait() for proc in proc_list]
    return ret_code

def make_scratch_dirs(srr_lx, suffix=None): 
    if suffix is None:
        file_suffix = "/" + suffix
    else:
        file_suffix = ""
    return run_subproc_commands(
        [['mkdir', '-p', 
         SCRATCH_DIR + srr_name + file_suffix] for srr_name in srr_lx])

def remove_scratch_files(srr_lx, pattern, suffix=None): 
    if suffix is None:
        file_suffix = "/" + suffix + "/"
    else:
        file_suffix = ""
    return run_subproc_commands([
        ['rm', '-rf', 
         SCRATCH_DIR + srr_name + file_suffix + pattern]
          for srr_name in srr_lx])

def download_fastq(srr_lx):
    cmds_list = [
        FASTQ_DUMP_COMMAND.format(
            SCRATCH_DIR + srr_name, 
            srr_name).split() for srr_name in srr_lx]
    run_subproc_commands(cmds_list)

def run_hisat2(srr_lx):
# /usr/bin/time -v hisat2 -x ../ref/hisat2/TAIR10_r47 -U ${x}_1.fastq.gz \
#         -p 8 -t --new-summary -S /scratch/${x}.sam 2>>hisat2_r1.log
#
# /usr/bin/time -v samtools sort -@ 8 -o /scratch/${x}.srt.bam \
#         /scratch/${x}.sam 2>>hisat2_r1.log
    make_scratch_dirs(srr_lx, "hisat2")
    cmd_list = [
        HISAT_COMMAND.format(
            SCRATCH_DIR + srr_name + "/" + srr_name, 
            SCRATCH_DIR + srr_name + "/hisat2/" + srr_name).split() for srr_name in srr_lx]
    ret_codes = run_subproc_commands(cmd_list)
    cmd_list = [
        SAMTOOLS_COMMAND.format(
            SCRATCH_DIR + srr_name + "/hisat2/" + srr_name,
            SCRATCH_DIR + srr_name + "/hisat2/" + srr_name
        ).split() for srr_name in srr_lx ]
    ret_codes2 = run_subproc_commands(cmd_list) 
    return [x + y for x,y in zip(ret_codes, ret_codes2)]

def run_star(srr_lx):
# /usr/bin/time -v STAR --genomeDir ../ref/star/TAIR10_r47/ \
#         --readFilesIn ${x}_1.fastq.gz \
#         --readFilesCommand gunzip -c \
#         --runThreadN 8 --outSAMtype BAM SortedByCoordinate \
#         --outFileNamePrefix /scratch/${x}/ >>star_r1.log 2>&1
# rm -rf star/${x}/
# /usr/bin/time -v mv /scratch/${x} star/  >>star_r1.log 2>&1
    make_scratch_dirs(srr_lx, "star")
    cmd_list = [
        STAR_COMMAND.format(
            SCRATCH_DIR + srr_name + "/" + srr_name, 
            SCRATCH_DIR + srr_name + "/star/" ).split() for srr_name in srr_lx]
    return run_subproc_commands(cmd_list)

def run_hisat2_paired(srr_lx):
    make_scratch_dirs(srr_lx, "hisat2")
    cmd_list = [
        HISAT_COMMAND_PAIRS.format(
            SCRATCH_DIR + srr_name + "/" + srr_name,
            SCRATCH_DIR + srr_name + "/" + srr_name,
            SCRATCH_DIR + srr_name + "/hisat2/" + srr_name).split() for srr_name in srr_lx]
    ret_codes = run_subproc_commands(cmd_list)
    cmd_list = [
        SAMTOOLS_COMMAND.format(
            SCRATCH_DIR + srr_name + "/hisat2/" + srr_name,
            SCRATCH_DIR + srr_name + "/hisat2/" + srr_name
        ).split() for srr_name in srr_lx ]
    ret_codes2 = run_subproc_commands(cmd_list)
    return [x + y for x,y in zip(ret_codes, ret_codes2)]

def run_star_paired(srr_lx):
    make_scratch_dirs(srr_lx, "star")
    cmd_list = [
        STAR_COMMAND_PAIRS.format(
            SCRATCH_DIR + srr_name + "/" + srr_name, 
            SCRATCH_DIR + srr_name + "/" + srr_name, 
            SCRATCH_DIR + srr_name + "/star/" ).split() for srr_name in srr_lx]
    return run_subproc_commands(cmd_list)

def copy_results(srr_lx):
    pass

def run_gene_expr(srr_lx, paired_flag):
    make_scratch_dirs(srr_lx)
    download_fastq(srr_lx)
    if paired_flag:
        run_hisat2_paired(srr_lx)
        run_star_paired(srr_lx)
    else:
        run_hisat2(srr_lx)
        run_star(srr_lx)
    # run_cufflinks_hisat2(srr_lx)
    # run_cufflinks_star(srr_lx)
    # run_stringtie_hisat2(srr_lx)
    # run_stringtie_star(srr_lx)
    # run_salmon(srr_lx)
    copy_results(srr_lx)
    remove_scratch_files(srr_lx, "*.fastq.gz")

def run(input_file, output_file, paired_flag):
    comm = MPI.COMM_WORLD
    rank = comm.Get_rank()
    size = comm.Get_size()
    with open(input_file) as fx:
        srr_lines = [l.strip() for l in fx.readlines()]
    srr_list = list(itertools.islice(srr_lines, rank, None, size))
    grp_srr = [list(x) for x in grouper(srr_list, 3)]
    for srr_lx in grp_srr:
        srr_lx = [x for x in srr_lx if x is not None]
        run_gene_expr(srr_lx, paired_flag)

    

def main():
    parser = argparse.ArgumentParser(description="Run Expression Table")
    parser.add_argument("input_file",
                        help="Input List of SRRs file")
    parser.add_argument("output_file", 
                        help="Output status file")
    parser.add_argument('-p', '--paired', action='store_true')
    args = parser.parse_args()
    print(args.input_file, args.output_file, args.paired)
    run(args.input_file, args.output_file, args.paired)

if __name__ == '__main__':
    main()


