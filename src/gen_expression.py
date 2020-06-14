import argparse
from mpi4py import MPI
import itertools
import subprocess
#from subprocess import Popen, PIPE

HISAT_INDEX   = "/nv/hswarm1/schockalingam6/data2/CIBR/data/ref/hisat2/TAIR10_r47"
STAR_INDEX    = "/nv/hswarm1/schockalingam6/data2/CIBR/data/ref/star/TAIR10_r47/"
SALMON_INDEX  = "/nv/hswarm1/schockalingam6/data2/CIBR/data/ref/athal_index"
GTF_FILE      = "/nv/hswarm1/schockalingam6/data2/CIBR/data/ref/TAIR10_r47.gtf"

SCRATCH_DIR   = "/scratch/"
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
    --readFilesIn {}_1.fastq.gz,{}_2.fastq.gz \
    --readFilesCommand gunzip -c \
    --runThreadN " + NUM_THREADS + " \
    --outSAMtype BAM SortedByCoordinate \
    --outFileNamePrefix {}"
STRINGTIE_COMMAND = "stringtie {}.bam \
     -G " + GTF_FILE + " -e -B \
     -o {}/assemble.gtf"
CUFFQUANT_COMMMAD = "cuffquant " + GTF_FILE + " \
    {}.bam -p " + NUM_THREADS + " \
    --library-type fr-firststrand -o {}"
SALMON_COMMAND = "salmon quant " + " \
    -i " + SALMON_INDEX +  " -l A \
    -r {}_1.fastq.gz --validateMappings \
    -o {} -p " + NUM_THREADS 
SALMON_COMMAND_PAIRS = "salmon quant " + " \
    -i " + SALMON_INDEX +  " -l A \
    -1 {}_1.fastq.gz -2 {}_2.fastq.gz \
    --validateMappings \
    -o {} -p " + NUM_THREADS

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
    return [str(x) for x in ret_code]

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
         SCRATCH_DIR + srr_name + file_suffix + pattern]
          for srr_name in srr_lx])

def copy_dest_dir(srr_lx, file_suffix):
    return run_subproc_commands([
        ['cp', '-r', 
         SCRATCH_DIR + srr_name + file_suffix,
         DEST_DIR + srr_name ]
          for srr_name in srr_lx])

def download_fastq(srr_lx):
    cmd_list = [
        FASTQ_DUMP_COMMAND.format(
            SCRATCH_DIR + srr_name, 
            srr_name).split() for srr_name in srr_lx]
    run_subproc_commands(cmd_list)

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
    return [x + ',' + y for x,y in zip(ret_codes, ret_codes2)]

def run_star_paired(srr_lx):
    make_scratch_dirs(srr_lx, "star")
    cmd_list = [
        STAR_COMMAND_PAIRS.format(
            SCRATCH_DIR + srr_name + "/" + srr_name, 
            SCRATCH_DIR + srr_name + "/" + srr_name, 
            SCRATCH_DIR + srr_name + "/star/" ).split() for srr_name in srr_lx]
    return run_subproc_commands(cmd_list)


def run_cufflinks_hisat2(srr_lx):
    make_scratch_dirs(srr_lx, "cufflinks/hisat2/")
# mkdir -p cufflinks/hisat2/${x}/
# /usr/bin/time -v cuffquant ../ref/TAIR10_r47.gtf \
#         {}.bam -p 8 --library-type fr-firststrand \
#         -o cufflinks/hisat2/${x}/ >> cuff_rall.log 2>&1
    cmd_list = [
        CUFFQUANT_COMMMAD.format(
            SCRATCH_DIR + srr_name + "/hisat2/" + srr_name + ".srt",
            SCRATCH_DIR + srr_name + "/cufflinks/hisat2/"
        ).split() for srr_name in srr_lx]
    return run_subproc_commands(cmd_list)

def run_cufflinks_star(srr_lx):
# mkdir -p cufflinks/star/${x}/
# /usr/bin/time -v cuffquant ../ref/TAIR10_r47.gtf \
#         {}.bam -p 8 \
#         --library-type fr-firststrand \
#         -o cufflinks/star/${x}/ >> cuff_rall.log 2>&1
    cmd_list = [
        CUFFQUANT_COMMMAD.format(
            SCRATCH_DIR + srr_name + "/star/Aligned.sortedByCoord.out",
            SCRATCH_DIR + srr_name + "/cufflinks/hisat2/"
        ).split() for srr_name in srr_lx]
    return run_subproc_commands(cmd_list)

def run_stringtie_hisat2(srr_lx):
    # stringtie hisat2/SRR6767635.srt.bam -G ../ref/TAIR10_r47.gtf -e -B -o stringtie/hisat2/SRR6767635/assemble.gtf
    make_scratch_dirs(srr_lx, "stringtie/hisat2/")
    cmd_list = [
        STRINGTIE_COMMAND.format(
            SCRATCH_DIR + srr_name + "/hisat2/" + srr_name + ".srt",
            SCRATCH_DIR + srr_name + "/stringtie/hisat2/"
        ).split() for srr_name in srr_lx]
    return run_subproc_commands(cmd_list)

def run_stringtie_star(srr_lx):
    # stringtie star/SRR6767637/Aligned.sortedByCoord.out.bam -G ../ref/TAIR10_r47.gtf -e -B -o stringtie/star/SRR6767637/assemble.gtf
    make_scratch_dirs(srr_lx, "stringtie/star/")
    cmd_list = [
        STRINGTIE_COMMAND.format(
            SCRATCH_DIR + srr_name + "/star/Aligned.sortedByCoord.out",
            SCRATCH_DIR + srr_name + "/stringtie/star/"
        ).split() for srr_name in srr_lx]
    return run_subproc_commands(cmd_list)

def run_salmon(srr_lx):
    # salmon quant -i ../ref/athal_index -l A -r SRR847501_1.fastq.gz --validateMappings -o salmon/SRR847501_quant -p 8
    make_scratch_dirs(srr_lx, "salmon/")
    cmd_list = [
        SALMON_COMMAND.format(
            SCRATCH_DIR + srr_name + "/" + srr_name,
            SCRATCH_DIR + srr_name + "/salmon/"
        ).split() for srr_name in srr_lx]
    return run_subproc_commands(cmd_list)

def run_salmon_paired(srr_lx):
    # salmon quant -i ../ref/athal_index -l A -r SRR847501_1.fastq.gz --validateMappings -o salmon/SRR847501_quant -p 8
    make_scratch_dirs(srr_lx, "salmon/")
    cmd_list = [
        SALMON_COMMAND_PAIRS.format(
            SCRATCH_DIR + srr_name + "/" + srr_name,
            SCRATCH_DIR + srr_name + "/" + srr_name,
            SCRATCH_DIR + srr_name + "/salmon/"
        ).split() for srr_name in srr_lx]
    return run_subproc_commands(cmd_list)

def copy_results(srr_lx):
    make_dest_dirs(srr_lx)
    copy_dest_dir(srr_lx, "cufflinks")
    copy_dest_dir(srr_lx, "stringtie")
    copy_dest_dir(srr_lx, "salmon")


def run_gene_expr(srr_lx, paired_flag):
    make_scratch_dirs(srr_lx)
    rx = download_fastq(srr_lx)
    if paired_flag:
        rx += run_hisat2_paired(srr_lx)
        rx += run_star_paired(srr_lx)
    else:
        rx += run_hisat2(srr_lx)
        rx += run_star(srr_lx)
    rx += run_cufflinks_hisat2(srr_lx)
    rx += run_cufflinks_star(srr_lx)
    rx += run_stringtie_hisat2(srr_lx)
    rx += run_stringtie_star(srr_lx)
    if paired_flag:
        rx += run_salmon_paired(srr_lx)
    else:
        rx += run_salmon(srr_lx)
    copy_results(srr_lx)
    srr_size = len(srr_lx)
    return [[srr_lx[ix]] + 
            list(itertools.islice(rx, ix, 
                    None, srr_size))
                for ix in range(srr_size)]
    #remove_scratch_files(srr_lx, "*.fastq.gz")

def run(input_file, output_file, paired_flag):
    comm = MPI.COMM_WORLD
    rank = comm.Get_rank()
    size = comm.Get_size()
    with open(input_file) as fx:
        srr_lines = [l.strip() for l in fx.readlines()]
    srr_list = list(itertools.islice(srr_lines, rank, None, size))
    grp_srr = [list(x) for x in grouper(srr_list, GROUP_SIZE)]
    ret_codes = ""
    for srr_lx in grp_srr:
        srr_lx = [x for x in srr_lx if x is not None]
        r_codes = run_gene_expr(srr_lx, paired_flag)
        ret_codes += "".join(["\t".join(rx) + "\n" for rx in r_codes])
    ret_codes_all = None
    comm.Gather(ret_codes, ret_codes_all, root=0)
    if rank == 0:
        print(ret_codes_all)
    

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


