shhh <- suppressPackageStartupMessages # It's a library, so shhh!
shhh(library(argparser, quietly=TRUE))
shhh(library(qrqc))
shhh(library(stringr))

qrqc_stats = function(srr_name, pre1.fastq, pre2.fastq, post1.fastq, post2.fastq) {

    px1 = getSeqlen(pre1.fastq)
    px2 = getSeqlen(pre2.fastq)
    py1 = getSeqlen(post1.fastq)
    py2 = getSeqlen(post2.fastq)

    post_size = sum(c(py1$length * py1$count), c(py2$length * py2$count))
    pre_size = sum(c(px1$length * px1$count), c(px2$length * px2$count))
    pct_remain = post_size*100/pre_size

    px_avg = pre_size/sum(px1$count, px2$count)
    py_avg = post_size/sum(py1$count, py2$count)

    px_count = px1$count + px2$count
    px_sum = rep(0, length(px1$length))
    px_sum[1] = px_count[1]
    for (i in 2:length(px_count)) {
            px_sum[i] = px_sum[i-1] + px_count[i]
    }
    px_half_point = sum(px_count)/2
    px_median_point = 1
    for (j in 1:length(px_sum)) {
        if(px_sum[j] > px_half_point) {
            px_median_point = j;
            break;
        }
    }
    px_median_length = px1$length[px_median_point]

    py_count = py1$count + py2$count
    py_sum = rep(0, length(py1$length))
    py_sum[1] = py_count[1]
    for(i in 2:length(py_count)){
        py_sum[i] = py_sum[i-1] + py_count[i]
    }
    py_half_point = sum(py_count)/2
    py_median_point = 1
    for(j in 1:length(py_sum)) {
       if(py_sum[j] > py_half_point) {
           py_median_point = j;
           break;
       }
    }

    py_median_length = if(py_median_point > 1) {
        pa = py1$length[py_median_point - 1]
        pb = (py_half_point - py_sum[py_median_point - 1])
        pb = pb / py_count[py_median_point]
        pa + pb
    } else {
        py1$length[1]
    }

    cat(srr_name, pre_size, post_size, pct_remain, px_avg,
            py_avg, px_median_length, py_median_length, "\n")

}

run_fqtools_count = function(fname, 
    cmd = "/nv/hswarm1/schockalingam6/bin/fqtools") {
    cmd.sout = system2(cmd, args=c("count", fname), stdout=T)      
    lx = lapply(str_split(cmd.sout, "\t"), as.numeric)
    as.numeric(lx)
}

run_fqtools_ltab = function(fname, 
       cmd = "/nv/hswarm1/schockalingam6/bin/fqtools") {
  cmd.sout = system2(cmd, args=c("lengthtab", fname), stdout=T)      
  lx = lapply(str_split(cmd.sout, "\t"), as.numeric)
  vlx = t(as.data.frame(lx, col.names=1:length(lx)))
  maxl = max(vlx[,1])
  vxlen = rep(0, maxl)
  for(i in 1:length(vlx[,1])){
      vxlen[vlx[i,1]] = vlx[i,2]
  }
   vxlen
}
fqtools_stat_single=function(srr_name, pre1.fastq, post1.fastq ) {
    pre1.length_cts = run_fqtools_ltab(pre1.fastq)
    post1.length_cts = run_fqtools_ltab(post1.fastq)
    #pre1.count = run_fqtools_count(pre1.fastq)
    #post1.count = run_fqtools_count(post1.fastq)


    px_count = pre1.length_cts 
    pre_size = sum(1:length(px_count) * px_count)
    px_sum = rep(0, length(px_count))
    px_sum[1] = px_count[1]
    for (i in 2:length(px_count)) {
            px_sum[i] = px_sum[i-1] + px_count[i]
    }
    px_half_point = sum(px_count)/2
    px_median_point = 1
    for (j in 1:length(px_sum)) {
        if(px_sum[j] > px_half_point) {
            px_median_point = j;
            break;
        }
    }
    px_median_length = j
    px_avg = pre_size/sum(px_count)
    
    py_count = post1.length_cts 
    post_size = sum(1:length(py_count) * py_count)
    py_sum = rep(0, length(py_count))
    py_sum[1] = py_count[1]
    for(i in 2:length(py_count)){
        py_sum[i] = py_sum[i-1] + py_count[i]
    }
    py_half_point = sum(py_count)/2
    py_median_point = 1
    for(j in 1:length(py_sum)) {
       if(py_sum[j] > py_half_point) {
           py_median_point = j;
           break;
       }
    }

    py_median_length = if(py_median_point > 1) {
        pa = py_median_point - 1
        pb = (py_half_point - py_sum[py_median_point - 1])
        pb = pb / py_count[py_median_point]
        pa + pb
    } else {
       1
    }
    py_avg = post_size/sum(py_count)

    pct_remain = post_size*100/pre_size
    cat(srr_name, sum(px_count), sum(py_count), pre_size, post_size, 
	pct_remain, px_avg, py_avg, px_median_length, py_median_length, "\n")
}

fqtools_stat=function(srr_name, pre1.fastq, pre2.fastq, post1.fastq, post2.fastq) {
    pre1.length_cts = run_fqtools_ltab(pre1.fastq)
    pre2.length_cts = run_fqtools_ltab(pre2.fastq)
    post1.length_cts = run_fqtools_ltab(post1.fastq)
    post2.length_cts = run_fqtools_ltab(post2.fastq)
    #pre1.count = run_fqtools_count(pre1.fastq)
    #pre2.count = run_fqtools_count(pre2.fastq)
    #post1.count = run_fqtools_count(post1.fastq)
    #post2.count = run_fqtools_count(post2.fastq)


    px_count = pre1.length_cts + pre2.length_cts
    pre_size = sum(1:length(px_count) * px_count)
    px_sum = rep(0, length(px_count))
    px_sum[1] = px_count[1]
    for (i in 2:length(px_count)) {
            px_sum[i] = px_sum[i-1] + px_count[i]
    }
    px_half_point = sum(px_count)/2
    px_median_point = 1
    for (j in 1:length(px_sum)) {
        if(px_sum[j] > px_half_point) {
            px_median_point = j;
            break;
        }
    }
    px_median_length = j
    px_avg = pre_size/sum(px_count)
    
    py_count = post1.length_cts + post2.length_cts
    post_size = sum(1:length(py_count) * py_count)
    py_sum = rep(0, length(py_count))
    py_sum[1] = py_count[1]
    for(i in 2:length(py_count)){
        py_sum[i] = py_sum[i-1] + py_count[i]
    }
    py_half_point = sum(py_count)/2
    py_median_point = 1
    for(j in 1:length(py_sum)) {
       if(py_sum[j] > py_half_point) {
           py_median_point = j;
           break;
       }
    }

    py_median_length = if(py_median_point > 1) {
        pa = py_median_point - 1
        pb = (py_half_point - py_sum[py_median_point - 1])
        pb = pb / py_count[py_median_point]
        pa + pb
    } else {
       1
    }
    py_avg = post_size/sum(py_count)

    pct_remain = post_size*100/pre_size
    cat(srr_name, sum(px_count), sum(py_count), pre_size, post_size, 
	pct_remain, px_avg, py_avg, px_median_length, py_median_length, "\n")
}

#    pre1.fastq = readSeqFile(paste(srr_name, "/", srr_name, "_1.fastq.gz", sep=""))
#    pre2.fastq = readSeqFile(paste(srr_name, "/", srr_name, "_2.fastq.gz", sep=""))
#    post1.fastq = readSeqFile(paste(srr_name, "/trimg/", srr_name,
#                                    "_1_val_1.fq.gz", sep=""))
#    post2.fastq = readSeqFile(paste(srr_name, "/trimg/", srr_name,
#                                    "_1_val_2.fq.gz", sep=""))

main = function(srr_name, pre1.fastq, pre2.fastq, post1.fastq, post2.fastq){
    if(!is.na(post1.fastq) && !is.na(post2.fastq)){
        fqtools_stat(srr_name, pre1.fastq, pre2.fastq, post1.fastq, post2.fastq)
    } else {
        fqtools_stat_single(srr_name, pre1.fastq, post1.fastq)
    }
}
# Create a parser
p <- arg_parser("Compute Read statistics before and after trimming")

# Add command line arguments
p <- add_argument(p, "srr_name",
          help="Root directory of datasets", type="character")
p <- add_argument(p, "pre1_fastq",
          help="FASTQ before trimming", type="character")
p <- add_argument(p, "post1_fastq",
          help="FASTQ after trimming", type="character")
p <- add_argument(p, "--pre2_fastq", short="-r",
          help="Paired FASTQ before trimming", type="character", default=NA)
p <- add_argument(p, "--post2_fastq", short="-s",
          help="Paired FASTQ after trimming", type="character", default=NA)

# Parse the command line arguments
argv <- parse_args(p)

srr_name = argv$srr_name
pre1_fastq = argv$pre1_fastq
pre2_fastq = argv$pre2_fastq
post1_fastq = argv$post1_fastq
post2_fastq = argv$post2_fastq
main(srr_name, pre1_fastq, pre2_fastq, post1_fastq, post2_fastq)
