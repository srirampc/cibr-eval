shhh <- suppressPackageStartupMessages # It's a library, so shhh!
shhh(library(argparser, quietly=TRUE))
shhh(library(dplyr))

precent_coverage <- function(srr_name) {
    pre_file = paste(srr_name, "/stringtie/hisat2/", "t_data.ctab", 
             sep="")
    post_file = paste(srr_name, "/stringtie/trimg2/", "t_data.ctab", 
              sep="")
    tx = read.table(pre_file, sep="\t",header=T, quote = "\"")
    covered1 = tx %>% select(gene_id, cov) %>% 
        group_by(gene_id) %>%  summarise(expr=sum(cov)) %>% filter(expr!=0)
    missed1 = tx %>% select(gene_id, cov) %>% 
        group_by(gene_id) %>%  summarise(expr=sum(cov)) %>% filter(expr==0)
    ncovered = covered1 %>%  nrow
    nmissed = missed1 %>%  nrow
    ntotal = sum(nrow(covered1), nrow(missed1))
    p1 = ncovered*100/ntotal
    
    tx = read.table(post_file, sep="\t",header=T, quote = "\"")
    covered2 = tx %>% select(gene_id, cov) %>% 
        group_by(gene_id) %>%  summarise(expr=sum(cov)) %>% filter(expr!=0)
    missed2 = tx %>% select(gene_id, cov) %>% 
        group_by(gene_id) %>%  summarise(expr=sum(cov)) %>% filter(expr==0)
    ncovered = covered2 %>%  nrow
    nmissed = missed2 %>%  nrow
    ntotal = sum(nrow(covered2), nrow(missed2))
    p2 = ncovered*100/ntotal
    
    rx = full_join(covered1, covered2, by="gene_id")

cat(srr_name, p1, p2, sum(is.na(rx$expr.x)), sum(is.na(rx$expr.y)),
    sum(!is.na(rx$expr.x) & !is.na(rx$expr.y)),
    sum(rx[is.na(rx$expr.y) & !is.na(rx$expr.x), 
     "expr.x"]) * 100 / sum(rx[!is.na(rx$expr.x), "expr.x"]), 
    "\n")
}

# Create a parser
p <- arg_parser(
    "Compute gene coverage as the percentage of genes with non-zero expression")

# Add command line arguments
p <- add_argument(p, "srr_name", help="Root directory of datasets", type="character")

# Parse the command line arguments
argv <- parse_args(p)

precent_coverage(argv$srr_name)
