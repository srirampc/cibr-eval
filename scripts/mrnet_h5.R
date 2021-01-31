library(minet)
library(rhdf5)

loadhdf5data <- function(h5File) {

    listing <- h5ls(h5File)
    # Find all data nodes, values are stored in *_values and corresponding column
    # titles in *_items
    data_nodes <- grep("_values", listing$name)
    name_nodes <- grep("_items", listing$name)
    data_paths = paste(listing$group[data_nodes], listing$name[data_nodes], sep = "/")
    name_paths = paste(listing$group[name_nodes], listing$name[name_nodes], sep = "/")
    columns = list()
    for (idx in seq(data_paths)) {
      # NOTE: matrices returned by h5read have to be transposed to obtain
      # required Fortran order!
      data <- data.frame(t(h5read(h5File, data_paths[idx])))
      names <- t(h5read(h5File, name_paths[idx]))
      entry <- data.frame(data)
      colnames(entry) <- names
      columns <- append(columns, entry)
    }

    data <- data.frame(columns)

    return(data)
}


run.minet <- function(h5.fname, out.fname) {
   # exp_tab <- read.table(exp.fname , skip = 3, as.is = T)
   #rownames(exp_tab) <- exp_tab[,1]
   #dt <- dim(exp_tab)
   #exp_tab <- exp_tab[,3:dt[2]]

   exp_tab = loadhdf5data(h5.fname)
   rnames = h5read(h5.fname, "array/axis1")
   rownames(exp_tab) = rnames
   print(exp_tab[1:5, 1:5])
   exp_tab <- t(exp_tab)
   mim = minet::build.mim(exp_tab,estimator="spearman")
   net = minet::mrnet(mim)
   write.table(net, file=out.fname)
}

args = commandArgs(trailingOnly=TRUE)
options(stringsAsFactors=FALSE)
print(length(args))
print(args)
if (length(args) >= 2) {
    run.minet(args[1], args[2])
}

