import time as tx
import pandas as pd
import sys
import os

import multiprocessing.popen_spawn_posix
from distributed import Client, LocalCluster
from distributed.metrics import time

from arboreto.utils import load_tf_names
from arboreto.algo import grnboost2


if __name__ == "__main__":
    cargs = sys.argv[1:]
    print("ARGS : ", cargs)
    in_file = cargs[0]
    tf_file = cargs[1]
    out_file = cargs[2]
    nworkers = int(cargs[3])
    tmp_dir = os.getenv('TMPDIR')

    with Client(LocalCluster(n_workers=nworkers,threads_per_worker=1,local_directory=tmp_dir)) as cx:
        #
        start = time()
 
        # ex_matrix is a DataFrame with gene names as column names
        if in_file.endswith("tsv"):
            ex_matrix = pd.read_csv(in_file, sep='\t')
        elif in_file.endswith("h5"):
            df = pd.read_hdf(in_file)
            ex_matrix = df.T
        else:
            sys.exit(0)
            
        # tf_names is read using a utility function included in Arboreto
        tf_names = load_tf_names(tf_file)
        print("CX   : Running GRN Boost")
        # compute the GRN
        network = grnboost2(expression_data=ex_matrix.to_numpy(),
                            tf_names=tf_names,
                            gene_names=ex_matrix.columns,
                            client_or_address=cx)
            
        # write the GRN to file
        network.to_csv(out_file, sep='\t', index=False, header=False)
