import time as tx
import pandas as pd
import sys

from distributed import Client
from distributed.metrics import time

from arboreto.utils import load_tf_names
from arboreto.algo import grnboost2

from mpi4py import MPI
import dmpi


if __name__ == "__main__":
    comm = MPI.COMM_WORLD
    rank = comm.Get_rank()
    nproc = comm.Get_size()
    cargs = sys.argv[1:]
    if rank == 0:
        print("ARGS : ", cargs)
    in_file = cargs[0]
    tf_file = cargs[1]
    out_file = cargs[2]

    dmpi.initialize(local_directory="/tmp/")

    with Client() as cx:
        #
        start = time()
        tx.sleep(0.2)
        print("CX   : ", nproc, len(cx.scheduler_info()["workers"]))
        while len(cx.scheduler_info()["workers"]) != nproc-2:
            assert time() < start + 10
            tx.sleep(0.2)
        print("CX   : ", nproc, len(cx.scheduler_info()["workers"]))
            
        #in_file  = 'net1_expression_data.tsv'
        #tf_file  = 'net1_transcription_factors.tsv'
        #out_file = 'net1_grn_output.tsv'
        #    
        # ex_matrix is a DataFrame with gene names as column names
        ex_matrix = pd.read_csv(in_file, sep='\t')
            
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
