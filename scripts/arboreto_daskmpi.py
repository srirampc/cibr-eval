import time as tx
import pandas as pd
import sys

from distributed import Client
from distributed.metrics import time

from arboreto.utils import load_tf_names
from arboreto.algo import grnboost2

import dask_mpi as dmpi

dmpi.initialize()
cargs = sys.argv[1:]
nproc = int(cargs[0])
in_file = cargs[1]
tf_file = cargs[2]
out_file = cargs[3]
with Client() as cx:

    start = time()
    while len(cx.scheduler_info()["workers"]) != nproc-2:
        assert time() < start + 10
        tx.sleep(0.2)

    #in_file  = 'net1_expression_data.tsv'
    #tf_file  = 'net1_transcription_factors.tsv'
    #out_file = 'net1_grn_output.tsv'

    # ex_matrix is a DataFrame with gene names as column names
    ex_matrix = pd.read_csv(in_file, sep='\t')

    # tf_names is read using a utility function included in Arboreto
    tf_names = load_tf_names(tf_file)

    # compute the GRN
    network = grnboost2(expression_data=ex_matrix,
                       tf_names=tf_names,
                       client_or_address=cx)

    # write the GRN to file
    network.to_csv(out_file, sep='\t', index=False, header=False)
