# Load modules
import sys
import time as tmx
import json
import dmpi
from distributed import Client
from distributed.metrics import time

from inferelator import utils
from inferelator.distributed import AbstractController
from inferelator.distributed.inferelator_mp import MPControl

from inferelator import workflow
from mpi4py import MPI

# Set verbosity level to "Talky"
utils.Debug.set_verbose_level(1)

# Set the location of the input data and the desired location of the output files
with open(sys.argv[1]) as json_file:
    INPUT_CONFIG = json.load(json_file)

COMM = MPI.COMM_WORLD
RANK = COMM.Get_rank()
NPROC = COMM.Get_size()
if RANK == 0:
    print("RUN ARGS : ", INPUT_CONFIG)

DATA_DIR = INPUT_CONFIG['DATA_DIR']
OUTPUT_DIR = INPUT_CONFIG['OUTPUT_DIR']
EXPRESSION_FILE_NAME = INPUT_CONFIG['EXPRESSION_FILE_NAME']
TF_LIST_FILE_NAME = INPUT_CONFIG['TF_LIST_FILE_NAME']
PRIORS_FILE_NAME = INPUT_CONFIG['PRIORS_FILE_NAME'] if 'PRIORS_FILE_NAME' in INPUT_CONFIG else None
META_DATA_FILE_NAME = INPUT_CONFIG['META_DATA_FILE_NAME'] if 'META_DATA_FILE_NAME' in INPUT_CONFIG else None
GOLD_STANDARD_FILE_NAME = INPUT_CONFIG['GOLD_STANDARD_FILE_NAME'] if 'GOLD_STANDARD_FILE_NAME' in INPUT_CONFIG else None
GENE_METADATA_FILE_NAME = INPUT_CONFIG['GENE_METADATA_FILE_NAME'] if 'GENE_METADATA_FILE_NAME' in INPUT_CONFIG else None
GENE_METADATA_COLUMN = INPUT_CONFIG['GENE_METADATA_COLUMN'] if 'GENE_METADATA_COLUMN' in INPUT_CONFIG else None
RUN_METHOD = INPUT_CONFIG['RUN_METHOD'] if 'RUN_METHOD' in INPUT_CONFIG else ['BBSRCV', 'ELASTICCV', 'FINAL']
NUM_BOOTSTRAPS = int(INPUT_CONFIG['NUM_BOOTSTRAPS']) if 'NUM_BOOTSTRAPS' in INPUT_CONFIG else 50
CV_SEEDS = list(range(42,52))


class DaskMPIController(AbstractController):
    _controller_name = "dask-mpi-cluster"
    _controller_dask = True
    is_master = True
    client = None
    # The dask cluster object
    num_process = None

    @classmethod
    def connect(cls, *args, **kwargs):
        cls.client = Client()
        start = time()
        while len(cls.client.scheduler_info()["workers"]) != NPROC-2:
            assert time() < start + 10
            tmx.sleep(0.2)
        print("All Workers Online")
        cls.num_process = NPROC - 2

    @classmethod
    def shutdown(cls):
        # No need to do this for dask mpi
        # This will be done by the atexit signal at daskmpi
        #cls.client.close()
        return True

    @classmethod
    def map(cls, func, *args, **kwargs):
        raise NotImplementedError

    @classmethod
    def sync_processes(self, *args, **kwargs):
        """
        This is a thing for KVS. Just return True.
        """
        return True

    @classmethod
    def is_dask(cls):
        """
        Block when something asks if this is a dask function until the workers are alive
        """
        
        if len(cls.client.scheduler_info()["workers"]) > 0:
            return True

        sleep_time = 0
        while len(cls.client.scheduler_info()["workers"]) == 0:
            tmx.sleep(1)
            if sleep_time % 60 == 0:
                utils.Debug.vprint("Awaiting workers ({sleep_time} seconds elapsed)".format(sleep_time=sleep_time),
                                   level=0)
            sleep_time += 1

        return True


# Define the general run parameters

def set_up_workflow(wkf):
    wkf.input_dir = DATA_DIR
    wkf.output_dir = OUTPUT_DIR
    wkf.expression_matrix_file = EXPRESSION_FILE_NAME
    wkf.meta_data_file = META_DATA_FILE_NAME
    wkf.tf_names_file = TF_LIST_FILE_NAME
    if PRIORS_FILE_NAME is not None:
        wkf.priors_file = PRIORS_FILE_NAME
    else:
        wkf.use_no_prior = True  # bool
    if GOLD_STANDARD_FILE_NAME is not None:
        wkf.gold_standard_file = GOLD_STANDARD_FILE_NAME
    else:
        wkf.use_no_gold_standard = True  # bool
    wkf.gene_metadata_file = GENE_METADATA_FILE_NAME
    wkf.gene_list_index = GENE_METADATA_COLUMN
    wkf.expression_matrix_columns_are_genes = False
    wkf.num_bootstraps = 5
    return wkf

dmpi.initialize(local_directory="/tmp/")
MPControl.set_multiprocess_engine(DaskMPIController)
MPControl.num_process = NPROC
MPControl.connect()

if 'BBSRCV' in RUN_METHOD and GOLD_STANDARD_FILE_NAME is not None:
    # Inference with BBSR (crossvalidation)
    # Run the regression 10 times and hold 20% of the gold standard out of the priors for testing each time
    for random_seed in CV_SEEDS:
        worker = workflow.inferelator_workflow(regression="bbsr", workflow="tfa")
        worker = set_up_workflow(worker)
        worker.split_gold_standard_for_crossvalidation = True
        worker.cv_split_ratio = 0.2
        worker.random_seed = random_seed
        worker.append_to_path('output_dir', 'bbsr_cv_' + str(random_seed))
        worker.run()
        del worker

if 'ELASTICCV' in RUN_METHOD and GOLD_STANDARD_FILE_NAME is not None:
    # Inference with Elastic Net (crossvalidation)
    # Run the regression 10 times and hold 20% of the gold standard out of the priors for testing each time
    for random_seed in CV_SEEDS:
        worker = workflow.inferelator_workflow(regression="elasticnet", workflow="tfa")
        worker = set_up_workflow(worker)
        worker.split_gold_standard_for_crossvalidation = True
        worker.cv_split_ratio = 0.2
        worker.random_seed = random_seed
        worker.append_to_path('output_dir', 'elasticnet_cv_' + str(random_seed))
        worker.run()
        del worker

if 'FINAL' in RUN_METHOD:
    # Final network
    worker = workflow.inferelator_workflow(regression="bbsr", workflow="tfa")
    worker = set_up_workflow(worker)
    worker.append_to_path('output_dir', 'final')
    worker.split_gold_standard_for_crossvalidation = False
    worker.cv_split_ratio = None
    worker.num_bootstraps = NUM_BOOTSTRAPS
    worker.random_seed = 100
    final_network = worker.run()
    del worker
