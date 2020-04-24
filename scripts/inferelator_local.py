# Load modules
import sys
import json
from inferelator import utils
from inferelator.distributed.inferelator_mp import MPControl

from inferelator import workflow

# Set verbosity level to "Talky"
utils.Debug.set_verbose_level(1)

# Set the location of the input data and the desired location of the output files
with open(sys.argv[1]) as json_file:
    INPUT_CONFIG = json.load(json_file)
n_cores_local = int(sys.argv[2])
local_engine = True

# Set the location of the input data and the desired location of the output files
# DATA_DIR = '/nv/hswarm1/schockalingam6/data2/CIBR/datasets/inferelator/data/yeast/'
# OUTPUT_DIR = '/nv/hswarm1/schockalingam6/data2/CIBR/output/inferelator/yeast/'
# EXPRESSION_FILE_NAME = 'yeast_microarray_expression.tsv.gz'
# META_DATA_FILE_NAME = 'yeast_microarray_meta_data.tsv'
# PRIORS_FILE_NAME = 'gold_standard.tsv'
# GOLD_STANDARD_FILE_NAME = 'gold_standard.tsv'
# TF_LIST_FILE_NAME = 'tf_names_restrict.tsv'
# GENE_METADATA_FILE_NAME = 'orfs.tsv'
# GENE_METADATA_COLUMN = 'SystematicName'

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

# Multiprocessing uses the pathos implementation of multiprocessing (with dill instead of cPickle)
# This is suited for a single computer but will not work on a distributed cluster


#if __name__ == '__main__' and local_engine:
print("Start multiproessing")
MPControl.set_multiprocess_engine("multiprocessing")
MPControl.client.processes = n_cores_local
MPControl.connect()
print("MP Control connected : ", MPControl.client.processes, MPControl.client.chunk)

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

# Inference with BBSR (crossvalidation)
# Run the regression 10 times and hold 20% of the gold standard out of the priors for testing each time
if 'BBSRCV' in RUN_METHOD and GOLD_STANDARD_FILE_NAME is not None:
    for random_seed in CV_SEEDS:
        worker = workflow.inferelator_workflow(regression="bbsr", workflow="tfa")
        worker = set_up_workflow(worker)
        worker.split_gold_standard_for_crossvalidation = True
        worker.cv_split_ratio = 0.2
        worker.random_seed = random_seed
        worker.append_to_path('output_dir', 'bbsr_cv_' + str(random_seed))
        worker.run()
        del worker

# Inference with Elastic Net (crossvalidation)
# Run the regression 10 times and hold 20% of the gold standard out of the priors for testing each time
if 'ELASTICCV' in RUN_METHOD and GOLD_STANDARD_FILE_NAME is not None:
    for random_seed in CV_SEEDS:
        worker = workflow.inferelator_workflow(regression="elasticnet", workflow="tfa")
        worker = set_up_workflow(worker)
        worker.split_gold_standard_for_crossvalidation = True
        worker.cv_split_ratio = 0.2
        worker.random_seed = random_seed
        worker.append_to_path('output_dir', 'elasticnet_cv_' + str(random_seed))
        worker.run()
        del worker

# Final network
if 'FINAL' in RUN_METHOD:
    worker = workflow.inferelator_workflow(regression="bbsr", workflow="tfa")
    worker = set_up_workflow(worker)
    worker.append_to_path('output_dir', 'final')
    worker.split_gold_standard_for_crossvalidation = False
    worker.cv_split_ratio = None
    worker.num_bootstraps = NUM_BOOTSTRAPS
    worker.random_seed = 100
    final_network = worker.run()
    del worker
