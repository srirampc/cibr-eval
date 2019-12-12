module load anaconda3
conda create --name arboreto-env
source activate arboreto-env
# https://docs.dask.org/en/latest/install.html#conda
conda install dask-core
# https://distributed.dask.org/en/latest/install.html
conda install distributed -c conda-forge
# https://jobqueue.dask.org/en/latest/install.html#conda
conda install dask-jobqueue -c conda-forge
# https://arboreto.readthedocs.io/en/latest/installation.html
conda install -c bioconda arboreto

# http://mpi.dask.org/en/latest/
conda install dask-mpi -c conda-forge


