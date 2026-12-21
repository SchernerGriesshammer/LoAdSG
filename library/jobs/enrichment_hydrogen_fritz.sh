#!/bin/bash -l
# Fritz (NHR@FAU), one whole node: 8 MPI processes x 9 OpenMP threads = 72 cores.
# Hydrogen with enrichment (zeta = 1.2 as in the last run), LOBPCG, no operator shift (c_hat = 0), mu = -270 < lambda_1 = -225.
#
# Build once on the login node (3D, abbrevi.h unchanged):
#   module load cmake/4.0.3 openmpi/5.0.8-nvhpc25.5
#   cd ~/build_hydrogen/LoAdSG/library && mkdir -p build_enrichment_hydrogen && cd build_enrichment_hydrogen
#   cmake .. -DMPI_ON=ON -DOPENMP_ON=ON -DMAIN_FILE=mainfiles/enrichment_hydrogen.cpp && make -j
# Submit from library/build_enrichment_hydrogen:
#   sbatch ../jobs/enrichment_hydrogen_fritz.sh
# The result file is written to library/results/ (header + table), the job log to hydrogen_lobpcg.o<jobid>.
#
#SBATCH --job-name=hydrogen_lobpcg
#SBATCH --partition=singlenode
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=8
#SBATCH --cpus-per-task=9
#SBATCH --time=24:00:00
#SBATCH --output=hydrogen_lobpcg.o%j
#SBATCH --export=NONE

unset SLURM_EXPORT_ENV
module load openmpi/5.0.8-nvhpc25.5   # same modules as for the build

export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OMP_PLACES=cores
export OMP_PROC_BIND=close

# arguments (enrichment_hydrogen.cpp):
#  zeta  mu    l_start l_end cg_eps stable verbose mc_samples c_center subtract cellcoupling seed      qmc lobpcg c_hat
ARGS="1.2  -270  2       8     1e-12  1      0       100        1000     1        1            649454244 1   1      0"

srun --cpus-per-task=$SLURM_CPUS_PER_TASK --cpu-bind=cores ./run $ARGS
