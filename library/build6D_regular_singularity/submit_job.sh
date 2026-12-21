#!/bin/bash -l

#SBATCH --nodes=20
#SBATCH --ntasks-per-node=8
#SBATCH --cpus-per-task=9
#SBATCH --time=5:00:00
#SBATCH --export=NONE
#SBATCH --job-name=6D_regular_const


unset SLURM_EXPORT_ENV

# set number of threads to requested cpus-per-task
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
# for Slurm version >22.05: cpus-per-task has to be set again for srun
export SRUN_CPUS_PER_TASK=$SLURM_CPUS_PER_TASK


export OMP_SCHEDULE=dynamic

module load cmake/3.23.1
module load openmpi/4.1.2-gcc11.2.0
module load  vtune/2023.2.0 

srun ./runConstCoeff