#!/bin/bash
#SBATCH -J tst
#SBATCH --nodes=2
#SBATCH --ntasks-per-node=32
#SBATCH --time=99:00:00
#SBATCH --output=%J.log

# load the environment
module purge
export PATH=/public/home/kfkt5/yyin/download/softwares/vasp544_greku/bin:${PATH}
module load compiler/intel/2017.5.239
module load mpi/intelmpi/2017.4.239

mpirun -np 64 vasp_gk
