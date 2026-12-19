#!/bin/bash
#SBATCH -J Al-tst_kg10
#SBATCH --nodes=2
#SBATCH --ntasks-per-node=10
#SBATCH --time=9:00:00
#SBATCH --output=%J.log

# load the environment

cd $SLURM_SUBMIT_DIR

mpirun -np 20 /public/home/kfkt5/yyin/download/softwares/kg4vasp_parra/src/kg4vasp.x
