#!/bin/bash
#SBATCH -J Al-tst_kg02
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=20
#SBATCH --time=9:00:00
#SBATCH --output=%J.log

# load the environment

cd $SLURM_SUBMIT_DIR

mpirun -np 20 /public/home/kfkt5/yyin/download/softwares/kg4vasp_parra/src/kg4vasp.x
