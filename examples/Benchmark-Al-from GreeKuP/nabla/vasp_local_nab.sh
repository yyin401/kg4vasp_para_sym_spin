#!/bin/bash
#SBATCH -J Al-tst-kg4vasp
#SBATCH --nodes=2
#SBATCH --ntasks-per-node=32
#SBATCH --time=999:00:00
#SBATCH --output=%J.log

# load the environment
module purge
export PATH=/public/home/kfkt5/yyin/download/softwares/vasp544/bin:/public/home/kfkt5/anaconda3/envs/py27/bin:/public/home/kfkt5/yyin/download/softwares/qvasp-v2.21/exefile/Tools/USERTooLs/vtstscripts:/public/home/kfkt5/yyin/download/softwares/qvasp-v2.21://public/home/kfkt5/yyin/download/softwares/ab/bin:/public/home/kfkt5/yyin/download/softwares/vasp544/bin:/public/home/kfkt5/yyin/download/softwares/vaspkit.1.5.1/bin:/opt/rocm/opencl/bin/x86_64/:/opt/hpc/software/mpi/hpcx/v2.4.1/gcc-7.3.1/bin:/opt/hpc/software/mpi/hpcx/v2.4.1/hcoll/bin:/opt/hpc/software/mpi/hpcx/v2.4.1/ucx_without_rocm/bin:/opt/rocm/bin:/opt/rocm/hcc/bin:/opt/rocm/hip/bin:/opt/rh/devtoolset-7/root/usr/bin:/usr/lib64/qt-3.3/bin:/opt/gridview/pmix/bin:/opt/gridview/pmix/sbin:/public/home/kfkt5/perl5/bin:/opt/gridview/slurm/bin:/opt/gridview/slurm/sbin:/opt/gridview/munge/bin:/opt/gridview/munge/sbin:/opt/gridview/clusquota//bin:/opt/gridview/clusquota//sbin:/opt/clusconf/sbin:/opt/clusconf/bin:/usr/bin:/bin:/usr/sbin:/sbin:/usr/local/sbin:/public/home/kfkt5/.local/bin:/public/home/kfkt5/bin
module load compiler/intel/2017.5.239
module load mpi/intelmpi/2017.4.239

mpirun -np 64 vasp_std
