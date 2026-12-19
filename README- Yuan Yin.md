Modified by Yuan Yin, 06/2026

This package includes a parallel version of KG4VASP.
My environment is mpirun (Open MPI) 4.1.4/5.0.0
Check the Makefile in the path /src to make sure the F90=mpifort or other compilers work on your system.
The sum_rule.f90 and sigma_real_dc.f90 files are ignored during compilation. Thus, the output files are now kappa_vs_freq.dat, L11_vs_freq.dat, L12_vs_freq.dat, and L22_vs_freq.dat.
The structure of kappa_vs_freq.dat includes freq (eV) in the 1st column, xx (11), yy (22), zz(33), and TRACE/3 (average for 3 directions) for the other columns.
The structure of L11_vs_freq.dat includes freq (eV), 11, 12, 13, 21, 22, 23, 31, 32, 33, and TRACE/3 (average for 11, 22, and 33) columns.
Thermal conductivity can be obtained by plotting the freq (eV) against TRACE/3 in the kappa_vs_freq.dat file.
Electrical conductivity can be obtained by plotting the freq (eV) against TRACE/3 in the L11_vs_freq.dat file.

Be careful when extrapolating the frequency-dependent profiles for electrical/thermal conductivities to zero frequency.
1) First, you need to ignore the extremely high/low values at very low frequencies (e.g., 0.0001, 0.001, and 0.002 eV).
2) Then, the parameter GAUS_SIGMA is very important; tests on this parameter must be done from 0.005 to 0.01 to ~0.3 eV.
3) In the end, you will find that the frequency-dependent curves converge to an electrical/thermal conductivity value at low frequencies, but the noise becomes strong.

There are two Fortran files in the path of /src, sigma_real.f90_para_asym and sigma_real.f90_para_sym. They are the asymmetric and symmetric dynamic Onsager coefficients in the Kubo-Greenwood equation. You can copy each of them to sigma_real.f90 file to recompile the code.
The current default version uses the symmetric formalism of the KG equation, which is different from the original code from Di Paola.

e.g.,
in the path/src

a) make clean

b) cp sigma_real_para_sym_spin.f90 sigma_real.f90

c) make	

There is an example for aluminium (Benchmark-Al-from GreeKuP) in the folder of 'examples'

!) Remember that kg4vasp.x requires a huge amount of memory during calculation. A typical setting for a nabla.dat (bin) file of 47 GB requires a memory of 21Gb/core, and the calculation costs 6 minutes.
For a nabla.dat (bin) file of 27 GB, it requires a memory of 12 GB/core, and the calculation costs 4 min.


Update to include spin, 12/18/2026

We use the method from a GitHub project (https://github.com/octalduck/cs-kg4vasp) to include the spin-polarised case. So, you must include the keyword NISS = 1 or 2 (1 is non-spin-polarised, 2 is spin-polarised) in the INPUT file.


Here I provide two typical INPUT and script files:	
xxxxxxxxxxxxxxxxxxxxxxxxxxx	
1) INPUT	
####  INPUT FILE PARAMETERS	
SYSTEM= b2FeSi136g4kk	
NBANDS= 1440     # total number of bands	
FILE_NABLA=nabla.dat	
NABLA_BIN=TRUE     # binary file to save storage and time	
NKPOINTS= 32       # total number of kpoints 	
NISS = 1           # 1 is for non-spin-polarised case, 2 is for spin-polarised case	
NP_FREQ= 200	
DELTAE= 1.0D-2      # degeneracy threshold for energies; I would suggest a value of 0.05-0.001.  	
MAX_FREQ= 1.0	
MIN_FREQ= 0.001	
GAUS_SIGMA= 0.01    # standard deviation for Gaussian repres. of delta function in eV. Do many tests from 0.01 to 0.2, depending on your system	
VOLUME= 2046.28    # in Angstrom^3	
DEGAUSS= 0.3447       # electronic temperature (degauss in QE, sigma for VASP) in eV 
INTRA_BAND=TRUE  
FERMI_ENERGY= 17.2763  # in eV
FROM_VASP=TRUE  
OCC_FROM_CODE=TRUE
N_ELECTRON= 2250

xxxxxxxxxxxxxxxxxxxxxxxxx
2) kg.sh
#!/bin/bash
#SBATCH -J b2fesi4kk_kg50t01
#SBATCH --nodes=2
#SBATCH --ntasks-per-node=10
#SBATCH --time=9:00:00
#SBATCH --output=%J.log

# load the environment
module load mpi/openmpi/5.0.0-gcc-11.4.0-ch4
cd $SLURM_SUBMIT_DIR

mpirun -np 20 /public/home/kfkt5/yyin/download/softwares/kg4vasp_parra/src/kg4vasp.x



