# kg4vasp_para_sym_spin
This is for electrical and thermal conductivity calculation based on the kg4vasp package
The original code is from Di Paola: https://github.com/conodipaola/kg4vasp
We use the method from a GitHub project (https://github.com/octalduck/cs-kg4vasp) to include the spin-polarised case. So, you must include the keyword NISS = 1 (non-spin-polarised) or NISS = 2 (spin-polarised) in the INPUT file.
