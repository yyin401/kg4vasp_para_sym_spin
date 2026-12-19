# kg4vasp_para_sym_spin
This is for electrical and thermal conductivity calculations based on the kg4vasp package.

The original code is from Di Paola: https://github.com/conodipaola/kg4vasp

We use the method from a GitHub project (https://github.com/octalduck/cs-kg4vasp) to include the spin-polarised case. So, you must include the keyword NISS = 1 (non-spin-polarised) or NISS = 2 (spin-polarised) in the INPUT file.

This code includes parallel computation and the symmetric form of the Kubo-Greenwood equation (see Knyazev, D.V., Levashov, P.R., 2013). Ab initio calculation of transport and optical properties of aluminium: Influence of simulation parameters. Comput. Mater. Sci. 79, 817–829. https://doi.org/10.1016/j.commatsci.2013.04.066; https://github.com/dvknyazev/GreeKuP, and spin polarisation.

Please read the instructions in README-Yuan Yin.md first.
