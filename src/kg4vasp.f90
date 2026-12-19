!
! Copyright (C) 2019- 
!
! This program is free software; you can redistribute it and/or modify 
! it under the terms of the GNU General Public License as published by 
! the Free Software Foundation; either version 2 of the License, or 
! any later version. See the file LICENSE in the root directory of the 
! present distribution, or http://www.gnu.org/copyleft/gpl.txt ,
! or contact developers via e-mail: cono.dipaola@gmail.com 
!
! This program is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.
! 
! Author: Cono Di Paola
!-----------------------------------------------------------------------
! 
program kubo_greenwood
    use prec
    use params
    use input
    use nabla
    use sigma_part_real
!    use sum_rule
    use mpi
!    use L11_L12_exct_dc
!    use read_nabla
!    implicit none

!    real(q) ::
!    real(q) ::

!    integer ::

!    character (LEN=) ::
!
    OPEN(UNIT=12,FILE='input_parameters')
    call mpi_initialize()

    if (myrank == 0) then
        write(*,*) '.....READING PARAMETERS FILE.....'
        call read_input()
        write(*,*) '.....ECHO PARAMETERS IN FILE.....'
        call write_param(12)
        write(*,*) '.....READING NABLA MATRIX ELEMENTS.....'
        call read_nabla()
        write(*,*) 'JOB DONE!'
    else
        ! Other ranks: skip actual file reading, but variables must be defined/allocated later via broadcast
        ! We don't call read_input() or read_nabla() here
    end if

    ! ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤
    ! Broadcast all scalar/string/logical parameters from module input/params
    ! ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤
    call MPI_Bcast(SZNAM,   40, MPI_CHARACTER,          0, MPI_COMM_WORLD, ierr_mpi)
    call MPI_Bcast(FNAME,   40, MPI_CHARACTER,          0, MPI_COMM_WORLD, ierr_mpi)   ! assuming LEN=40 or adjust

    call MPI_Bcast(nbands,   1, MPI_INTEGER,            0, MPI_COMM_WORLD, ierr_mpi)
    call MPI_Bcast(nkpoints, 1, MPI_INTEGER,            0, MPI_COMM_WORLD, ierr_mpi)
    call MPI_Bcast(nfreq,    1, MPI_INTEGER,            0, MPI_COMM_WORLD, ierr_mpi)
    call MPI_Bcast(nelec,    1, MPI_INTEGER,            0, MPI_COMM_WORLD, ierr_mpi)

    call MPI_Bcast(de,       1, MPI_DOUBLE_PRECISION,   0, MPI_COMM_WORLD, ierr_mpi)
    call MPI_Bcast(omegamn,  1, MPI_DOUBLE_PRECISION,   0, MPI_COMM_WORLD, ierr_mpi)
    call MPI_Bcast(omegamx,  1, MPI_DOUBLE_PRECISION,   0, MPI_COMM_WORLD, ierr_mpi)
    call MPI_Bcast(dispers,  1, MPI_DOUBLE_PRECISION,   0, MPI_COMM_WORLD, ierr_mpi)
    call MPI_Bcast(volume,   1, MPI_DOUBLE_PRECISION,   0, MPI_COMM_WORLD, ierr_mpi)
    call MPI_Bcast(dsigma,   1, MPI_DOUBLE_PRECISION,   0, MPI_COMM_WORLD, ierr_mpi)
    call MPI_Bcast(e_f,      1, MPI_DOUBLE_PRECISION,   0, MPI_COMM_WORLD, ierr_mpi)

    call MPI_Bcast(intrab,   1, MPI_LOGICAL,            0, MPI_COMM_WORLD, ierr_mpi)
    call MPI_Bcast(FROM_VASP,1, MPI_LOGICAL,            0, MPI_COMM_WORLD, ierr_mpi)
    call MPI_Bcast(FROM_CODE,1, MPI_LOGICAL,            0, MPI_COMM_WORLD, ierr_mpi)
    call MPI_Bcast(n_bin,    1, MPI_LOGICAL,            0, MPI_COMM_WORLD, ierr_mpi)

    ! ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤
    ! Now broadcast the big arrays from module nabla
    ! ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤
    ! First broadcast dimensions if needed (but already done above)

    ! Allocate on ALL ranks (important!)
    if (myrank /= 0) then
        allocate(kx(nkpoints), ky(nkpoints), kz(nkpoints))
        allocate(en(nbands, nkpoints), fw(nbands, nkpoints))
        allocate(psi_nabla_psi(3, nbands, nbands, nkpoints))
        allocate(psi_nabla_psi_i(3, nbands, nbands, nkpoints))
        allocate(wk(nkpoints))
    end if

    call MPI_Bcast(kx,               nkpoints, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr_mpi)
    call MPI_Bcast(ky,               nkpoints, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr_mpi)
    call MPI_Bcast(kz,               nkpoints, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr_mpi)
    call MPI_Bcast(wk,               nkpoints, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr_mpi)

    call MPI_Bcast(en,    nbands*nkpoints, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr_mpi)
    call MPI_Bcast(fw,    nbands*nkpoints, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr_mpi)

    call MPI_Bcast(psi_nabla_psi,  3*nbands*nbands*nkpoints, MPI_DOUBLE_COMPLEX, 0, MPI_COMM_WORLD, ierr_mpi)
    call MPI_Bcast(psi_nabla_psi_i,3*nbands*nbands*nkpoints, MPI_DOUBLE_COMPLEX, 0, MPI_COMM_WORLD, ierr_mpi)

    ! Optional: add a barrier to make sure everyone has the data before proceeding
    call MPI_Barrier(MPI_COMM_WORLD, ierr_mpi)
!
    write(*,*) '.....ELEC. CONDUCTIVITY VS. FREQUENCY: STARTING CALCULATION.....'
    call freq_binning()
!
    call real_exact_conductivity()
    write(*,*) 'JOB DONE!!'
!    call sumrule_1()
!    call sumrule_2()
!    write(13,*) 'sum rule (without frequency dependency) = ', sumrule1, ' over ',nbands,'bands'
!    write(13,*) 'sum rule (integral with frequency dependency) = ', sumrule2, ' over ',nbands,'bands'
!    CLOSE(13)
!
!    write(12,*) 'sum rule (without frequency dependency) = ', sumrule1, ' over ',nbands,'bands'
!    write(12,*) 'sum rule (integral with frequency dependency) = ', sumrule2, ' over ',nbands,'bands'
    CLOSE(12)
    call mpi_finalize_sigma()
!    call L11_L12_exct_dc_trace ()
!    CLOSE(13)
!    
stop 
end program kubo_greenwood 
