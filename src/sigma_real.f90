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

module sigma_part_real
    use prec
    use mpi
    use params
    use nabla, ONLY : fw,en,psi_nabla_psi,psi_nabla_psi_i,wk
    IMPLICIT NONE
! private variables
    integer :: ifreq                             ! counter for Frequency
    integer :: ikpoints, ibands, jbands          ! counters for k-points and internal and external bands
    integer :: ig                                ! counter on plane waves
    integer :: icart,jcart                       ! counters for x, y and z component
    integer :: myrank, nprocs, ierr_mpi

    real(q) :: pref, dfermi,pref1,pref2
    real(q) :: domega,sigma,T
    real(q) :: tmp1,tmp2,tmp3,tmp4,tmp5
    real(q) :: t11_red(3,3), t12_red(3,3), t22_red(3,3)

    real(q) :: calc1, denerg, denerg_1
    real(q) :: psi_grad_psi_aux(3), t11tmp1(3,3), t12tmp1(3,3), t22tmp1(3,3)

    ! === Variables for symmetric Onsager coefficients and stable kappa ===
    real(q) :: L11, L12sq_over_L11, L22_minus_term
    real(q) :: e_av_minus_efermi   ! symmetric average energy

   integer  :: ios , ierr ! Input and memory allocation error status variables
! global variables
    real(q), allocatable :: t11tmp(:,:,:), t12tmp(:,:,:), t22tmp(:,:,:), kappa(:,:,:)
!
contains
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
subroutine freq_binning()
    if ( nfreq == 0 ) then
        domega = 0.0_q
    else
        domega   = ( omegamx - omegamn ) / dble(nfreq)
    endif

    allocate( freq_g(0:nfreq), STAT=ierr )

    do ifreq = 0, nfreq
        freq_g(ifreq) = omegamn + ifreq * domega
    enddo

    if (myrank == 0) then
        write(12,*) '    Frequency grid:'
        write(12,*) "       Frequency step (eV)       :", domega
        write(12,*) "       Frequency steps           :", nfreq
        write(12,'(a, f10.4,a,f10.4 )') &
            "        Frequency range (eV)      :", freq_g(0),  ' to ',freq_g(nfreq)
    endif
end subroutine freq_binning
    
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    
subroutine real_exact_conductivity
    ! Gaussian representation of Dirac's delta: exp(-e*e)
    ! Collinear spin adaptation, 2026-12-18, following octalduck/cs-kg4vasp.
    integer :: channel, slot
    real(q) :: degeneracy

    degeneracy=2.0_q/real(niss,q)
    sigma=dispers
    calc1=dsqrt(pi)/sigma

    allocate(t11tmp(1:3,1:3,0:nfreq),STAT=ierr)
    allocate(t12tmp(1:3,1:3,0:nfreq),STAT=ierr)
    allocate(t22tmp(1:3,1:3,0:nfreq),STAT=ierr)
    allocate(kappa(1:3,1:3,0:nfreq),STAT=ierr)

    T=dsigma/KB

    ! === OPEN FILES ONLY ON RANK 0 ===
    if (myrank == 0) then
        OPEN(unit=10,FILE='L11_vs_freq.dat',STATUS='NEW')
        write(10,'(2x,11(A20,2x))')'## freq (eV)', '11', '12', '13', '21', '22', '23',&
             '31', '32', '33','TRACE/3'
        OPEN(unit=20,FILE='L12_vs_freq.dat',STATUS='NEW')
        write(20,'(2x,11(A20,2x))')'## freq (eV)', '11', '12', '13', '21', '22', '23',&
             '31', '32', '33','TRACE/3'
        OPEN(unit=30,FILE='L22_vs_freq.dat',STATUS='NEW')
        write(30,'(2x,11(A20,2x))')'## freq (eV)', '11', '12', '13', '21', '22', '23',&
             '31', '32', '33','TRACE/3'
        OPEN(unit=40,FILE='kappa_vs_freq.dat',STATUS='NEW')
        write(40,'(2x,5(A20,2x))')'## freq (eV)', '11', '22', '33','TRACE/3'
    endif

    do ifreq = 0,nfreq
        t11tmp1=0.0_q
        t12tmp1=0.0_q
        t22tmp1=0.0_q

        do icart=1,3
            do jcart=1,3
                ! === MPI: each process only does its share of k-points ===
                do ikpoints = myrank + 1, nkpoints, nprocs
                    ! Sum same-spin transitions into common moments before MPI reduction.
                    do channel=1,niss
                        slot=ikpoints+(channel-1)*nkpoints
                        do ibands=1,nbands
                            do jbands=1,nbands
                                if ( (.not.intrab) .and. (ibands==jbands) )  cycle

                                if (.not.FROM_VASP) then
                                    denerg=(en(ibands,slot) - en(jbands,slot)) * 0.5d0
                                else if (FROM_VASP) then
                                    denerg=(en(ibands,slot) - en(jbands,slot))
                                endif

                                denerg_1=denerg-freq_g(ifreq)

                                if (dabs(denerg) <= de) then
                                    if (.not.intrab) cycle
                                    pref = 1.0_q / (dexp((en(jbands,slot)-e_f)/dsigma)+1.d0)
                                    dfermi = -wk(ikpoints)*pref*(pref-1.d0)/dsigma*degeneracy
                                else
                                    if (.not.FROM_CODE) then
                                        pref1=1.0_q / (dexp((en(jbands,slot)-e_f)/dsigma)+1.d0)
                                        pref2=1.0_q / (dexp((en(ibands,slot)-e_f)/dsigma)+1.d0)
                                        dfermi = wk(ikpoints)*(pref1-pref2) / denerg * degeneracy
                                    else if (FROM_CODE) then
                                        ! File occupations already include k weight and multiplicity.
                                        dfermi = (fw(jbands,slot)-fw(ibands,slot)) / denerg
                                    endif
                                endif

                                ! === Symmetric Onsager coefficients ===
                                e_av_minus_efermi = 0.5_q * (en(ibands,slot) + en(jbands,slot)) - e_f

                                t11tmp1(jcart,icart) = t11tmp1(jcart,icart) &
                                    + dfermi &
                                    * real(conjg(psi_nabla_psi(icart,jbands,ibands,slot)) &
                                    *            psi_nabla_psi(jcart,jbands,ibands,slot)) &
                                    * dexp((-denerg_1*denerg_1)/(sigma*sigma))

                                t12tmp1(jcart,icart) = t12tmp1(jcart,icart) &
                                    + dfermi &
                                    * real(conjg(psi_nabla_psi(icart,jbands,ibands,slot)) &
                                    *            psi_nabla_psi(jcart,jbands,ibands,slot)) &
                                    * dexp((-denerg_1*denerg_1)/(sigma*sigma)) &
                                    * e_av_minus_efermi

                                t22tmp1(jcart,icart) = t22tmp1(jcart,icart) &
                                    + dfermi &
                                    * real(conjg(psi_nabla_psi(icart,jbands,ibands,slot)) &
                                    *            psi_nabla_psi(jcart,jbands,ibands,slot)) &
                                    * dexp((-denerg_1*denerg_1)/(sigma*sigma)) &
                                    * e_av_minus_efermi * e_av_minus_efermi

                            enddo
                        enddo
                    enddo ! channel
                enddo ! ikpoints (MPI strided)
            enddo
        enddo ! icart/jcart

        ! === MPI: sum the partial results from ALL processes ===
        call MPI_Allreduce(t11tmp1, t11_red, 9, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr_mpi)
        call MPI_Allreduce(t12tmp1, t12_red, 9, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr_mpi)
        call MPI_Allreduce(t22tmp1, t22_red, 9, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr_mpi)

        t11tmp1 = t11_red
        t12tmp1 = t12_red
        t22tmp1 = t22_red

        ! === Apply common scaling prefactor ===
        t11tmp(1:3,1:3,ifreq)=(((HBAR**3)*(EVTOJ**3))/((ELEMASS**2)*(ANGTOMT**5))) * &
                              t11tmp1 * calc1 / volume

        t12tmp(1:3,1:3,ifreq)=(((HBAR**3)*(EVTOJ**3))/((ELEMASS**2)*(ANGTOMT**5))) * &
                              t12tmp1 * calc1 / volume

        t22tmp(1:3,1:3,ifreq)=(((HBAR**3)*(EVTOJ**3))/((ELEMASS**2)*(ANGTOMT**5))) * &
                              t22tmp1 * calc1 / volume

        ! === STRONG STABILIZATION for Thermal Conductivity ===
        do icart=1,3
            do jcart=1,3
                L11 = t11tmp1(icart,jcart)

                !if (abs(L11) > 1.0e-8_q) then
                    L12sq_over_L11 = (t12tmp1(icart,jcart)**2) / L11
                !else
                !    L12sq_over_L11 = 0.0_q
                !endif

                L22_minus_term = t22tmp1(icart,jcart) - L12sq_over_L11

                Kappa(icart,jcart,ifreq) = (((HBAR**3)*(EVTOJ**3))/((ELEMASS**2)*(ANGTOMT**5))) * &
                                           L22_minus_term * calc1 / volume / T
            enddo
        enddo

        ! === WRITE ONLY ON RANK 0 ===
        if (myrank == 0) then
            write(10,'(2x,11(E20.14,2x))') freq_g(ifreq),(((t11tmp(icart,jcart,ifreq)), icart=1,3),jcart=1,3), &
                ( (t11tmp(1,1,ifreq)+t11tmp(2,2,ifreq)+t11tmp(3,3,ifreq))/3.0_q )
            write(20,'(2x,11(E20.14,2x))') freq_g(ifreq),(((t12tmp(icart,jcart,ifreq)), icart=1,3),jcart=1,3), &
                ( (t12tmp(1,1,ifreq)+t12tmp(2,2,ifreq)+t12tmp(3,3,ifreq))/3.0_q )
            write(30,'(2x,11(E20.14,2x))') freq_g(ifreq),(((t22tmp(icart,jcart,ifreq)), icart=1,3),jcart=1,3), &
                ( (t22tmp(1,1,ifreq)+t22tmp(2,2,ifreq)+t22tmp(3,3,ifreq))/3.0_q )
            write(40,'(2x,5(E20.14,2x))') freq_g(ifreq),(Kappa(1,1,ifreq)),(Kappa(2,2,ifreq)),(Kappa(3,3,ifreq)), &
                ( (Kappa(1,1,ifreq)+Kappa(2,2,ifreq)+Kappa(3,3,ifreq))/3.0_q )
        endif
    enddo ! ifreq

    if (myrank == 0) then
        CLOSE(10)
        CLOSE(20)
        CLOSE(30)
        CLOSE(40)
    endif

    return
end subroutine real_exact_conductivity
!
subroutine mpi_initialize()
        call MPI_Init(ierr_mpi)
        call MPI_Comm_rank(MPI_COMM_WORLD, myrank, ierr_mpi)
        call MPI_Comm_size(MPI_COMM_WORLD, nprocs, ierr_mpi)
        if (myrank == 0) write(12,*) 'MPI initialized with ', nprocs, ' processes'
    end subroutine mpi_initialize

    subroutine mpi_finalize_sigma()
        call MPI_Finalize(ierr_mpi)
    end subroutine mpi_finalize_sigma
!
end module sigma_part_real
