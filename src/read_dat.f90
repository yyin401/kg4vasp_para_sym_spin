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
module nabla
    use prec
    use params
    implicit none
!  local
    integer :: ik,itemp,ierror1,nbands1
    integer :: ibands,jbands,k1bands,k2bands
    integer :: ikpoints,ispin
    integer :: icart,jcart
    real(q) :: deltae

!  global
    complex(q), allocatable :: psi_nabla_psi(:,:,:,:) ! <psi|nabla|psi> matrix elements
    complex(q), allocatable :: psi_nabla_psi_i(:,:,:,:) ! <psi|nabla|psi>*(0,-i) matrix elements
    real(q), allocatable :: en(:,:)  ! eigenvalues
    real(q), allocatable :: fw(:,:)
    real(q), allocatable :: kx(:),ky(:),kz(:),wk(:)
contains
!====================================================
subroutine read_nabla()
    ! Collinear spin adaptation, 2026-12-18, following octalduck/cs-kg4vasp.
    ! Keep original ranks. First nkpoints slots are spin 1, then spin 2.
    integer :: block, slot, channel, nslots
    logical, allocatable :: seen(:)
    real(q) :: xyzkw(4), e1, e2, f1, f2
    character :: extra

    if (niss /= 1 .and. niss /= 2) stop 'Expected NISS=1 or 2'
    nslots = nkpoints*niss
    IU2=7
    if (n_bin) then
        open(IU2,file=FNAME,status='old',form='unformatted',access='sequential')
    else
        open(IU2,file=FNAME,status='old')
    endif
    allocate(kx(nkpoints),ky(nkpoints),kz(nkpoints),wk(nkpoints))
    allocate(en(nbands,nslots),fw(nbands,nslots),seen(nslots))
    allocate(psi_nabla_psi(3,nbands,nbands,nslots),psi_nabla_psi_i(3,nbands,nbands,nkpoints))
    seen=.false.
    do block=1,nslots
        if (n_bin) then
            read(IU2,iostat=ierror1) xyzkw
        else
            read(IU2,*,iostat=ierror1) xyzkw
        endif
        if (ierror1 /= 0) stop 'Missing k-point record. Check NISS and NKPOINTS'
        do icart=1,3
            if (n_bin) then
                read(IU2,iostat=ierror1) ikpoints,ispin,jcart,nbands1
            else
                read(IU2,*,iostat=ierror1) ikpoints,ispin,jcart,nbands1
            endif
            if (ierror1 /= 0) stop 'Invalid nabla header'
            if (nbands1 /= nbands .or. jcart /= icart) stop 'Check NBANDS and Cartesian order'
            if (ikpoints < 1 .or. ikpoints > nkpoints) stop 'Invalid k-point index'
            if (ispin < 1 .or. ispin > niss) stop 'Invalid spin index. Check NISS'
            if (icart == 1) then
                ik=ikpoints
                channel=ispin
                slot=ik+(channel-1)*nkpoints
                if (seen(slot)) stop 'Duplicate k-point/spin block'
                if (seen(ik) .or. seen(ik+(niss-1)*nkpoints)) then
                    if (any(abs(xyzkw-(/kx(ik),ky(ik),kz(ik),wk(ik)/)) > 1.e-10_q)) &
                        stop 'Inconsistent k-point or weight between spin channels'
                endif
                seen(slot)=.true.
                kx(ik)=xyzkw(1)
                ky(ik)=xyzkw(2)
                kz(ik)=xyzkw(3)
                wk(ik)=xyzkw(4)
            else if (ik /= ikpoints .or. channel /= ispin) then
                stop 'Inconsistent Cartesian block'
            endif
            do ibands=1,nbands
                do jbands=1,nbands
                    if (n_bin) then
                        read(IU2,iostat=ierror1) k1bands,e1,f1,k2bands,e2,f2
                    else
                        read(IU2,*,iostat=ierror1) k1bands,e1,f1,k2bands,e2,f2
                    endif
                    if (ierror1 /= 0) stop 'Invalid band record'
                    if (min(k1bands,k2bands)<1 .or. max(k1bands,k2bands)>nbands) stop 'Invalid band index'
                    if (k1bands==k2bands .and. abs(e1-e2)>de) stop 'Inconsistent intraband energies'
                    en(k1bands,slot)=e1
                    fw(k1bands,slot)=f1
                    en(k2bands,slot)=e2
                    fw(k2bands,slot)=f2
                    if (n_bin) then
                        read(IU2,iostat=ierror1) psi_nabla_psi(icart,k1bands,k2bands,slot)
                    else
                        read(IU2,*,iostat=ierror1) psi_nabla_psi(icart,k1bands,k2bands,slot)
                    endif
                    if (ierror1 /= 0) stop 'Invalid nabla matrix element'
                enddo
            enddo
        enddo
    enddo
    if (n_bin) then
        read(IU2,iostat=ierror1) extra
    else
        read(IU2,*,iostat=ierror1) extra
    endif
    if (ierror1 >= 0) stop 'Unexpected extra nabla data. Check NISS and NKPOINTS'
    close(IU2)
    deallocate(seen)
    if (.not.FROM_VASP) then
        en=en * AUTOEV
        psi_nabla_psi=psi_nabla_psi / BRTOANG
    endif
end subroutine read_nabla
end module nabla
