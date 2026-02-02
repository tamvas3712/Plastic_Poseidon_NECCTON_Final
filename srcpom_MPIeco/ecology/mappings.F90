#ifdef ERSEM
!   subroutine setup_3to1_mapping(fsm, im, jm, kb)
    subroutine setup_3to1_mapping
!!  Initialization of the 3d<->1d mappings
    implicit none
!   include 'sesame_params.h'
    include 'pom.h'
    include 'mappings.h'
    integer :: i,j,k,iw,iw1
    data init_map/0/
            
!   set init_map to 1 (the mapXtoX functions check this for error checking)
    init_map = 1
    iw = 0
    iw1 = 0
    do k = 1, kb-1
        do j = 1, jm
            do i = 1, im
                if( fsm(i,j) > 0. ) then
                    iw = iw + 1
                    if(k == 1)iw1 = iw1 + 1
                    i3d(iw) = i
                    j3d(iw) = j
                    k3d(iw) = k
                endif
            enddo
        enddo
    enddo

    N_COMP=iw
    n_upper$=iw1
            

    return
    end subroutine setup_3to1_mapping





subroutine map1to3(ar1d, ar3d)
!!  Maps 1d arrays to 3d
!   include 'sesame_params.h'
    include 'pom.h'
    include 'mappings.h'
    real :: ar3d(im,jm,kb), ar1d(N_COMP)

    integer :: i,j,k,n

    if(init_map == 0) then
        write(*,*) 'error in mappings'
        call exit(1)
    endif


    do n = 1, N_COMP
        i = i3d(n)
        j = j3d(n)
        k = k3d(n)
        ar3d(i, j, k) = ar1d(n)
    enddo

    return
    end subroutine map1to3






subroutine map1to3zero(ar1d, ar3d)
!!  Zeros the 3d array and maps the 1d array to it
    include 'pom.h'
!   include 'sesame_params.h'

    integer :: i,j,k,n
    real :: ar3d(im,jm,kb), ar1d(N_COMP)

!       Zero the array
    do k = 1, kb
        do j = 1, jm
            do i = 1, im
                ar3d(i, j, k) = 0.0
            enddo
        enddo
    enddo

!       do the mapping...
    call map1to3(ar1d, ar3d)

    return
    end subroutine map1to3zero




subroutine map1to3_val(ar1d, ar3d, val)
!!  Zeros the 3d array and maps the 1d array to it
    include 'pom.h'
!   include 'sesame_params.h'

    integer :: i,j,k,n
    real :: ar3d(im,jm,kb), ar1d(N_COMP)
    real :: val

!       Zero the array
    do k = 1, kb
        do j = 1, jm
            do i = 1, im
                ar3d(i, j, k) = val
            enddo
        enddo
    enddo

!       do the mapping...
    call map1to3(ar1d, ar3d)

    return
    end subroutine map1to3_val






subroutine map3to1(ar3d, ar1d)
!!  Maps 3d arrays to 1d
!   include 'sesame_params.h'
    include 'pom.h'
    include 'mappings.h'
    integer :: i,j,k,n
    real :: ar3d(im,jm,kb), ar1d(N_COMP)

    if(init_map == 0) then
        write(*,*) 'error in mappings'
        call exit(1)
    endif

    do n = 1, N_COMP
        i = i3d(n)
        j = j3d(n)
        k = k3d(n)
        ar1d(n) = ar3d(i, j, k)
    enddo

    return
    end subroutine map3to1




! ST XXX
! not finished yet...
subroutine map2to1(ar2d, ar1d)
!   Maps 2d arrays to 1d
!   include 'sesame_params.h'
    include 'pom.h'
    include 'mappings.h'
    integer :: i,j,n
    real :: ar2d(im,jm), ar1d(N_UPPER$)

    if(init_map == 0) then
        write(*,*) 'error in mappings'
        call exit(1)
    endif


    do n = 1, N_UPPER$
        i = i3d(n)
        j = j3d(n)
        ar1d(n) = ar2d(i, j)
    enddo

    return
    end subroutine map2to1
#else
subroutine mappings
    return
end subroutine mappings
#endif
