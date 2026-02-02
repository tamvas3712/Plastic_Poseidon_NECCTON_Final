#ifdef ERSEM

subroutine nmap1to3(ar1d, ar3d, state)
!!  Maps 1d arrays to 3d
    include 'pom.h'
    include 'mappings.h'
    real :: ar3d(im,jm,kb), ar1d(I_STATE,N_COMP)

    integer :: state

    if(init_map == 0) then
        write(*,*) 'error in mappings'
        call exit(1)
    endif

    do n = 1, N_COMP
        i = i3d(n)
        j = j3d(n)
        k = k3d(n)
        ar3d(i, j, k) = ar1d(state, n) &
        / advcor(state)
    enddo


    return
    end subroutine nmap1to3






subroutine nmap1to3zero(ar1d, ar3d, state)
!!  Zeros the 3d array and maps the 1d array to it
    include 'pom.h'

    integer ::  state
    real :: ar3d(im_local,jm_local,kb), ar1d(I_STATE, N_COMP)

!       Zero the array
    do k = 1, kb
        do j = 1, jm
            do i = 1, im
                ar3d(i, j, k) = 0.0
            enddo
        enddo
    enddo

!       do the mapping...
    call nmap1to3(ar1d, ar3d, state)

    return
    end subroutine nmap1to3zero




subroutine nmap3to1(ar3d, ar1d, state)
!!  Maps 3d arrays to 1d
!   include 'sesame_params.h'
    include 'pom.h'
    include 'mappings.h'
    integer ::  state
    real :: ar3d(im_local,jm_local,kb), ar1d(I_STATE, N_COMP)

    if(init_map == 0) then
        write(*,*) 'error in mappings'
        call exit(1)
    endif

    do n = 1, N_COMP
        i = i3d(n)
        j = j3d(n)
        k = k3d(n)
        ar1d(state, n) = ar3d(i, j, k) &
        * advcor(state)
    enddo

    return
    end subroutine nmap3to1



#else
    subroutine mappings2
    return
    end subroutine mappings2
#endif
