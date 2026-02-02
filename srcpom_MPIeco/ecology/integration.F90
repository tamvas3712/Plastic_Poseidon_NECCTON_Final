#ifdef ERSEM
    subroutine integration(delt)
!!integration in time
    implicit none
    include 'sesame.fcm'
    real :: delt
    integer :: i,j
!	save icount
!        data icount/-1/
            
            
! !!!!!!!!!!!!!!!!!!!!!!!!!!
!   simple variable time step eularian intergration
!   to replace the vesion in sesame
!   icarus allen 27/6/96
! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!    used simple fixed time step
!    set value of variable = 1e-10 is -ve
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 

!      write(*,*)'TESTECO'
!      do i=1,p_state
!      write(*,*)srvar(i,4744),stvar(i,4744),wsi(i,4744),wso(i,4744)
!      enddo
    do j=1,N_COMP
        do i = 1, I_STATE
        !          srvar(i,j) = srvar(i,j) + wti(i,j)-wso(i,j)+wsi(i,j)
            srvar(i,j) = srvar(i,j) - wso(i,j) + wsi(i,j)
            if (itr(i) > 0) then
                stvar(i,j) = stvar(i,j) + delt * srvar(i,j)
            endif
            if (stvar(i,j) < 1e-10) then
                stvar(i,j) = 1.0e-10
            endif
        enddo
    enddo

    RETURN
    end subroutine integration
#else
    subroutine integration
    return
    end subroutine integration
#endif
