#ifdef ERSEM
    subroutine pom2ersem
!!POM works using arrays, whereas ERSEM works on a 1D array of possitions.
!!This subroutine converts the data of one to be used by the other. 
    include 'pom.h'
    include 'mappings.h'

    real :: work(im,jm,kb),wind(im,jm),ar1d(N_UPPER$)

    integer ::  iw2d(im,jm), jw2d(im,jm)

    integer :: iw

!**************************************************************************
!     write environmental variables to ERSEM
!**************************************************************************

    do n=1,N_COMP
        do m = 1, I_STATE
            if(isnan(stvar(m,n)))then
                write(*,*)'NAN',i3d(n),j3d(n),k3d(n),n,iint
                write(*,*)h(i3d(n),j3d(n))
                do kk = 1, I_STATE
                    write(*,*)kk,stvar(kk,n)
                enddo
                stop
            endif
        enddo
    enddo


    do i=1,im
        do j=1,jm
            wind(i,j)=sqrt(uair(i,j)**2.+vair(i,j)**2.)
        enddo
    enddo

    call map2to1(wind, ar1d)

    do i=1,N_UPPER$
        wnd(i)=ar1d(i)
    enddo

    call map3to1(tb, etw)
    call map3to1(sb, x1x)

    call map3to1(rho, pdens)

    do i = 1, N_COMP
        etw(i) = etw(i) + 10.
        x1x(i) = x1x(i) + 35.
        pdens(i) = pdens(i)*1025.+1000.
    enddo

!      write(*,*)'X1X',tb(29,40,1)+10.,sb(29,40,1)+35.,
!     & x1x(4744),etw(4744)

! ST XXX
! euv, evv seem to be unused....
!      call map3to1(kh, edz)
!      call map3to1(ub, euv)
!      call map3to1(vb, evv)

    do i = 1, im
        do j = 1, jm
            do k = 1, kb
                work(i,j,k) = dz(k)*( h(i,j)+et(i,j) )
            enddo
        enddo
    enddo
    call map3to1(work, pdepth)

    do i = 1, im
        do j = 1, jm
            do k = 1, kb
                work(i,j,k) = -zz(k)*( h(i,j)+et(i,j) )
            enddo
        enddo
    enddo
    call map3to1(work, zdepth)


    do i = 1, im
        do j = 1, jm
            do k = 1, kb
                work(i,j,k) = art(i,j)
            enddo
        enddo
    enddo
    call map3to1(work, parea)

    do i = 1, N_COMP
        pvol(i) = parea(i) * pdepth(i)
    enddo

    iw=0

    do j = 1, jm
        do i = 1, im
            if( fsm(i,j) > 0. ) then
                iw = iw + 1
                iw2d(i,j)=iw
            endif
        enddo
    enddo


    return
    end subroutine pom2ersem


#else
subroutine pom2ersem
    return
end subroutine pom2ersem
#endif
