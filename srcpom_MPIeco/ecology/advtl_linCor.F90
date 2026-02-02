#ifdef ERSEM
    SUBROUTINE ADVTL_LIN(FB,F,FF,dtadv)

!!      THIS SUBROUTINE INTEGRATES CONSERVATIVE CONSTITUENT EQUATIONS
!!      PASSIVE AND ACTIVE.
!!   It uses a conservative upstream advection scheme developed in
!!   Lin, S.J., W.C. Chao, Y.C. Sud, and G.K. Walker, "A Class of the van Leer
!!   type transport schemes and its application to the moisture transport in a
!!   general circulation model",  Mon. Wea. Rev., 122, 1575-1593, 1994.

    include 'pom.h'

    real :: dtadv
    real :: FB(im_local,jm_local,KB),F(im_local,jm_local,KB), &
    FF(im_local,jm_local,KB)
    real :: XFLUX(IM,JM,KB),YFLUX(IM,JM,KB),ZFLUX1(IM,JM,KB)
    real :: delfiavg(im,jm,kb),delfi(im,jm,kb)
    real :: fimin(im,jm,kb),fimax(im,jm,kb)
    real :: co


    do j=1, jm
        do i=1, im
            F(i,j,KB)=F(i,j,KBM1)
            FB(i,j,KB)=FB(i,j,KBM1)
        enddo
    enddo

    do k=1,kb
        do j=1,jm
            do i=1,im
                FF(i,j,k)=0.
                XFLUX(i,j,k)=0.
                YFLUX(i,j,k)=0.
                ZFLUX1(i,j,k)=0.
            enddo
        enddo
    enddo

    do k=1,kb
        do j=1,jm
            delfiavg(2,j,k)  = 0.
            delfiavg(im,j,k) = 0.
            delfi(2,j,k)     = 0.
            delfi(im,j,k)    = 0.
            fimin(2,j,k)     = 0.
            fimin(im,j,k)    = 0.
            fimax(2,j,k)     = 0.
            fimax(im,j,k)    = 0.
        end do
    end do

           
!  solving equation du/dt+vc*du/dx=0
!  to satisfy CFL-criterion: vc*dtx<1.0
!  let dt(i,j)=h(i,j)+et(i,j)

!     ------------  ADVECTIVE FLUXES -----------
!  ----------x-direction:-----------
    do k=1,kb
        do j=1,jm
            do i=2,imm1
                delfiavg(i,j,k)=0.5*(f(i+1,j,k)-f(i-1,j,k))
                fimin(i,j,k)=min(f(i-1,j,k),f(i,j,k),f(i+1,j,k))
                fimax(i,j,k)=max(f(i-1,j,k),f(i,j,k),f(i+1,j,k))
                delfi(i,j,k)=sign(1.0,delfiavg(i,j,k))* &
                min(abs(delfiavg(i,j,k)), &
                2*dim(f(i,j,k),fimin(i,j,k)), &
                2*dim(fimax(i,j,k),f(i,j,k)))
            enddo
        enddo
    enddo

! set border values:
!      do k=1,kb
!        do j=1,jm
!          delfi(1,j,k)=delfi(2,j,k)
!          delfi(im,j,k)=delfi(imm1,j,k)
!        enddo
!      enddo
             
    call exchange3d_mpi(delfi(:,:,1:kbm1),im,jm,kbm1)

    do k=1,kb-1
        do j=1,jm
            do i=2,im
            !  wall at i:
                if (u(i,j,k) >= 0.) then
                    co=0.5*(1.-u(i,j,k)*dtadv/dx(i-1,j))
                    xflux(i,j,k)=u(i,j,k)* &
                    0.5*(dt(i-1,j)+dt(i,j))*(f(i-1,j,k)+delfi(i-1,j,k)*co)
                else
                    co=0.5*(1.+u(i,j,k)*dtadv/dx(i,j))
                    xflux(i,j,k)=u(i,j,k)* &
                    0.5*(dt(i-1,j)+dt(i,j))*(f(i,j,k)-delfi(i,j,k)*co)
                endif
            enddo
        enddo
    enddo

! ----------- y-direction:--------------------
          
    do k=1,kb
        do i=1,jm
            delfiavg(i,2,k)  = 0.
            delfiavg(i,jm,k) = 0.
            delfi(i,2,k)     = 0.
            delfi(i,jm,k)    = 0.
            fimin(i,2,k)     = 0.
            fimin(i,jm,k)    = 0.
            fimax(i,2,k)     = 0.
            fimax(i,jm,k)    = 0.
        enddo
    enddo

    do k=1,kb
        do j=2,jmm1
            do i=1,im
                delfiavg(i,j,k)=0.5*(f(i,j+1,k)-f(i,j-1,k))
                fimin(i,j,k)=min(f(i,j-1,k),f(i,j,k),f(i,j+1,k))
                fimax(i,j,k)=max(f(i,j-1,k),f(i,j,k),f(i,j+1,k))
                delfi(i,j,k)=sign(1.0,delfiavg(i,j,k))* &
                min(abs(delfiavg(i,j,k)), &
                2*dim(f(i,j,k),fimin(i,j,k)), &
                2*dim(fimax(i,j,k),f(i,j,k)))
            enddo
        enddo
    enddo

!      do k=1,kb
!        do i=1,im
!          delfi(i,1,k)=delfi(i,2,k)
!          delfi(i,jm,k)=delfi(i,jmm1,k)
!        enddo
!      enddo

    call exchange3d_mpi(delfi(:,:,1:kbm1),im,jm,kbm1)


!  wall at j:
    do  k=1,kb-1
        do  j=2,jm
            do  i=1,im
                if (v(i,j,k) >= 0.) then
                    co=0.5*(1.-v(i,j,k)*dtadv/dy(i,j-1))
                    yflux(i,j,k)=v(i,j,k)* &
                    0.5*(dt(i,j-1)+dt(i,j))*(f(i,j-1,k)+delfi(i,j-1,k)*co)
                else
                    co=0.5*(1.+v(i,j,k)*dtadv/dy(i,j))
                    yflux(i,j,k)=v(i,j,k)* &
                    0.5*(dt(i,j-1)+dt(i,j))*(f(i,j,k)-delfi(i,j,k)*co)

                endif
            enddo
        enddo
    enddo
!--------------ADD HORIZONTAL DIFFUSION-------------------------
!  since we are only time stepping once, we must either use F
!  instead of FB in this calculation, or multiply by 2 since we
!  are only jumping one timestep. Lin claims he runs without
!  any diffusion at all.
    do  k=1,kbm1
        do  j=2,jm
            do  i=2,im
            !         xflux(i,j,k)=xflux(i,j,k)
            !     1    -0.5*(AAM(I,J,K)+AAM(I-1,J,K))*(H(I,J)+H(I-1,J))
            !     2    *(FB(I,J,K)-FB(I-1,J,K))*DUM(I,J)/(TPRNU*(DX(I,J)+DX(I-1,J)))
            !         yflux(i,j,k)=yflux(i,j,k)
            !     1    -0.5*(AAM(I,J,K)+AAM(I,J-1,K))*(H(I,J)+H(I,J-1))
            !     2    *(FB(I,J,K)-FB(I,J-1,K))*DVM(I,J)/(TPRNU*(DY(I,J)+DY(I,J-1)))
            
                xflux(i,j,k)=0.5*(dy(i,j)+dy(i-1,j))*xflux(i,j,k)
                yflux(i,j,k)=0.5*(dx(i,j)+dx(i,j-1))*yflux(i,j,k)
            enddo
        enddo
    enddo
!--------------VERTICAL ADVECTION------------------
    do j=1,jm
        do i=1,im
            delfiavg(i,j,1)=0.
            delfiavg(i,j,kb)=0.
            delfi(i,j,1)=0.
            delfi(i,j,kb)=0.
            fimin(i,j,1)=0.
            fimin(i,j,kb)=0.
            fimax(i,j,1)=0.
            fimax(i,j,kb)=0.
        enddo
    enddo

!  z-direction:
    do k=2,kb-1
        do j=1,jm
            do i=1,im
                delfiavg(i,j,k)=0.5*(f(i,j,k-1)-f(i,j,k+1))
                fimin(i,j,k)=min(f(i,j,k-1),f(i,j,k),f(i,j,k+1))
                fimax(i,j,k)=max(f(i,j,k-1),f(i,j,k),f(i,j,k+1))
                delfi(i,j,k)=sign(1.0,delfiavg(i,j,k))*min(abs(delfiavg(i,j,k)) &
                ,2*dim(f(i,j,k),fimin(i,j,k)),2*dim(fimax(i,j,k) &
                ,f(i,j,k)))

            enddo
        enddo
    enddo

    do j=1,jm
        do i=1,im
            delfi(i,j,1)=delfi(i,j,2)
            delfi(i,j,kb)=delfi(i,j,kbm1)
        enddo
    enddo
!  wall at k:
    k=1
    do 505 j=1,jm
        do 505 i=1,im
            if (w(i,j,k) >= 0.) then
                co=0.5*(1.-w(i,j,k)*dtadv/(dz(k)*dt(i,j)))
                zflux1(i,j,k)=w(i,j,k)* &
                (f(i,j,k)+delfi(i,j,k)*co)
            else
                zflux1(i,j,k)=0.0
            endif
    505 END DO

    DO 160 K=2,KBM1
        DO 160 J=1,JM
            DO 160 I=1,IM
                if (w(i,j,k) >= 0.) then
                    co=0.5*(1.-w(i,j,k)*dtadv/(dz(k)*dt(i,j)))
                    zflux1(i,j,k)=w(i,j,k)* &
                    (f(i,j,k)+delfi(i,j,k)*co)
                else
                    co=0.5*(1.+w(i,j,k)*dtadv/(dz(k-1)*dt(i,j)))
                    zflux1(i,j,k)=w(i,j,k)* &
                    (f(i,j,k-1)-delfi(i,j,k-1)*co)
                endif
    160 END DO

!  wall at kb:
    k=kb
    DO 506 J=1,JM
        DO 506 I=1,IM
            if (w(i,j,k) >= 0.) then
                zflux1(i,j,k)=0.0
            else
                co=0.5*(1.+w(i,j,k)*dtadv/(dz(k-1)*dt(i,j)))
                zflux1(i,j,k)=w(i,j,k)* &
                (f(i,j,k-1)-delfi(i,j,k-1)*co)
            endif
    506 END DO

    668 format(16(2x,e10.4))
    DO 161 K=1,KBM1
        DO 161 J=1,JMM1
            DO 161 I=1,IMM1
                ff(i,j,k)=(zflux1(i,j,k)-zflux1(i,j,k+1))/dz(k)
    161 END DO

!      write(*,*)'TEST-ADVW',w(21,62,24),w(21,62,25),
!     &                      w(21,63,24),w(21,63,25),
!     &                 zflux(21,62,24),zflux(21,62,25),
!     &                 zflux(21,63,24),zflux(21,63,25),
!       write(*,*)'TEST-ADVW',
!     &                 ff(21,62,24),ff(21,63,24)
!      write(*,*)'TEST-ADVW',ff(182,68,1),ff(182,68,24),
!     &                      ff(185,69,1),ff(185,69,24)

!-----------ADD NET HORIZONTAL FLUXES------------------
!  divide by dxdy:

!      call exchange3d_mpi(xflux(:,:,1:kbm1),im,jm,kbm1)
!      call exchange3d_mpi(yflux(:,:,1:kbm1),im,jm,kbm1)

    DO 180 K=1,KBM1
        DO 180 J=2,JMM1
            DO 180 I=2,IMM1
                FF(I,J,K)=FF(I,J,K) &
                +(XFLUX(I+1,J,K)-XFLUX(I,J,K) &
                + YFLUX(I,J+1,K)-YFLUX(I,J,K))/ART(I,J)
    180 END DO

!      write(*,*)'TEST-ADVALL',ff(21,62,24),ff(21,63,24)

    DO 200 K=1,KBM1
        DO 200 J=2,JMM1
            DO 200 I=2,IMM1
            !     ----------  STEP FORWARD ---------
                FF(I,J,K)=(f(I,J,K)*(H(I,J)+ET(I,J))-dtadv*FF(I,J,K)) &
                /(H(I,J)+ETF(I,J))
    200 END DO

!      write(*,*)'TEST-ADVALL',f(21,62,24),ff(21,62,24)
!      write(*,*)'TEST-ADVALL',f(21,63,24),ff(21,63,24)


    RETURN
    END SUBROUTINE ADVTL_LIN
#else
    subroutine advtl_lin
    return
    end subroutine advtl_lin
#endif
