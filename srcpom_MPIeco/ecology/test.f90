
program test
    parameter (im=10,imm1=im-1)
    integer :: ii1(2),ii2(2)
    real*4 :: dtadv
    real*4 :: FB(im),F(im,2),u(im),dt(im),et(im),h(im),dx(im), &
    art(im),dy(im),aa,f1(im)
    real*8 :: FF(im,2),ff1(im)
    real*4 :: XFLUX(IM,2),XFLUX1(IM)
    real*4 :: delfix(im,2),delfix1(im)
    real*4 :: delfiavg(im,2),delfiavg1(im)
    real*4 :: fimin(im,2),fimax(im,2),fimin1(im),fimax1(im)
    real*4 :: co

          
    dtadv=1200.
    do i=1,im
        FF(i,1)=0.
        FF(i,2)=0.
        FF1(i)=0.
        XFLUX(i,1)=0.
        XFLUX(i,2)=0.
        XFLUX1(i)=0.
        f1(i)=(0.1-(i-1)*0.01)*0.0001
        u(i)=0.1
        dt(i)=10.
        h(i)=10.
        et(i)=0.
        dx(i)=10000.+(i-1)*10.
        dy(i)=10000.+(i-1)*10.
        art(i)=10000.*10000.
    enddo
           
    do i=1,6
        f(i,1)=(0.1-(i-1)*0.01)*0.0001
    enddo
    do i=5,10
        f(i,2)=(0.1-(i-1)*0.01)*0.0001
    enddo

               
!  solving equation du/dt+vc*du/dx=0
!  to satisfy CFL-criterion: vc*dtx<1.0
!  let dt(i,j)=h(i,j)+et(i,j)
!     ------------  ADVECTIVE FLUXES -----------
!  ----------x-direction:-----------


             
    ii1(1)=2
    ii2(1)=6
             
    ii1(2)=5
    ii2(2)=9
              
    do il=1,2
        i1=ii1(il)
        i2=ii2(il)
         
        do i=i1,i2
            delfiavg(i,il)=0.5*(f(i+1,il)-f(i-1,il))
            fimin(i,il)=min(f(i-1,il),f(i,il),f(i+1,il))
            fimax(i,il)=max(f(i-1,il),f(i,il),f(i+1,il))
            delfix(i,il)=sign(1.0,delfiavg(i,il))* &
            min(abs(delfiavg(i,il)), &
            2*dim(f(i,il),fimin(i,il)), &
            2*dim(fimax(i,il),f(i,il)))
        enddo
    enddo

    delfix(5,2)=delfix(5,1)
    delfix(6,1)=delfix(6,2)

    do il=1,2
        i1=ii1(il)
        i2=ii2(il)

        do i=i1,i2
        !  wall at i:
            if (u(i) >= 0.) then
                co=0.5*(1.-u(i)*dtadv/dx(i-1))
                xflux(i,il)=u(i)* &
                0.5*(dt(i-1)+dt(i))*(f(i-1,il)+delfix(i-1,il)*co)
            else
                co=0.5*(1.+u(i)*dtadv/dx(i))
                xflux(i,il)=u(i)* &
                0.5*(dt(i-1)+dt(i))*(f(i,il)-delfix(i,il)*co)
            endif
        enddo

    enddo
!            xflux(5,2)=xflux(5,1)
!            xflux(6,1)=xflux(6,2)

    do il=1,2
        i1=ii1(il)
        i2=ii2(il)

    !--------------ADD HORIZONTAL DIFFUSION-------------------------
    !  since we are only time stepping once, we must either use F
    !  instead of FB in this calculation, or multiply by 2 since we
    !  are only jumping one timestep. Lin claims he runs without
    !  any diffusion at all.
        do  i=i1,i2
            xflux(i,il)=0.5*(dy(i)+dy(i-1))*xflux(i,il)
        enddo

    !-----------ADD NET HORIZONTAL FLUXES------------------
    !  divide by dxdy:


        DO 180 I=i1,i2
            FF(I,il)=FF(I,il) &
            +(XFLUX(I+1,il)-XFLUX(I,il))/ART(I)
        180 END DO

    enddo

!            ff(5,2)=ff(5,1)
!            ff(6,1)=ff(6,2)

    do il=1,2
        i1=ii1(il)
        i2=ii2(il)

        DO 200 I=i1,i2
        !     ----------  STEP FORWARD ---------
            FF(I,il)=(f(I,il)*(H(I)+ET(I))-dtadv*FF(I,il)) &
            /(H(I)+ET(I))
        200 END DO

    enddo

    i1=2
    i2=im-1

    do i=i1,i2
        delfiavg1(i)=0.5*(f1(i+1)-f1(i-1))
        fimin1(i)=min(f1(i-1),f1(i),f1(i+1))
        fimax1(i)=max(f1(i-1),f1(i),f1(i+1))
        delfix1(i)=sign(1.0,delfiavg1(i))* &
        min(abs(delfiavg1(i)), &
        2*dim(f1(i),fimin1(i)), &
        2*dim(fimax1(i),f1(i)))
    enddo

! set border values:
    delfix1(1)=delfix1(2)
    delfix1(im)=delfix1(imm1)


    do i=i1,i2
    !  wall at i:
        if (u(i) >= 0.) then
            co=0.5*(1.-u(i)*dtadv/dx(i-1))
            xflux1(i)=u(i)* &
            0.5*(dt(i-1)+dt(i))*(f1(i-1)+delfix1(i-1)*co)
        else
            co=0.5*(1.+u(i)*dtadv/dx(i))
            xflux1(i)=u(i)* &
            0.5*(dt(i-1)+dt(i))*(f1(i)-delfix1(i)*co)
        endif
    enddo


!--------------ADD HORIZONTAL DIFFUSION-------------------------
!  since we are only time stepping once, we must either use F
!  instead of FB in this calculation, or multiply by 2 since we
!  are only jumping one timestep. Lin claims he runs without
!  any diffusion at all.
    do  i=i1,i2
        xflux1(i)=0.5*(dy(i)+dy(i-1))*xflux1(i)
    enddo

!-----------ADD NET HORIZONTAL FLUXES------------------
!  divide by dxdy:


    DO 280 I=i1,i2
        FF1(I)=FF1(I) &
        +(XFLUX1(I+1)-XFLUX1(I))/ART(I)
    280 END DO


    DO 300 I=i1,i2
    !     ----------  STEP FORWARD ---------
        FF1(I)=(f1(I)*(H(I)+ET(I))-dtadv*FF1(I)) &
        /(H(I)+ET(I))
    300 END DO


!      open(1,file='test1.dat')
!      do i=2,8
!       read(1,*)delfix1(i),xflux1(i),ff1(i)
!      enddo

    open(1,file='test2.dat')
    do i=2,5
        write(1,*)delfix(i,1),xflux(i,1),ff(i,1)
        write(*,*)delfix(i,1)-delfix1(i),xflux(i,1)-xflux1(i), &
        ff(i,1)-ff1(i)
    enddo
    do i=6,8
        write(*,*)delfix(i,2)-delfix1(i),xflux(i,2)-xflux1(i), &
        ff(i,2)-ff1(i)

    enddo
end program

