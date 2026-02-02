program find_sources_beach
!!Find sources of plastic at beach per country ??
    include 'grid.h'
    parameter (nsou=1137,ncountry=20)
    real :: xlon(nsou),ylat(nsou),country(nsou),pop(nsou),partmacro(nsou),simacro(nsou)
    integer :: korigin(nsou)
    integer :: is(nsou),js(nsou),isis1(nsou)
    integer :: iadd(8),jadd(8)
    real :: plasticountry(ncountry)
    data iadd/1,1,0,-1,-1,-1,0,1/
    data jadd/0,-1,-1,-1,0,1,1,1/

    open(120,file='coastSourcesMed.dat')
    do n=1,nsou
        read(120,*)xlon(n),ylat(n),pop(n),country(n),korigin(n)
        if(pop(n) < 0.)pop(n)=2000.
    enddo
    close(120)

! Albania,Algeria,Croatia,Cyprus,Egypt,France,Greece,Israel,
! Italy, Lebanon,Libya,Malta,Morroco,Monaco,Montenegro,Slovenia,Spain,
! Syria,Tunisia,Turkey

!      data plasticountry/0.874,2.34,0.765,0.161,3.31,0.104,0.108,
!     &0.212,0.072,0.915,0.970,0.482,1.334,0.136,1.263,0.123,0.15,
!     &3.24,2.4,1.063/

!--std x 0.5
    data plasticountry/0.93,1.6,0.88,0.58,2.15,0.55,0.55, &
    0.6,0.53,0.96,0.985,0.74,1.16,0.56,1.13,0.56,0.57, &
    2.12,1.7,1.03/

!--std x 0.25
!      data plasticountry/0.97,1.33,0.94,0.79,1.58,0.78,0.780,
!     &0.80,0.76,0.97,0.99,0.87,1.08,0.78,1.07,0.78,0.78,
!     &1.56,1.35,1.02/
        
!--read atmos forcing and interpolate to fine grid
    open(50,file='../data/INITnew.DAT',form='UNFORMATTED')
    read(50) Z,ZZ,DZ,DZZ,ALON,ALAT,DX,DY,H,COR,ANG, &
    ART,ARU,ARV,FSM,DUM,DVM
    close(50)

    tarea=0.
    do i=1,im
        do j=1,jm
            if(fsm(i,j) == 1.)tarea=tarea+art(i,j)/1000000.
        enddo
    enddo
    write(*,*)tarea
!      stop
!      DO 30 J=1,JM
!      DO 30 I=1,IM
!      FSM(I,J)=1.E0
!      DUM(I,J)=1.E0
!      DVM(I,J)=1.E0
!      IF(H(I,J).GT.1.E0) GO TO 30
!      FSM(I,J)=0.E0
!      DUM(I,J)=0.E0
!      DVM(I,J)=0.E0
! 30   CONTINUE
!      DO 35 J=1,JMM1
!      DO 35 I=1,IM
!      IF(FSM(I,J).EQ.0.E0.AND.FSM(I,J+1).NE.0.E0) DVM(I,J+1)=0.E0
! 35   CONTINUE
!      DO 40 J=1,JM
!      DO 40 I=1,IMM1
!      IF(FSM(I,J).EQ.0.E0.AND.FSM(I+1,J).NE.0.E0) DUM(I+1,J)=0.E0
! 40   CONTINUE

    open(12,file='nopointWWT.dat')
    do k=1,nsou
        x=xlon(k)
        y=ylat(k)
        i=int((x-(alon(1,1)-xres*0.5))/xres)+1
        j=int((y-(alat(1,1)-yres*0.5))/yres)+1
        if(i > im)i=im
        if(i < 1)i=1
        if(j > jm)i=jm
        if(j < 1)j=1
    ! exclude areas
        if(alon(i,j) < 0 .AND. alat(i,j) > 42.)goto 123
    ! tlantic
        if(alon(i,j) > 26.3 .AND. alat(i,j) > 40.)goto 123
    ! armara
        if(alon(i,j) > 10 .AND. alon(i,j) < 12.5 .AND. alat(i,j) < 36.)goto 123

!        write(*,*)'POINT',k,x,y,i,j,fsm(i,j)
        if(fsm(i,j) == 1.)then
            is(k)=i
            js(k)=j
    !        write(*,*)x,y,is(k),js(k)
        else
            tdist=1000000000.
    !        do n=1,8
    !         ii=i+iadd(n)
    !         jj=j+jadd(n)
            do ii=i-2,i+2
                do jj=j-2,j+2
                    if(fsm(ii,jj) == 1.)then
                        dist=(y-alat(ii,jj))**2.+(x-alon(ii,jj))**2.
                        if(dist < tdist)then
                            tdist=dist
                            is(k)=ii
                            js(k)=jj
                        endif
                    endif
                enddo
            enddo
        endif
        if(is(k) == 0)then
    !        write(*,*)'NO POINT',x,y
            write(12,*)k,x,y
        endif
123 continue
    enddo
    close(12)

!    open(30,FILE='points.bin',form='unformatted')
!    write(30)(fsm(i,1),i=1,im*jm)
!    close(30)
!--convert #particles/day assuming:
!--mean weight macro=0.185gr
!--mean weight macro=6.3 (assuming 60% >20cm/10gr, 30% 2-20cm/1gr, 10% 5mm-2cm/0.17gr)
!--total population=80M
!--discharge of 0.2Kg/ind/year->80M * 0.05Kg/365= 11 tn/day = 4000tn/year

!--mean weight macro=0.24gr (assuming 1% >20cm/10gr,4.5%2-20cm/1gr,95%5mm-2cm/0.1gr)
!--#total particles/day = 11 tn/day/0.24gr=45.8e+6 #/day  x3.4(total 13000tn/year~River)
!--#particles/ind/day=45.8e+6 #/day/80M = 0.57 #/ind/day
!--10ktn/year->125gr/ind/year

!--mean weight macro=0.2gr (assuming 0.6%>20cm/10gr,4.8%2-20cm/1gr,94.6%5mm-2cm/0.1gr)
!--#total particles/day = 11 tn/day/0.2gr=55e+6 #/day  x3.4(total 13000tn/year~River)
!--#particles/ind/day=55e+6 #/day/80M = 0.68 #/ind/day
!--10ktn/year->125gr/ind/year

    xfiav=0.24
    fiav=0.57

!    xfiav=0.2
!    fiav=0.68

!--(total 10000tn/year)

    open(14,file='../data/sourcesMed_coast.dat')

    sis=5000
    tloadmacro=0.
    tparticlesmacro=0.
    poptot=0.
    icount=0
    fact=1.
    do k=1,nsou
        if(is(k) > 0 .AND. pop(k) > 0.)then
            icountry=int(country(k))
            fact=plasticountry(icountry)
            partmacro(k)=pop(k)*fiav*fact &
            *(1-0.95*pop(k)/(pop(k)+50000))*15.
            icount=icount+1
    !         write(*,*)is(k),js(k), partmicro(k), partnano(k)
    !         if(alon(is(k),js(k)).le.17.and. alat(is(k),js(k)).ge.37.)then
            poptot=poptot+pop(k)
    !         endif

            tloadmacro=tloadmacro+partmacro(k)*xfiav
            tparticlesmacro=tparticlesmacro+partmacro(k)
        endif
    enddo

    write(*,*)icount
    write(*,*)'TOTAL mass(tn/year)',365*tloadmacro*1.e-6
    write(*,*)'TOTAL particles(#/day)',tparticlesmacro
    write(*,*)'TOTAL particles/SI',tparticlesmacro/sis
    write(*,*)'TOTAL population',poptot
    tsis=tparticlesmacro/sis
    write(*,*)'TSIS',tsis,tparticlesmacro

    tloadmacro=0.
    icount1=0
    totalsis1=0
    do k=1,nsou
        if(is(k) > 0 .AND. pop(k) > 0. .AND. partmacro(k)/tsis > 1.)then
!            if(alon(is(k),js(k)).le.17.and. alat(is(k),js(k)).ge.37.)then
            tloadmacro=tloadmacro+partmacro(k)*xfiav
    !         endif

            isis1(k)=nint(partmacro(k)/tsis)
            totalsis1=totalsis1+partmacro(k)/tsis
            simacro(k)=partmacro(k)/isis1(k)
            icount1=icount1+isis1(k)
        endif
        if(isis1(k) > 0)then
            if(pop(k) > 1000000.)write(*,*)isis1(k),korigin(k)
            write(14,189)alon(is(k),js(k)),alat(is(k),js(k)),isis1(k),simacro(k),korigin(k)
            189 format(2(f6.2,1x),I4,1x,e12.5,1x,I4)
        endif
    enddo
    write(*,*)'TOTAL ACTUAL',icount1,totalsis1,365*tloadmacro*1.e-6
end program
