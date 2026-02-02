program find_sources_WWT
!! find sources of plastic polution ??
    include 'grid.h'
    parameter (nsou=1137,ncountry=20)
    real :: xlon(nsou),ylat(nsou),plasticin1(nsou),plasticin2(nsou), &
    partmicro(nsou),partnano(nsou),simicro(nsou), &
    sinano(nsou),pop(nsou)
    real :: ratiotreat,untreatwater
    real :: partmacro(nsou)
    integer :: is(nsou),js(nsou),isis1(nsou),isis2(nsou)
    integer :: iadd(8),jadd(8)
    integer :: iitype(nsou),icountry(nsou)
    data iadd/1,1,0,-1,-1,-1,0,1/
    data jadd/0,-1,-1,-1,0,1,1,1/
    real :: plasticountry(ncountry)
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

    open(120,file='wwtSourcesMed.dat')
    open(124,file='../data/wwtMedpoptype.dat')

    do n=1,nsou
        read(120,*)xlon(n),ylat(n),plasticin1(n),plasticin2(n),k
        read(124,*)pop(n),icountry(n),iitype(n),ratiotreat,untreatwater
    enddo
    close(120)
    close(124)

    789 format(2(f8.4,2X),3(e12.5,2X),i2,2X,f6.2,2X,e12.5,2X,i4)

    open(15,file='../data/sourcesMedWWT.csv')
    open(16,file='../data/sourcesMedMacroCities.csv')
    open(126,file='wwtSourcesMedNewPlot.dat')

!--read atmos forcing and interpolate to fine grid
    open(50,FILE='../data/INITnew.DAT',FORM='UNFORMATTED')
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
        if(alon(i,j) > 10 .AND. alon(i,j) < 12.5 .AND. &
        alat(i,j) < 36.)goto 123

!       write(*,*)'POINT',k,x,y,i,j,fsm(i,j)
        if(fsm(i,j) == 1.)then
            is(k)=i
            js(k)=j
    !        write(*,*)x,y,is(k),js(k)
        else
            tdist=1000000000.
    !        do n=1,8
    !            ii=i+iadd(n)
    !            jj=j+jadd(n)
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

    do k=1,nsou
        if(is(k) > 0.)then
            write(126,*)xlon(k),ylat(k),iitype(k),plasticin1(k), &
            plasticin2(k)
        endif
    enddo

    fiav=0.57
    xfiav=0.24

    do k=1,nsou
        if(is(k) > 0.)then
            write(15,154)xlon(k),';',ylat(k),';', &
            plasticin1(k)*0.06,';',plasticin2(k)*0.06,';',pop(k),';', &
            iitype(k),';',icountry(k)
            fact=plasticountry(icountry(k))
            partmacro(k)=pop(k)*fiav*fact &
            *(1-0.95*pop(k)/(pop(k)+50000))*15.
            poptot=poptot+pop(k)
            tloadmacro=tloadmacro+partmacro(k)*xfiav
            write(16,155)xlon(k),';',ylat(k),';',pop(k),';', &
            icountry(k),';',fact,';',partmacro(k)*xfiav*365*1.e-6
        endif
    enddo
    write(*,*)'POPTOT',poptot,365*tloadmacro*1.e-6

    154 format(f7.3,a1,f7.3,a1,e12.5,a1,e12.5,a1,f8.0,a1,i1,a1,i2)
    155 format(f7.3,a1,f7.3,a1,f8.0,a1,i2,a1,f7.3,a1,e12.5)


!    open(30,FILE='points.bin',form='unformatted')
!    write(30)(fsm(i,1),i=1,im*jm)
!    close(30)

!--convert #particles/day assuming:
!--mean weight micro=0.003gr, nano=0.185gr
!--#particles nano/micro~0.04

    open(14,file='../data/sourcesMed_wwt.dat')
    sis=20000
    tloadmicro=0.
    tloadnano=0.
    tparticlesmicro=0.
    tparticlesnano=0.
    icount=0
    do k=1,nsou
!        write(*,*)'TEST',k,plasticin1(k),is(k)
        if(is(k) > 0 .AND. plasticin1(k) > 0.01)then
            partmicro(k)=plasticin2(k)
            partnano(k)=plasticin1(k)
            icount=icount+1
    !        write(*,*)is(k),js(k),partmicro(k),partnano(k)
            tloadmicro=tloadmicro+partmicro(k)*0.0003
            tloadnano=tloadnano+partnano(k)*0.000002
            tparticlesmicro=tparticlesmicro+partmicro(k)
            tparticlesnano=tparticlesnano+partnano(k)
        endif
    enddo

    write(*,*)icount
    write(*,*)'TOTAL mass(tn/year)',365*tloadmicro*1.e-6, &
    365*tloadnano*1.e-6
    write(*,*)'TOTAL particles(#/day)', &
    tparticlesmicro,tparticlesnano
    write(*,*)'TOTAL particles/SI', &
    tparticlesmicro/sis,tparticlesnano/sis

    tsis2=tparticlesmicro/sis*16.
    tsis1=tparticlesnano/sis
    write(*,*)'TSIS',tsis1,tsis2,tparticlesnano,tparticlesmicro

    tloadmicro=0.
    tloadnano=0.
    icount1=0
    icount2=0
    totalsis1=0
    totalsis2=0
    do k=1,nsou
        if(is(k) > 0 .AND. plasticin2(k) > 0.01 .AND. &
        partmicro(k)/tsis2 > 1.)then
    !        write(*,*)partmicro(k)/tsis2
            tloadmicro=tloadmicro+partmicro(k)*0.0003
            isis2(k)=nint(partmicro(k)/tsis2)
            totalsis2=totalsis2+partmicro(k)/tsis2
            simicro(k)=partmicro(k)/isis2(k)
            icount2=icount2+isis2(k)
        endif
        if(is(k) > 0 .AND. plasticin1(k) > 0.01 .AND. &
        partnano(k)/tsis1 > 1.)then
            isis1(k)=nint(partnano(k)/tsis1)
            sinano(k)=partnano(k)/isis1(k)
            tloadnano=tloadnano+ &
            partnano(k)*0.5*(1.00e-7+4.0192e-06)
            totalsis2=totalsis1+partmicro(k)/tsis1
            icount1=icount1+isis1(k)
        endif
        if(isis1(k) > 0)then
            write(14,189)alon(is(k),js(k)),alat(is(k),js(k)), &
            isis2(k),isis1(k),simicro(k),sinano(k),k+5000
            189 format(2(f6.2,1x),I4,1x,I4,1x,2(e12.5,1x),I4)
        endif
    enddo
    write(*,*)'TOTAL',icount1+icount2,totalsis1,totalsis2, &
    365*tloadmicro*1.e-6,365*tloadnano*1.e-6
end program
