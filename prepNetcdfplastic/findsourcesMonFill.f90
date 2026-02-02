program find_sources_MonFill
!! ??
    include 'grid.h'
    parameter (nsou=3250)
    real :: xlon(nsou),ylat(nsou),an_mid(nsou),ampw(nsou),area(nsou), &
    runoff_ann(nsou),partmicro(nsou),partmacro(nsou),simicro(nsou), &
    simacro(nsou),an_midMon(nsou,12),runoffMon(nsou,12), &
    runoffMonm3Ann(nsou)
    integer :: is(nsou),js(nsou),isis(nsou),iflag(nsou)
    integer :: iadd(8),jadd(8)
    character indf*2
    data iadd/1,1,0,-1,-1,-1,0,1/
    data jadd/0,-1,-1,-1,0,1,1,1/

    open(30,FILE='sourcesBlackSeaMonRivEquationMod.bin', form='unformatted', recordtype='stream',status='old')
    read(30)(xlon(k),k=1,nsou)
    read(30)(ylat(k),k=1,nsou)
    read(30)(an_mid(k),k=1,nsou)
    read(30)(ampw(k),k=1,nsou)
    read(30)(area(k),k=1,nsou)
    do imo=1,12
        read(30)(an_midMon(k,imo),k=1,nsou)
    enddo
    do imo=1,12
        read(30)(runoffMon(k,imo),k=1,nsou)
    enddo
    close(30)

    do k=1,nsou
        write(*,*)an_mid(k),an_midMon(k,1),an_midMon(k,2)
        do imo=1,12
            runoffMonm3Ann(k)=runoffMonm3Ann(k)+ runoffMon(k,imo)*0.001*area(k)/86400./12.
        enddo
    enddo
    write(*,*)'LONRHON',xlon(1145),ylat(1145)
         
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

    open(12,file='nopoint.dat')
    do k=1,nsou
        x=xlon(k)
        y=ylat(k)
!       write(*,*)x,y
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
!        if(alon(i,j).gt.10.and.alon(i,j).lt.12.5.and.
!     &     alat(i,j).lt.36.)goto 123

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
            write(12,*),x,y
        endif
123 continue
    enddo
    close(12)

    open(30,FILE='points.bin',form='unformatted')
    write(30)(fsm(i,1),i=1,im*jm)
    close(30)

!--convert tn/year to #particles/day assuming:
!--mean weight micro=0.003gr, macro=0.185gr
!--mass load macro/micro~2.26 => (micro,macro) = (0.3,0.7) x  total load(tn/year)
!--#particles macro/micro~0.04
!--micro/macro #particles/day= (0.3,0.7) x 1/365 x 10.e6 x 1/(0.003,0.185) x load(tn/year)=(2.7e5,1e4) x total load(tn/year)

! EW
!--mean weight micro=0.00036gr, macro=0.17gr (Van Der Val2015,Schmidt2017)
!--#particles macro/micro~0.0029
!--mass load macro/micro~1.37-> (micro,macro) = (0.43,0.57) x  total load(tn/year)
!--micro/macro #particles/day= (0.43,0.57) x 1/365 x 10.e6 x 1/(0.00036,0.185) x load(tn/year)=(3.3e+06,9.2e+03)x load(tn/year)

    tmass=0.
    tmass1=0.
    tmass2=0.
    do imo=1,12
        write(indf,'(i2.2)')imo
        open(14,file='../data/sourcesMedEquaModFill3'//indf//'.dat')
        sis1=9000
        sis2=1000
!        sis=40000
        tloadmicro=0.
        tloadmacro=0.
        tparticlesmicro1=0.
        tparticlesmacro1=0.
        tparticlesmicro2=0.
        tparticlesmacro2=0.

        icount=0
        do k=1,nsou
            if(is(k) > 0 .AND. an_midMon(k,imo) > 0.0000001)then
                partmicro(k)=2.71*1.e+5*an_midMon(k,imo)
                partmacro(k)=1.*1.e+4*an_midMon(k,imo)
                icount=icount+1
        !        if(k.eq.1145)write(*,*)'TEST',xlon(k),ylat(k),an_midMon(k,imo),partmicro(k),partmacro(k),an_midMon(k,imo)
                tloadmicro=tloadmicro+0.3*an_midMon(k,imo)
                tloadmacro=tloadmacro+0.7*an_midMon(k,imo)
                if(an_midMon(k,imo) > 0.01)then
                    tparticlesmicro1=tparticlesmicro1+partmicro(k)
                    tparticlesmacro1=tparticlesmacro1+partmacro(k)
                else
                    tparticlesmicro2=tparticlesmicro2+partmicro(k)
                    tparticlesmacro2=tparticlesmacro2+partmacro(k)
                endif
            endif
        enddo
        tparticlesmicro=tparticlesmicro1+tparticlesmicro2
        tparticlesmacro=tparticlesmacro1+tparticlesmacro2

        tmass1=tmass1+tloadmicro/12.
        tmass2=tmass2+tloadmacro/12.
        tmass=tmass+(tloadmicro+tloadmacro)/12.
!        write(*,*)icount,imo
!        write(*,*)'TOTAL mass(tn/year)',tloadmicro,tloadmacro
!        write(*,*)'TOTAL particles(#/day)',tparticlesmicro,tparticlesmacro
!        write(*,*)'TOTAL particles/SI',tparticlesmicro1/sis1,tparticlesmacro1/sis1,tparticlesmicro2/sis2,tparticlesmacro2/sis2
        tsis1=tparticlesmicro1/sis1
        tsis2=tparticlesmicro2/sis2
!        write(*,*)'TSIS',tsis1,tsis2

        tloadmicro1=0.
        tloadmicro2=0.
        tloadmacro1=0
        icount=0
        totalsis1=0
        totalsis2=0

        do k=1,nsou
            iflag(k)=0
            if(is(k) > 0 .AND. an_midMon(k,imo) > 0.0000001 .AND. &
            partmicro(k)/tsis1 > 1.)then
                iflag(k)=1
        !         write(*,*)partmicro(k)/tsis
                tloadmicro1=tloadmicro1+0.3*an_midMon(k,imo)
                tloadmacro1=tloadmacro1+0.7*an_midMon(k,imo)
                totalsis1=totalsis1+partmicro(k)/tsis1
                icount=icount+1
                isis(k)=nint(partmicro(k)/tsis1)
                simicro(k)=partmicro(k)/isis(k)
                simacro(k)=partmacro(k)/isis(k)
                write(14,189)alon(is(k),js(k)),alat(is(k),js(k)), &
                isis(k),simicro(k),simacro(k),k,runoffMonm3Ann(k)

        !        if(k.eq.1145)write(*,*)'RHONE',imo,alon(is(k),js(k)),&alat(is(k),js(k)),an_midMon(k,imo)
        !        if(k.eq.869)write(*,*)'PO',alon(is(k),js(k)),alat(is(k),js(k)),an_midMon(k,imo)
                189 format(2(f6.2,1x),I4,1x,2(e12.5,1x),I4,1X,f9.2)
            endif
        enddo

        do k=1,nsou
            if(iflag(k) == 0 .AND. is(k) > 0 .AND. &
            an_midMon(k,imo) > 0.0000001 .AND. &
            partmicro(k)/(80*tsis2) > 1.)then
                tloadmicro2=tloadmicro2+0.3*an_midMon(k,imo)
                totalsis2=totalsis2+partmicro(k)/(tsis2*80)
                icount=icount+1
                isis(k)=nint(partmicro(k)/(tsis2*80))
                simicro(k)=partmicro(k)/isis(k)
                simacro(k)=partmacro(k)/isis(k)
                write(14,189)alon(is(k),js(k)),alat(is(k),js(k)), &
                isis(k),simicro(k),simacro(k),k,runoffMonm3Ann(k)
                if(k == 1145)write(*,*)'RHONE',imo,alon(is(k),js(k)), &
                alat(is(k),js(k)),an_midMon(k,imo)
                if(k == 869)write(*,*)'PO',alon(is(k),js(k)),alat(is(k),js(k)), &
                an_midMon(k,imo)
            endif
        enddo

        close(14)
    enddo
    write(*,*)'TOTAL',icount,totalsis,tmass,tmass1,tmass2
end program
