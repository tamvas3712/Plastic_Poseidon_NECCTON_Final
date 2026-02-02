program makeBeachPool
    use poseidon_common_modules,only:PRXY
    use ibm_common_modules,only:Geo2Cart,Fcoord
    include 'ibmall.fcm'
    include 'grid.h'
    include 'fsm3d.h'
    include 'lagr.h'
    parameter (im2=im,jm2=jm)                !downscaled grid for better resolution
    parameter (nsou=1137,ncountry=20)
    parameter (unitArea10=9.6450272E+01)     !km2
    parameter (unitArea20=unitArea10/4.)
    parameter (unitArea240=unitArea10/576.)
    parameter (areamed=2504632.)             !km2
    integer :: isiind(nmax)
    real :: nfi99(nmax),nfi2(nmax),ref99(nmax),icoast(nmax)
    real ::        pi,                g
    parameter ( pi = 3.1415926536, g = 9.81 )
!---fish SI read
    integer :: ch
!---2-D distributions
    real :: concbiom(im,jm,nvariantsmax,nspecies), &  !biomass gr/Km2
    conc(im,jm,nvariantsmax,nspecies), &              !particles/Km2
    concbeach1(im,jm,nvariantsmax,nspecies), &        !particles/Km2
    concbeach2(im,jm,nvariantsmax,nspecies), &        !particles/Km2
    concbottom(im,jm,nvariantsmax,nspecies), &        !particles/Km2
    sidep(im,jm,nvariantsmax,nspecies),countsi(im,jm,nvariantsmax,nspecies)
    real :: concmean(nvariantsmax,nspecies),concmeanBeach(nvariantsmax,nspecies)
    real :: conc3d(im,jm,24,nspecies),sink2d(im,jm,nvariantsmax,nspecies), &
    density(im,jm,nvariantsmax,nspecies), &
    countsink(im,jm,nvariantsmax,nspecies)
    character directory*140,fname1*26,fname*160,fname2*150,chara*1
    character fishname*80
    real :: xlon(nsou),ylat(nsou),country(nsou),pop(nsou)
    real :: plasticountry(ncountry)
    real :: popul(im,jm),countr(im,jm),bur2d(im,jm)
    data plasticountry/0.93,1.6,0.88,0.58,2.15,0.55,0.55, &
    0.6,0.53,0.96,0.985,0.74,1.16,0.56,1.13,0.56,0.57, &
    2.12,1.7,1.03/
    real :: nfiInitCoa(1:nvariants2,2),bur(1:nvariants2,2),inp(1:nvariants2,2)
    real :: kpop(1:nvariants2,2)
    real :: nfi2d99(im,jm,1:nvariants2,2),nfi2d77(im,jm,1:nvariants2,2)
    integer :: ref2d(im,jm,nvariantsmax,nspecies)
    data nfiInitCoast(1:nvariants1,1)/0.,0.,0.,0.,0.,0./
    data nfiInitCoast(1:nvariants2,2)/92.,240.,240.,98.,300./ !mean (#/m x 1000/5) from Literwatch
    data bur(1:nvariants2,2)/0.2,0.2,0.018,0.044,0.023/
    data kpop(1:nvariants2,2)/0.2,2000,20000.,20000.,20000./
    data inp(1:nvariants2,2)/0.,0.,0.02,0.02,0.02/
!    data nfiInitCoast(1:nvariants2,2)/1200.,4100.,2400.,1200.,4050./
!    data bur(1:nvariants2,2)/0.99,0.03,0.012,0.012,0.012/

    open(50,FILE='../data/INITnew.DAT',FORM='UNFORMATTED')
    read(50) Z,ZZ,DZ,DZZ,ALON,ALAT,DX,DY,H
    close(50)

    do j=1,jm
        do i=1,im
            fsm(i,j)=1.
            if(h(i,j) <= 1.)fsm(i,j)=0.
        enddo
    enddo

!---find coast
    do j=1,jm
        do i=1,im
            coast(i,j)=0
            if(fsm(i,j) == 0.)then
                nav=0
                do jj=-1,1
                    do ii=-1,1
                        if(i+ii > 0 .AND. i+ii <= im .AND. j+jj > 0 &
                         .AND. j+jj <= jm)then
                            nav=(fsm(i+ii,j+jj))+nav
                        endif
                    enddo
                enddo
                if (nav > 0.)then
                    coast(i,j)=1
                endif
            endif
        enddo
    enddo

!---find population along coastline
    open(120,file='coastSourcesMed.dat')
    do n=1,nsou
        read(120,*)xlon(n),ylat(n),pop(n),country(n)
        if(pop(n) < 0.)pop(n)=2000.
    enddo
    close(120)

    do k=1,nsou
        x=xlon(k)
        y=ylat(k)
        i=int((x-(alon(1,1)-xres*0.5))/xres)+1
        j=int((y-(alat(1,1)-yres*0.5))/yres)+1
        if(i > im)i=im
        if(i < 1)i=1
        if(j > jm)i=jm
        if(j < 1)j=1
        if(coast(i,j) == 1.)then
            popul(i,j)=pop(k)
            countr(i,j)=country(k)
        else
            tdist=1000000000.
            do ii=i-3,i+3
                do jj=j-3,j+3
                    if(coast(ii,jj) == 1.)then
                        dist=(y-alat(ii,jj))**2.+(x-alon(ii,jj))**2.
                        if(dist < tdist)then
                            tdist=dist
                            popul(ii,jj)=pop(k)
                            countr(ii,jj)=country(k)
                        endif
                    endif
                enddo
            enddo
        endif
    enddo

    open(50,FILE='populationMed20.bin',FORM='UNFORMATTED')
    write(50)(popul(i,1),i=1,im*jm)
    close(50)
!    do j=1,jm
!    do i=1,im
!    if(coast(i,j).eq.1..and.popul(i,j).gt.0.)then
!        bur2d(i,j)=
    iw=0
    do j = 1, jm
        do i = 1, im
            if( coast(i,j) == 1)then
                iw=iw+1
                icoast(iw)=1
                do ivariant=1,5
                    fact=0.1
                    if(ivariant > 1)fact=1.
            !        fact=1.
            !        if(ivariant.gt.1)fact=100.
                    nfi2d99(i,j,ivariant,2)=nfiInitCoast(ivariant,2)*fact
            !        write(*,*)'COAST0',i,j,nfi2d99(i,j,ivariant,2)
                enddo
            endif
        enddo
    enddo
!    CALL PRXY('COAST',TIME,coast,im,1,jm,1,1.E-2)
    write(*,*)'COAST',iw
    directory='/data/ktsiaras/MED20/Plastic/Paper/ &
    HindPlastic12assimSinkDepBeach144fdepTestSinkMacro/FISHOUT/'
!    directory='/home/ktsiaras/POSEIDON_MED20_ECO/RunPlasticMPIaris/&
!    HindPlastic12assimSinkDepBeach144fdepTest/FISHOUT/'
    icount=0
    open(14,file='pop2010_2011seasBeacht1sizePap4.bin', &
    form='unformatted')
    open(15,file='pop2010_2011seasBeacht2sizePap4.bin', &
    form='unformatted')
    unit1=1.E-6
    ldf=0
    do ii=1,120
        chara=directory(ii:ii)
        if(chara /= ' ')then
            ldf=ldf+1
        endif
    enddo

    fname=directory(1:ldf)//'listdays'
    ldf1=ldf+13
    write(*,*)fname(1:ldf1)

    open(33,file=fname(1:ldf1),status='old')
    ndays=365*4
!    ndays=365*8-5
!    ndays=2191
!    ndays=728
    nsum=ndays
    do 20 iday=1,ndays
        read(33,'(a26)',end=3000)fname1
        write(*,*)fname1
        fname2=directory(1:ldf)//fname1
        ldf2=ldf+26
        write(*,*)fname2(1:ldf2)
        iwrite=0
        if(mod(iday,nsum) == 0)iwrite=1
        open(99,file=fname2(1:ldf2),form='unformatted',status='old')
        read(99)nsi
        read(99)(species(n),n=1,nsi)
!        read(99)(xfi(n),n=1,nsi)
        read(99)(nfi(n),n=1,nsi)
        read(99)(variant(n),n=1,nsi)
        read(99)(xsi(n),n=1,nsi)
        read(99)(ysi(n),n=1,nsi)
        read(99)(ref(n),n=1,nsi)
!        read(99)(iarea(n),n=1,nsi)
        read(99)(fdep(n),n=1,nsi)
        read(99)(icountdays(n),n=1,nsi)
        read(99)(fou(n),n=1,nsi)
        close(99)
              
        do nsp=1,nspecies
            do ivariant=1,nvariants(nsp)
                do j=1,jm
                    do i=1,im
                        nfi2d77(i,j,ivariant,nsp)=0.
                        nfi2d99(i,j,ivariant,nsp)=nfi2d99(i,j,ivariant,nsp) &
                        -nfi2d99(i,j,ivariant,nsp)*bur(ivariant,nsp)*1. &
                        *(1-popul(i,j)/(popul(i,j)+kpop(ivariant,nsp)))
                    enddo
                enddo
            enddo
        enddo

        nsi=nmax
        factor=1.
        icount=0
        do ch=1,nsi
            if(variant(ch) > 0 .AND. species(ch) == 2)then
                nsp=species(ch)
                ivariant=variant(ch)
                iref=ref(ch)
                ii=nint((xsi(ch)-xleft)/xres)+1
                jj=nint((ysi(ch)-ybot)/xres)+1
        !        write(*,*)'TEST',nsp,ivariant,iref,ii,jj
                if(ii <= im .AND. ii >= 1 .AND. jj <= jm .AND. jj >= 1)then
                    if(iref == 77. .AND. nsp == 2)then
                        call Geo2Cart(xo(ch), yo(ch), xleft-(xres/2.), &
                        ybot-(xres/2.), xsi(ch),ysi(ch), pi, dg)
                        call FCoord(io, jo, xleft-(xres/2.), &
                        ybot-(xres/2.), xres, xres, &
                        xo(ch), yo(ch), pi, dg)
                        if(coast(io,jo) == 1)then
                            ii=io
                            jj=jo
                        else
                            do i=io-2,io+2
                                do j=jo-2,jo+2
                                    if(coast(i,j) == 1)then
                                        ii=i
                                        jj=j
                                        goto 678
                                    endif
                                enddo
                            enddo
                        endif
                !        write(*,*)'NOCOAST',ivariant,k,io,jo
678 continue
                    endif
                    if(iref == 77. .AND. coast(ii,jj) == 1.)then

                        if(ivariant <= 1)then
                            factBea=0.01
                        elseif(ivariant == 2)then
                            factBea=0.01
                        else
                            factBea=0.05
                            if(ivariant == 4)factBea=0.02
                        endif
                        if(nfi(ch) > 0.)then
                            nfi2d99(ii,jj,ivariant,2)=nfi2d99(ii,jj,ivariant,2)+nfi(ch)*factBea
                            nfi2d77(ii,jj,ivariant,2)=nfi2d77(ii,jj,ivariant,2)+nfi(ch)*(1-factBea)
                        endif
                    endif
                endif
            endif
        enddo
        totbeach77=0
        totbeach99=0
        do j=1,jm
            do i=1,im
                do nsp=2,2
                    do ivariant=1,5
                        factor=1.
                        concbeach1(i,j,ivariant,nsp)=concbeach1(i,j,ivariant,nsp)+ &
                        factor*nfi2d77(i,j,ivariant,2)/unitArea20/float(nsum)
                        if(ivariant > 2)totbeach77=totbeach77+ &
                        factor*nfi2d77(i,j,ivariant,2)/unitArea20
                        concmeanBeach(ivariant,nsp)=concmeanBeach(ivariant,nsp)+ &
                        factor*nfi2d77(i,j,ivariant,2)/unitArea20
                        concbeach2(i,j,ivariant,nsp)=concbeach2(i,j,ivariant,nsp)+ &
                        factor*nfi2d99(i,j,ivariant,2)/unitArea20/float(nsum)
                        concmeanBeach(ivariant,nsp)=concmeanBeach(ivariant,nsp)+ &
                        factor*nfi2d99(i,j,ivariant,2)/unitArea20
                        if(ivariant > 2)totbeach99=totbeach99+ &
                        factor*nfi2d99(i,j,ivariant,2)/unitArea20
                    enddo
                enddo
            enddo
        enddo
        write(*,*)'TOT',iday,totbeach77,totbeach99

!-------stop
        7777 format(2X,f7.1,2X,f7.1,2X,e12.5,2X,e12.5,2X,25(f8.1,2X))

        if(iwrite == 1)then
            write(*,*)'iwrite'
            call totfish(1)
            write(*,*)'totfish'
        !---write monthly mean fields for eggs/adults etc
            do nsp=1,nspecies
                do ivariant=1,nvariants(nsp)
                    do j=1,jm
                        do i=1,im
                            if(concbeach1(i,j,ivariant,nsp) == 0.) &
                            concbeach1(i,j,ivariant,nsp)=-1.E+10
                            if(concbeach2(i,j,ivariant,nsp) == 0.) &
                            concbeach2(i,j,ivariant,nsp)=-1.E+10
                        enddo
                    enddo
                    write(14)(concbeach1(i,1,ivariant,nsp),i=1,im2*jm2)
                    write(15)(concbeach2(i,1,ivariant,nsp),i=1,im2*jm2)
                enddo
            enddo
            do nsp=1,nspecies
                do ivariant=1,nvariants(nsp)
                    do i=1,im2
                        do j=1,jm2
                            concbeach1(i,j,ivariant,nsp)=0.
                            concbeach2(i,j,ivariant,nsp)=0.
                        enddo
                    enddo
                enddo
            enddo
        endif
    20 enddo
3000 continue
    stop
end program






subroutine totfish(iwrite)
!! ??
    include 'ibmall.fcm'
    parameter (areamed=2504632.)
    integer :: ch,i,nn,iwres
    integer :: icountempty,iwrite
    real :: weira(nvariantsmax,nspecies)
    integer :: countdays(nvariantsmax,nspecies)

    do nsp=1,nspecies
        do i=1,nvariants(nsp)
            weivariant(i,nsp)=0.
            tbvariant(i,nsp)=0.
            tbvariant100(i,nsp)=0.
            tbvariantBea(i,nsp)=0.
            tbvariantBot(i,nsp)=0.
            tnvariant(i,nsp)=0.
            tsivariant(i,nsp)=0.
            denvariant(i,nsp)=0.
            fdepvariant(i,nsp)=0.
            countdays(i,nsp)=0.
        enddo
    enddo

! Calculation of empty SIs,then fill with new eggs in ersem_fishGrad.F90
    do n=1,nmax
        nempty(n)=0
    enddo
    icountempty=0
    icountsource=0
    icountback=0
    do n=1,nsi
        factor=1.
        if(iarea(n) == 1)then
            if(species(n) == 1)factor=30.2
            if(species(n) == 2 .AND. variant(n) >= 3)factor=1.
    !        if(species(n).eq.2.and.variant(n).lt.3)factor=5.
        endif
        if(iarea(n) > 1)then
            if(species(n) == 2 .AND. variant(n) >= 3)factor=0.25
        endif
        factor=1.
        if(iarea(n) > 1)then
            if(species(n) == 2 .AND. variant(n) >= 3)factor=2.
            if(species(n) == 2 .AND. variant(n) < 3)factor=5.
        endif
        factor=1.
        if(variant(n) == 0)then
            icountempty=icountempty+1
            nempty(icountempty)=n
        else
            if(iarea(n) > 1)icountsource=icountsource+1
            if(iarea(n) == 1)icountback=icountback+1
            nsp=species(n)
            ivariant=variant(n)
            if(ref(n) > 0)tbvariantBea(ivariant,nsp)=tbvariantBea(ivariant,nsp)+ &
            nfi(n)*xfi(n)*factor
            if(ref(n) == -1)tbvariantBot(ivariant,nsp)=tbvariantBot(ivariant,nsp)+ &
            nfi(n)*xfi(n)*factor
            if(ref(n) == 0)then
                tbvariant(ivariant,nsp)=tbvariant(ivariant,nsp)+nfi(n)*xfi(n)*factor
                if(fdep(n) > -10)then
                    tbvariant100(ivariant,nsp)=tbvariant100(ivariant,nsp)+ &
                    nfi(n)*xfi(n)*factor
                endif
                tnvariant(ivariant,nsp)=tnvariant(ivariant,nsp)+nfi(n)*factor
                tsivariant(ivariant,nsp)=tsivariant(ivariant,nsp)+1
                weivariant(ivariant,nsp)=weivariant(ivariant,nsp)+nfi(n)*xfi(n)
                den = dens(ivariant,nsp) & !
            !         + dens(ivariant,nsp)*weightloss(ivariant,nsp)*icountdays(n)
                if(den > 1050.)den=1050.
                denvariant(ivariant,nsp)=denvariant(ivariant,nsp)+den*nfi(n)
                fdepvariant(ivariant,nsp)=fdepvariant(ivariant,nsp)-fdep(n)*nfi(n)
                countdays(ivariant,nsp)=countdays(ivariant,nsp)+ &
                icountdays(n)*nfi(n)
            endif
        endif
    enddo

    do n=1,nspecies
        do i=1,nvariants(n)
            if(tnvariant(i,n) > 0.)then
                weivariant(i,n)=weivariant(i,n)/tnvariant(i,n)
                denvariant(i,n)=denvariant(i,n)/tnvariant(i,n)
                fdepvariant(i,n)=fdepvariant(i,n)/tnvariant(i,n)
                countdays(i,n)=countdays(i,n)/tnvariant(i,n)
            else
                weivariant(i,n)=0.
                fdepvariant(i,n)=0.
                countdays(i,n)=0.
                denvariant(i,n)=0.
            endif
        enddo
    enddo

    if(iwrite == 1)then
!        write(*,*)'NSI=',nsi
!        write(*,*)'EMPTY=',icountempty
!        write(*,*)'SIs Source',icountsource
!        write(*,*)'SIs Background',icountback
!        do n=1,nspecies
!            write(*,*)'SPECIES',n
        adultbiom=0.
!            do ivariant=1,nvariants(n)
!                write(*,*)'TOTAL BIOMASS',ivariant,tbvariant(ivariant,n)*1.e-6
!                write(*,*)'PARTICLES',ivariant,tnvariant(ivariant,n)
!                write(*,*)'SIs',ivariant,tsivariant(ivariant,n)
!                write(*,*)'PARTICLE WEIGHT(mgr)',ivariant,weivariant(ivariant,n)
!                write(*,*)'DEPTH(m)',ivariant,fdepvariant(ivariant,n)
!                write(*,*)'DAYS-AT-SEA',ivariant,countdays(ivariant,n)
!                write(*,*)'DENS',ivariant,denvariant(ivariant,n)
!            enddo
!        enddo
        write(*,*)'MICRO',tbvariant(2,1)*1.e-6,tsivariant(2,1), &
        tnvariant(2,1)/areamed,tbvariantBea(2,1)*1.e-6
        write(*,*)'MACRO1',tbvariant(1,2)*1.e-6,tsivariant(1,2), &
        tnvariant(1,2)/areamed,tbvariantBea(1,2)*1.e-6
        write(*,*)'MACRO2',tbvariant(2,2)*1.e-6,tsivariant(2,2), &
        tnvariant(2,2)/areamed,tbvariantBea(2,2)*1.e-6
        write(*,*)'MACRO3',tbvariant(3,2)*1.e-6,tsivariant(3,2), &
        tnvariant(3,2)/areamed,tbvariantBea(3,2)*1.e-6
        write(*,*)'MACRO4',tbvariant(4,2)*1.e-6,tsivariant(4,2), &
        tnvariant(4,2)/areamed,tbvariantBea(4,2)*1.e-6
        write(*,*)'MACRO5',tbvariant(5,2)*1.e-6,tsivariant(5,2), &
        tnvariant(5,2)/areamed,tbvariantBea(5,2)*1.e-6
        write(*,*)'MICRO100',tbvariant100(2,1)*1.e-6, &
        tbvariant100(4,2)*1.e-6
    endif
    return
end subroutine totfish




