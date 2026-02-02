program READ
    include 'ibmSou/fishIBM.fcm'
!    include 'grid.h'
    parameter (im=872,jm=317,xleft=-7.,ybot=30.25,xs=0.05,kb=25) !model grid
    include 'fsm3d.h'
    include 'lagr.h'
    parameter (im2=im,jm2=jm)                            !downscaled grid for better resolution
    parameter (unitArea10=9.6450272E+01)                   !km2
    parameter (unitArea20=unitArea10/4.)
    parameter (unitArea240=unitArea10/576.)
    parameter (areamed=2504632.)                           !km2
    integer :: isiind(nmax)
    parameter (nsc=4)   !Local
!    parameter (nsc=5)   !40-120-240-400
!    parameter (nsc=2)   !time / all sources
!    parameter (nsc=1)
!---fish SI read
    integer :: ch
    real :: h(im,jm),alon(im,jm),alat(im,jm),dx(im,jm),dy(im,jm), &
    z(kb),zz(kb),dz(kb),dzz(kb),fsm(im,jm)
    integer :: isceMacro(5000),isceMicro(5000)
    parameter (n1Riv=2,n2Riv=3250,n1WWT=5001,n2WWT=6136)
!---2-D distributions
    real :: concbiom(im,jm,nvariantsmax,nspecies,nsc),     & ! biomass gr/Km2
    conc(im,jm,nvariantsmax,nspecies,nsc),         & ! particles/Km2
    concbottom(im,jm,nvariantsmax,nspecies,nsc),   & ! particles/Km2
    concbeach(im,jm,nvariantsmax,nspecies,nsc)         !particles/Km2
    real :: sidep(im,jm,nvariantsmax,nspecies), &
    countsi1(im,jm,nvariantsmax,nspecies)
!---area average diagnostics
    real :: concmean(nvariantsmax,nspecies,nsc), &
    concmean100(nvariantsmax,nspecies,nsc), &
    concmeanBea(nvariantsmax,nspecies,nsc), &
    concmeanBot(nvariantsmax,nspecies,nsc), &
    concmeanBea2(nvariantsmax,nspecies,nsc)
!---scenarios
    real :: factorN(nvariantsmax,nspecies,nsoumax,nsc), &
    factorS(nvariantsmax,nspecies,nsoumax,nsc), &
    factorI(nvariantsmax,nspecies,nsoumax,nsc), &
    nnfi(nvariantsmax,nspecies,nsoumax),load(nvariantsmax,nspecies,nsoumax)
    real :: factSce(nmax,nsc),facttot(nmax)
    real :: loadRivtot(nvariantsmax,nspecies,nsc), &
    loadWWTtot(nvariantsmax,nspecies,nsc), &
    loadBeatot(nvariantsmax,nspecies,nsc)
    real :: costRivtot(nvariantsmax,nspecies,nsc), &
    costWWTtot(nvariantsmax,nspecies,nsc)
    integer :: icmax(nsoumax)
!---greens functions
    real :: green(im,jm,nvariantsmax,nspecies,nsoumax), &
    greentot(nvariantsmax,nspecies,nsoumax)
!---ranking
    real :: rankgreencostMicro1(nsoumax)
    real :: rankgreencostMicro2(nsoumax)
    real :: rankgreencostMacro1(nsoumax)
    real :: rankgreencostMacro3(nsoumax)
    real :: rankRivers(nsoumax)
    real :: rankPop(nsoumax)
    real :: rankmaskRiv(nsoumax),rankmaskWWT(nsoumax), &
    rankmaskBea(nsoumax)
    real :: coast(im,jm)
    character directory*140,fname1*26,fname*160,fname2*150,chara*1
    character fishname*80,fname11*26,fname22*150,indf*2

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
    coastmed=0.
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
                    coastmed=coastmed+5000.
                endif
            endif
        enddo
    enddo
    write(*,*)coastmed

!    directory='../HindPlastic12assimSinkDepBeach144cha22/FISHOUT/'
    directory='../data/FISHOUT/' ! ??

!---read greens total and load
!   open(144,file='../data/greentot2010_2017annual_assimBeach144SouRef.dat')
!   open(145,file='../data/load2010_2017annual_assimBeach144SouRef.dat')
!   do nsp=1,nspecies
!       do ivariant=1,nvariants(nsp)
!           read(144,889)(greentot(ivariant,nsp,i),i=1,nsoumax)
!           read(145,889)(load(ivariant,nsp,i),i=1,nsoumax)
!       enddo
!   enddo
!   close(144)
!   close(145)

!---read ranking of sources based on greentot/cost
    open(135,file='../data/loadtotRankingMicro1_2015.dat')
    do i=1,nsoumax
        read(135,*,end=2000)alon1,alat1,greencost1,rankgreencostMicro1(i)
        nsouMicro1=i
    enddo
2000 continue
    close(135)
    open(135,file='../data/loadtotRankingMicro2_2015.dat')
    do i=1,nsoumax
        read(135,*,end=2010)alon1,alat1,greencost1,rankgreencostMicro2(i)
        nsouMicro2=i
    enddo
2010 continue
    close(135)
    open(135,file='../data/loadtotRankingMacro1_2015.dat')
    do i=1,nsoumax
        read(135,*,end=2020)alon1,alat1,greencost1,rankgreencostMacro1(i)
        nsouMacro1=i
    enddo
2020 continue
    close(135)
    open(135,file='../data/rivRanking.dat')
    do i=1,nsoumax
        read(135,*,end=2030)alon1,alat1,greencost1,rankRivers(i)
        nsouRivers=i
    enddo
2030 continue
    close(135)
    open(135,file='../data/popRanking.dat')
    do i=1,nsoumax
        read(135,*,end=2040)alon1,alat1,greencost1,rankPop(i)
        nsouPop=i
    enddo
2040 continue
    close(135)
    write(*,*)'READ RANKING'
!---calculate load and particles input for each source SI
    call findload(imo,nnfi,load)
    write(*,*)'findload'

!---specify scenario
    effiRiv=0.5
    effiWWT=0.5
    effiBea=0.5
!    effiRiv=1.
!    effiWWT=1.
!    effiBea=1.
    treat=1.

! 5653 Napoli
! 5395 Athens
! 869 River Po
! 1797 River Axios
! River Nile 481

!    open(120,file='../data/loadAll2015annual_assimBeach144SouSce025load.dat')

    do 2 isc=1,nsc
        nsouRank=(isc-1)*20*isc
!        nsouRank=(isc-1)*200*isc
        write(*,*)'SCENARIOS',isc,nsouRank
        do n=1,nsoumax
            rankmaskRiv(n)=0
            rankmaskWWT(n)=0
        enddo
        if(nsc < 6)then
            do i=1,nsouRank
                k=rankgreencostMacro1(i)
                rankmaskRiv(k)=1
            !       write(*,*)'RIV',k,load(1,2,k)
                k=rankgreencostMicro1(i)
                rankmaskWWT(k)=1
            !       write(*,*)'WWT',k,load(1,1,k)
            enddo
        else
            do n=n1Riv,n2Riv
                rankmaskRiv(n)=1
            enddo
            do n=n1WWT,n2WWT
                rankmaskWWT(n)=1
            enddo
        endif
         
!        if(isc.eq.1)then
        do n=1,nsoumax
            rankmaskRiv(n)=0
            rankmaskWWT(n)=0
        enddo

!        else
!            do n=n1Riv,n2Riv
!                rankmaskRiv(n)=1
!            enddo
!            do n=n1WWT,n2WWT
!                rankmaskWWT(n)=1
!            enddo

!            do n=1,nsoumax
!                rankmaskRiv(n)=1
!                rankmaskWWT(n)=1
!            enddo

!        rankmaskWWT(5653)=1 !Napoli
!        rankmaskWWT(5395)=1 !Athens
!        rankmaskWWT(5792)=1 !Venice
!        rankmaskRiv(869)=1   !Po
!        rankmaskRiv(1797)=1 !Axios
        rankmaskRiv(2633)=1 !Buyuk
!        endif

    !---specify scenario
        effiRiv=(isc-1)*0.25
        effiWWT=(isc-1)*0.25
        effiBea=(isc-1)*0.25

    !--find Scenario reduction
        call findscenario(effiRiv,effiWWT,treat,load, &
        rankmaskRiv,rankmaskWWT,isc,nsc, &
        factorN,loadRivtot,loadWWTtot,costRivtot,costWWTtot)

!        do n=n1WWT,n2WWT
!            if(rankmaskWWT(n).eq.1)write(*,*)'maskWWT',n
!        enddo

        do n=n1Riv,n2Riv
            write(*,*)'maskMicro',isc,factorN(1,1,n,isc),factorN(2,1,n,isc)
        enddo

    !---fill background SIs
        do nsp=1,nspecies
            do ivariant=1,nvariants(nsp)
                nnfi(ivariant,nsp,1)=nfiInit(ivariant,nsp)
            enddo
        enddo

        factorN(1,1,1,isc)=1.
        factorN(2,1,1,isc)=1.
    !    factorN(1,2,1,isc)=1.25
        factorN(1,2,1,isc)=1.
        factorN(2,2,1,isc)=0.25
        factorN(1,2,1,isc)=1.
        factorN(2,2,1,isc)=1.
    !    factorN(3,2,1,isc)=0.3
    !    factorN(4,2,1,isc)=0.3
    !    factorN(5,2,1,isc)=0.3

    !--correction factors
    !     do isou=5000,nsoumax
    !         factorN(2,1,isou,isc)=factorN(2,1,isou,isc)*1.25
    !     enddo

        do isou=2,nsoumax
            factorN(2,2,isou,isc)=factorN(2,2,isou,isc)*0.25
    !        factorN(1,2,isou,isc)=factorN(1,2,isou,isc)*1.25
        enddo

    !    do isou=n1Riv,n2Riv
    !        do ivariant=1,2
    !            factorN(ivariant,1,isou,isc)=0.
    !        enddo
    !    enddo
               
        do isou=8001,10000
            write(*,*)'BEA',isc,factorN(1,2,isou,isc)
            do ivariant=1,5
    !        factorN(ivariant,2,isou,isc)=factorN(ivariant,2,isou,isc)*0.75
    !        factorN(ivariant,2,isou,isc)=factorN(ivariant,2,isou,isc)*0.5
    !        factorN(ivariant,2,isou,isc)=factorN(ivariant,2,isou,isc)*0.25
    !        factorN(ivariant,2,isou,isc)=0.
            enddo
        enddo

        do nsp=1,nspecies
            do ivariant=1,nvariants(nsp)
        !        do isou=2,nsoumax
                factorI(ivariant,nsp,1,isc)=factorN(ivariant,nsp,1,isc)
                do isou=2,nsoumax
            !        factorN(ivariant,nsp,isou,isc)=0.
                    factorS(ivariant,nsp,isou,isc)=factorN(ivariant,nsp,isou,isc)
                    factorI(ivariant,nsp,isou,isc)=1.
                enddo
            enddo
        enddo
           
        do nsp=1,nspecies
            do ivariant=1,nvariants(nsp)
                write(120,887)isc,nsp,ivariant, &
                loadRivtot(ivariant,nsp,isc),loadWWTtot(ivariant,nsp,isc), &
                costRivtot(ivariant,nsp,isc),costWWTtot(ivariant,nsp,isc)
            enddo
        enddo
        887 format(3(2X,I2),15(2X,e12.5))

        write(*,*)'findscenario',isc
    2 enddo

    icount=0
!---open file to write 3-D distributions
!    open(12,file='popAll2015annual_assimBeach144SouSce025allSIsload.bin',form='unformatted')
!    open(12,file='popAll2015annual_assimBeach144SouSce075SIsloadNew.bin',form='unformatted')
!    open(12,file='popAll2015annual_assimBeach144SouRefSIsNew1.bin',form='unformatted')
!    open(12,file='popAll2015_2017annual_assimBeach144SouSce05SIsload3Yia.bin',form='unformatted')
!    open(12,file='popAll2015_2017annual_assimBeach144SouSce025SIstime3.bin',form='unformatted')
!    open(12,file='popAll2015_2017annual_assimBeach144SouSceNapoli.bin',form='unformatted')
!    open(12,file='popAll2015_2017annual_assimBeach144SouSceAthens.bin',form='unformatted')
!    open(12,file='popAll2015_2017annual_assimBeach144SouSceVenice2.bin',form='unformatted')
!    open(12,file='popAll2015_2017annual_assimBeach144SouScePo.bin',form='unformatted')
!    open(14,file='popAll2015_2017annual_assimBeach144SouSceAxiosBea.bin',form='unformatted')
    open(14,file='popAll2015_2017annual_assimBeach144SouSceBuyukBea.bin',form='unformatted')

!    open(13,file='depAlldaydistrWaveWindNew_2010_2011seasFact12assimSinkDepBeach144cha2.bin',form='unformatted')

!---open file to write mean diagnostics (load,cost,conc)
!    open(122,file='meanAll2015annual_assimBeach144SouSce025allSIsloadNew.dat')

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
!    do iday=1,365
!        read(33,'(a26)',end=3000)fname1
!    enddo
    ndays=365*3
!    ndays=365
    fname=directory(1:ldf)//'listdaysSou'
    ldf1=ldf+13
    write(*,*)fname(1:ldf1)
    open(44,file=fname(1:ldf1),status='old')
!    do iday=1,365
!        read(44,'(a26)',end=3000)fname1
!    enddo
!    nsum=20
    nsum=365*3
!    nsum=365
    do 20 iday=1,nsum
        read(33,'(a26)',end=3000)fname1
        write(*,*)fname1
        fname2=directory(1:ldf)//fname1
        ldf2=ldf+16
        write(*,*)fname2(1:ldf2)

        indf=fname1(7:8)
        read(indf,'(i2.2)')imo
        write(*,*)'IMO',imo
    !-------------------
        iwrite=0
        if(mod(iday,nsum) == 0)iwrite=1
        open(99,file=fname2(1:ldf2),form='unformatted',status='old')
        read(99)nsi
        write(*,*)nsi
        read(99)(species(n),n=1,nsi)
        read(99)(xfi(n),n=1,nsi)
        read(99)(nfi(n),n=1,nsi)
    !    write(*,*)(nfi(n),n=1,100)
        read(99)(variant(n),n=1,nsi)
        read(99)(xsi(n),n=1,nsi)
        read(99)(ysi(n),n=1,nsi)
        read(99)(ref(n),n=1,nsi)
        read(99)(fdep(n),n=1,nsi)
        read(99)(icountdays(n),n=1,nsi)
        close(99)
        do ch=1,nsi
            facttot(ch)=0.
            do isc=1,nsc
                factSce(ch,isc)=0.
            enddo
        enddo
    !    ii=13
    !    write(*,*)'TEST9',nfi(ii),ref(ii),variant(ii),species(ii)
        read(44,'(a26)',end=3000)fname11
        write(*,*)fname11
        fname22=directory(1:ldf)//fname11
        ldf2=ldf+18
        write(*,*)fname22(1:ldf2)
        open(99,file=fname22(1:ldf2),form='unformatted',status='old')

        do 30 isou=1,nsoumax
            read(99)icmax(isou)
            if(icmax(isou) > 0)then
        !        write(*,*)'COUNTSOU-READ',isou,icmax(isou)
                read(99)(countsou(isou,ic),ic=1,icmax(isou))
                read(99)(sisou(isou,ic),ic=1,icmax(isou))
                do ic=1,icmax(isou)
                    if(countsou(isou,ic) /= 0 .AND. isou >= 1)then
                        ch=sisou(isou,ic)
                        ivariant=variant(ch)
                        nsp=species(ch)
                        if(ivariant > 0)then
                            sis=countsou(isou,ic)
                            idaysi=icountdays(ch)
                            ii=nint((xsi(ch)-xleft)/xs)+1
                            jj=nint((ysi(ch)-ybot)/xs)+1
                    !        if(nsp.eq.2.and.ivariant.eq.1..and.isou.eq.869)write(*,*)'TEST1',ic,ch,sis
                    !--calculate factor (factSce(ch)) to apply on SI ch, 
                    ! based on known reducing factors on sources (factorN(ivariant,nsp,isou))
                            do isc=1,nsc
                               !scenario decrease only for sis created after the measure start
                                if(isc > 1 .AND. iday > idaysi .AND. isou > 1)then
                                    factorN(ivariant,nsp,isou,isc)=factorI(ivariant,nsp,isou,isc)* &
                                    factorS(ivariant,nsp,isou,isc)
                                else
                                    factorN(ivariant,nsp,isou,isc)=factorI(ivariant,nsp,isou,isc)
                                endif
                            enddo
                            do isc=1,nsc
                                factSce(ch,isc)=factSce(ch,isc)+ &
                                factorN(ivariant,nsp,isou,isc)*sis*nnfi(ivariant,nsp,isou)/nfi(ch)
                            !    if(nsp.eq.2.and.ivariant.eq.1..and.isou.eq.1)write(*,*)'TEST2',isc, &
                            !           sis*nnfi(ivariant,nsp,isou),nfi(ch),factSce(ch,isc)
                            enddo
                            facttot(ch)=facttot(ch)+sis*nnfi(ivariant,nsp,isou)/nfi(ch)
                        !    if(isou.eq.1.and.ivariant.eq.2.and.nsp.eq.1)write(*,*)'TESTBACK', &
                        !            factSce(ch,1),factorN(ivariant,nsp,isou,isc),nfi(ch), &
                        !            sis*nnfi(ivariant,nsp,isou),fdep(ch) 
                        !    if(nsp.eq.1)write(*,*)'TESTFDEP',ivariant,fdep(ch)
                        endif
                    endif
                enddo
            endif
        30 enddo
        close(99)

        do ch=1,nsi
        !---remove not conforming SIs
            if(abs(facttot(ch)-1.) > 0.1 .AND. facttot(ch) /= 0.)then
                if(variant(ch) == 2 .AND. species(ch) == 1)write(*,*)'ERR',ch, &
                species(ch),variant(ch),ref(ch)
                do isc=1,nsc
                    factSce(ch,isc)=0.
                enddo
            endif
        enddo

        icount=icount+1
        write(*,*)'DAY',icount

        do 40 isc=1,nsc
            do 45 ch=1,nsi
                if(variant(ch) > 0 .AND. species(ch) > 0)then
                    nsp=species(ch)
                    ivariant=variant(ch)
                    factor=1.
                    iref=ref(ch)
                    ii=nint((xsi(ch)-xleft)/xs)+1
                    jj=nint((ysi(ch)-ybot)/xs)+1
                    if(ii <= im .AND. ii >= 1 .AND. jj <= jm .AND. jj >= 1)then
                    !--apply scenario factor on plastics concentration based on calculated factor for each SI (factSce(ch))
                    !    if(factSce(ch,isc).gt.0.)then
                        fact=factSce(ch,isc)
                        facttot(ch)=fact*factor
                    !    else
                    !        fact=1.
                    !        facttot(ch)=fact*factor
                    !    endif
                    !    if(fdep(ch).gt.-1.5.and.iref.eq.0)then
                        if(fdep(ch) > -11. .AND. iref == 0)then
                            conc(ii,jj,ivariant,nsp,isc)=conc(ii,jj,ivariant,nsp,isc)+ &
                            factor*nfi(ch)/unitArea20/float(nsum)*fact
                        endif
                        sidep(ii,jj,ivariant,nsp)=sidep(ii,jj,ivariant,nsp)+fdep(ch)*nfi(ch)
                        countsi1(ii,jj,ivariant,nsp)=countsi1(ii,jj,ivariant,nsp)+nfi(ch)
                        if(ref(ch) == -1)then
                            concbottom(ii,jj,ivariant,nsp,isc)=concbottom(ii,jj,ivariant,nsp,isc)+ &
                            factor*nfi(ch)/unitArea20/float(nsum)*fact
                        endif
                    !---beach conc.
                        if(ref(ch) == 77 .AND. coast(ii,jj) == 1)then
                    !        write(*,*)'FACT',isc,ch,fact
                            concbeach(ii,jj,ivariant,nsp,isc)=concbeach(ii,jj,ivariant,nsp,isc)+ &
                            factor*nfi(ch)/unitArea20/float(nsum)*fact
                            concmeanBea2(ivariant,nsp,isc)=concmeanBea2(ivariant,nsp,isc)+ &
                            concbeach(ii,jj,ivariant,nsp,isc)
                        endif
                    endif
                endif
            45 enddo
            call totfish(0,facttot)
            do nsp=1,nspecies
                do ivariant=1,nvariantsmax
                    concmean(ivariant,nsp,isc)=concmean(ivariant,nsp,isc)+tnvariant(ivariant,nsp)/areamed/float(nsum)
                    concmean100(ivariant,nsp,isc)=concmean100(ivariant,nsp,isc)+tnvariant100(ivariant,nsp)/areamed/float(nsum)
                    concmeanBot(ivariant,nsp,isc)=concmeanBot(ivariant,nsp,isc)+tnvariantBot(ivariant,nsp)/areamed/float(nsum)
                    concmeanBea(ivariant,nsp,isc)=concmeanBea(ivariant,nsp,isc)+tnvariantBea(ivariant,nsp)/float(nsum)
                enddo
            enddo
            if(iwrite == 1)then
                write(*,*)'iwrite'
                call totfish(1,facttot)
                write(*,*)'totfish'
                do nsp=1,nspecies
                    do ivariant=1,nvariantsmax
                        do i=1,im
                            do j=1,jm
                                sidep(i,j,ivariant,nsp)=sidep(i,j,ivariant,nsp)/countsi1(i,j,ivariant,nsp)
                            enddo
                        enddo
                    enddo
                enddo
            !---write monthly mean fields for eggs/adults etc
                do nsp=1,nspecies
                    do ivariant=1,nvariants(nsp)
                        do j=1,jm
                            do i=1,im
                                if(sidep(i,j,ivariant,nsp) == 0.)sidep(i,j,ivariant,nsp)=-1.E+10
                                if(conc(i,j,ivariant,nsp,isc) == 0.)conc(i,j,ivariant,nsp,isc)=-1.E+10
                                if(concbottom(i,j,ivariant,nsp,isc) == 0.) &
                                concbottom(i,j,ivariant,nsp,isc)=-1.E+10
                                if(concbeach(i,j,ivariant,nsp,isc) == 0.) &
                                concbeach(i,j,ivariant,nsp,isc)=-1.E+10
                            enddo
                        enddo
                !        write(13)(sidep(i,1,ivariant,nsp),i=1,im2*jm2)
                !        write(15)(concbottom(i,1,ivariant,nsp),i=1,im2*jm2)
                !        write(12)(conc(i,1,ivariant,nsp,isc),i=1,im2*jm2)
                        write(14)(concbeach(i,1,ivariant,nsp,isc),i=1,im2*jm2)
                    enddo
                enddo
        !        write(12)(conc(i,1,1,1,isc),i=1,im2*jm2)
        !        write(12)(conc(i,1,2,1,isc),i=1,im2*jm2)
        !        write(12)(conc(i,1,1,2,isc),i=1,im2*jm2)
        !        write(12)(conc(i,1,4,2,isc),i=1,im2*jm2)
                889 format(10000(2X,e12.5))
                do nsp=1,nspecies
                    do ivariant=1,nvariants(nsp)
                        write(*,*)'MEAN','MEAN100','MEAN-BOT','MEAN-BEA',nsp,ivariant,isc
                        write(*,*)concmean(ivariant,nsp,isc),concmean100(ivariant,nsp,isc), &
                        concmeanBot(ivariant,nsp,isc),concmeanBea(ivariant,nsp,isc), &
                        concmeanBea2(ivariant,nsp,isc)
                        write(122,887)isc,nsp,ivariant,concmean(ivariant,nsp,isc), &
                        concmean100(ivariant,nsp,isc),concmeanBot(ivariant,nsp,isc), &
                        concmeanBea(ivariant,nsp,isc)
                    enddo
                enddo
                do nsp=1,nspecies
                    do ivariant=1,nvariants(nsp)
                        concmean(ivariant,nsp,isc)=0.
                        concmean100(ivariant,nsp,isc)=0.
                        concmeanBea(ivariant,nsp,isc)=0.
                        concmeanBea2(ivariant,nsp,isc)=0.
                        concmeanBot(ivariant,nsp,isc)=0.
                        do i=1,im2
                            do j=1,jm2
                                conc(i,j,ivariant,nsp,isc)=0.
                                concbottom(i,j,ivariant,nsp,isc)=0.
                                concbeach(i,j,ivariant,nsp,isc)=0.
                            enddo
                        enddo
                    enddo
                enddo
            endif
        40 enddo
    20 enddo
3000 continue
    stop
end program











subroutine totfish(iwrite,fact)
!! ??
    include 'ibmSou/fishIBM.fcm'
    parameter (areamed=2504632.)
    integer :: ch,i,nn,iwres
    integer :: icountempty,iwrite
    real :: weira(nvariantsmax,nspecies)
    integer :: countdays(nvariantsmax,nspecies)
    real :: fact(nmax)

    do nsp=1,nspecies
        do i=1,nvariants(nsp)
            weivariant(i,nsp)=0.
            tbvariant(i,nsp)=0.
            tbvariant100(i,nsp)=0.
            tbvariantBea(i,nsp)=0.
            tbvariantBot(i,nsp)=0.
            tnvariant(i,nsp)=0.
            tnvariant100(i,nsp)=0.
            tnvariantBea(i,nsp)=0.
            tnvariantBot(i,nsp)=0.
            tsivariant(i,nsp)=0.
            denvariant(i,nsp)=0.
            fdepvariant(i,nsp)=0.
            countdays(i,nsp)=0.
        enddo
    enddo
!---Calculation of empty SIs,then fill with new eggs in ersem_fishGrad.F
    do n=1,nmax
        nempty(n)=0
    enddo
    icountempty=0
    icountsource=0
    icountback=0
    do n=1,nsi
        factor=fact(n)
        if(variant(n) == 0)then
            icountempty=icountempty+1
            nempty(icountempty)=n
        else
            nsp=species(n)
            ivariant=variant(n)
            if(ref(n) > 0)tnvariantBea(ivariant,nsp)=tnvariantBea(ivariant,nsp)+nfi(n)*factor
            if(ref(n) == -1)tnvariantBot(ivariant,nsp)=tnvariantBot(ivariant,nsp)+nfi(n)*factor
            if(ref(n) == 0)then
                tbvariant(ivariant,nsp)=tbvariant(ivariant,nsp)+nfi(n)*xfi(n)*factor
                if(fdep(n) > -10)then
                    tnvariant100(ivariant,nsp)=tnvariant100(ivariant,nsp)+nfi(n)*factor
                endif
                tnvariant(ivariant,nsp)=tnvariant(ivariant,nsp)+nfi(n)*factor
                tsivariant(ivariant,nsp)=tsivariant(ivariant,nsp)+1
                den = dens(ivariant,nsp) !  &
            !         + dens(ivariant,nsp)*weightloss(ivariant,nsp)*icountdays(n)
                if(den > 1050.)den=1050.
                denvariant(ivariant,nsp)=denvariant(ivariant,nsp)+den*nfi(n)
                fdepvariant(ivariant,nsp)=fdepvariant(ivariant,nsp)-fdep(n)*nfi(n)
                countdays(ivariant,nsp)=countdays(ivariant,nsp)+icountdays(n)*nfi(n)
            endif
        endif
    enddo

    do n=1,nspecies
        do i=1,nvariants(n)
            if(tnvariant(i,n) > 0.)then
                denvariant(i,n)=denvariant(i,n)/tnvariant(i,n)
                fdepvariant(i,n)=fdepvariant(i,n)/tnvariant(i,n)
                countdays(i,n)=countdays(i,n)/tnvariant(i,n)
            else
                fdepvariant(i,n)=0.
                countdays(i,n)=0.
                denvariant(i,n)=0.
            endif
        enddo
    enddo

    if(iwrite == 1)then
        write(*,*)'MICRO1',tnvariant(1,1)/areamed,tnvariant100(1,1)/areamed,tnvariantBea(1,1)
        write(*,*)'MICRO2',tnvariant(2,1)/areamed,tnvariant100(2,1)/areamed,tnvariantBea(2,1)
        write(*,*)'MACRO1',tnvariant(1,2)/areamed,tnvariant100(1,2)/areamed,tnvariantBea(1,2)
        write(*,*)'MACRO2',tnvariant(2,2)/areamed,tnvariant100(2,2)/areamed,tnvariantBea(2,2)
        write(*,*)'MACRO3',tnvariant(3,2)/areamed,tnvariant100(3,2)/areamed,tnvariantBea(3,2)
        write(*,*)'MACRO4',tnvariant(4,2)/areamed,tnvariant100(4,2)/areamed,tnvariantBea(4,2)
        write(*,*)'MACRO5',tnvariant(5,2)/areamed,tnvariant100(5,2)/areamed,tnvariantBea(5,2)
    endif
    return
end subroutine totfish






subroutine findload(imo,nnfi,load)
!! ??
    include 'ibmSou/fishIBM.fcm'
    parameter (nsou=3250,neff=5)
    character indf*2
    real :: nnfi(nvariantsmax,nspecies,nsoumax), &
    alonAll(nsoumax),alatAll(nsoumax),popAll(nsoumax),qAll(nsoumax), &
    typeAll(nsoumax)
    real :: alonsRiv(nsou),alatsRiv(nsou)
    real :: simicroRiv(nsou),simacroRiv(nsou),runoffMonm3Ann(nsou)
    integer :: koriginRiv(nsou)
    real :: alonsWWT(nsou),alatsWWT(nsou)
    real :: simicroWWT(nsou),sinanoWWT(nsou)
    integer :: isisRiv(nsou),isis1wwt(nsou),isis2wwt(nsou)
    integer :: koriginWWT(nsou),icountry(nsou),itype(nsou)
    real :: pop(nsou),ratiotreat(nsou)
    real :: alonsBea(nsou),alatsBea(nsou)
    real :: simacroBea(nsou)
    integer :: isisBea(nsou)
    integer :: koriginBea(nsou)
    real :: load(nvariantsmax,nspecies,nsoumax)

    open(14,file='wwtSourcesMedpoptype21.dat')
    do k=1,nsou
        read(14,*,end=500)pop(k),icountry(k),itype(k),ratiotreat(k)
        if(pop(k) < 0.)pop(k)=2000.
        if(itype(k) < 0.)itype(k)=1.
    enddo
500 continue
    close(14)
!---read sources
    icount=0
    write(indf,'(i2.2)')imo
!    open(14,file='../data/sourcesMedEquaModFill1'//indf//'.dat')
    open(14,file='../data/sourcesMedEquaModFillAnn.dat')
    icountsouRiv=0
    do k=1,nsou
        read(14,189,end=1000)alonsRiv(k),alatsRiv(k), &
        isisRiv(k),simicroRiv(k),simacroRiv(k),koriginRiv(k), &
        runoffMonm3Ann(k)
        icount=icount+1
        alonAll(koriginRiv(k))=alonsRiv(k)
        alatAll(koriginRiv(k))=alatsRiv(k)
        qAll(koriginRiv(k))=runoffMonm3Ann(k)
        189 format(2(f6.2,1x),I4,1x,2(e12.5,1x),I4,1X,f9.2)
        icountsouRiv=icountsouRiv+1
        kk=koriginRiv(k)
        nnfi(1,1,kk)=simicroRiv(k)*0.7
        nnfi(2,1,kk)=simicroRiv(k)*0.3
        nnfi(1,2,kk)=simacroRiv(k)*0.985*1.5
        nnfi(2,2,kk)=simacroRiv(k)*0.01
        nnfi(3,2,kk)=simacroRiv(k)*0.0075*0.18*0.2
        nnfi(4,2,kk)=simacroRiv(k)*0.0075*0.45*0.2
        nnfi(5,2,kk)=simacroRiv(k)*0.0075*0.37*0.2
        do nsp=1,2
            do ivariant=1,nvariants(nsp)
                load(ivariant,nsp,kk)=nnfi(ivariant,nsp,kk)*isisRiv(k)
            enddo
        enddo
    enddo
1000 continue
    close(14)

    open(14,file='../data/sourcesMed_wwtNew22.dat')
    icountsouWWT=0
    do k=1,nsou
        read(14,199,end=2000)alonsWWT(k),alatsWWT(k), &
        isis2wwt(k),isis1wwt(k),simicroWWT(k),sinanoWWT(k),koriginWWT(k)
        alonAll(koriginWWT(k))=alonsWWT(k)
        alatAll(koriginWWT(k))=alatsWWT(k)
        popAll(koriginWWT(k))=pop(koriginWWT(k)-5000)
        typeAll(koriginWWT(k))=itype(koriginWWT(k)-5000)
        199 format(2(f6.2,1x),I4,1x,I4,1x,2(e12.5,1x),I4)
        icountsouWWT=icountsouWWT+1
        kk=koriginWWT(k)
        nnfi(1,1,kk)=sinanoWWT(k)*0.3
        nnfi(2,1,kk)=simicroWWT(k)*0.3
        load(1,1,kk)=nnfi(1,1,kk)*isis1wwt(k)
        load(2,1,kk)=nnfi(2,1,kk)*isis2wwt(k)
    enddo
2000 continue
    close(14)

    open(14,file='../data/sourcesMed_coast2.dat')
    icountsouBea=0
    do k=1,nsou
        read(14,209,end=3000)alonsBea(k),alatsBea(k), &
        isisBea(k),simacroBea(k),koriginBea(k)
        alonAll(koriginBea(k))=alonsBea(k)
        alatAll(koriginBea(k))=alatsBea(k)
        popAll(koriginBea(k))=pop(koriginBea(k)-8000)
        209 format(2(f6.2,1x),I4,1x,e12.5,1x,I4)
        icountsouBea=icountsouBea+1
        kk=koriginBea(k)
        nnfi(1,2,kk)=simacroBea(k)*0.95 !macro(5mm-2cm)
        nnfi(2,2,kk)=simacroBea(k)*0.02 !macro(2cm-20cm)
        nnfi(3,2,kk)=simacroBea(k)*0.045*0.32 !bottles
        nnfi(4,2,kk)=simacroBea(k)*0.045*0.15 !bags
        nnfi(5,2,kk)=simacroBea(k)*0.045*0.52 !foam
        do ivariant=1,5
            load(ivariant,2,kk)=nnfi(ivariant,2,kk)*isisBea(k)
        enddo
    enddo
3000 continue
    close(14)

!    open(156,file='sourceAllloc.dat')
!    do k=1,nsoumax
!        write(156,*)alonAll(k),alatAll(k),qAll(k),popAll(k)
!        write(*,*)'POP',alonAll(k),alatAll(k),qAll(k),popAll(k)
!    enddo
!    close(156)
    return
end subroutine findload
     






subroutine findscenario(effiRiv,effiWWT,treat,load, &
    rankmaskRiv,rankmaskWWT,isc,nsc, &
    factor,loadRivtot,loadWWTtot,costRivtot,costWWTtot)
!! ??           
    include 'ibmSou/fishIBM.fcm'
    parameter (n1Riv=2,n2Riv=3250,n1WWT=5001,n2WWT=6136, &
    n1Bea=8000,n2Bea=9103,neff=5)
    real :: effiRiv,effiWWT,effiBea,popsce1,popsce2, &
    rivsce1,rivsce2,treat
    real :: factor(nvariantsmax,nspecies,nsoumax,nsc)
    real :: rankmaskRiv(nsoumax),rankmaskWWT(nsoumax), &
    rankmaskBea(nsoumax), &
    alonAll(nsoumax),alatAll(nsoumax),popAll(nsoumax),qAll(nsoumax), &
    typeAll(nsoumax)
    real :: load(nvariantsmax,nspecies,nsoumax)
    real :: loadRivtot(nvariantsmax,nspecies,nsc), &
    loadWWTtot(nvariantsmax,nspecies,nsc), &
    loadBeatot(nvariantsmax,nspecies,nsc)
    real :: costRivtot(nvariantsmax,nspecies,nsc), &
    costWWTtot(nvariantsmax,nspecies,nsc), &
    costBeatot(nvariantsmax,nspecies,nsc)
    real :: costperweightRiv
    real :: costperweightWWT
    data costperweightRiv/1./
    data costperweightWWT/1./
    real :: treatment1(neff),treatment2(neff)
    data treatment1/0.1,0.12,0.13,0.4,1./
    data treatment2/0.,0.,0.,0.,0./
    real :: wei(nvariantsmax,nspecies)
    data wei(1:2,1)/1.25e-7,1.e-3/
    data wei(1:5,2)/0.1,1.,15.,5.,4./

    open(156,file='sourceAllloc.dat')
    do k=1,nsoumax
        read(156,*)alonAll(k),alatAll(k),qAll(k),popAll(k)
    enddo
    close(156)
    do nsp=1,2
        do ivariant=1,nvariants(nsp)
            loadRivtot(ivariant,nsp,isc)=0.
            loadWWTtot(ivariant,nsp,isc)=0.
            loadBeatot(ivariant,nsp,isc)=0.
            costWWTtot(ivariant,nsp,isc)=0.
            costRivtot(ivariant,nsp,isc)=0.
            costBeatot(ivariant,nsp,isc)=0.
        enddo
    enddo

!    eff=1.
!    if(runoffMonm3Ann(k).ge.rivsce1.and. runoffMonm3Ann(k).lt.rivsce2)eff=effiRiv
    eff=effiRiv

    do 5 k=n1Riv,n2Riv
        factor(1,1,k,isc)=1.
        factor(2,1,k,isc)=1.
        if(rankmaskRiv(k) == 1)then
    !        factor(1,1,k,isc)=eff
    !        factor(2,1,k,isc)=eff
            factor(1,2,k,isc)=eff
            factor(2,2,k,isc)=eff
            factor(3,2,k,isc)=eff
            factor(4,2,k,isc)=eff
            factor(5,2,k,isc)=eff
        else
    !        factor(1,1,k,isc)=1.
    !        factor(2,1,k,isc)=1.
            factor(1,2,k,isc)=1.
            factor(2,2,k,isc)=1.
            factor(3,2,k,isc)=1.
            factor(4,2,k,isc)=1.
            factor(5,2,k,isc)=1.
        endif
        if(rankmaskRiv(k) == 1)write(*,*)'RIVfact',isc,k,eff
        do nsp=2,2
            do ivariant=1,nvariants(nsp)
                loadRivtot(ivariant,nsp,isc)=loadRivtot(ivariant,nsp,isc)+ &
                load(ivariant,nsp,k)*factor(ivariant,nsp,k,isc)
                costRivtot(ivariant,nsp,isc)=costRivtot(ivariant,nsp,isc)+ &
                load(ivariant,nsp,k)*wei(ivariant,nsp)*costperweightRiv* &
                (1-factor(ivariant,nsp,k,isc))* &
                (1.-qAll(k)/(qAll(k)+10000))
            enddo
        enddo
    5 enddo
    write(*,*)'RIVload',isc,loadRivtot(1,2,isc)

    do 15 k=n1WWT,n2WWT
        factor(1,2,k,isc)=1.
        factor(2,2,k,isc)=1.
        factor(3,2,k,isc)=1.
        factor(4,2,k,isc)=1.
        factor(5,2,k,isc)=1.
    !    eff=1.
    !    if(pop(k).ge.popsce1*1000..and.pop(k).lt.popsce2*1000.)eff=effiWWT
        eff=effiWWT
        if(rankmaskWWT(k) == 1)then
            factor(1,1,k,isc)=eff
            factor(2,1,k,isc)=eff
        else
            factor(1,1,k,isc)=1.
            factor(2,1,k,isc)=1.
        endif
        if(rankmaskWWT(k) == 1)write(*,*)'WWTfact',isc,k,eff,popAll(k)
        do nsp=1,1
            do ivariant=1,2
                loadWWTtot(ivariant,nsp,isc)=loadWWTtot(ivariant,nsp,isc)+ &
                load(ivariant,nsp,k)*factor(ivariant,nsp,k,isc)
                costWWTtot(ivariant,nsp,isc)=costWWTtot(ivariant,nsp,isc)+ &
                load(ivariant,nsp,k)*wei(ivariant,nsp)*costperweightWWT* &
                (1-factor(ivariant,nsp,k,isc))* &
                (1.-popAll(k)/(popAll(k)+1000000.))
            enddo
        enddo
    15 enddo
    write(*,*)'WWTload',isc,loadWWTtot(1,1,isc)

    eff=effiWWT
    do 25 k=n1Bea,n2Bea
    !    eff=1.
    !    if(pop(k).ge.popsce1*1000..and.pop(k).lt.popsce2*1000.)eff=effiBea
        factor(1,1,k,isc)=1.
        factor(2,1,k,isc)=1.
        if(rankmaskBea(k) == 1)then
            factor(1,2,k,isc)=eff
            factor(2,2,k,isc)=eff
            factor(3,2,k,isc)=eff
            factor(4,2,k,isc)=eff
            factor(5,2,k,isc)=eff
        else
            factor(1,2,k,isc)=1.
            factor(2,2,k,isc)=1.
            factor(3,2,k,isc)=1.
            factor(4,2,k,isc)=1.
            factor(5,2,k,isc)=1.
        endif
        write(*,*)'BEAfact',isc,k,eff,rankmaskBEA(k),factor(1,2,k,isc)
        do ivariant=1,2
            loadBeatot(ivariant,1,isc)=loadBeatot(ivariant,1,isc)+ &
            load(ivariant,1,k)*factor(ivariant,nsp,k,isc)
            costBeatot(ivariant,nsp,isc)=costBeatot(ivariant,nsp,isc)+ &
            load(ivariant,nsp,k)*wei(ivariant,nsp)*costperweightWWT* &
            (1-factor(ivariant,nsp,k,isc))* &
            (1.-popAll(k)/(popAll(k)-1000000.))
        enddo
    25 enddo
!    write(*,*)'BEAload',isc,loadBeatot(1,2,isc)
    return
end subroutine findscenario
