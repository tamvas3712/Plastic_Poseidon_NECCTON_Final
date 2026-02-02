program READ
!! ??
    include 'ibmSouSize/fishIBM.fcm'
!    include 'grid.h'
    parameter (im=872,jm=317,xleft=-7.,ybot=30.25,xs=0.05,kb=25) !model grid
    include 'fsm3d.h'
    include 'ibmSouSize/lagr.h'
    parameter (im2=im,jm2=jm)                            !downscaled grid for better resolution
    parameter (unitArea10=9.6450272E+01)                   !km2
    parameter (unitArea20=unitArea10/4.)
    parameter (unitArea240=unitArea10/576.)
    parameter (areamed=2504632.)                           !km2
    integer :: isiind(nmax)
!    parameter (nsc=5)
    parameter (nsc=1)
!---fish SI read
    integer :: ch
    real :: h(im,jm),alon(im,jm),alat(im,jm),dx(im,jm),dy(im,jm), &
    z(kb),zz(kb),dz(kb),dzz(kb)
    integer :: isceMacro(5000),isceMicro(5000)
    parameter (n1Riv=2,n2Riv=3250,n1WWT=5001,n2WWT=6136)
!---2-D distributions
    real :: concbiom(im,jm,nvariantsmax,nspecies,nsc),     & ! biomass gr/Km2
    conc(im,jm,nvariantsmax,nspecies,nsc),         & ! particles/Km2
    concbottom(im,jm,nvariantsmax,nspecies,nsc),         & ! particles/Km2
    conc1(im,jm,nvariantsmax,nspecies,nsc), &
    conc1tot1(im,jm,nsc),conc1tot2(im,jm,nsc)
    real :: sidep(im,jm,nvariantsmax,nspecies), &
    countsi1(im,jm,nvariantsmax,nspecies), &
    sidays(im,jm,nvariantsmax,nspecies), &
    countsi2(im,jm,nvariantsmax,nspecies)
!---area average diagnostics
    real :: concmean(nvariantsmax,nspecies,nsc), &
    concmean100(nvariantsmax,nspecies,nsc), &
    concmeanBea(nvariantsmax,nspecies,nsc), &
    concmeanBot(nvariantsmax,nspecies,nsc)
!---scenarios
    real :: factorI(nvariantsmax,nspecies,nsoumax,nsc), &
    factorS(nvariantsmax,nspecies,nsoumax,nsc), &
    factorN(nvariantsmax,nspecies,nsoumax,nsc), &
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
    character directory*140,fname1*26,fname*160,fname2*150,chara*1
    character fishname*80,fname11*26,fname22*150,indf*2

    open(50,FILE='../data/INITnew.DAT',FORM='UNFORMATTED')
    read(50) Z,ZZ,DZ,DZZ,ALON,ALAT,DX,DY,H
    close(50)

    directory='../data/FISHOUT/'

!---read greens total and load
!    open(144,file='greentot2010_2017annual_assimBeach144SouRef.dat')
!    open(145,file='load2010_2017annual_assimBeach144SouRef.dat')
!    do nsp=1,nspecies
!        do ivariant=1,nvariants(nsp)
!            read(144,889)(greentot(ivariant,nsp,i),i=1,nsoumax)
!            read(145,889)(load(ivariant,nsp,i),i=1,nsoumax)
!        enddo
!    enddo
!    close(144)
!    close(145)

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
!    open(135,file='../data/rivRanking.dat')
!    do i=1,nsoumax
!        read(135,*,end=2030)alon1,alat1,greencost1,rankRivers(i)
!        nsouRivers=i
!    enddo
2030 continue
!    close(135)
!    open(135,file='../data/popRanking.dat')
!    do i=1,nsoumax
!        read(135,*,end=2040)alon1,alat1,greencost1,rankPop(i)
!        nsouPop=i
!    enddo
2040 continue
!    close(135)
    write(*,*)'READ RANKING'
!--calculate load and particles input for each source SI
    call findload2(imo,nnfi,load)
    write(*,*)'findload'

!---specify scenario
!    effiRiv=0.25
!    effiWWT=0.25
!    effiBea=0.25
    effiRiv=1.
    effiWWT=1.
    effiBea=1.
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
            rankmaskRiv(k)=0
            rankmaskWWT(k)=0
        enddo
        if(nsc < 6)then
            do i=1,nsouRank
                k=rankgreencostMacro1(i)
                rankmaskRiv(k)=1
        !        write(*,*)'RIV',k,load(1,2,k)
                k=rankgreencostMicro2(i)
                rankmaskWWT(k)=1
        !        write(*,*)'WWT',k,load(1,1,k)
            enddo
        else
            do n=n1Riv,n2Riv
                rankmaskRiv(n)=1
            enddo
            do n=n1WWT,n2WWT
                rankmaskWWT(n)=1
            enddo
        endif
    !    do n=n1WWT,n2WWT
    !         if(rankmaskWWT(n).eq.1)write(*,*)'WWT',isc,n
    !    enddo
    !    do n=n1Riv,n2Riv
    !         if(rankmaskRiv(n).eq.1)write(*,*)'RIV',isc,n
    !    enddo

    !---find Scenario reduction
        call findscenario(effiRiv,effiWWT,treat,load, &
        rankmaskRiv,rankmaskWWT,isc,nsc, &
        factorS,loadRivtot,loadWWTtot,costRivtot,costWWTtot)
    !    do n=n1Riv,n2Riv
    !        if(rankmaskRiv(n).eq.1)write(*,*)'FACTRIV',isc,n,factorS(1,2,n,isc)
    !    enddo
    !    do n=n1WWT,n2WWT
    !        if(rankmaskWWT(n).eq.1)write(*,*)'FACTWWT',isc,n,factorS(1,1,n,isc)
    !    enddo
        do n=1,nsoumax
            write(*,*)'FACTRIV',isc,n,factorS(1,2,n,isc),factorS(1,1,n,isc)
        enddo


    !---fill background SIs
        do nsp=1,nspecies
            do ivariant=1,nvariants(nsp)
                nnfi(ivariant,nsp,1)=nfiInit(ivariant,nsp)
            enddo
        enddo

!        open(133,file='../data/nfiAllsouNew.bin',form='unformatted')
!        do nsp=1,nspecies
!            do ivariant=1,nvariants(nsp)
!                write(133)(nnfi(ivariant,nsp,isou),isou=1,nsoumax)
!            enddo
!        enddo
!        close(133)
!        stop

        write(*,*)'TESTINIT',nnfi(3,2,1)

    !---correction factors
    !    do isou=5000,nsoumax
    !         factorI(2,1,isou,isc)=factorI(2,1,isou,isc)*1.25
    !    enddo
    !    do isou=2,nsoumax
    !         factorI(2,2,isou,isc)=factorI(2,2,isou,isc)*0.25
    !         factorI(1,2,isou,isc)=factorI(1,2,isou,isc)*1.25
    !    enddo

    !    do isou=n1Riv,n2Riv
    !        do ivariant=12
    !            factorI(ivariant,1,isou,isc)=0.
    !        enddo
    !    enddo
    !    do ivariant=1,5
    !        do isou=8001,10000
    !            factorI(ivariant,2,isou,isc)=factorI(ivariant,2,isou,isc)*0.75
    !            factorI(ivariant,2,isou,isc)=factorI(ivariant,2,isou,isc)*0.5
    !            factorI(ivariant,2,isou,isc)=factorI(ivariant,2,isou,isc)*0.25
    !            factorI(ivariant,2,isou,isc)=0.
    !        enddo
    !    enddo
        do nsp=1,nspecies
            do ivariant=1,nvariants(nsp)
                factorI(ivariant,nsp,1,isc)=1.
                factorS(ivariant,nsp,1,isc)=1.
                do isou=2,nsoumax
                    factorI(ivariant,nsp,isou,isc)=1.
                    if(isc == 1)then
                        factorS(ivariant,nsp,isou,isc)=1.
            !        else
            !            factorS(ivariant,nsp,n,isc)=0.5
                    endif
                enddo
            enddo
        enddo

    !    do n=n1Riv,n2Riv
    !        do nsp=1,1
    !            do ivariant=1,nvariants(nsp)
    !                factorS(ivariant,nsp,n,isc)=1.
    !            enddo
    !        enddo
    !    do nsp=2,2
    !        do ivariant=1,nvariants(nsp)
    !            if(rankmaskRiv(n).eq.1)then
    !                factorS(ivariant,nsp,n,isc)=effiRiv
    !            else
    !                factorS(ivariant,nsp,n,isc)=1.
    !            endif
    !        enddo
    !    enddo
    !    enddo

    !    do n=n1WWT,n2WWT
    !        do nsp=2,2
    !            do ivariant=1,nvariants(nsp)
    !                factorS(ivariant,nsp,n,isc)=1.
    !            enddo
    !        enddo
    !        do nsp=1,1
    !            do ivariant=1,nvariants(nsp)
    !                if(rankmaskwwt(n).eq.1)then
    !                    factorS(ivariant,nsp,n,isc)=effiWWT
    !                else
    !                    factorS(ivariant,nsp,n,isc)=1.
    !                endif
    !            enddo
    !        enddo
    !    enddo
           

    !--correct Saronikos
    !    do ivariant=3,6
    !        factorI(ivariant,1,5298,isc)=0.
    !        factorI(ivariant,1,5438,isc)=0.
    !    enddo
    !    do ivariant=1,6
    !        factorI(ivariant,1,5280,isc)=0.
    !        factorI(ivariant,1,5293,isc)=0.
    !        factorI(ivariant,1,5293,isc)=0.
    !        factorI(ivariant,1,5301,isc)=0.
    !        factorI(ivariant,1,5309,isc)=0.
    !        factorI(ivariant,1,5333,isc)=0.
    !        factorI(ivariant,1,5369,isc)=0.
    !        factorI(ivariant,1,5381,isc)=0.
    !        factorI(ivariant,1,5383,isc)=0.
    !        factorI(ivariant,1,5437,isc)=0.
    !        factorI(ivariant,1,5440,isc)=0.
    !    enddo

        do nsp=1,nspecies
            do ivariant=1,nvariants(nsp)
                write(120,887)isc,nsp,ivariant, &
                loadRivtot(ivariant,nsp,isc),loadWWTtot(ivariant,nsp,isc), &
                costRivtot(ivariant,nsp,isc),costWWTtot(ivariant,nsp,isc)
            enddo
        enddo
        887 format(3(2X,I2),15(2X,e12.5))
        write(*,*)'findscenario',isc,factorI(3,1,1,isc)
    2 enddo

    icount=0
!---open file to write 3-D distributions
!    open(12,file='popAll2019annual144depNewSce05T2.bin',form='unformatted')
!    open(12,file='popMicro2018_2019seasRefT.bin',form='unformatted')
    open(12,file='../data/popAll2016_2018annual.bin', form='unformatted')
    open(13,file='../data/popAll2016_2018annualT2.bin', form='unformatted')
!    open(12,file='popAll2017_2019annualRefTmicro1.bin',form='unformatted')
!    open(13,file='popAll2017_2019annualSce05400Tmicro1.bin',form='unformatted')
!    open(13,file='popAll2018_2019seas144depNewRefT1.bin',form='unformatted')
!    open(13,file='popAll2019annual144depNewRef.bin',form='unformatted')
!    open(15,file='popAll2018_2019annual144depNewRefBot.bin',form='unformatted')
!    open(19,file='daysAll2018_2019seasnewDep10.bin',form='unformatted')
!    open(12,file='popAll2015annual_assimBeach144SouSce025allSIsload.bin',form='unformatted')
!    open(12,file='popAll2015annual_assimBeach144SouSce075SIsloadNew.bin',form='unformatted')
!    open(12,file='popAll2015annual_assimBeach144SouRefSIsNew1.bin',form='unformatted')
!    open(13,file='depAlldaydistrWaveWindNew_2010_2011seasFact12assimSinkDepBeach144cha2.bin',form='unformatted')

!---open file to write mean diagnostics (load,cost,conc)
!    open(122,file='../data/meanAll2016_2018annualSce025loadNew.dat')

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

    ndays=365*10

    fname=directory(1:ldf)//'listdaysSou'
    ldf1=ldf+13
    write(*,*)fname(1:ldf1)

    open(44,file=fname(1:ldf1),status='old')
!    do iday=1,365
!        read(44,'(a26)',end=3000)fname1
!    enddo

    nsum=365*3
!    nsum=90
!    nsum=365
!    nsum=10
    do 20 iday=1,nsum
        read(33,'(a26)',end=3000)fname1
        write(*,*)fname1
        fname2=directory(1:ldf)//fname1
        ldf2=ldf+16
        write(*,*)fname2(1:ldf2)

        indf=fname1(7:8)
        read(indf,'(i2.2)')imo
        write(*,*)'IMO',imo
    !--------------------------
        iwrite=0
        if(mod(iday,nsum) == 0)iwrite=1
        open(99,file=fname2(1:ldf2),form='unformatted',status='old')
        read(99)nsi
        write(*,*)nsi
        read(99)(species(n),n=1,nsi)
    !    read(99)(xfi(n),n=1,nsi)
        read(99)(nfi(n),n=1,nsi)
        read(99)(variant(n),n=1,nsi)
        read(99)(xsi(n),n=1,nsi)
        read(99)(ysi(n),n=1,nsi)
        read(99)(ref(n),n=1,nsi)
        read(99)(fdep(n),n=1,nsi)
        read(99)(icountdays(n),n=1,nsi)
        close(99)
          
    !    do ii=1,100
    !        if(variant(ii).eq.3.and.species(ii).eq.1)write(*,*)'FDEP',ii,ref(ii),fdep(ii),nfi(ii)
    !    enddo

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
                        idaysi=icountdays(ch)
                        if(ivariant > 0)then
                            sis=countsou(isou,ic)
                            ii=nint((xsi(ch)-xleft)/xs)+1
                            jj=nint((ysi(ch)-ybot)/xs)+1
                            if(isou == 8132)then
                                write(*,*)'TEST111',nsp,ivariant,ch,ref(ch),nfi(ch)
                            endif
                            do isc=1,nsc
                        !       if(isc.gt.1.and.iday.gt.idaysi.and.isou.gt.1)then 
                     !scenario decrease only for sis created after the measure start
                                factorN(ivariant,nsp,isou,isc)=factorI(ivariant,nsp,isou,isc)* &
                                factorS(ivariant,nsp,isou,isc)
                            !   else
                            !       factorN(ivariant,nsp,isou,isc)=factorI(ivariant,nsp,isou,isc)
                            !   endif
                            enddo
                             
                        !    if(iday.eq.10.and.ivariant.eq.3.and.nsp.eq.1) &
                        !        write(*,*)'TEST',isou,idaysi,factorI(ivariant,nsp,isou,1), &
                        !        factorS(ivariant,nsp,isou,1),factorN(ivariant,nsp,isou,1)
                        !    if(nsp.eq.2.and.ivariant.eq.1..and.isou.eq.869)write(*,*)'TEST1',ic,ch,sis
                       
                        !---calculate factor (factSce(ch)) to apply on SI ch,
                        !   based on known reducing factors on sources (factorN(ivariant,nsp,isou))
                            do isc=1,nsc
                                factSce(ch,isc)=factSce(ch,isc)+ &
                                factorN(ivariant,nsp,isou,isc)*sis*nnfi(ivariant,nsp,isou)/nfi(ch)
                            !   if(nsp.eq.2.and.ivariant.eq.3..and.isou.gt.8000)write(*,*)'TEST2', &
                            !      isou,sis*nnfi(ivariant,nsp,isou),nfi(ch),factSce(ch,isc), &
                            !      factorN(ivariant,nsp,isou,isc)
                            enddo

                            facttot(ch)=facttot(ch)+sis*nnfi(ivariant,nsp,isou)/nfi(ch)

                        !    if(isou.eq.1.and.ivariant.eq.2.and.nsp.eq.1)write(*,*)'TESTBACK', &
                        !        factSce(ch,1),factorN(ivariant,nsp,isou,isc),nfi(ch), &
                        !        sis*nnfi(ivariant,nsp,isou),fdep(ch)
                        !    if(nsp.eq.1)write(*,*)'TESTFDEP',ivariant,fdep(ch)
                        !    if(ch.eq.13)write(*,*)'TEST',ivariant,nsp,sis,isou,sis,nnfi(ivariant,nsp,isou),nfi(ch)

                        endif
                    endif
                enddo
            endif
        30 enddo
        close(99)

        do ch=1,nsi
        !---remove not conforming SIs
            if(abs(facttot(ch)-1.) > 0.15 .AND. facttot(ch) /= 0.)then
                if(variant(ch) == 3 .AND. species(ch) == 2)write(*,*)'ERR',ch, &
                species(ch),variant(ch),ref(ch)
        !        write(*,*)'ERR',ch,species(ch),variant(ch),ref(ch),nfi(ch),facttot(ch)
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

                        if(fdep(ch) > -11. .AND. iref == 0)then
                            conc1(ii,jj,ivariant,nsp,isc)=conc1(ii,jj,ivariant,nsp,isc)+ &
                            nfi(ch)/unitArea20/float(nsum)*fact
                        !---mean days at sea
                            sidays(ii,jj,ivariant,nsp)=sidays(ii,jj,ivariant,nsp)+ &
                            icountdays(ch)*nfi(ch)
                            countsi2(ii,jj,ivariant,nsp)=countsi2(ii,jj,ivariant,nsp)+nfi(ch)
                        endif
                               
                        if(fdep(ch) > -0.3 .AND. iref == 0)then
                        !    conc1(ii,jj,ivariant,nsp,isc)=conc1(ii,jj,ivariant,nsp,isc)+ &
                        !                nfi(ch)/unitArea20/float(nsum)*fact
                            if(nsp == 1 .AND. ivariant <= 2 .AND. fdep(ch) > -11. .AND. iref == 0)then
                                conc1tot1(ii,jj,isc)=conc1tot1(ii,jj,isc)+ &
                                nfi(ch)/unitArea20/float(nsum)*fact
                            endif
                            if(nsp == 1 .AND. ivariant > 2 .AND. fdep(ch) > -11. .AND. iref == 0)then
                                conc1tot2(ii,jj,isc)=conc1tot2(ii,jj,isc)+ &
                                nfi(ch)/unitArea20/float(nsum)*fact
                            endif
                        endif
                        if(fdep(ch) > -11. .AND. iref == 0)then
                            conc(ii,jj,ivariant,nsp,isc)=conc(ii,jj,ivariant,nsp,isc)+ &
                            factor*nfi(ch)/unitArea20/float(nsum)
                        endif
                        sidep(ii,jj,ivariant,nsp)=sidep(ii,jj,ivariant,nsp)+fdep(ch)*nfi(ch)
                        countsi1(ii,jj,ivariant,nsp)=countsi1(ii,jj,ivariant,nsp)+nfi(ch)
                        if(ref(ch) == -1)then
                            concbottom(ii,jj,ivariant,nsp,isc)=concbottom(ii,jj,ivariant,nsp,isc)+ &
                            nfi(ch)/unitArea20/float(nsum)
                        endif
                    endif
                endif
            45 enddo
            call totfish(0,facttot)

            do nsp=1,nspecies
                do ivariant=1,nvariantsmax
                    concmean(ivariant,nsp,isc)=concmean(ivariant,nsp,isc)+ &
                    tnvariant(ivariant,nsp)/areamed/float(nsum)
                    concmean100(ivariant,nsp,isc)=concmean100(ivariant,nsp,isc)+ &
                    tnvariant100(ivariant,nsp)/areamed/float(nsum)
                    concmeanBot(ivariant,nsp,isc)=concmeanBot(ivariant,nsp,isc)+ &
                    tnvariantBot(ivariant,nsp)/areamed/float(nsum)
                    concmeanBea(ivariant,nsp,isc)=concmeanBea(ivariant,nsp,isc)+ &
                    tnvariantBea(ivariant,nsp)/float(nsum)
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
                                sidays(i,j,ivariant,nsp)=sidays(i,j,ivariant,nsp)/countsi2(i,j,ivariant,nsp)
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
                                if(sidays(i,j,ivariant,nsp) == 0.)sidays(i,j,ivariant,nsp)=-1.E+10
                                if(conc(i,j,ivariant,nsp,isc) == 0.)conc(i,j,ivariant,nsp,isc)=-1.E+10
                                if(conc1(i,j,ivariant,nsp,isc) == 0.)conc1(i,j,ivariant,nsp,isc)=-1.E+10
                                if(conc1tot1(i,j,isc) == 0.)conc1tot1(i,j,isc)=-1.E+10
                                if(conc1tot2(i,j,isc) == 0.)conc1tot2(i,j,isc)=-1.E+10
                                if(concbottom(i,j,ivariant,nsp,isc) == 0.) &
                                concbottom(i,j,ivariant,nsp,isc)=-1.E+10
                            enddo
                        enddo

            !        enddo
            !    enddo
            !    if(nsp.eq.1.and.ivariant.ge.3)then
            !        if(isc.eq.1.and.nsp.eq.1.and.ivariant.eq.1)then
            !             write(12)(conc1tot1(i,1,isc),i=1,im2*jm2)
            !             write(12)(conc1tot2(i,1,isc),i=1,im2*jm2)
            !        endif
            !        if(isc.eq.2.and.nsp.eq.1.and.ivariant.eq.1)then
            !             write(13)(conc1tot1(i,1,isc),i=1,im2*jm2)
            !             write(13)(conc1tot2(i,1,isc),i=1,im2*jm2)
            !        endif
            !    endif

                        write(12)(conc(i,1,ivariant,nsp,isc),i=1,im2*jm2)
                        write(13)(conc1(i,1,ivariant,nsp,isc),i=1,im2*jm2)
                !        write(13)(conc1tot1(i,1,isc),i=1,im2*jm2)
                !        write(13)(conc1tot2(i,1,isc),i=1,im2*jm2)
                !        write(13)(conc1(i,1,1,2,isc),i=1,im2*jm2)
                !        write(19)(sidays(i,1,ivariant,nsp),i=1,im2*jm2)
                !        write(13)(sidep(i,1,ivariant,nsp),i=1,im2*jm2)

                        889 format(10000(2X,e12.5))

                !        write(15)(concbottom(i,1,ivariant,nsp,isc),i=1,im2*jm2)
                    enddo
                enddo

                do nsp=1,nspecies
                    do ivariant=1,nvariants(nsp)
                        write(*,*)'MEAN','MEAN100','MEAN-BOT','MEAN-BEA',nsp,ivariant,isc
                        write(*,*)concmean(ivariant,nsp,isc),concmean100(ivariant,nsp,isc), &
                        concmeanBot(ivariant,nsp,isc),concmeanBea(ivariant,nsp,isc)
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
                        concmeanBot(ivariant,nsp,isc)=0.
                        do i=1,im2
                            do j=1,jm2
                                conc(i,j,ivariant,nsp,isc)=0.
                                conc1(i,j,ivariant,nsp,isc)=0.
                                concbottom(i,j,ivariant,nsp,isc)=0.
                                conc1tot1(i,j,isc)=0.
                                conc1tot2(i,j,isc)=0.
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
    include 'ibmSouSize/fishIBM.fcm'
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
            if(ref(n) > 0)tnvariantBea(ivariant,nsp)=tnvariantBea(ivariant,nsp)+ &
            nfi(n)*factor
            if(ref(n) == -1)tnvariantBot(ivariant,nsp)=tnvariantBot(ivariant,nsp)+ &
            nfi(n)*factor
            if(ref(n) == 0)then
                tbvariant(ivariant,nsp)=tbvariant(ivariant,nsp)+nfi(n)*xfi(n)*factor
                if(fdep(n) > -10)then
                    tnvariant100(ivariant,nsp)=tnvariant100(ivariant,nsp)+ &
                    nfi(n)*factor
                endif
                tnvariant(ivariant,nsp)=tnvariant(ivariant,nsp)+nfi(n)*factor
                tsivariant(ivariant,nsp)=tsivariant(ivariant,nsp)+1
                den = dens(ivariant,nsp) & !
                    ! +dens(ivariant,nsp)*weightloss(ivariant,nsp)*icountdays(n)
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
    write(*,*)'MACRO11',tnvariant(1,1),tnvariant100(1,1),tnvariantBea(1,1)
    return
end subroutine totfish








subroutine findload2(imo,nnfi,load)
!! ??
    include 'ibmSouSize/fishIBM.fcm'
    parameter (nsou=3250,neff=5)
    character indf*2
    real :: nnfi(nvariantsmax,nspecies,nsoumax)
    real :: load(nvariantsmax,nspecies,nsoumax)
    real :: allnfi(nvariantsmax,nspecies,nsoumax)
    integer :: allsis(nvariantsmax,nspecies,nsoumax)
    real :: totload(nvariantsmax,nspecies)

    open(45,file='../data/allnfi.dat')
    do n=2,nsoumax
        read(45,789)((allnfi(ivariant,nsp,n),ivariant=1,nvariants(nsp)),nsp=1,2)
        read(45,788)((allsis(ivariant,nsp,n),ivariant=1,nvariants(nsp)),nsp=1,2)
    enddo
    close(45)

    789 format(11(e12.5,2X))
    788 format(11(i4,2X))

    do nsp=1,2
        do ivariant=1,nvariants(nsp)
            totload(ivariant,nsp)=0.
            do kk=2,nsoumax
                nnfi(ivariant,nsp,kk)=allnfi(ivariant,nsp,kk)
                sis=float(allsis(ivariant,nsp,kk))
                load(ivariant,nsp,kk)=nnfi(ivariant,nsp,kk)*sis
                totload(ivariant,nsp)=totload(ivariant,nsp)+load(ivariant,nsp,kk)
            enddo
        enddo
    enddo

    do nsp=1,2
        do ivariant=1,nvariants(nsp)
            write(*,*)'TOTLOAD',nsp,ivariant,totload(ivariant,nsp)
        enddo
    enddo
    return
end subroutine findload2








subroutine findload(imo,nnfi,load)
!! ??
    include 'ibmSouSize/fishIBM.fcm'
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
    real :: pload(4),factsize(2,2)

    open(14,file='../data/wwtSourcesMedpoptype21.dat')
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
    open(14,file='../data/sourcesMedEquaModFillAnnNew1.dat')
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
        nnfi(2,1,kk)=simicroRiv(k)*0.7

        scalefactor=1.4
        ttload=0
        nsize=4
        do isize=1,nsize
            ivariant=2+isize
            pload(isize)=1./(diam(ivariant,1)*0.5)**scalefactor
            ttload=ttload+pload(isize)
        enddo

        do isize=1,nsize
            pload(isize)=pload(isize)/ttload
        enddo
        do isize=1,nsize
            nsp=1
            ivariant=2+isize
            nnfi(ivariant,1,kk)=simicroRiv(k)*pload(isize)*0.3
        enddo
        nnfi(1,2,kk)=simacroRiv(k)*1.1*0.946
        nnfi(2,2,kk)=simacroRiv(k)*1.1*0.0485
        nnfi(3,2,kk)=simacroRiv(k)*1.1*0.0055*0.4
        nnfi(4,2,kk)=simacroRiv(k)*1.1*0.0055*0.3
        nnfi(5,2,kk)=simacroRiv(k)*1.1*0.0055*0.3
        do nsp=1,2
            do ivariant=1,nvariants(nsp)
                load(ivariant,nsp,kk)=nnfi(ivariant,nsp,kk)*isisRiv(k)
            enddo
        enddo
    enddo
1000 continue
    close(14)

    open(14,file='../data/sourcesMed_wwtNew221.dat')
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

        nsize=2
        factsize(1,1)=0.7
        factsize(2,1)=0.3
        factsize(1,2)=0.5
        factsize(2,2)=0.5

        fact=1.
        do isize=1,nsize
            if(itype(korigin-5000) > 1)then
                fact=factsize(isize,1)
            else
                fact=factsize(isize,2)
            endif
            nnfi(isize,1,kk)=sinanoWWT(k)*0.3*0.2*fact
            load(ivariant,1,kk)=nnfi(ivariant,1,kk)*isis1wwt(k)
        enddo

        nsize=4
        scalefactor=1.4
        ttload=0
        do isize=1,nsize
            ivariant=2+isize
            pload(isize)=1./(diam(ivariant,1)*0.5)**scalefactor
            ttload=ttload+pload(isize)
        enddo
        do isize=1,nsize
            pload(isize)=pload(isize)/ttload
        enddo
        do isize=1,nsize
            ivariant=2+isize
            nnfi(ivariant,1,kk)=simicroWWT(k)*0.3*pload(isize)*0.2
            load(ivariant,1,kk)=nnfi(ivariant,1,kk)*isis2wwt(k)
        enddo
    enddo
2000 continue
    close(14)
    open(14,file='../data/sourcesMed_coast51.dat')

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
        nnfi(1,2,kk)=simacroBea(k)*0.945 !macro(5mm-2cm)
        nnfi(2,2,kk)=simacroBea(k)*0.045 !macro(2cm-20cm)
        nnfi(3,2,kk)=simacroBea(k)*0.01*0.4 !bottles
        nnfi(4,2,kk)=simacroBea(k)*0.01*0.3 !bags
        nnfi(5,2,kk)=simacroBea(k)*0.01*0.3 !foam

        do ivariant=1,5
            load(ivariant,2,kk)=nnfi(ivariant,2,kk)*isisBea(k)
        enddo
    enddo
3000 continue
    close(14)

!    open(156,file='../data/sourceAllloc.dat')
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
    include 'ibmSouSize/fishIBM.fcm'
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

    open(156,file='../data/sourceAllloc.dat')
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
!    if(runoffMonm3Ann(k).ge.rivsce1.and.runoffMonm3Ann(k).lt.rivsce2)eff=effiRiv

    eff=effiRiv
    do 5 k=n1Riv,n2Riv
        do nsp=1,1
            do ivariant=1,nvariants(nsp)
                factor(ivariant,nsp,k,isc)=1
            enddo
        enddo
        if(rankmaskRiv(k) == 1)then
            do nsp=2,2                       !change only macro from rivers
                do ivariant=1,nvariants(nsp)
                    factor(ivariant,nsp,k,isc)=eff
                enddo
            enddo
        else
            do nsp=2,2
                do ivariant=1,nvariants(nsp)
                    factor(ivariant,nsp,k,isc)=1
                enddo
            enddo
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
        do nsp=2,2
            do ivariant=1,nvariants(nsp)
                factor(ivariant,nsp,k,isc)=1
            enddo
        enddo
    !    eff=1.
    !    if(pop(k).ge.popsce1*1000..and. pop(k).lt.popsce2*1000.)eff=effiWWT
        eff=effiWWT
        if(rankmaskWWT(k) == 1)then
            do nsp=1,1                      !change only micro from wwt
                do ivariant=1,nvariants(nsp)
                    factor(ivariant,nsp,k,isc)=eff
                enddo
            enddo
        else
            do nsp=1,1
                do ivariant=1,nvariants(nsp)
                    factor(ivariant,nsp,k,isc)=1.
                enddo
            enddo
        endif
        if(rankmaskWWT(k) == 1)write(*,*)'WWTfact',isc,k,eff, &
        popAll(k)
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
!    if(pop(k).ge.popsce1*1000..and. pop(k).lt.popsce2*1000.)eff=effiBea
        do nsp=1,1
            do ivariant=1,nvariants(nsp)
                factor(ivariant,nsp,k,isc)=1.
            enddo
        enddo
        if(rankmaskBea(k) == 1)then
            do nsp=2,2                      !change only macro from beach
                do ivariant=1,nvariants(nsp)
                    factor(ivariant,nsp,k,isc)=eff
                enddo
            enddo
        else
            do nsp=2,2
                do ivariant=1,nvariants(nsp)
                    factor(ivariant,nsp,k,isc)=1.
                enddo
            enddo
        endif
    !    write(*,*)'BEAfact',isc,k,eff,rankmaskBEA(k),factor(1,2,k,isc)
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
