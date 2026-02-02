program READ
!! Discharge of MED coastal cities.
!--location(alonwwt,alatwwt),
!--population,
!--type of treatment (-1=no-treatment, 0=pre-treatment, 1=primary, 2=secondary, 3=tertiary)
!--treated/untreated discharge(m3/day) (in case of no-data these are
!--calculated from mean discharge=f(population) for each country (treatav/untreatav)
    include 'grid.h'
    parameter (nwwt=1137,ntypes=5,ncountry=20)
    real :: alonwwt(nwwt),alatwwt(nwwt),pop(nwwt), &
    treat(nwwt),untreat(nwwt), &
    treatCal(nwwt),untreatCal(nwwt)
    real :: plasticin1,plasticin2,ratiotreat,treatwater,untreatwater
    integer :: icountry,iitype
    integer :: itreat(nwwt),i
    integer :: inum(ncountry)
    real :: treatav(ncountry),untreatav(ncountry)
    integer :: icount1(ncountry),icount2(ncountry),icount3(ncountry)
    data inum /1,10,31,83,117,150,246,454,             & ! first line for each country
    471,803,831,857,892,914,916,922,924, &
    1047,1058,1072/
! Albania,Algeria,Croatia,Cyprus,Egypt,France,Greece,Israel,
! Italy, Lebanon,Libya,Malta,Morroco,Monaco,Montenegro,Slovenia,Spain,
! Syria,Tunisia,Turkey
    real :: gamma_tr(20), gamma_untr(20)
    real, parameter :: gamma_glob_sm_tr=0.1239       !! gamma values_gloabal .  treated(or untreated) = gamma*pop
    real, parameter :: gamma_glob_big_tr=0.1358
    real, parameter :: gamma_glob_sm_untr=0.1239
    real, parameter :: gamma_glob_big_untr=0.06
    real :: plastic(ntypes),plasticountry(ncountry)       !estimates for
!----plastic concentration for different treatment types and countries
     
    data plastic/0.,0.85,0.75,0.25,0.10/                !plastic conc depending on treatment type
!--Murphy 2016:249 part/m3 (6.5*10^7 part/day from 261000m3/day secondary)
!--Carr 2016: 9.3 part/m3 (0.93*10^6 part/day from 1000000m3/day, secondary)
!--Talvitie 2015: 6-651 part/m3 (2-8 10^8part/day, 241 m3/day, secondary)
!      data plasticnotreat /567000./                       !plastic conc in untreated water (Talvitie2017)
!      data plasticnotreat /290000./                       !plastic concin untreated water (Talvitie2017)
    data plasticnotreat /17500./                       !plastic concin untreated water
! Med only Tsiaras 2021 (Gundoğdu et al., 2018; Magni et al., 2019;Bayo et al., 2020)

    data plasticountry/1.,1.,1.,1.,1.,1.,1.,1.,1.,1.,   & ! plastic conc coef. for each country
    1.,1.,1.,1.,1.,1.,1.,1.,1.,1./
!       data plasticountry/0.385,0.6,1.05,1.035,0.685,0.96,1.,1.,1.115,   !plastic conc coef. for each country
!     &               1.,0.6,0.9,0.73,1.05,0.6,0.6,1.05,0.685,0.6,0.9/


    open(120,file='wwtSourcesMed.dat')
    open(124,file='../data/wwtMedpoptype.dat')
    open(125,file='coastSourcesMed.dat')
    open(100,file='gamma_test.txt')

!----- gamma values for each country --- treated(or untreated) = gamma*pop
    do i=1,ncountry
        open(15, file = 'gamma_treat.txt',form='formatted')
        read(15,'(e12.5)'),gamma_tr
        close(15)
        write(*,*), 'gamma= ', gamma_tr
        open(25, file = 'gamma_untreated.txt',form='formatted')
        read(25,'(e12.5)'),gamma_untr
        close(25)
    enddo

!--read model grid to find model point for plastic discharge
    open(50,FILE='../data/INITnew.DAT',FORM='UNFORMATTED')
    read(50) Z,ZZ,DZ,DZZ,ALON,ALAT,DX,DY,H,COR,ANG,ART,ARU,ARV,FSM,DUM,DVM
    close(50)
    open(1,file='wwt.dat')
!   open(18,file='wwt2.dat')
    icountry=0
    icountalluntr=0
    icountalltr=0
    tload1=0.
    tload2=0.
    tloadin1=0.
    tloadin2=0.
    plasticin1all=0.
    plasticin2all=0.
    do i=1,nwwt
        read(1,*)alonwwt(i),alatwwt(i),pop(i),itreat(i), &
        treat(i),untreat(i)
        if(i == inum(icountry+1))icountry=icountry+1
    !--calculate country and global averages of treated/untreated water/population--NOT USED
        if(itreat(i) > -1 .AND. treat(i) >= 0. .AND. pop(i) > 0.)then
            treatav(icountry)=treatav(icountry)+treat(i)/pop(i)
            icount1(icountry)=icount1(icountry)+1
            treatglob=treatglob+treat(i)/pop(i)
            icountalltr=icountalltr+1
    !        write(*,*)'TEST',icountalltr,treatglob,treat(i),pop(i)
        endif
               
        if(itreat(i) == -1 .AND. untreat(i) >= 0. .AND. pop(i) > 0.)then
            untreatav(icountry)=untreatav(icountry)+untreat(i)/pop(i)
            icount2(icountry)=icount2(icountry)+1
            untreatglob=untreatglob+untreat(i)/pop(i)
            icountalluntr=icountalluntr+1
    !        write(*,*)'TEST-UN',icountalluntr,untreatglob,untreat(i),pop(i)
        endif
    enddo

    do icountry=1,ncountry
        if(icount1(icountry) > 0)then
            treatav(icountry)=treatav(icountry)/float(icount1(icountry))
        else
            treatav(icountry)=-88
        endif
        if(icount2(icountry) > 0)then
            untreatav(icountry)=untreatav(icountry)/float(icount2(icountry))
        else
            untreatav(icountry)=-88
        endif
!        write(*,*)'MEAN COUNTRY',icountry,treatav(icountry),untreatav(icountry)
    enddo
    treatglob=treatglob/float(icountalltr)
    untreatglob=untreatglob/float(icountalluntr)
!    write(*,*)'MEAN GLOBAL',treatglob,untreatglob

!---calculate discharge of plastics
!---plasticin=concentration(type of treatment & country?) * treated/untreated discharge
    icountry=0
    do i=1,nwwt
        if(i == inum(icountry+1))then
            icountry=icountry+1
    !        write(*,*)'COUNTRY',icountry
        endif
        treatwater=0.
        untreatwater=0.
    !---use the existing data
        if(itreat(i) > -1 .AND. treat(i) > 0.)treatwater=treat(i)
        if(untreat(i) > 0.)untreatwater=untreat(i)
    !---in case of no-data calculate discharge based on country or global mean discharge=f(pop)
        if(itreat(i) > -1)then
            if(treat(i) < 0. .AND. pop(i) > 0.)then
                if(gamma_tr(icountry) > 0.)then
                    treatwater=gamma_tr(icountry)*pop(i)
            !         write(*,*)'CALC-TREA-COUNTRY',i,icountry,pop(i),treatwater
                elseif (gamma_tr(icountry) < 0.) then
                    if(pop(i) < 10000.) then
                        treatwater=gamma_glob_sm_tr*pop(i)
                    elseif (pop(i) >= 10000.) then
                        treatwater=gamma_glob_big_tr*pop(i)
                !        write(*,*)'CALC-TREA-GLOB',i,icountry,pop(i),treatwater
                    endif
                endif
            endif
        endif

        if(itreat(i) == -1)then
            if(untreat(i) <= 0. .AND. pop(i) > 0.)then
                if(gamma_untr(icountry) > 0.)then
                    untreatwater=gamma_untr(icountry)*pop(i)
            !        write(*,*)'CALC-UNTREA-COUNTRY',i,icountry,pop(i),untreatwater
                elseif (gamma_untr(icountry) < 0) then
                    if(pop(i) < 10000.) then
                        untreatwater=gamma_glob_sm_untr*pop(i)
                    elseif (pop(i) >= 10000.) then
                        untreatwater=gamma_glob_big_untr*pop(i)
                !        write(*,*)'CALC-UNTREA-GLOB',i,icountry,pop(i),untreatwater
                    endif
                endif
            endif
        endif
                
        if(treatwater < 0. .OR. untreatwater < 0.)write(*,*)'ERROR',i,treatwater,untreatwater

        iitype=itreat(i)+2 !0=pre-treatment, 1=primary, 2=secondary etc
        plasticin= &
        plasticnotreat*plastic(iitype)*plasticountry(icountry)*treatwater+ &
        plasticnotreat*plasticountry(icountry)*untreatwater
        plasticin1=plasticnotreat*plasticountry(icountry)*(plastic(iitype)*treatwater+untreatwater)
        plasticin2=plasticnotreat*0.2*plasticountry(icountry)* & ! assuming micro>300um ~ 20%
        untreatwater

        xfi2=0.0003
        if(iitype > 1)then
            xfi1=0.7*6.2800e-8+0.3*4.0192e-06  ! (100-300um ~30%, 20-100um ~70%, Talvitie 2017)
        else
            xfi1=0.5*(6.2800e-8+4.0192e-06)    ! both 50%, Talvitie 2017
        endif
        factor=1.

        tload1=tload1+ &
        xfi1*plasticnotreat*0.8*(treatwater+untreatwater)*factor
        tload2=tload2+ &
        xfi2*plasticnotreat*0.2*(treatwater+untreatwater)*factor

        tloadin1=tloadin1+plasticin1*xfi1*factor
        tloadin2=tloadin2+plasticin2*xfi2*factor
        plasticin1all=plasticin1all+plasticin1*factor
        plasticin2all=plasticin2all+plasticin2*factor

        plastic1all=plastic1all+plasticnotreat*0.8*(treatwater+untreatwater)*factor
        plastic2all=plastic2all+plasticnotreat*0.2*(treatwater+untreatwater)*factor

        ttreated=ttreated+treatwater
        tuntreated=tuntreated+untreatwater
        if(pop(i) > 0.)popall=popall+pop(i)
        ratiotreat=treatwater/(treatwater+untreatwater)
         
        write(120,*)alonwwt(i),alatwwt(i),plasticin1,plasticin2,i+5000
        write(124,*)pop(i),icountry,iitype,ratiotreat,treatwater+untreatwater
        write(125,*)alonwwt(i),alatwwt(i),pop(i),icountry,i+8000
    enddo
    close(120)
    close(124)
    close(125)

    789 format(2(f8.4,2X),3(e12.5,2X),i2,2X,f6.2,2X,e12.5,2X,i4,2X)

    write(*,*)'POPALL',popall
    write(*,*)'Discharge Treated/Untreated(m3/day)',ttreated,tuntreated
    write(*,*)'Effluent mass1 (t/year)',tloadin1*365*1.e-6
    write(*,*)'Effluent mass2 (t/year)',tloadin2*365*1.e-6
    write(*,*)'Influent mass1 (t/year)',tload1*365*1.e-6
    write(*,*)'Influent mass2 (t/year)',tload2*365*1.e-6
    write(*,*)'Effluent particles1 (#/day)',plasticin1all
    write(*,*)'Effluent particles2 (#/day)',plasticin2all
    write(*,*)'Influent particles1 (#/day)',plastic1all
    write(*,*)'Influent particles2 (#/day)',plastic2all
    stop
end program
          

