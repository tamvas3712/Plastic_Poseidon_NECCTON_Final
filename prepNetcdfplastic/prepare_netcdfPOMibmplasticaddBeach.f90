program prepare_netcdf_addBeach
!!  This program reads INIT.DAT and writes plastic at beaches netcdf files
!! 
!! @details This script manages beach-related plastic dynamics by:
!! - Reading the current particle state from the simulation NetCDF file
!! - Processing beach sources and coastal plastic inputs
!! - Implementing beach burial and removal processes
!! - Adding new coastal plastic sources
!! - Updating particle properties for beach interactions
!! - Writing updated particle data to NetCDF format
!!
!! Beach processes include:
!! - Coastal identification: Uses land-sea mask to identify coastal areas
!! - Beach burial: Particles on beaches (ref=77) are reduced by burial rates
!! - Burial rates: Defined by burial(ivariant,nsp) for each plastic type
!! - Random density changes: 2.5% of bottles get increased density (fou=1300)
!!
!! Beach sources are processed with characteristics:
!! - Location: Geographic coordinates (alons, alats) from coastal database
!! - Discharge: Flow rates (isis) representing coastal inputs
!! - Load: Macroplastic concentrations (simacro) from coastal sources
!! - Origin: Source identification (korigin)
!!
!! Particle modifications:
!! - Beach particles (ref=77): Reduced by burial factor * 0.5
!! - Bottle density: Random increase for 2.5% of bottles in sea (ref=0)
!! - New coastal sources: Added with appropriate size distributions
!!
!! The script tracks macroplastic totals in different compartments:
!! - Sea (ref=0): Floating macroplastics
!! - Beach (ref=77): Beached macroplastics
!! - Bottom (ref<0): Sedimented macroplastics
!!
!! @note This script handles the complex interactions between marine and coastal plastic
!! @see prepare_netcdfPOMibmplasticaddRiver.f90 for river sources
    use poseidon_common_subroutines
    use ibm_common_subroutines
    include "netcdf.inc"
    include 'grid.h'
    include 'sesame_params.h'
    include 'ibmall.fcm'
    include 'lagr.h'

    parameter (nsi_local = 3000,nsou=1137)
    integer :: nsi_id,species_id,xfi_id,nfi_id,variant_id,xsi_id,ysi_id, &
    iflagVariant_id,weirate_id,rbufcum_id, &
    conxfi_id,ref_id,iarea_id,indsi_id,rbt_id,fou_id,nschoo_id, &
    icountEgg_id,keepeggs_id,adday_coho_id,fdep_id,icountdays_id, &
    dista_id
    real ::        pi,                g
    parameter ( pi = 3.1415926536, g = 9.81 )
    character indf*2
    real :: xxfi,nnfi,xxsi,yysi
    real :: alons(nsou),alats(nsou),simacro(nsou)
    integer :: isis(nsou),korigin(nsou)
    real :: xilon(n_upper$g),yilat(n_upper$g)
    real :: ref2d(im,jm,nvariantsmax,nspecies)
    integer :: bot(nmax)
    parameter (MINCHK=-900)
    integer :: NCID1,NCID,status
    CHARACTER CFILE1*128

    write(*,*)'in prepNetcdfplastic/prepare_netcdfPOMibmplasticaddBeach.f90'

    read(*,110) iday2,imo2
    write(*,*)iday2,imo2
    110 format(1X,i2,1X,i2)
!---read INIT.DAT (grid+TSclim,Rmean,TS at boundaries)
    open(50,FILE='../data/INITnew.DAT',FORM='UNFORMATTED')
    read(50) Z,ZZ,DZ,DZZ,ALON,ALAT,DX,DY,H
    close(50)
    do j=1,jm
        do i=1,im
            fsm(i,j)=1.
            if(h(i,j) <= 1.)fsm(i,j)=0.
        enddo
    enddo
!    call PRXY('TOPO',TIME,H,IM,1,JM,1,1.E0)

!---get coastal sites
!---find coast
    do j=1,jm
        do i=1,im
            coast(i,j)=0
            if(fsm(i,j) == 0.)then
                nav=0
                do jj=-1,1
                    do ii=-1,1
                        if(i+ii > 0 .AND. i+ii <= im .AND. j+jj > 0 .AND. j+jj <= jm)then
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

!    iw = 0
!    do j = 1, jm
!        do i = 1, im
!            if( coast(i,j).eq.1)then
!                iw=iw+1
!                xilon(iw) = alon(i,j)
!                yilat(iw) = alat(i,j)
!                iarea(iw) = 9999
!                write(*,*)i,j,iw,xilon(iw),yilat(iw)
!            endif
!        enddo
!    enddo
!    ncoast=iw
! 123  continue

    nsi=nmax
    write(*,*)'NSI=',nsi

    status = NF_OPEN('../data/pom.ibmplasticNew2.nc',0, ncid)
    write(*,*)'OK',filename,ncid
!---get variables
    status=nf_inq_varid(ncid,'species',species_id)
!    status=nf_inq_varid(ncid,'xfi',xfi_id)
    status=nf_inq_varid(ncid,'nfi',nfi_id)
    status=nf_inq_varid(ncid,'variant',variant_id)
    status=nf_inq_varid(ncid,'xsi',xsi_id)
    status=nf_inq_varid(ncid,'ysi',ysi_id)
    status=nf_inq_varid(ncid,'ref',ref_id)
    status=nf_inq_varid(ncid,'iarea',iarea_id)
    status=nf_inq_varid(ncid,'fdep',fdep_id)
    status=nf_inq_varid(ncid,'rbt',rbt_id)
    status=nf_inq_varid(ncid,'fou',fou_id)
    status=nf_inq_varid(ncid,'icountdays',icountdays_id)
    status=nf_inq_varid(ncid,'dista',dista_id)
!    status=nf_inq_varid(ncid,'nschoo',nschoo_id)
    status=nf_get_var_int(ncid,species_id,species)
    status=nf_get_var_int(ncid,variant_id,variant)
    status=nf_get_var_int(ncid,iarea_id,iarea)
    status=nf_get_var_int(ncid,ref_id,ref)
    status=nf_get_var_int(ncid,icountdays_id,icountdays)
!    status=nf_get_var_int(ncid,nschoo_id,nschoo)
!    status=nf_get_var_real(ncid,xfi_id,xfi)
    status=nf_get_var_real(ncid,nfi_id,nfi)
    status=nf_get_var_real(ncid,xsi_id,xsi)
    status=nf_get_var_real(ncid,ysi_id,ysi)
    status=nf_get_var_real(ncid,fdep_id,fdep)
    status=nf_get_var_real(ncid,rbt_id,rbt)
    status=nf_get_var_real(ncid,fou_id,fou)
    status=nf_get_var_real(ncid,dista_id,dista)
    status = NF_CLOSE (NCID)

    totmacro1=0.
    totmacro2=0.
    totmacro3=0.
    do k=1,nsi
        nsp=species(k)
        ivariant=variant(k)
        if(ivariant == 1 .AND. nsp == 2 .AND. ref(k) == 0) &
        totmacro1=totmacro1+nfi(k)
        if(ivariant == 1 .AND. nsp == 2 .AND. ref(k) == 77) &
        totmacro2=totmacro2+nfi(k)
        if(ivariant == 1 .AND. nsp == 2 .AND. ref(k) < 0) &
        totmacro3=totmacro3+nfi(k)
    enddo
    write(*,*)'TOTMACRO1-SEA/BEACH/BOT',totmacro1,totmacro2,totmacro3

!---random density increase of bottles
    icount=0
    do n=1,nsi
        if(species(n) == 2 .AND. variant(n) == 3 .AND. ref(n) == 0)then
            icount=icount+1
            bot(icount)=n
        endif
    enddo
    do n=1,int(icount*0.025)
!        do n=1,int(icount*0.012)
        nnn=randomf1(1,icount)
        nn=bot(nnn)
        fou(nn)=1300.
        write(*,*)'BOTTLE',icount,n,nn,nnn,species(nn),variant(nn)
    enddo
          
    call totfish(1,iempty)
!    call gathersiPlastic
!    call totfish(1,iempty)
!    stop
!    goto 567

!---decrease partics on beach (burial, removal etc)
    totmacro1=0.
    do k=1,nsi
        nsp=species(k)
        ivariant=variant(k)
        iref=ref(k)
        if(iref == 77)then
    !        factBea=burial(ivariant,nsp)*0.75 !decrease in coarse MED10 (increased beaching)
            factBea=burial(ivariant,nsp)
            nfi(k)=nfi(k)-nfi(k)*factBea
            if(ivariant == 1 .AND. nsp == 2 .AND. ref(k) >= 0) &
            totmacro1=totmacro1+nfi(k)
        endif
    enddo
    write(*,*)'TOTMACRO1-BEACHOUT',totmacro1,totmacro2, &
    totmacro2-totmacro1

!---add sources sources from cities/beaches
567 continue
    write(*,*)'SOURCES',icount
!---read sources
    totmacro1=0.
    icount=0
    open(14,file='../data/sourcesMed_coast.dat')
    do k=1,nsou
        read(14,189,end=1000)alons(k),alats(k), &
        isis(k),simacro(k),korigin(k)
        icount=icount+1
        write(*,*)'SOURCE',k,isis(k)
        189 format(2(f6.2,1x),I4,1x,e12.5,1x,I4)
        xxsi=alons(k)
        yysi=alats(k)
!        icount=0
!        do k=1,ncoast
!            icount=icount+1
!            xxsi=xilon(iw)
!            yysi=yilat(iw)
!            isis(k)=1
!            simacro(k)=???
        factSou=1.
        do iloop=1,isis(k)
    !        nsp=1
    !        ivariant=1
    !        xxfi=0.0000006
    !        nnfi=simicro(k)*0.7
    !        call StartNew(nsp,ivariant,xxfi,nnfi,xxsi,yysi,korigin) !micro
    !        nsp=1
    !        ivariant=2
    !        xxfi=0.003
    !        nnfi=simicro(k)*0.3
    !        call StartNew(nsp,ivariant,xxfi,nnfi,xxsi,yysi,korigin) !nano
            nsp=2
            ivariant=1
            xxfi=0.17
            nnfi=simacro(k)*0.946*factSou
            call StartNew(nsp,ivariant,xxfi,nnfi,xxsi,yysi,korigin) !macro (5mm-2cm)
            totmacro1=totmacro1+nnfi
            nsp=2
            ivariant=2
            xxfi=1.
            nnfi=simacro(k)*0.047*factSou
            call StartNew(nsp,ivariant,xxfi,nnfi,xxsi,yysi,korigin) !macro (2cm-20cm)
            nsp=2
            ivariant=3
            xxfi=10.
            nnfi=simacro(k)*0.008*0.25*factSou
            call StartNew(nsp,ivariant,xxfi,nnfi,xxsi,yysi,korigin) !macro (>20cm) bottle
            nsp=2
            ivariant=4
            xxfi=10.
            nnfi=simacro(k)*0.008*0.5*factSou
            call StartNew(nsp,ivariant,xxfi,nnfi,xxsi,yysi,korigin) !macro (>20cm) bag
            nsp=2
            ivariant=5
            xxfi=10.
            nnfi=simacro(k)*0.008*0.25*factSou
            call StartNew(nsp,ivariant,xxfi,nnfi,xxsi,yysi,korigin) !macro (>20cm) foam
        enddo
    enddo
1000 continue
    close(14)
    write(*,*)'TOTMACRO1-BEACHIN',totmacro1
    call totfish(1,iempty)
    write(*,*)'Sources added'

!    if(iempty.lt.50000)then
    call gathersiPlastic
!        write(*,*)'GATHER-COAST'
!    endif

    call totfish(1,iempty)

    if(iempty < 50000)then
        call gathersiPlastic
    endif

!---open NetCDF files
    CFILE1='../data/pom.ibmplasticNew3.nc'
    status=NF_CREATE(CFILE1(1:(INDEX(CFILE1,' '))-1),NF_SHARE,NCID1)!create dataset
    write(*,*)status,NCID1
    status = NF_REDEF(NCID1)
    status = NF_DEF_DIM(NCID1, 'nsi',nsi, nsi_id)
    write(*,*)status,nsi,nsi_id,nsi
    status = NF_REDEF(NCID1)
    status = NF_DEF_VAR(NCID1,'species',NF_INT,1,nsi_id,species_id)
!    status = NF_DEF_VAR(NCID1,'xfi',NF_FLOAT,1,nsi_id,xfi_id)
    status = NF_DEF_VAR(NCID1,'nfi',NF_FLOAT,1,nsi_id,nfi_id)
    status = NF_DEF_VAR(NCID1,'variant',NF_INT,1,nsi_id,variant_id)
    status = NF_DEF_VAR(NCID1,'xsi',NF_FLOAT,1,nsi_id,xsi_id)
    status = NF_DEF_VAR(NCID1,'ysi',NF_FLOAT,1,nsi_id,ysi_id)
    status = NF_DEF_VAR(NCID1,'ref',NF_INT,1,nsi_id,ref_id)
    status = NF_DEF_VAR(NCID1,'iarea',NF_INT,1,nsi_id,iarea_id)
    status = NF_DEF_VAR(NCID1,'fdep',NF_FLOAT,1,nsi_id,fdep_id)
    status = NF_DEF_VAR(NCID1,'rbt',NF_FLOAT,1,nsi_id,rbt_id)
    status = NF_DEF_VAR(NCID1,'fou',NF_FLOAT,1,nsi_id,fou_id)
    status = NF_DEF_VAR(NCID1,'dista',NF_FLOAT,1,nsi_id,dista_id)
    status = NF_DEF_VAR(NCID1,'icountdays',NF_INT,1,nsi_id,icountdays_id)
    status = NF_ENDDEF(ncid1, iret)
    write(*,*)CFILE1
    status = nf_put_var_int(ncid1,species_id,species)
!    status = nf_put_var_real(ncid1,xfi_id,xfi)
    status = nf_put_var_real(ncid1,nfi_id,nfi)
    status = nf_put_var_int(ncid1,variant_id,variant)
    status = nf_put_var_real(ncid1,xsi_id,xsi)
    status = nf_put_var_real(ncid1,ysi_id,ysi)
    status = nf_put_var_int(ncid1,ref_id,ref)
    status = nf_put_var_int(ncid1,iarea_id,iarea)
    status = nf_put_var_int(ncid1,icountdays_id,icountdays)
    status = nf_put_var_real(ncid1,fdep_id,fdep)
    status = nf_put_var_real(ncid1,rbt_id,rbt)
    status = nf_put_var_real(ncid1,fou_id,fou)
    status = nf_put_var_real(ncid1,dista_id,dista)
    status = NF_CLOSE (NCID1)

!    do k=1,nsi
!        if(species(k).eq.1..and.variant(k).gt.2..and.iarea(k).gt.1)then
!            write(*,*)'READIBM',species(k),variant(k),nfi(k),ref(k),iarea(k)
!        endif
!    enddo
    stop
end program






subroutine StartNew(nsp,ivariant,xxfi,nnfi,xxsi,yysi,korigin)
!! ??
    implicit none
    include 'ibmall.fcm'
    integer :: nnn,nn,n,iflagFill,nsp,ivariant,korigin
    real :: xxfi,nnfi,xxsi,yysi,xxsiNew,yysiNew

!---first fill empty S.I
    iflagFill=0
    do nn=1,nmax
        if(nempty(nn) /= 0)then
            nnn=nempty(nn)
            species(nnn)=nsp
            variant(nnn)=ivariant
            iflagFill=1
            nfi(nnn)=nnfi
            xfi(nnn)=xxfi
            ref(nnn)=77
            iarea(nnn)=korigin
            icountdays(nnn)=0
            nschoo(nnn)=0
            icountdays(nnn)=0
            dista(nnn)=0.
            if(nsp == 2 .AND. ivariant <= 4)then
                fou(nnn)=dens(ivariant,nsp)
            else
                fou(nnn)=0.
            endif
            fdep(nnn)=0.
            rbt(nnn)=rtime(ivariant,nsp)
            nempty(nn)=0
!            write(*,*)'NEW SI ON EMPTY',nnn
            goto 145
        endif
    enddo

145 continue
    if(iflagFill == 0)then
        write(*,*)'ERROR EMPTY'
    else
        call init_lagrSI(xxsi,yysi,xxsiNew, yysiNew)
        xsi(nnn)=xxsiNew
        ysi(nnn)=yysiNew
!        write(*,*)'OK NEW SI',xxsi,yysi,xxsiNew, yysiNew,ivariant
!        write(*,*)'OK NEW SI',nsp,ivariant,nnfi,nnn
    endif
    return
end Subroutine StartNew





subroutine StartNewCoast(nsp,ivariant,xxfi,nnfi,xxsi,yysi,korigin)
!! ??
    implicit none
    include 'ibmall.fcm'
    integer :: nnn,nn,n,iflagFill,nsp,ivariant,korigin
    real :: xxfi,nnfi,xxsi,yysi,xxsiNew,yysiNew

!---first fill empty S.I
    iflagFill=0
    do nn=1,nmax
        if(nempty(nn) /= 0)then
            nnn=nempty(nn)
            species(nnn)=nsp
            variant(nnn)=ivariant
            iflagFill=1
            nfi(nnn)=nnfi
            xfi(nnn)=xxfi
            ref(nnn)=99
            iarea(nnn)=korigin
            icountdays(nnn)=0
!            icountdays(nnn)=5
            fdep(nnn)=0.
            rbt(nnn)=rtime(ivariant,nsp)
            nempty(nn)=0
!            write(*,*)'NEW SI ON EMPTY',nnn
            goto 145
        endif
    enddo
145 continue
    if(iflagFill == 0)then
        write(*,*)'ERROR EMPTY'
    else
        xsi(nnn)=xxsi
        ysi(nnn)=yysi
    endif
    return
end Subroutine StartNewCoast








subroutine totfish(iwrite,icountempty)
!! ??
    include 'ibmall.fcm'
    integer :: ch,i,nn,iwres
    integer :: icountempty,iwrite
    real :: weira(nvariantsmax,nspecies)
    real :: countd(nvariantsmax,nspecies)
     
    do nsp=1,nspecies
        do i=1,nvariants(nsp)
            weivariant(i,nsp)=0.
            tbvariant(i,nsp)=0.
            tnvariant(i,nsp)=0.
            tsivariant(i,nsp)=0.
            countd(i,nsp)=0.
            tsivariantBea(i,nsp)=0.
        enddo
    enddo

!---Calculation of empty SIs,then fill with new eggs in ersem_fishGrad.F
    do n=1,nmax
        nempty(n)=0
    enddo
    nbeach=0
    icountempty=0
    do n=1,nsi
        if(variant(n) == 0)then
            icountempty=icountempty+1
            nempty(icountempty)=n
        else
            nsp=species(n)
            ivariant=variant(n)

            if(ref(n) /= -2)then
                tbvariant(ivariant,nsp)=tbvariant(ivariant,nsp)+nfi(n)*xfi(n)
                tnvariant(ivariant,nsp)=tnvariant(ivariant,nsp)+nfi(n)
                tsivariant(ivariant,nsp)=tsivariant(ivariant,nsp)+1
            endif
            if(ref(n) > 0) &
            tsivariantBea(ivariant,nsp)=tsivariantBea(ivariant,nsp)+1
            weivariant(ivariant,nsp)=weivariant(ivariant,nsp)+nfi(n)*xfi(n)
            countd(ivariant,nsp)=countd(ivariant,nsp)+ &
            icountdays(n)*nfi(n)
        endif
    enddo

    do n=1,nspecies
        do i=1,nvariants(n)
            if(tnvariant(i,n) > 0.)then
                weivariant(i,n)=weivariant(i,n)/tnvariant(i,n)
                countd(i,n)=countd(i,n)/tnvariant(i,n)
            else
                weivariant(i,n)=0.
                countd(i,n)=0.
            endif
        enddo
    enddo

    if(iwrite == 1)then
        write(*,*)'NSI=',nsi
        write(*,*)'EMPTY=',icountempty
        do n=1,nspecies
            write(*,*)'SPECIES',n
            adultbiom=0.
            do ivariant=1,nvariants(n)
                write(*,*)'TOTAL BIOMASS',ivariant,tbvariant(ivariant,n)*1.e-6
                write(*,*)'PARTICLES',ivariant,tnvariant(ivariant,n)
                write(*,*)'SIs',ivariant,tsivariant(ivariant,n),tsivariantBea(ivariant,n)
                write(*,*)'PARTICLE WEIGHT(mgr)',ivariant,weivariant(ivariant,n)
                write(*,*)'DAYS',ivariant,countd(ivariant,n)
            enddo
        enddo
    endif
    return
end subroutine totfish







subroutine init_lagrSI(xilonSI,yilatSI,xxsi, yysi)
!! Initialize lagrangian Super Individuals ??
    use ibm_common_subroutines
    include 'ibmall.fcm'
    include 'grid.h'
    include 'lagr.h'
    real :: xi,yi !position in cartesian coordinates (m)
    real :: xn,yn,zn
    real ::     pi,                g
    parameter ( pi = 3.1415926536, g = 9.81 )
!---Proceed with Initialization - Get Geographic coordinates
!   and Set Cartesian and Grid coordinates

!---Set CARTESIAN coordinates (meters)
    call Geo2Cart(xi, yi, alon(1,1)-(stepx/2.), &
    alat(1,1)-(stepy/2.), xilonSI,yilatSI, pi, dg)
!---position of each particle
    xn = xi
    yn = yi
    zn = 10.

    call FCoord(io, jo, alon(1,1)-(stepx/2.), &
    alat(1,1)-(stepy/2.), stepx, stepy, &
    xn, yn, pi, dg)

    iloop=0
    if(coast(io, jo) == 1.) goto 123

50 continue
    iloop=iloop+1
    r1 = rand(0)
    r2 = rand(0)

    xn = xi + r1 * 5*rin * cos(2. * pi * r2)
    yn = yi + r1 * 5*rin * sin(2. * pi * r2)
    zn = 10.

    call FCoord(io, jo, alon(1,1)-(stepx/2.), &
    alat(1,1)-(stepy/2.), stepx, stepy, &
    xn, yn, pi, dg)

!    write(*,*)'TEST',io, jo,yn,yi,r2,sin(2. * pi * r2),pi

    if(io < 1 .OR. io > im .OR. jo < 1 .OR. jo > jm) goto 50
    if(coast(io, jo) /= 1. .AND. iloop < 20) goto 50

123 continue
!---initialize ibm (i,j) and position
    call Cart2Geo(xxsi, yysi, alon(1,1)-(stepx/2.), &
    alat(1,1)-(stepy/2.), xn, yn, pi, dg)
    if(abs(xxsi-xilonSI) > 1.) &
    write(*,*)'RANDX',xi,xn,xi-xn,r1,r2,rin
    if(abs(yysi-yilatSI) > 1.) &
    write(*,*)'RANDY',yi,yn,yi-yn,r1,r2,rin
    return
end subroutine init_lagrSI



