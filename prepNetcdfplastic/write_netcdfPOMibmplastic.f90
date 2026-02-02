program write_netcdf_ibmPlastic
!! This program reads INIT.DAT and writes netcdf ibm plastic data
!! 
!! @details This script handles the output generation and data export for the plastic pollution simulation.
!! It processes simulation results and creates output files by:
!! - Reading the hydrodynamic grid from INIT.DAT
!! - Loading particle data from the simulation NetCDF file
!! - Processing particle properties and positions
!! - Creating time-stamped output files (FISHyyyymmdd.18UTC format)
!! - Writing particle data in binary format for analysis
!! - Handling boundary conditions for nested model configurations
!! - Exporting particle trajectories and properties
!!
!! The script processes all Super Individuals (SIs) and exports their properties:
!! - Species: Plastic type (1=microplastics, 2=macroplastics)
!! - Size (xfi): Particle diameter in meters
!! - Number (nfi): Number of particles represented
!! - Variant: Plastic type and age classification
!! - Position (xsi, ysi): Geographic coordinates
!! - Reference (ref): Source identification
!! - Deposition (fdep): Vertical position/depth
!! - Age (icountdays): Days since release
!! - Fouling (fou): Biofouling state
!! - Distance (dista): Total distance traveled
!!
!! @note Output files are used for post-processing analysis and visualization
!! @see prepare_netcdfPOMibmplastic.f90 for input preparation
    use poseidon_common_subroutines,only:findtime0
    include "netcdf.inc"
    include 'grid.h'
    include 'ibmall.fcm'
    include 'coarse.h'

    parameter (nsi_local = 3000,nsou=3250)
    integer :: ch
    integer :: nsi_id,species_id,xfi_id,nfi_id,variant_id,xsi_id,ysi_id, &
    iarea_id,ref_id,fdep_id,icountdays_id,fou_id,dista_id
    COMMON/NEST_INDICES1/IISTART(NESTS),IIEND(NESTS), &
    IISTARTU(NESTS),IIENDU(NESTS)
    COMMON/NEST_INDICES2/JJSTART(NESTS),JJEND(NESTS), &
    JJSTARTV(NESTS),JJENDV(NESTS)
    COMMON/NEST_INDICES3/IIWEST(NESTS),IIWESTU(NESTS), &
    IIEAST(NESTS),IIEASTU(NESTS)
    COMMON/NEST_INDICES4/JJSOUTH(NESTS),JJSOUTHV(NESTS), &
    JJNORTH(NESTS),JJNORTHV(NESTS)
    integer :: species_s(nmax),variant_s(nmax),ref_s(nmax), &
    iarea_s(nmax),icountdays_s(nmax)
    integer :: species_n(nmax),variant_n(nmax),ref_n(nmax), &
    iarea_n(nmax),icountdays_n(nmax)
    integer :: species_e(nmax),variant_e(nmax),ref_e(nmax), &
    iarea_e(nmax),icountdays_e(nmax)
    integer :: species_w(nmax),variant_w(nmax),ref_w(nmax), &
    iarea_w(nmax),icountdays_w(nmax)
    real :: xfi_s(nmax),nfi_s(nmax),xsi_s(nmax),ysi_s(nmax),fdep_s(nmax)
    real :: xfi_n(nmax),nfi_n(nmax),xsi_n(nmax),ysi_n(nmax),fdep_n(nmax)
    real :: xfi_e(nmax),nfi_e(nmax),xsi_e(nmax),ysi_e(nmax),fdep_e(nmax)
    real :: xfi_w(nmax),nfi_w(nmax),xsi_w(nmax),ysi_w(nmax),fdep_w(nmax)
    real :: fou_s(nmax),fou_n(nmax),fou_w(nmax),fou_e(nmax)
    PARAMETER (MINCHK=-900)
    integer :: NCID1,NCID,status
    CHARACTER CFILE1*128,indf1*2,indf2*2,indf3*2,indf4*2,filename*20

    write(*,*)'in prepNetcdfplastic/write_netcdfPOMibmplastic.f90'

!--read INIT.DAT (grid+TSclim,Rmean,TS at boundaries)
    OPEN(50,FILE='../data/INITnew.DAT',FORM='UNFORMATTED')
    READ(50) Z,ZZ,DZ,DZZ,ALON,ALAT,DX,DY,H
    CLOSE(50)

    nsi=nmax
    write(*,*)'NSI=',nsi
      
    status = NF_OPEN('../in/pom.ibmplastic.nc',0, ncid)

    write(*,*)'OK',filename,ncid
! get variables
    status=nf_inq_varid(ncid,'species',species_id)
    status=nf_inq_varid(ncid,'xfi',xfi_id)
    status=nf_inq_varid(ncid,'nfi',nfi_id)
    status=nf_inq_varid(ncid,'variant',variant_id)
    status=nf_inq_varid(ncid,'xsi',xsi_id)
    status=nf_inq_varid(ncid,'ysi',ysi_id)
    status=nf_inq_varid(ncid,'ref',ref_id)
    status=nf_inq_varid(ncid,'iarea',iarea_id)
    status=nf_inq_varid(ncid,'icountdays',icountdays_id)
    status=nf_inq_varid(ncid,'fdep',fdep_id)
    status=nf_inq_varid(ncid,'fou',fou_id)
    status=nf_inq_varid(ncid,'dista',dista_id)
    status=nf_get_var_int(ncid,species_id,species)
    status=nf_get_var_int(ncid,variant_id,variant)
    status=nf_get_var_int(ncid,iarea_id,iarea)
    status=nf_get_var_int(ncid,ref_id,ref)
    status=nf_get_var_int(ncid,icountdays_id,icountdays)
    status=nf_get_var_real(ncid,xfi_id,xfi)
    status=nf_get_var_real(ncid,nfi_id,nfi)
    status=nf_get_var_real(ncid,xsi_id,xsi)
    status=nf_get_var_real(ncid,ysi_id,ysi)
    status=nf_get_var_real(ncid,fdep_id,fdep)
    status=nf_get_var_real(ncid,fou_id,fou)
    status=nf_get_var_real(ncid,dista_id,dista)
    status = NF_CLOSE (NCID)

    call totfish(1)

!--write binary file
    read(*,110) iday2,imo2,iyr2
    write(*,*)iday2,imo2,iyr2
    110 format(1X,i2,1X,i2,1X,i2)

    iyr=iyr2
    if(iyr2 <= 50)then
        iyr=iyr+2000
    else
        iyr=iyr+1900
    endif

    year=float(iyr)
    IHOUR = 18
    call findtime0(time0,year,ihour,iday2,imo2,iyr)

    write(indf1,'(i2.2)')iday2
    write(indf2,'(i2.2)')imo2
    write(indf3,'(i2.2)')iyr2
!   write(*,*)'XFI',(xfi(ch),ch=1,100)

    open(99,file='FISH'//indf3//indf2//indf1//'.18UTC',form='unformatted')
!    write(99)nsi
!    write(99)(species(n),n=1,nsi)
!    write(99)(xfi(n),n=1,nsi)
!    write(99)(nfi(n),n=1,nsi)
!    write(99)(variant(n),n=1,nsi)
!    write(99)(xsi(n),n=1,nsi)
!    write(99)(ysi(n),n=1,nsi)
!    write(99)(ref(n),n=1,nsi)
!    write(99)(iarea(n),n=1,nsi)
!    write(99)(fdep(n),n=1,nsi)
!    write(99)(icountdays(n),n=1,nsi)
!    write(99)(fou(n),n=1,nsi)
!    write(99)(dista(n),n=1,nsi)
    do n=1,nsi
        if(variant(n) > 0)then
            write(99)n
            write(99)species(n),xfi(n),nfi(n),variant(n),xsi(n),ysi(n),ref(n),fdep(n), &
            icountdays(n),fou(n),dista(n)
        endif
    enddo
    close(99)

!---write SIs at boundaries for nested models
    goto 123
    write(*,*)'BOUND-SI'
    do NS = 1,NESTS
        call FIND_INDICES_COARSE(NS)
        write(indf4,'(i2.2)')NS
!       open(156,file='boundary'//indf4)
!       read(156,*)IISTART(NS),IIEND(NS),JJSTART(NS),JJEND(NS)
!       close(156)
        write(*,*)'NEST-SI',IISTART(NS),IIEND(NS),JJSTART(NS),JJEND(NS)
        nsi_s=0
        nsi_n=0
        nsi_e=0
        nsi_w=0
        do ch=1,nsi
            ii=nint((xsi(ch)-xleft-0.5*xres)/xres)+1
            jj=nint((ysi(ch)-ybot-0.5*xres)/xres)+1
            if(SOUTHBOUND_F(NS) == .TRUE. .AND. &
            jj == JJSTART(NS) .AND. ii >= IISTART(NS) .AND. &
            ii <= IIEND(NS))then
                nsi_s=nsi_s+1
                write(*,*)'SOUTH-SI',nsi_s,ii,jj
                species_s(nsi_s)=species(ch)
                variant_s(nsi_s)=variant(ch)
                xsi_s(nsi_s)=xsi(ch)
                ysi_s(nsi_s)=ysi(ch)
                xfi_s(nsi_s)=xfi(ch)
                nfi_s(nsi_s)=nfi(ch)
                iarea_s(nsi_s)=iarea(ch)
                fdep_s(nsi_s)=fdep(ch)
                fou_s(nsi_s)=fou(ch)
                ref_s(nsi_s)=ref(ch)
                icountdays_s(nsi_s)=icountdays(ch)
            endif

            if(NORTHBOUND_F(NS) == .TRUE. .AND. &
            jj == JJEND(NS) .AND. ii >= IISTART(NS) .AND. &
            ii <= IIEND(NS))then
                nsi_n=nsi_n+1
                write(*,*)'NORTH-SI',nsi_n,ii,jj
                species_n(nsi_n)=species(ch)
                variant_n(nsi_n)=variant(ch)
                xsi_n(nsi_n)=xsi(ch)
                ysi_n(nsi_n)=ysi(ch)
                xfi_n(nsi_n)=xfi(ch)
                nfi_n(nsi_n)=nfi(ch)
                iarea_n(nsi_n)=iarea(ch)
                fdep_n(nsi_n)=fdep(ch)
                fou_n(nsi_n)=fou(ch)
                ref_n(nsi_n)=ref(ch)
                icountdays_n(nsi_n)=icountdays(ch)
            endif

            if(WESTBOUND_F(NS) == .TRUE. .AND. &
            ii == IISTART(NS) .AND. jj >= JJSTART(NS) .AND. &
            jj <= JJEND(NS))then
                nsi_w=nsi_w+1
                write(*,*)'WEST-SI',nsi_w,ii,jj
                species_w(nsi_w)=species(ch)
                variant_w(nsi_w)=variant(ch)
                xsi_w(nsi_w)=xsi(ch)
                ysi_w(nsi_w)=ysi(ch)
                xfi_w(nsi_w)=xfi(ch)
                nfi_w(nsi_w)=nfi(ch)
                iarea_w(nsi_w)=iarea(ch)
                fdep_w(nsi_w)=fdep(ch)
                fou_w(nsi_w)=fou(ch)
                ref_w(nsi_w)=ref(ch)
                icountdays_w(nsi_w)=icountdays(ch)
            endif

            if(EASTBOUND_F(NS) == .TRUE. .AND. &
            ii == IIEND(NS) .AND. jj >= JJSTART(NS) .AND. &
            jj <= JJEND(NS))then

                nsi_e=nsi_e+1
                write(*,*)'EAST-SI',nsi_e,ii,jj
                species_e(nsi_e)=species(ch)
                variant_e(nsi_e)=variant(ch)
                xsi_e(nsi_e)=xsi(ch)
                ysi_e(nsi_e)=ysi(ch)
                xfi_e(nsi_e)=xfi(ch)
                nfi_e(nsi_e)=nfi(ch)
                iarea_e(nsi_e)=iarea(ch)
                fdep_e(nsi_e)=fdep(ch)
                fou_e(nsi_e)=fou(ch)
                ref_e(nsi_e)=ref(ch)
                icountdays_e(nsi_e)=icountdays(ch)
            endif
        enddo
        open(99,file='boundarySIs'//indf4,form='unformatted')
              
        if(SOUTHBOUND_F(NS) == .TRUE. )then
            write(99)nsi_s
            write(99)(species_s(n),n=1,nsi_s)
        !    write(99)(xfi_s(n),n=1,nsi_s)
            write(99)(nfi_s(n),n=1,nsi_s)
            write(99)(variant_s(n),n=1,nsi_s)
            write(99)(xsi_s(n),n=1,nsi_s)
            write(99)(ysi_s(n),n=1,nsi_s)
            write(99)(ref_s(n),n=1,nsi_s)
        !    write(99)(iarea_s(n),n=1,nsi_s)
            write(99)(fdep_s(n),n=1,nsi_s)
            write(99)(icountdays_s(n),n=1,nsi_s)
            write(99)(fou_s(n),n=1,nsi_s)
        endif
        if(NORTHBOUND_F(NS) == .TRUE. )then
            write(99)nsi_n
            write(99)(species_n(n),n=1,nsi_n)
        !    write(99)(xfi_n(n),n=1,nsi_n)
            write(99)(nfi_n(n),n=1,nsi_n)
            write(99)(variant_n(n),n=1,nsi_n)
            write(99)(xsi_n(n),n=1,nsi_n)
            write(99)(ysi_n(n),n=1,nsi_n)
            write(99)(ref_n(n),n=1,nsi_n)
        !    write(99)(iarea_n(n),n=1,nsi_n)
            write(99)(fdep_n(n),n=1,nsi_n)
            write(99)(icountdays_n(n),n=1,nsi_n)
            write(99)(fou_n(n),n=1,nsi_n)
        endif
        if(WESTBOUND_F(NS) == .TRUE. )then
            write(99)nsi_w
            write(99)(species_w(n),n=1,nsi_w)
        !    write(99)(xfi_w(n),n=1,nsi_w)
            write(99)(nfi_w(n),n=1,nsi_w)
            write(99)(variant_w(n),n=1,nsi_w)
            write(99)(xsi_w(n),n=1,nsi_w)
            write(99)(ysi_w(n),n=1,nsi_w)
            write(99)(ref_w(n),n=1,nsi_w)
        !      write(99)(iarea_w(n),n=1,nsi_w)
            write(99)(fdep_w(n),n=1,nsi_w)
            write(99)(icountdays_w(n),n=1,nsi_w)
            write(99)(fou_w(n),n=1,nsi_w)
        endif
        if(EASTBOUND_F(NS) == .TRUE. )then
            write(99)nsi_e
            write(99)(species_e(n),n=1,nsi_e)
        !    write(99)(xfi_e(n),n=1,nsi_e)
            write(99)(nfi_e(n),n=1,nsi_e)
            write(99)(variant_e(n),n=1,nsi_e)
            write(99)(xsi_e(n),n=1,nsi_e)
            write(99)(ysi_e(n),n=1,nsi_e)
            write(99)(ref_e(n),n=1,nsi_e)
        !    write(99)(iarea_e(n),n=1,nsi_e)
            write(99)(fdep_e(n),n=1,nsi_e)
            write(99)(icountdays_e(n),n=1,nsi_e)
            write(99)(fou_e(n),n=1,nsi_e)
        endif
        close(99)
    enddo
123 continue
end program      







subroutine totfish(iwrite)
!! ??
    include 'ibmall.fcm'
    integer :: ch,i,nn,iwres
    integer :: icountempty,iwrite
    real :: weira(nvariantsmax,nspecies)

    do nsp=1,nspecies
        do i=1,nvariants(nsp)
            weivariant(i,nsp)=0.
            tbvariant(i,nsp)=0.
            tnvariant(i,nsp)=0.
            tsivariant(i,nsp)=0.
        enddo
    enddo

! Calculation of empty SIs,then fill with new eggs in ersem_fishGrad.F
    do n=1,nmax
        nempty(n)=0
    enddo
    icountempty=0
    icountsource=0
    icountback=0
    icountbea=0
    icountbot=0
    totbiom1=0.
    totbiom2=0.
    totbiom1bea=0.
    totbiom2bea=0.

    do n=1,nsi
        if(variant(n) == 0)then
            icountempty=icountempty+1
            nempty(icountempty)=n
        else
            if(iarea(n) > 1)icountsource=icountsource+1
            if(iarea(n) == 1)icountback=icountback+1
            if(ref(n) == 77)icountbea=icountbea+1
            if(ref(n) == -1)icountbot=icountbot+1
            nsp=species(n)
            ivariant=variant(n)
            tbvariant(ivariant,nsp)=tbvariant(ivariant,nsp)+ &
            nfi(n)*xfiInit(ivariant,nsp)
            if(nsp == 1)totbiom1=totbiom1+nfi(n)*xfiInit(ivariant,nsp)
            if(nsp == 2)totbiom2=totbiom2+nfi(n)*xfiInit(ivariant,nsp)
            if(nsp == 1 .AND. ref(n) == 77)totbiom1bea=totbiom1bea+ &
            nfi(n)*xfiInit(ivariant,nsp)
            if(nsp == 2 .AND. ref(n) == 77)totbiom2bea=totbiom2bea+ &
            nfi(n)*xfiInit(ivariant,nsp)
            tnvariant(ivariant,nsp)=tnvariant(ivariant,nsp)+nfi(n)
            tsivariant(ivariant,nsp)=tsivariant(ivariant,nsp)+1
            weivariant(ivariant,nsp)=weivariant(ivariant,nsp)+ &
            nfi(n)*xfiInit(ivariant,nsp)
        endif
    enddo

    do n=1,nspecies
        do i=1,nvariants(n)
            if(tnvariant(i,n) > 0.)then
                weivariant(i,n)=weivariant(i,n)/tnvariant(i,n)
            else
                weivariant(i,n)=0.
            endif
        enddo
    enddo

    if(iwrite == 1)then
        write(*,*)'NSI=',nsi
        write(*,*)'EMPTY=',icountempty
        write(*,*)'SIs Source',icountsource
        write(*,*)'SIs Background',icountback
        write(*,*)'SIs Beach',icountbea
        write(*,*)'SIs BOTTOM',icountbot
        do n=1,nspecies
            write(*,*)'SPECIES',n
            adultbiom=0.
            do ivariant=1,nvariants(n)
                write(*,*)'BIOMASS',ivariant,tbvariant(ivariant,n)*1.e-6
                write(*,*)'PARTICLES',ivariant,tnvariant(ivariant,n)
                write(*,*)'SIs',ivariant,tsivariant(ivariant,n)
!                write(*,*)'PARTICLE WEIGHT(mgr)',ivariant,weivariant(ivariant,n)
            enddo
        enddo
    endif
    write(*,*)'BIOMASS MICROSEA/BEACH',totbiom1*1.e-6, &
    totbiom1bea*1.e-6
    write(*,*)'BIOMASS MACRO SEA/BEACH',totbiom2*1.e-6, &
    totbiom2bea*1.e-6
    return
end subroutine totfish





subroutine FIND_INDICES_COARSE(NS)
!! ??
    include 'coarse.h'
    include 'grid.h'
    COMMON/NEST_INDICES1/IISTART(NESTS),IIEND(NESTS), &
    IISTARTU(NESTS),IIENDU(NESTS)
    COMMON/NEST_INDICES2/JJSTART(NESTS),JJEND(NESTS), &
    JJSTARTV(NESTS),JJENDV(NESTS)
    COMMON/NEST_INDICES3/IIWEST(NESTS),IIWESTU(NESTS), &
    IIEAST(NESTS),IIEASTU(NESTS)
    COMMON/NEST_INDICES4/JJSOUTH(NESTS),JJSOUTHV(NESTS), &
    JJNORTH(NESTS),JJNORTHV(NESTS)


    RESX = ALON(2,1) - ALON(1,1)
    RESY = ALAT(1,2) - ALAT(1,1)
!---SOUTH - NORTH BOUNDARIES INDEXES
!---SOUTH
!---V - VELOCITY AT SOUTH: JSOUTHV   ISTART-->IEND
!---U - VELOCITY AT SOUTH: JSOUTH    ISTARTU --> IENDU
!---T,S AT SOUTH: JSOUTH    ISTART --> IEND
    JJSOUTHV(NS) = &
    (LAT_SOUTH_F(NS) +2./RESY_F(NS)- ALAT(1,1)+RESY/2.)/RESY + 1
    JJSOUTH(NS) = (LAT_SOUTH_F(NS) - ALAT(1,1))/RESY + 1
    IISTARTU(NS) = &
    (LON_WEST_F(NS) -2./RESX_F(NS)-ALON(1,1)+RESX/2.)/RESX + 1
    IIENDU(NS) = &
    (LON_EAST_F(NS) -2./RESX_F(NS)-ALON(1,1)+RESX/2.)/RESX + 1

!---NORTH
!---V - VELOCITY AT NORTH: JNORTHV ISTART-->IEND
!---U - VELOCITY AT NORTH: JNORTH ISTARTU-->IENDU
!---T,S AT NORTH: JNORTH    ISTART --> IEND
    JJNORTHV(NS) = &
    (LAT_NORTH_F(NS) -2./RESY_F(NS)- ALAT(1,1)+RESY/2.)/RESY + 1
    JJNORTH(NS) = (LAT_NORTH_F(NS) - ALAT(1,1))/RESY + 1
    IISTART(NS) = (LON_WEST_F(NS) - ALON(1,1))/RESX + 1
    IIEND(NS) = (LON_EAST_F(NS) - ALON(1,1))/RESX + 1

!---WEST - EAST BOUNDARIES INDEXES
!---WEST
!---U - VELOCITY AT WEST: IWESTU  JSTART-->JEND
!---V - VELOCITY AT WEST: IWEST JSTARTV --->JENDV
!---T,S AT WEST: IWEST JSTART--->JEND
    IIWESTU(NS) = &
    (LON_WEST_F(NS)+2./RESX_F(NS) - ALON(1,1)+RESX/2.)/RESX + 1
    IIWEST(NS) = (LON_WEST_F(NS) - ALON(1,1))/RESX + 1

!---EAST
!---U - VELOCITY AT EAST: IEASTU  JSTART-->JEND
!---V - VELOCITY AT EAST: IEAST JSTARTV --->JENDV
!---T,S AT EAST: IEAST JSTART--->JEND
    IIEASTU(NS) = &
    (LON_EAST_F(NS)-2./RESX_F(NS) - ALON(1,1)+RESX/2.)/RESX + 1
    IIEAST(NS) = (LON_EAST_F(NS) - ALON(1,1))/RESX + 1
    JJSTARTV(NS) = &
    (LAT_SOUTH_F(NS)-2./RESY_F(NS)-ALAT(1,1)+RESY/2.)/RESY + 1
    JJENDV(NS) = &
    (LAT_NORTH_F(NS)-2./RESY_F(NS)-ALAT(1,1)+RESY/2.)/RESY + 1
    JJSTART(NS) = (LAT_SOUTH_F(NS)-ALAT(1,1))/RESY + 1
    JJEND(NS) = (LAT_NORTH_F(NS)-ALAT(1,1))/RESY + 1
   return

end subroutine FIND_INDICES_COARSE


