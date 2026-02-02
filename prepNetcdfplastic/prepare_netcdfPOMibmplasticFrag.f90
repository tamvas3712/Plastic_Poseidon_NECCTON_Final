program prepare_netcdf_ibmPlastic
!!  This program reads INIT.DAT and writes netcdf plastic data
!! 
!! @details This is the main preparation script for the fragmentation-enabled plastic pollution simulation.
!! It initializes the Lagrangian particle tracking system with advanced fragmentation dynamics by:
!! - Reading the hydrodynamic grid and bathymetry from INIT.DAT
!! - Setting up the land-sea mask (FSM) and boundary conditions
!! - Creating initial particle locations across the domain
!! - Identifying coastal areas for beaching processes
!! - Initializing Super Individuals (SIs) with plastic properties including size tracking
!! - Calculating initial concentration fields
!! - Writing particle data to NetCDF format for the simulation
!!
!! The script handles both microplastics (species=1) and macroplastics (species=2)
!! with continuous size tracking (siz) and fragmentation indices (fragmt, fragind).
!! Particle properties include:
!! - Position (xsi, ysi): Geographic coordinates
!! - Size (xfi): Particle diameter in meters
!! - Continuous size (siz): Precise size for fragmentation tracking
!! - Number (nfi): Number of particles represented by each SI
!! - Variant: Plastic type and age classification (automatically adjusted based on size)
!! - Reference (ref): Source identification
!! - Area (iarea): Initial release area
!! - Fouling (fou): Biofouling state
!! - Distance (dista): Distance traveled
!! - Fragmentation (fragmt, fragind): Fragmentation state and history
!!
!! @note This version includes advanced fragmentation dynamics with continuous size tracking
!! @see prepare_netcdfPOMibmplastic.f90 for regular version without fragmentation
    use poseidon_common_subroutines
    use ibm_common_subroutines
    include "netcdf.inc"
    include 'grid.h'
    include 'sesame_params.h'
    include 'ibmallFrag.fcm'
          
    parameter  (ip=0)
    parameter  (nadd=2*ip+1)                        !add more particles in the same grid box (e.g ip=1->np=9)
    parameter  (iskip=1)                            !particles in every iskip grid boxes
!    parameter  (nareas=n_upper$g*nadd*nadd/iskip/iskip-2)  !number of Initial area locations
    parameter (unitArea10=9.6450272E+01)                   !km2
    parameter (unitArea20=unitArea10/4.)
!    real weiarea(nareas)                           ! distribution weight for initial areas
!    real xilon(nareas),yilat(nareas)                !initial locations
    real :: xilon(n_upper$g),yilat(n_upper$g)
    integer :: icoast(n_upper$g),ch
    parameter (nsi_local = 3000,nsou=3250)
    integer :: nsi_id,species_id,siz_id,nfi_id,variant_id,xsi_id,ysi_id,xfi_id, &
    ref_id,iarea_id,fdep_id,icountdays_id,rbt_id,fou_id,fragmt_id,fragind_id
    real :: countvariant(7,2)
    real :: concbiom(im,jm),conc(im,jm,nvariantsmax,nspecies),conc2d(im,jm)
    parameter (MINCHK=-900)
    integer :: NCID1
    character CFILE1*128
!---read INIT.DAT (grid+TSclim,Rmean,TS at boundaries)
     
    write(*,*)'in prepNetcdfplastic/prepare_netcdfPOMibmplastic.f90'

    open(50,FILE='../data/INITnew.DAT',FORM='UNFORMATTED')
    read(50) Z,ZZ,DZ,DZZ,ALON,ALAT,DX,DY,H
    close(50)
    do 30 J=1,JM
        do 30 I=1,IM
            FSM(I,J)=1.E0
            DUM(I,J)=1.E0
            DVM(I,J)=1.E0
            if(H(I,J) > 1.E0) goto 30
            FSM(I,J)=0.E0
            DUM(I,J)=0.E0
            DVM(I,J)=0.E0
    30 enddo
    do 35 J=1,JMM1
        do 35 I=1,IM
            if(FSM(I,J) == 0.E0 .AND. FSM(I,J+1) /= 0.E0) DVM(I,J+1)=0.E0
    35 enddo
    do 40 J=1,JM
        do 40 I=1,IMM1
            if(FSM(I,J) == 0.E0 .AND. FSM(I+1,J) /= 0.E0) DUM(I+1,J)=0.E0
    40 enddo
!    call PRXY('ALON',TIME,alon,im,1,jm,1,1.E-1)
!    call PRXY('ALAT',TIME,alat,im,1,jm,1,1.E-1)
!---set uniform SI's locations
    xstep=xres
    ystep=yres
    if(ip > 0)then
        xadd=xstep/(4*ip)
        yadd=ystep/(4*ip)
    else
        xadd=0.
        yadd=0.
    endif
    if(iskip > 1)then
        xskip=xstep*0.5*(iskip-1)
        yskip=ystep*0.5*(iskip-1)
    else
        xskip=0.
        yskip=0.
    endif
    xadd=0.
    yadd=0.
    xskip=0.
    yskip=0.
    iw = 0
    do j = 1, jm
        do i = 1, im
            if( fsm(i,j) > 0.)then
                if(mod(i-1,iskip) == 0. .AND. mod(j-1,iskip) == 0)then
                    do ii=-ip,ip
                        do jj=-ip,ip
                            iw = iw + 1
                            xilon(iw) = alon(i,j) +ii*xadd + xskip
                            yilat(iw) = alat(i,j) +jj*yadd + yskip
                    !        write(*,*)i,j,iw,xilon(iw),yilat(iw),xilon(1),yilat(1)
                        enddo
                    enddo
                endif
            endif
        enddo
    enddo
    nsea=iw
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
    ncoast=iw-nsea
!    nareas=ncoast+nsea
    nareas=nsea
    write(*,*)'NAREAS',nareas,nsea,ncoast
!    write(*,*)iw/25433
!    stop
    write(*,*)'initfish0',nareas,xilon(1),yilat(1)

    call initfish(nsi_local,nareas,init_nsi,icoast)
    write(*,*)'initfish',nareas,xilon(1),yilat(1)

    call init_lagr(xilon,yilat,icoast,nareas,nsea,init_nsi)
    write(*,*)'initlagr',nsi,nareas,xilon(1),yilat(1)
        
    do n=1,nsi
        ivariant=variant(n)
        nsp=species(n)
        if(ivariant > 0)then
            countvariant(ivariant,nsp)=countvariant(ivariant,nsp)+1
        endif
    enddo
    do nsp=1,2
        do ivariant=1,6
            write(*,*)'AGES',nsp,ivariant,countvariant(ivariant,nsp)
        enddo
    enddo
    xs=alon(2,1)-alon(1,1)
    ic=0
    do ch=1,nsi
        ivariant=variant(ch)
        nsp=species(ch)
        ii=nint((xsi(ch)-xleft-0.5*xs)/xs)+1
        jj=nint((ysi(ch)-ybot-0.5*xs)/xs)+1
!        if(variant(ch) == 1 .AND. species(ch) == 1)then
!            concbiom(ii,jj)=concbiom(ii,jj)+ &
!            nfi(ch)*xfi(ch)*1.e-6/unitArea10
!        endif
        if(species(ch) /= 0)then
            conc(ii,jj,ivariant,nsp)=conc(ii,jj,ivariant,nsp)+ &
            nfi(ch)/unitArea10
            if(nsp.eq.1.and.ivariant.eq.5)write(*,*)'NFI',nfi(ch)/unitArea10
        endif
    enddo

!    call PRXY('BIOM',TIME,concbiom,im,1,jm,1,1.E-4)

    open(12,file='testibm.bin',form='unformatted')
    do nsp=1,nspecies
        do ivariant=1,nvariants(nsp)
            do j=1,jm
                do i=1,im
                    if(conc(i,j,ivariant,nsp) == 0.)conc(i,j,ivariant,nsp)=-1.E+10
                    conc2d(i,j)=conc(i,j,ivariant,nsp)
                enddo
            enddo
            if(nsp == 2 .AND. ivariant == 4)then
               ! call PRXY('BIOM',TIME,conc2d,im,1,jm,1,1.E-0)
            endif
            write(12)(conc(i,1,ivariant,nsp),i=1,im*jm)
        enddo
    enddo
    close(12)

    nsi=nmax
    write(*,*)'NSI=',nsi
!    do n=1,1000
!        write(*,*)n,species(n),xsi(n),xfi(n),variant(n)
!    enddo
!---------------
    icount=0
    do k=1,nsi
        if(species(k).eq.1.and.variant(k).ge.3)then
             if(siz(k).lt.8.50e-4)then
                 variant(k)=3
             else
                 variant(k)=4
             endif
        endif
        if(ref(k) == 99)then
            icount=icount+1
            isi(k)=int((xsi(k)-xleft)/xres)+1
            jsi(k)=int((ysi(k)-ybot)/xres)+1
            if(fsm(isi(k),jsi(k)) == 1)write(*,*)'TEST-COAST', &
            k,xsi(k),ysi(k)
        endif
    enddo
    write(*,*)'REF99',icount

!    do k=1,nsi
!        variant(k)=0
!    enddo

!---open NetCDF files
!    CFILE1='../data/pom.ibmplastic0.nc'
    CFILE1='../data/pom.ibmplastic.nc'
    istatus=NF_CREATE(CFILE1(1:(INDEX(CFILE1,' '))-1),NF_SHARE,NCID1)!create dataset
    istatus = NF_DEF_DIM(NCID1, 'nsi',nsi, nsi_id)
    istatus = NF_REDEF(NCID1)
    istatus = NF_DEF_VAR(NCID1,'species',NF_INT,1,nsi_id,species_id)
    istatus = NF_DEF_VAR(NCID1,'siz',NF_FLOAT,1,nsi_id,siz_id)
    istatus = NF_DEF_VAR(NCID1,'xfi',NF_FLOAT,1,nsi_id,xfi_id)
    istatus = NF_DEF_VAR(NCID1,'nfi',NF_FLOAT,1,nsi_id,nfi_id)
    istatus = NF_DEF_VAR(NCID1,'variant',NF_INT,1,nsi_id,variant_id)
    istatus = NF_DEF_VAR(NCID1,'xsi',NF_FLOAT,1,nsi_id,xsi_id)
    istatus = NF_DEF_VAR(NCID1,'ysi',NF_FLOAT,1,nsi_id,ysi_id)
    istatus = NF_DEF_VAR(NCID1,'fdep',NF_FLOAT,1,nsi_id,fdep_id)
    istatus = NF_DEF_VAR(NCID1,'ref',NF_INT,1,nsi_id,ref_id)
    istatus = NF_DEF_VAR(NCID1,'iarea',NF_INT,1,nsi_id,iarea_id)
    istatus = NF_DEF_VAR(NCID1,'icountdays',NF_INT,1,nsi_id,icountdays_id)
    istatus = NF_DEF_VAR(NCID1,'dista',NF_FLOAT,1,nsi_id,dista_id)
    istatus = NF_DEF_VAR(NCID1,'fragmt',NF_FLOAT,1,nsi_id,fragmt_id)
    istatus = NF_DEF_VAR(NCID1,'rbt',NF_FLOAT,1,nsi_id,rbt_id)
    istatus = NF_DEF_VAR(NCID1,'fou',NF_FLOAT,1,nsi_id,fou_id)
    istatus = NF_DEF_VAR(NCID1,'fragind',NF_FLOAT,1,nsi_id,fragind_id)
    
    istatus = NF_ENDDEF(ncid1, iret)
   
    istatus = nf_put_var_int(ncid1,species_id,species)
    istatus = nf_put_var_real(ncid1,siz_id,siz)
    istatus = nf_put_var_real(ncid1,xfi_id,xfi)
    istatus = nf_put_var_real(ncid1,nfi_id,nfi)
    istatus = nf_put_var_int(ncid1,variant_id,variant)
    istatus = nf_put_var_real(ncid1,xsi_id,xsi)
    istatus = nf_put_var_real(ncid1,ysi_id,ysi)
    istatus = nf_put_var_real(ncid1,fdep_id,fdep)
    istatus = nf_put_var_int(ncid1,ref_id,ref)
    istatus = nf_put_var_int(ncid1,iarea_id,iarea)
    istatus = nf_put_var_int(ncid1,icountdays_id,icountdays)
    istatus = nf_put_var_real(ncid1,rbt_id,rbt)
    istatus = nf_put_var_real(ncid1,fou_id,fou)
    istatus = nf_put_var_real(ncid1,dista_id,dista)
    istatus = nf_put_var_real(ncid1,fragmt_id,fragmt)
    istatus = nf_put_var_real(ncid1,fragind_id,fragind)
    istatus = NF_CLOSE (NCID1)

    icount=0
    do n=1,nsi
        if(variant(n) == 1 .AND. species(n) == 1)then
            icount=icount+1
            write(*,*)'TESTINI',n,icount,ysi(n)
        endif
    enddo
    stop
end program








subroutine initfish(nsi_local,nareas,init_nsi,icoast)
!! Set initial Super Individual populations,
    use poseidon_common_subroutines
    use ibm_common_subroutines
    include 'ibmallFrag.fcm'
    integer :: ch,i,nar,nn
    integer :: icountempty
    real :: factor
    integer :: ipat,jpat,ii,init_nsi(nspecies),ic, &
    init_nsiall
    integer :: nsp
    integer :: icoast(nareas)
!---set initial SI polutations

    init_nsiall=0
    write(*,*)'Initialise particle, SPECIES='
    do nsp=1,nspecies
        init_nsi(nsp)=0
        write(*,*)'SPECIES=',nspecies,nvariants(1),nvariants(2)
        ic=0
        if(nsp == 1)then
            nvariants11=nvariants1
        else
            nvariants11=nvariants2
        endif
        do i=1,nvariants11
            write(*,*)'variant',i,nsiInit(i,nsp)*nareas
            init_nsi(nsp)=init_nsi(nsp)+nsiInit(i,nsp)*nareas
            init_nsiall=init_nsiall+nsiInit(i,nsp)*nareas
            if(nsiInit(i,nsp) > 0)then
                ic=ic+1
                icvariant(i,nsp)=ic
            endif
        enddo
        write(*,*)'NSIs',init_nsi(nsp)
    enddo
    write(*,*)'NSIs',init_nsiall

!    nsi=init_nsiall
    nsi=nmax
    do n=1,nsi
        variant(n)=0
    enddo
    icount=0
    do n=1,nsi
        if(variant(n) == 2)icount=icount+1
    enddo
    write(*,*)'TEST1',icount,nmax

!---Initialize particles of different variants
    iadd=0
    icount=0
    do nsp=1,nspecies
        write(*,*)'Species',nsp
        if(nsp == 1)then
            nvariants11=nvariants1
        else
            nvariants11=nvariants2
        endif
        do i=1,nvariants11
            nvariantloc=nvariants11
            write(*,*)'Variant',i,icvariant(i,nsp),nsiInit(i,nsp)
            do nn=1,nsiInit(i,nsp)*nareas
                ch=(nvariantloc*(nn-1)+icvariant(i,nsp)+iadd)*nskip !nsi1/nsi4+1
                variant(ch)=i
                species(ch)=nsp
                call random_number(r)
                fragmt(ch)=r*tFrag(i,nsp)*0.5
               ! fragmt(ch)=0

                if(fragmt(ch).gt.tFrag(i,nsp))write(*,*)'FRAG2',fragmt(ch)
                write(*,*)'FRAG',nsp,i,r,tFrag(i,nsp),fragmt(ch)
                fragind(ch)=0.
                siz(ch)=diam(i,nsp)
                if(nsp.eq.2)xfi(ch)=xfiInit(i,nsp)            !weight(gr)
                if(nsp.eq.1)xfi(ch)=4/3*3.14*(siz(ch))**3.*dens(i,1)*1000   !m=V*rho,V=4/3*R^3

                if(icoast(nn).eq.1)then
                    nfi(ch)=nfiInitCoast(i,nsp)*factorBiom(nsp)
                else 
                    nfi(ch)=nfiInit(i,nsp)*factorBiom(nsp)
                endif
                icountdays(ch)=0
                dista(ch)=0.
                if(variant(ch).le.3.and.species(ch).eq.2)then
                    fou(ch)=dens(i,nsp)
                else
                    fou(ch)=0.
                endif

!                write(*,*)'Variant',i,ch,real(xfi(ch)),real(nfi(ch))
                write(*,*)'Variant',i,ch,xfi(ch),nfi(ch)
                if(variant(ch) == 2)icount=icount+1
            enddo
        enddo
        iadd=iadd+init_nsi(nsp)
    enddo
    write(*,*)'TEST2',icount,nmax

    icount=0
    do n=1,nsi
        if(variant(n) == 2)icount=icount+1
    enddo
    write(*,*)'TEST3',icount,nmax

    do n=1,nmax
        nempty(n)=0
    enddo
    icountempty=0
    do n=1,nsi
        if(variant(n) == 0)then
            icountempty=icountempty+1
        endif
    enddo
    write(*,*)icountempty,nmax

    call totfish(1)
    return
end subroutine initfish

    





subroutine totfish(iwrite)
!! Calculate empty fish Super Individuals, then fill with eggs in ersem_fishGrad.F90 ??
    use poseidon_common_subroutines
    use ibm_common_subroutines
    include 'ibmallFrag.fcm'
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
!---Calculation of empty SIs,then fill with new eggs in ersem_fishGrad.F
    do n=1,nmax
        nempty(n)=0
    enddo
    icountempty=0
    do n=1,nsi
        if(variant(n) == 0)then
            icountempty=icountempty+1
            nempty(icountempty)=n
        else
            nsp=species(n)
            ivariant=variant(n)
            tbvariant(ivariant,nsp)=tbvariant(ivariant,nsp)+nfi(n)*xfiInit(ivariant,nsp)
            tnvariant(ivariant,nsp)=tnvariant(ivariant,nsp)+nfi(n)
            tsivariant(ivariant,nsp)=tsivariant(ivariant,nsp)+1
            weivariant(ivariant,nsp)=weivariant(ivariant,nsp)+nfi(n)*xfiInit(ivariant,nsp)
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
        do n=1,nspecies
            write(*,*)'SPECIES',n
            adultbiom=0.
            do ivariant=1,nvariants(n)
                write(*,*)'TOTAL BIOMASS',ivariant,tbvariant(ivariant,n)*1.e-6
                write(*,*)'PARTICLES',ivariant,tnvariant(ivariant,n)
                write(*,*)'SIs',ivariant,tsivariant(ivariant,n)
                write(*,*)'PARTICLE WEIGHT(mgr)',ivariant,weivariant(ivariant,n)
            enddo
        enddo
    endif
    return
end subroutine totfish

    





subroutine init_lagr(xilon,yilat,icoast,nareas,nsea,init_nsi)
!! Initialize lagrangian particles ??
    use poseidon_common_subroutines
    use ibm_common_subroutines
    include 'ibmallFrag.fcm'
    include 'grid.h'
    include 'lagr.h'
    real*4 :: ffsm
    common/FISHMASK/ffsm(im,jm)
    real :: xilon(nareas),yilat(nareas)
    integer :: icoast(nareas)
    real :: xi(nareas),yi(nareas) !position in cartesian coordinates (m)
    real :: xcg(nareas),ycg(nareas),vcg(nareas) !centre of gravity
!    real xn(nmax),yn(nmax),zn(nmax),rbt(nmax)
    real :: xn(nmax),yn(nmax),zn(nmax)
    real :: xxsi,yysi
    integer :: iwres,n1,n2,mb,nvariantloc
    integer :: init_nsi(nspecies)
    real ::        pi,                g
    parameter ( pi = 3.1415926536, g = 9.81 )
!---read FISH MASK
!    open(40,file='FMaskIBMadria10.bin',form='unformatted')
!    read(40)ffsm
!    close(40)
    do j=1,jm
        do i=1,im
            ffsm(i,j)=0.
            if(h(i,j) <= 200. .AND. h(i,j) > 1.)ffsm(i,j)=1.
        enddo
    enddo
    do k=1,nsi
        ref(k)=-9
    end do

    do ms=1,nareas

!---Proceed with Initialization - Get Geographic coordinates
!            and Set Cartesian and Grid coordinates

!---xilon(ms),yilat(ms) specified in ibm.f90
!        print *, 'Source=',ms
!        print *, 'Initial Geographic coordinates=', xilon(ms),yilat(ms)

!---Set CARTESIAN coordinates (meters)
        call Geo2Cart(xi(ms), yi(ms), alon(1,1)-(stepx/2.), &
            alat(1,1)-(stepy/2.), xilon(ms),yilat(ms), pi, dg)
!        write(*,*)ms,xilon(ms),yilat(ms),xi(ms),yi(ms)
    enddo   !end do ms=1,nareas

!---Proceed with intializations
! Before other initializations find different bc on land boxes
    call land_bc(lbc, h, im, jm, 1.)
!---assign retention time for coastal areas
    do j = 1, jm
        do i = 1, im
            rbc(i, j) = 0.
            if(h(i, j) <= 1.) rbc(i, j) = rtime(1,1)
        end do
    end do
    write(*,*)'OK2',nareas,xilon(1),yilat(1)
!---position of each particle
    iadd=0
    k=0
    do 5 nsp=1,nspecies
        write(*,*)'SPECIES',nsp
        do 10 ivariant=1,nvariants(nsp)
            write(*,*)'VARIANT',ivariant 
            nvariantloc=nvariants(nsp)
            do 20 ms=1,nsea
    !            write(*,*)'AREA',ms
                k=(nvariantloc*(ms-1)+icvariant(ivariant,nsp)+iadd)*nskip  !nsi1/nsi4+1
                write(*,*)'AREA',ms,nvariantloc,k
                if(variant(k) == 0)goto 122
    !            iarea(k)=ms
                iarea(k)=1
50 continue
                r1 = rand(0)
                r2 = rand(0)
                xn(k) = xi(ms)
                yn(k) = yi(ms)
!                xn(k) = xi(ms) + r1 * rin * cos(2. * pi * r2)
!                yn(k) = yi(ms) + r1 * rin * sin(2. * pi * r2)
                zn(k) = 10.
!                xn(k) = xi(ms)
!                yn(k) = yi(ms)
!                zn(k) = 10.
                xo(k) = xn(k)
                yo(k) = yn(k)
                zo(k) = zn(k)
                fdep(k)=0.
                call FCoord(io, jo, alon(1,1)-(stepx/2.), &
                    alat(1,1)-(stepy/2.), stepx, stepy, &
                    xo(k), yo(k), pi, dg)
                in = io
                jn = jo
    !            write(*,*)'IBM',k,xilon(ms),yilat(ms),io,jo,h(io, jo)
                if(h(io, jo) <= 1.) goto 50
                if(h(io, jo) > 1.) then
                    ref(k) = 0
                    rbt(k) = 0.
                else
                    call beaching(rbt(k), ref(k), in, jn, &
                    rbc, lbc, im, jm)
                end if
            !---initialize ibm (i,j) and position
                call Cart2Geo(xsi(k), ysi(k), alon(1,1)-(stepx/2.), &
                alat(1,1)-(stepy/2.), xn(k), yn(k), pi, dg)
            !    write(*,*)'XSI1',k,xsi(k),ysi(k),ysi(100390)
                call Geo2Cart(xn(k), yn(k), alon(1,1)-(stepx/2.), &
                alat(1,1)-(stepy/2.), xsi(k),ysi(k), pi, dg)
                write(*,*)'XSI',k,xsi(k),ysi(k)
            !---Initialization of the gravity centers
                xcg(ms)=0.
                ycg(ms)=0.
                vcg(ms)=0.
122 continue
20    continue     !ms=1,nareas / Position of each particle
                goto 10 
                do 25 ms=nsea+1,nareas
                    k=(nvariantloc*(ms-1)+icvariant(ivariant,nsp)+iadd)*nskip  !nsi1/nsi4+1
                    if(variant(k).eq.0)goto 124
                    iarea(k)=1

                    xn(k) = xi(ms)
                    yn(k) = yi(ms)
                    zn(k) = 10.

                    xo(k) = xn(k)
                    yo(k) = yn(k)
                    zo(k) = zn(k)

                    fdep(k)=0.

                    call FCoord (io, jo, alon(1,1)-(stepx/2.),alat(1,1)-(stepy/2.), stepx, stepy, &
                                 xo(k), yo(k), pi, dg)

                    ref(k) = 99
                    rbt(k) = rtime(ivariant,nsp)

!initialize ibm (i,j) and position
                   call Cart2Geo (xsi(k), ysi(k), alon(1,1)-(stepx/2.),alat(1,1)-(stepy/2.), xn(k), yn(k), pi, dg)

                   call Geo2Cart (xn(k), yn(k), alon(1,1)-(stepx/2.),alat(1,1)-(stepy/2.), xsi(k),ysi(k), pi, dg)

                   if(fsm(io, jo).eq.1)write(*,*)'XSI1',k,xsi(k),ysi(k),io,jo

            !    Initialization of the gravity centers
                   xcg(ms)=0.
                   ycg(ms)=0.
                   vcg(ms)=0.
124   continue

25     continue

10     continue
                  iadd=iadd+init_nsi(nsp)

5     continue
             return

123   continue

        return
end subroutine init_lagr


