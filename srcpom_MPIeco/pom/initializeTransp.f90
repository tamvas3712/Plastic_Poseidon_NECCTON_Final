! initialize.f

! initialize POM: define constant, read initial values, grid and initial
! conditions

! ______________________________________________________________________
    subroutine initialize
! initialize POM
    implicit none
    include 'pom.h'
    integer :: i,j,k,iyr_n,ihour
    real ::    year               !KTSIARAS

! initialize the MPI execution environment and create communicator for
! nternal POM communications
    call initialize_mpi

! distribute the model domain across processors
    call distribute_mpi

! read input values and define constants
    call read_input

! initialize arrays for safety (may be overwritten)
    call initialize_arrays

! read in grid data
    call read_grid

    CALL PRXY('TOPO',TIME,h(1,1),IM,1,JM,1,1.E0)

! read initial and lateral boundary conditions
!      call initial_conditions
    call tsclim
    call read_hydrobc_pnetcdf  !KTSIARAS

! update initial conditions and set the remaining conditions
    call update_initial

! calculate the bottom friction coefficient
    call bottom_friction

! read restart data from a previous run
    if(nread_rst /= 0) call read_restart_pnetcdf

!--read time from current date KTSIARAS----------------------
    open(15,file='dir1')
    read(15,'(i2.2,i2.2,i2.2)') iday,imon,iyr
    close(15)

    if(iyr <= 50)then
        iyr=iyr+2000
    else
        iyr=iyr+1900
    endif

    year=float(iyr)
    IHOUR = 18
    call findtime0(time0,year,ihour,iday,imon,iyr)
    TIME = TIME0
    write(*,*)'TEST-TIME',time0,iday,imon,iyr
! initialize ecology / KTSIARAS
#ifdef ERSEM
    call iecology
    write(*,*)'OK iecology'
#endif

!------------------------------------------------------------
! check for errors
    call sum0d_mpi(error_status,master_task)
    call bcast0d_mpi(error_status,master_task)
    if(error_status /= 0) then
        if(my_task == master_task) write(*,'(/a)') &
        'POM terminated with error'
        call finalize_mpi
        stop
    end if

! write grid and initial conditions
    if(netcdf_file /= 'nonetcdf') call write_output_pnetcdf
#ifdef ERSEM
    call write_ecologyrestart_pnetcdf
#endif

    if(my_task == master_task) write(*,'(/a)') 'End of initialization'

    return
    end subroutine initialize

! ______________________________________________________________________
    subroutine read_input
! read input values and defines constants
    implicit none
    include 'pom.h'
    namelist/pom_nml/ title,netcdf_file,mode,nadv,nitera,sw,npg,dte, &
    isplit,time_start,nread_rst,read_rst_file, &
    write_rst,write_rst_file,days,prtd1,prtd2, &
    swtch

! read input namelist
    open(73,file='pom.nml',status='old')
    read(73,nml=pom_nml)
    close(73)

! Input of filenames and constants

! Logical for inertial ramp (.true. if inertial ramp to be applied
! to wind stress and baroclinic forcing, otherwise .false.)
    lramp=.false.

! Reference density (recommended values: 1025 for seawater,
! 1000 for freswater; S.I. units):
    rhoref=1025.e0

! Temperature bias (deg. C)
    tbias=10.e0

! Salinity bias
    sbias=35.e0

! gravity constant (S.I. units)
    grav=9.806e0

! von Karman's constant
    kappa=0.4e0

! Bottom roughness (metres)
    z0b=.01e0

! Minimum bottom friction coeff.
    cbcmin=.0025e0

! Maximum bottom friction coeff.
!      cbcmax=1.e0
    cbcmax=0.1e0 !KTSIARAS

! Smagorinsky diffusivity coeff.
    horcon=0.1e0

! Inverse horizontal turbulent Prandtl number (ah/am; dimensionless):
! NOTE that tprni=0.e0 yields zero horizontal diffusivity!
!      tprni=.1e0
    tprni=1.e0 !KTSIARAS

! Background viscosity used in subroutines profq, proft, profu and
! profv (S.I. units):
    umol=1.e-6

! Maximum magnitude of vaf (used in check that essentially tests
! for CFL violation):
    vmaxl=100.e0

! Maximum allowable value of:
!   <difference of depths>/<sum of depths>
! for two adjacent cells (dimensionless). This is used in subroutine
! slpmax. If >= 1, then slpmax is not applied:
    slmax=2.e0

! Water type, used in subroutine proft.
!    ntp    Jerlov water type
!     1            i
!     2            ia
!     3            ib
!     4            ii
!     5            iii
    ntp=2

! Surface temperature boundary condition, used in subroutine proft:
!    nbct   prescribed    prescribed   short wave
!           temperature      flux      penetration
!     1        no           yes           no
!     2        no           yes           yes
!     3        yes          no            no
!     4        yes          no            yes
    nbct=1

! Surface salinity boundary condition, used in subroutine proft:
!    nbcs   prescribed    prescribed
!            salinity      flux
!     1        no           yes
!     3        yes          no
! NOTE that only 1 and 3 are allowed for salinity.
    nbcs=1

! Step interval during which external (2-D) mode advective terms are
! not updated (dimensionless):
    ispadv=1

! Constant in temporal filter used to prevent solution splitting
! (dimensionless):
    smoth=0.10e0

! Weight used for surface slope term in external (2-D) dynamic
! equation (a value of alpha = 0.e0 is perfectly acceptable, but the
! value, alpha=.225e0 permits a longer time step):
!     alpha=0.e0
    alpha=.225e0
! Initial value of aam:
    aam_init=0.e0

! End of input of constants

! calculate some constants
    small=1.e-9           ! Small value
    pi=atan(1.e0)*4.e0    ! PI

    dti=dte*float(isplit)
    dte2=dte*2
    dti2=dti*2

    iend=max0(nint(days*24.e0*3600.e0/dti),2)
    iprint=nint(prtd1*24.e0*3600.e0/dti)
    iswtch=nint(swtch*24.e0*3600.e0/dti)
    irestart=nint(write_rst*24.e0*3600.e0/dti)

    ispi=1.e0/float(isplit)
    isp2i=1.e0/(2.e0*float(isplit))

! initialise time
    time0=0.e0
    time=0.e0

! print initial summary
    if(my_task == master_task) then
        write(6,'(/'' title      = '',a40)') title
        write(6,'(/'' mode       = '',i10)') mode
        write(6,'('' nadv       = '',i10)') nadv
        write(6,'('' nitera     = '',i10)') nitera
        write(6,'('' sw         = '',f10.4)') sw
        write(6,'('' nread_rst  = '',i10)') nread_rst
        write(6,'('' write_rst  = '',f10.4)') write_rst
        write(6,'('' irestart   = '',i10)') irestart
        write(6,'('' dte        = '',f10.2)') dte
        write(6,'('' dti        = '',f10.1)') dti
        write(6,'('' isplit     = '',i10)') isplit
        write(6,'('' time_start = '',a26)') time_start
        write(6,'('' days       = '',f10.4)') days
        write(6,'('' iend       = '',i10)') iend
        write(6,'('' prtd1      = '',f10.4)') prtd1
        write(6,'('' iprint     = '',i10)') iprint
        write(6,'('' prtd2      = '',f10.4)') prtd2
        write(6,'('' swtch      = '',f10.2)') swtch
        write(6,'('' iswtch     = '',i10)') iswtch
        write(6,'('' lramp      = '',l10)') lramp
        write(6,'('' rhoref     = '',f10.3)') rhoref
        write(6,'('' tbias      = '',f10.3)') tbias
        write(6,'('' sbias      = '',f10.3)') sbias
        write(6,'('' grav       = '',f10.4)') grav
        write(6,'('' kappa      = '',f10.4)') kappa
        write(6,'('' z0b        = '',f10.6)') z0b
        write(6,'('' cbcmin     = '',f10.6)') cbcmin
        write(6,'('' cbcmax     = '',f10.6)') cbcmax
        write(6,'('' horcon     = '',f10.3)') horcon
        write(6,'('' tprni      = '',f10.4)') tprni
        write(6,'('' umol       = '',f10.4)') umol
        write(6,'('' vmaxl      = '',f10.4)') vmaxl
        write(6,'('' slmax      = '',f10.4)') slmax
        write(6,'('' ntp        = '',i10)') ntp
        write(6,'('' nbct       = '',i10)') nbct
        write(6,'('' nbcs       = '',i10)') nbcs
        write(6,'('' ispadv     = '',i10)') ispadv
        write(6,'('' smoth      = '',f10.4)') smoth
        write(6,'('' alpha      = '',f10.4)') alpha
    end if

    return
    end subroutine read_input

! ______________________________________________________________________
    subroutine initialize_arrays
! initialize arrays for safety
    implicit none
    include 'pom.h'
    integer :: i,j,k

! boundary arrays
    do i=1,im
        vabn(i)=0.e0
        vabs(i)=0.e0
        eln(i)=0.e0
        els(i)=0.e0
        do k=1,kb
            vbn(i,k)=0.e0
            vbs(i,k)=0.e0
            tbn(i,k)=0.e0
            tbs(i,k)=0.e0
            sbn(i,k)=0.e0
            sbs(i,k)=0.e0
        end do
    end do

    do j=1,jm
        uabe(j)=0.e0
        uabw(j)=0.e0
        ele(j)=0.e0
        elw(j)=0.e0
        do k=1,kb
            ube(j,k)=0.e0
            ubw(j,k)=0.e0
            tbe(j,k)=0.e0
            tbw(j,k)=0.e0
            sbe(j,k)=0.e0
            sbw(j,k)=0.e0
        end do
    end do

! 2-D and 3-D arrays
    do j=1,jm
        do i=1,im
            uab(i,j)=0.e0
            vab(i,j)=0.e0
            elb(i,j)=0.e0
            etb(i,j)=0.e0
            e_atmos(i,j)=0.e0
            vfluxb(i,j)=0.e0
            vfluxf(i,j)=0.e0
            wusurf(i,j)=0.e0
            wvsurf(i,j)=0.e0
            wtsurf(i,j)=0.e0
            wssurf(i,j)=0.e0
            swrad(i,j)=0.e0
            drx2d(i,j)=0.e0
            dry2d(i,j)=0.e0
        end do
    end do

    do k=1,kbm1
        do j=1,jm
            do i=1,im
                ub(i,j,k)=0.e0
                vb(i,j,k)=0.e0
            end do
        end do
    end do

    return
    end subroutine initialize_arrays

! ______________________________________________________________________
    subroutine read_grid
! set up vertical and horizontal grid, topography, areas and masks
    implicit none
    include 'pom.h'
    integer :: i,j,k
    real :: deg2rad

! degrees to radians
    deg2rad=pi/180.

! read grid
    call read_grid_pnetcdf

! derived vertical grid variables
    do k=1,kb-1
        dz(k)=z(k)-z(k+1)
        dzz(k)=zz(k)-zz(k+1)
    end do
    dz(kb)=0.
    dzz(kb)=0.

! print vertical grid information
    if(my_task == master_task) then
        write(6,'(/2x,a,7x,a,9x,a,9x,a,9x,a)') 'k','z','zz','dz','dzz'
        do k=1,kb
            write(6,'(1x,i5,4f10.3)') k,z(k),zz(k),dz(k),dzz(k)
        end do
    end if

! set up Coriolis parameter
    do j=1,jm
        do i=1,im
            cor(i,j)=2.*7.29e-5*sin(north_e(i,j)*deg2rad)
        end do
    end do

! inertial period for temporal filter
    period=(2.e0*pi)/abs(cor(im/2,jm/2))/86400.e0

! calculate areas of "t" and "s" cells
    do j=1,jm
        do i=1,im
            art(i,j)=dx(i,j)*dy(i,j)
        end do
    end do

! calculate areas of "u" and "v" cells
    do j=2,jm
        do i=2,im
            aru(i,j)=.25e0*(dx(i,j)+dx(i-1,j))*(dy(i,j)+dy(i-1,j))
            arv(i,j)=.25e0*(dx(i,j)+dx(i,j-1))*(dy(i,j)+dy(i,j-1))
        end do
    end do
    call exchange2d_mpi(aru,im,jm)
    call exchange2d_mpi(arv,im,jm)

    if (n_west == -1) then
        do j=1,jm
            aru(1,j)=aru(2,j)
            arv(1,j)=arv(2,j)
        end do
    end if

    if (n_south == -1) then
        do i=1,im
            aru(i,1)=aru(i,2)
            arv(i,1)=arv(i,2)
        end do
    end if

    do i=1,im
        do j=1,jm
            d(i,j)=h(i,j)+el(i,j)
            dt(i,j)=h(i,j)+et(i,j)
        end do
    end do

    return
    end subroutine read_grid

! ______________________________________________________________________

    subroutine initial_conditions
! set up initial and lateral boundary conditions
    implicit none
    include 'pom.h'
    integer :: nz
    parameter(nz=40)
    integer :: i,j,k,nn
    real :: sum1,sum2
    real :: tb0(im,jm,nz),sb0(im,jm,nz)
    real :: tb2(im,jm,nz),sb2(im,jm,nz)
    real :: p1(im,jm,kb),p2(im,jm,kb)
    real :: z2(nz)

! read initial temperature and salinity from ic file
    call read_initial_ts_pnetcdf(nz,z2,tb2,sb2)
    call read_clim_ts_pnetcdf(nz,z2,tb0,sb0)

! map onto sigma coordinate
    call ztosig(z2,tb0,zz,h,tclim,im,jm,nz,kb, &
    n_west,n_east,n_south,n_north)
    call ztosig(z2,sb0,zz,h,sclim,im,jm,nz,kb, &
    n_west,n_east,n_south,n_north)

! mean density
    call dens(sclim,tclim,rmean)

! map onto sigma coordinate
    call ztosig(z2,tb2,zz,h,tb,im,jm,nz,kb, &
    n_west,n_east,n_south,n_north)
    call ztosig(z2,sb2,zz,h,sb,im,jm,nz,kb, &
    n_west,n_east,n_south,n_north)

! density
    call dens(sb,tb,rho)

    do k=1,kbm1
        do j=1,jm
            do i=1,im
                tclim(i,j,k)=tb(i,j,k)
                sclim(i,j,k)=sb(i,j,k)
            end do
        end do
    end do

! iniital heat and water fluxes (see subroutine surface_forcing)
    do i=1,im
        do j=1,jm
            tsurf(i,j)=tb(i,j,1)
            ssurf(i,j)=sb(i,j,1)
        end do
    end do

! lateral boundary conditions
! boundary conditions are variable (see subroutine lateral_bc)
    rfe=2.e0 !KTSIARAS
    rfw=2.e0
    rfn=2.e0
    rfs=2.e0

    do k=1,kbm1
        do j=1,jm
            tbe(j,k)=tb(im,j,k)
            tbw(j,k)=tb(1,j,k)
            sbe(j,k)=sb(im,j,k)
            sbw(j,k)=sb(1,j,k)
        end do
        do i=1,im
            tbn(i,k)=tb(i,jm,k)
            tbs(i,k)=tb(i,1,k)
            sbn(i,k)=sb(i,jm,k)
            sbs(i,k)=sb(i,1,k)
        end do
    end do

    return
    end subroutine initial_conditions

! ______________________________________________________________________
    subroutine tsclim
! set up initial and lateral boundary conditions
    implicit none
    include 'pom.h'
    integer :: i,j,k

! read initial temperature and salinity from ic file
    call read_clim_tsrho_pnetcdf

    do k=1,kbm1
        do j=1,jm
            do i=1,im
                tb(i,j,k)=ttclim(i,j,k,1)
                sb(i,j,k)=ssclim(i,j,k,1)
            end do
        end do
    end do

! iniital heat and water fluxes (see subroutine surface_forcing)
    do i=1,im
        do j=1,jm
            tsurf(i,j)=tb(i,j,1)
            ssurf(i,j)=sb(i,j,1)
        end do
    end do

    write(*,*)'TESTCLIM',my_task,east_e(im/2,jm/2),north_e(im/2,jm/2), &
    ttclim(40,20,1,1),ssclim(40,20,1,1),rrmean(40,20,1,1)

    return
    end subroutine tsclim

    subroutine update_tsclim
! set up initial and lateral boundary conditions
    implicit none
    include 'pom.h'
    integer :: i,j,k
    real :: ttsclim,xp,xm
    integer :: ittsclim,mp,mm

    ttsclim=90 ! time between wind files (days)
    ittsclim=int(ttsclim*86400.e0/dti)

!      call CLOCK4(time,mp,mm,xp,xm)
!      write(*,*)'TESTCLOCK4',time,mp,mm,xp,xm
    call CLOCK4_360(time,mp,mm,xp,xm)
    write(*,*)'TESTCLOCK4_360',time,mp,mm,xp,xm
! linear interpolation in time
    do k=1,kb
        do i=1,im
            do j=1,jm
                tclim(i,j,k)=ttclim(i,j,k,mp)*xp+ttclim(i,j,k,mm)*xm
                sclim(i,j,k)=ssclim(i,j,k,mp)*xp+ssclim(i,j,k,mm)*xm
                rmean(i,j,k)=rrmean(i,j,k,mp)*xp+rrmean(i,j,k,mm)*xm
            end do
        end do
    enddo

    do k=1,kb
        do i=1,im
            tbs(i,k)=tclim(i,1,k)
            sbs(i,k)=sclim(i,1,k)
            tbn(i,k)=tclim(i,jm,k)
            sbn(i,k)=sclim(i,jm,k)
        enddo
        do j=1,jm
            tbe(j,k)=tclim(im,j,k)
            sbe(j,k)=sclim(im,j,k)
            tbw(j,k)=tclim(1,j,k)
            sbw(j,k)=sclim(1,j,k)
        enddo
    enddo

    write(*,*)'TESTCLIM',my_task,tclim(40,20,1),sclim(40,20,1), &
    rmean(40,20,1),tbw(57,1),sbw(57,1)
    return
    end subroutine update_tsclim

    subroutine update_tco2taclim
! set up initial and lateral boundary conditions
    implicit none
    include 'pom.h'
    integer :: i,j,k
    real :: ttco2clim,xp,xm,year
    integer :: itco2clim,mp,mm

    ttco2clim=30 ! time between files (days)
    itco2clim=int(ttco2clim*86400.e0/dti)

    year=2000.
    call CLOCK12(time,year,mp,mm,xp,xm)
    write(*,*)'TESTCLOCK12',time,mp,mm,xp,xm
! linear interpolation in time
    do i=1,im
        do j=1,jm
            taclim(i,j)=ttota(i,j,mp)*xp+ttota(i,j,mm)*xm
            tco2clim(i,j)=ttco2(i,j,mp)*xp+ttco2(i,j,mm)*xm
        end do
    end do

    write(*,*)'TESTTCO2CLIM',my_task,taclim(340,40),tco2clim(340,40)
    return
    end subroutine update_tco2taclim

    subroutine update_ecobcSeas
! set up initial and lateral boundary conditions
    implicit none
    include 'pom.h'
    integer :: i,j,k,is
    real :: ecoclim,xp,xm,factor
    integer :: iecoclim,mp,mm

    ecoclim=90 ! time between wind files (days)
    iecoclim=int(ecoclim*86400.e0/dti)

!      call CLOCK4(time,mp,mm,xp,xm)
!      write(*,*)'TESTCLOCK4',time,mp,mm,xp,xm
    call CLOCK4_360(time,mp,mm,xp,xm)
    write(*,*)'TESTCLOCK4_360',time,mp,mm,xp,xm
! linear interpolation in time

          
    factor=1.
    do is=1,p_state
        if(is == n1p .OR. is == n3n .OR. is == n4n)factor=0.75
        do k=1,kb-1
            do j=1,jm
                fbw(j,k,is)=(varpw(j,k,is,mp)*xp+varpw(j,k,is,mm)*xm)* &
                factor/advcor(is)
            end do
        enddo
    enddo

    write(*,*)'TESTECOBC',my_task,varpw(58,1,5,1),varpw(58,1,5,2), &
    fbw(58,1,5)
    return
    end subroutine update_ecobcSeas

    subroutine update_hydrobc
! set up initial and lateral boundary conditions
    implicit none
    include 'pom.h'
    include 'fine.h'
    integer :: nstart
    parameter (nstart=0)

    integer :: i,j,k,is
    integer :: ntime
    real :: xp,xm,factor,tday,thour
    integer :: mp,mm,itday
    real :: stransp,ntransp,wtransp,etransp
    real :: utot,surf


    thour=nfre ! time between wind files (hours)
    tday=(nfre*3600./86400.) !(days)
    itday=int(thour*3600.e0/dti)

! linear interpolation in time
    ntime=(time-time0)/tday
    mp=ntime-nstart+1
    if(nt > 1)then
        mm=mp+1
    else
        mm=mp
    endif

    xm=(time-time0)/tday-ntime
    xp=1.-xm

    write(*,*)'TESTCLOCK-HYDROBC',time,mp,mm,xp,xm
! linear interpolation in time



    if(NORTHBOUND)then
        do i=1,im
            do k=1,kb
                ubn(i,k)=(ubn_f(i,k,mp)*xp+ubn_f(i,k,mm)*xm)
                vbn(i,k)=(vbn_f(i,k,mp)*xp+vbn_f(i,k,mm)*xm)
                tbn(i,k)=(tbn_f(i,k,mp)*xp+tbn_f(i,k,mm)*xm)
                sbn(i,k)=(sbn_f(i,k,mp)*xp+sbn_f(i,k,mm)*xm)
            end do
        enddo
        do i=1,im
            eln(i)=(eln_f(i,mp)*xp+eln_f(i,mm)*xm)
        enddo
        ntransp=ntransp_f(mp)*xp+ntransp_f(mm)*xm

    ! Correct BC velocity to give the coarse model volume transport

        utot = 0.0
        surf = 0.0
        do k = 1,kb-1
            DO i = 1,im
                utot = utot + &
                dx(i,jm)*0.5*(h(i,jm)+eln(i)+h(i,jmm1)+eln(i))* &
                *dz(k)*vbn(i,k)*dvm(i,jm)

                surf = surf + &
                dx(i,jm)*0.5*(h(i,jm)+eln(i)+h(i,jmm1)+eln(i))* &
                *dz(k)*dvm(i,jm)
            end do
        end do

        do k = 1,kb-1
            do i = 1,im
                vbn(i,k) = vbn(i,k) + (ntransp - utot)/surf *dvm(i,jm)
            enddo
        enddo
             
        do i = 1,im
            uabn(i) = 0.0
            vabn(i) = 0.0
            do k = 1,kb-1
                uabn(i) = uabn(i) + ubn(i,k)*dz(k)
                vabn(i) = vabn(i) + vbn(i,k)*dz(k)
            enddo
        enddo

        write(*,*)'TESTHYDROBC-NORHT',my_task,vabn(15),vbn(15,1), &
        eln(15),tbn(15,1),sbn(15,1),ntransp

    endif
    if(SOUTHBOUND)then
        do i=1,im
            do k=1,kb
                ubs(i,k)=(ubs_f(i,k,mp)*xp+ubs_f(i,k,mm)*xm)
                vbs(i,k)=(vbs_f(i,k,mp)*xp+vbs_f(i,k,mm)*xm)
                tbs(i,k)=(tbs_f(i,k,mp)*xp+tbs_f(i,k,mm)*xm)
                sbs(i,k)=(sbs_f(i,k,mp)*xp+sbs_f(i,k,mm)*xm)
            end do
        enddo
        do i=1,im
            els(i)=(els_f(i,mp)*xp+els_f(i,mm)*xm)
        enddo

        stransp=stransp_f(mp)*xp+stransp_f(mm)*xm

    ! Correct BC velocity to give the coarse model volume transport

        utot = 0.0
        surf = 0.0
        do k = 1,kb-1
            DO i = 1,im
                utot = utot + &
                dx(i,2)*0.5*(h(i,1)+els(i)+h(i,2)+els(i))* &
                *dz(k)*vbs(i,k)*dvm(i,2)

                surf = surf + &
                dx(i,2)*0.5*(h(i,1)+eln(i)+h(i,2)+eln(i))* &
                *dz(k)*dvm(i,2)
            end do
        end do

        write(*,*)'TESTHYDROBC-SOUTH1',my_task,vabs(15),vbs(15,1),utot

        do k = 1,kb-1
            do i = 1,im
                vbs(i,k) = vbs(i,k) + (stransp - utot)/surf *dvm(i,2)
            enddo
        enddo

        do i = 1,im
            uabs(i) = 0.0
            vabs(i) = 0.0
            do k = 1,kb-1
                uabs(i) = uabs(i) + ubs(i,k)*dz(k)
                vabs(i) = vabs(i) + vbs(i,k)*dz(k)
            enddo
        enddo


        write(*,*)'TESTHYDROBC-SOUTH',my_task,vabs(15),vbs(15,1), &
        els(15),tbs(15,1),sbs(15,1),stransp


    endif
    if(WESTBOUND)then
        do j=1,jm
            do k=1,kb
                ubw(j,k)=(ubw_f(j,k,mp)*xp+ubw_f(j,k,mm)*xm)
                vbw(j,k)=(vbw_f(j,k,mp)*xp+vbw_f(j,k,mm)*xm)
                tbw(j,k)=(tbw_f(j,k,mp)*xp+tbw_f(j,k,mm)*xm)
                sbw(j,k)=(sbw_f(j,k,mp)*xp+sbw_f(j,k,mm)*xm)
            end do
        enddo
        do j=1,jm
            elw(j)=(elw_f(j,mp)*xp+elw_f(j,mm)*xm)
            uabw(j)=(uabw_f(j,mp)*xp+uabw_f(j,mm)*xm)
            vabw(j)=(vabw_f(j,mp)*xp+vabw_f(j,mm)*xm)
        enddo
        wtransp=wtransp_f(mp)*xp+wtransp_f(mm)*xm

    ! Correct BC velocity to give the coarse model volume transport

        utot = 0.0
        surf = 0.0
        do k = 1,kb-1
            DO j = 1,jm
                utot = utot + &
                dy(2,j)*0.5*(h(1,j)+elw(j)+h(2,j)+elw(j))* &
                *dz(k)*ubw(j,k)*dum(2,j)

                surf = surf + &
                dx(2,j)*0.5*(h(1,j)+elw(j)+h(2,j)+elw(j))* &
                *dz(k)*dum(2,j)
            end do
        end do

        do k = 1,kb-1
            do j = 1,jm
                ubw(j,k) = ubw(j,k) + (wtransp - utot)/surf *dum(2,j)
            enddo
        enddo

        do j = 1,jm
            uabw(j) = 0.0
            vabw(j) = 0.0
            do k = 1,kb-1
                uabw(j) = uabw(j) + ubw(j,k)*dz(k)
                vabw(j) = vabw(j) + vbw(j,k)*dz(k)
            enddo
        enddo


        write(*,*)'TESTHYDROBC-WEST',my_task,uabw(15),ubw(15,1), &
        elw(15),tbw(15,1),sbw(15,1),wtransp



    endif
    if(EASTBOUND)then
        do j=1,jm
            do k=1,kb
                ube(j,k)=(ube_f(j,k,mp)*xp+ube_f(j,k,mm)*xm)
                vbe(j,k)=(vbe_f(j,k,mp)*xp+vbe_f(j,k,mm)*xm)
                tbe(j,k)=(tbe_f(j,k,mp)*xp+tbe_f(j,k,mm)*xm)
                sbe(j,k)=(sbe_f(j,k,mp)*xp+sbe_f(j,k,mm)*xm)
            end do
        enddo
        do j=1,jm
            ele(j)=(ele_f(j,mp)*xp+ele_f(j,mm)*xm)
            uabe(j)=(uabe_f(j,mp)*xp+uabe_f(j,mm)*xm)
            vabe(j)=(vabe_f(j,mp)*xp+vabe_f(j,mm)*xm)
        enddo
        etransp=etransp_f(mp)*xp+etransp_f(mm)*xm

    ! Correct BC velocity to give the coarse model volume transport

        utot = 0.0
        surf = 0.0
        do k = 1,kb-1
            DO j = 1,jm
                utot = utot + &
                dy(im,j)*0.5*(h(im,j)+ele(j)+h(imm1,j)+ele(j))* &
                *dz(k)*ube(j,k)*dum(im,j)

                surf = surf + &
                dx(im,j)*0.5*(h(im,j)+ele(j)+h(imm1,j)+ele(j))* &
                *dz(k)*dum(im,j)
            end do
        end do

        do k = 1,kb-1
            do j = 1,jm
                ube(j,k) = ube(j,k) + (etransp - utot)/surf *dum(im,j)
            enddo
        enddo

        do j = 1,jm
            uabe(j) = 0.0
            vabe(j) = 0.0
            do k = 1,kb-1
                uabe(j) = uabe(j) + ube(j,k)*dz(k)
                vabe(j) = vabe(j) + vbe(j,k)*dz(k)
            enddo
        enddo


        write(*,*)'TESTHYDROBC-EAST',my_task,uabe(15),ube(15,1), &
        ele(15),tbe(15,1),sbe(15,1),etransp



    endif

    write(*,*)'TOTAL TRANSP', &
    ETRANSP+WTRANSP+STRANSP+NTRANSP

    return
    end subroutine update_hydrobc



    subroutine update_ecobc
! set up initial and lateral boundary conditions
    implicit none
    include 'pom.h'
    include 'fine.h'

    integer :: nstart
    parameter (nstart=0)

    integer :: i,j,k,is
    real :: xp,xm,factor,tday,thour
    integer :: itday,mp,mm,ntime

    thour=nfre_eco ! time between wind files (hours)
    tday=(nfre_eco*3600./86400.) !(days)
    itday=int(thour*3600.e0/dti)

! linear interpolation in time
    ntime=(time-time0)/tday
    mp=ntime-nstart+1
    mm=mp+1
    xm=(time-time0)/tday-ntime
    xp=1.-xm

    write(*,*)'TESTCLOCK',time,mp,mm,xp,xm

! linear interpolation in time


    factor=1.
    do is=1,p_state
        do k=1,kb-1

            if(NORTHBOUND)then
                do i=1,im
                    fbn(i,k,is)=(fbn_f(i,k,is,mp)*xp+fbn_f(i,k,is,mm)*xm)* &
                    factor
                end do
            endif
            if(SOUTHBOUND)then
                do i=1,im
                    fbs(i,k,is)=(fbs_f(i,k,is,mp)*xp+fbs_f(i,k,is,mm)*xm)* &
                    factor
                end do
            endif
            if(WESTBOUND)then
                do j=1,jm
                    fbw(j,k,is)=(fbw_f(j,k,is,mp)*xp+fbw_f(j,k,is,mm)*xm)* &
                    factor
                end do
            endif
            if(EASTBOUND)then
                do j=1,jm
                    fbe(j,k,is)=(fbe_f(j,k,is,mp)*xp+fbe_f(j,k,is,mm)*xm)* &
                    factor
                end do
            endif

        enddo
    enddo

    write(*,*)'TESTECOBC',my_task,fbs_f(54,1,5,1),fbs_f(54,1,5,2), &
    fbs(54,1,5)
    return
    end subroutine update_ecobc

! ______________________________________________________________________
    subroutine update_initial
! update the initial conditions and set the remaining initial conditions
    implicit none
    include 'pom.h'
    integer :: i,j,k

    do i=1,im
        do j=1,jm
            ua(i,j)=uab(i,j)
            va(i,j)=vab(i,j)
            el(i,j)=elb(i,j)
            et(i,j)=etb(i,j)
            etf(i,j)=et(i,j)
            d(i,j)=h(i,j)+el(i,j)
            dt(i,j)=h(i,j)+et(i,j)
            w(i,j,1)=vfluxf(i,j)
        end do
    end do

    do k=1,kb
        do j=1,jm
            do i=1,im
                l(i,j,k)=0.1*dt(i,j)
                q2b(i,j,k)=small
                q2lb(i,j,k)=l(i,j,k)*q2b(i,j,k)
                kh(i,j,k)=l(i,j,k)*sqrt(q2b(i,j,k))
                km(i,j,k)=kh(i,j,k)
                kq(i,j,k)=kh(i,j,k)
                aam(i,j,k)=aam_init
            end do
        end do
    end do

    do k=1,kbm1
        do i=1,im
            do j=1,jm
                q2(i,j,k)=q2b(i,j,k)
                q2l(i,j,k)=q2lb(i,j,k)
                t(i,j,k)=tb(i,j,k)
                s(i,j,k)=sb(i,j,k)
                u(i,j,k)=ub(i,j,k)
                v(i,j,k)=vb(i,j,k)
            end do
        end do
    end do

    call baropg

    do k=1,kbm1
        do j=1,jm
            do i=1,im
                drx2d(i,j)=drx2d(i,j)+drhox(i,j,k)*dz(k)
                dry2d(i,j)=dry2d(i,j)+drhoy(i,j,k)*dz(k)
            end do
        end do
    end do

    return
    end subroutine update_initial

! ______________________________________________________________________
    subroutine bottom_friction
! calculate the bottom friction coefficient
    implicit none
    include 'pom.h'
    integer :: i,j
! calculate bottom friction
    do i=1,im
        do j=1,jm
        !          Z0B=.01E0*(1.E0+100.E0/H(I,J)) !KTSIARAS
        !          cbc(i,j)=(kappa/log((1.+zz(kbm1))*h(i,j)/z0b))**2
        !          cbc(i,j)=max(cbcmin,cbc(i,j))
        ! if the following is invoked, then it is probable that the wrong
        ! choice of z0b or vertical spacing has been made:
        !          cbc(i,j)=min(cbcmax,cbc(i,j))
            Z0B=.01E0*(1.E0+100.E0/H(I,J))
            CBC(I,J)=AMAX1(CBCMIN,.16E0/ALOG((ZZ(KBM1)-Z(KB))*H(I,J) &
            /Z0B)**2)
            IF (CBC(I,J) > 0.1) CBC(I,J)=0.1
            CBC(I,J)=CBC(I,J)*FSM(I,J)

        end do
    end do
    return
    end subroutine bottom_friction

! ______________________________________________________________________
    subroutine ztosig(zs,tb,zz,h,t,im,jm,ks,kb, &
    n_west,n_east,n_south,n_north)
! interpolate vertically
    implicit none
    integer :: im,jm,ks,kb
    real :: zs(ks),tb(im,jm,ks),zz(kb),h(im,jm),t(im,jm,kb),tin(ks), &
    tout(kb),zzh(kb)
    integer :: n_west,n_east,n_south,n_north
    real :: tmax
    integer :: i,j,k

    do i=2,im-1
        do j=2,jm-1
            if (h(i,j) > 1.0) then
            ! special interp on z-lev for cases of no data because h smoothing
                do k=1,ks
                    tin(k)=tb(i,j,k)
                    if (zs(k) <= h(i,j) .AND. tin(k) < 0.01) then
                        tmax=amax1(tb(i-1,j,k),tb(i+1,j,k), &
                        tb(i,j-1,k),tb(i,j+1,k))
                        tin(k)=tmax
                    endif
                    if (tin(k) < 0.01 .AND. k /= 1) tin(k)=tin(k-1)
                end do

                do k=1,kb
                    zzh(k)=-zz(k)*h(i,j)
                end do

            ! vertical spline interp
                call splinc(zs,tin,ks,2.e30,2.e30,zzh,tout,kb)

                do k=1,kb
                    t(i,j,k)=tout(k)
                end do

            end if
        end do
    end do
    call exchange3d_mpi(t,im,jm,kb)

! boundaries
    do k=1,kb
        do j=1,jm
            if(n_west == -1) t(1,j,k)=t(2,j,k)
            if(n_east == -1) t(im,j,k)=t(im-1,j,k)
        end do
        do i=1,im
            if(n_south == -1) t(i,1,k)=t(i,2,k)
            if(n_north == -1) t(i,jm,k)=t(i,jm-1,k)
        end do
    end do

    return
    end subroutine ztosig

! ______________________________________________________________________
    subroutine splinc(x,y,n,yp1,ypn,xnew,ynew,m)
! interpolate using splines
    parameter (nmax=300)
    dimension x(n),y(n),y2(nmax),u(nmax),xnew(m),ynew(m)

    if (yp1 > .99e30) then
        y2(1)=0.
        u(1)=0.
    else
        y2(1)=-0.5
        u(1)=(3./(x(2)-x(1)))*((y(2)-y(1))/(x(2)-x(1))-yp1)
    endif

    do i=2,n-1
        sig=(x(i)-x(i-1))/(x(i+1)-x(i-1))
        p=sig*y2(i-1)+2.
        y2(i)=(sig-1.)/p
        u(i)=(6.*((y(i+1)-y(i))/(x(i+1)-x(i))-(y(i)-y(i-1)) &
        /(x(i)-x(i-1)))/(x(i+1)-x(i-1))-sig*u(i-1))/p
    end do

    if (ypn > .99e30) then
        qn=0.
        un=0.
    else
        qn=0.5
        un=(3./(x(n)-x(n-1)))*(ypn-(y(n)-y(n-1))/(x(n)-x(n-1)))
    endif

    y2(n)=(un-qn*u(n-1))/(qn*y2(n-1)+1.)
    do k=n-1,1,-1
        y2(k)=y2(k)*y2(k+1)+u(k)
    end do

    do i=1,m
        call splint(x,y,y2,n,xnew(i),ynew(i))
    end do

    return
    end subroutine splinc

! ______________________________________________________________________
    subroutine splint(xa,ya,y2a,n,x,y)
    dimension xa(n),ya(n),y2a(n)

    klo=1
    khi=n
    1 if (khi-klo > 1) then
        k=(khi+klo)/2
        if(xa(k) > x)then
            khi=k
        else
            klo=k
        endif
        goto 1
    endif
    h=xa(khi)-xa(klo)
    if (h == 0.)  then
        error_staus=1
        write(6,'(/a)') 'Error: bad xa input in splint'
    end if
    a=(xa(khi)-x)/h
    b=(x-xa(klo))/h
    y=a*ya(klo)+b*ya(khi)+ &
    ((a**3-a)*y2a(klo)+(b**3-b)*y2a(khi))*(h**2)/6.
    return
    end subroutine splint
