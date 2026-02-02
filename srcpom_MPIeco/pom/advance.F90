! advance.f

! advance POM

! ______________________________________________________________________
    subroutine advance(imem)
!! advance POM 1 step in time
    implicit none
    include 'pom.h'

    integer :: imem
! get time
    call get_time

! set time dependent surface boundary conditions
!      call surface_forcing
    call fluxes1 !KTSIARAS
    call runoff
! update TCLIM,SCLIM,RMEAN from seasonal fields / KTSIARAS
    call update_tsclim
#ifdef fine_run
    call update_hydrobc
#endif

#ifdef ERSEM
! update ecology  open BC
#ifdef fine_run
    call update_ecobc
#else
    call update_ecobcSeas
#endif
! update surface TCO2/TOTA climatology
    call update_tco2taclim
#endif
!       CALL PRXY('WUSURF',TIME,wusurf(1,1),IM,1,JM,1,1.E-4)
! set time dependent lateral boundary conditions
!     call lateral_bc

! set lateral viscosity
    call lateral_viscosity

! form vertical averages of 3-D fields for use in external (2-D) mode
    call mode_interaction

! external (2-D) mode calculation
    do iext=1,isplit
        call mode_external
    !      CALL PRXY('ELF',TIME,elf(1,1),IM,1,JM,1,1.E-2)
    end do

!      if(mod(iint,50).eq.0)then
          
!       CALL PRXY('ELB',TIME,elb(1,1),IM,10,JM,10,1.E-2)
!       CALL PRXYZ('TEMP',TIME,t(1,1,1),IM,10,JM,10,KB,1.E0)
!       CALL PRXYZ('SALT',TIME,s(1,1,1),IM,10,JM,10,KB,1.E0)
!       CALL PRXYZ('U-VEL',TIME,t(1,1,1),IM,10,JM,10,KB,1.E0)
!      endif

! internal (3-D) mode calculation
    call mode_internal

! call ecology KTSIARAS
#ifdef ERSEM
    call pom2ersem
!! ERSEM data structure is 1D, so we change the 3D pom grid into 1D for ERSEM 
!      write(*,*)'pom2ersem'
          
    call ecology
    if(mod(iint,irestart) == 0)then
        call rebuild3d
        call write_ecologyrestart_pnetcdf
        call write_ecologydiagn_pnetcdf
        write(*,*)'writeeco'
    endif
#endif

! print section
    call print_section

! write output
    if(netcdf_file /= 'nonetcdf' .AND. mod(iint,iprint) == 0)then
    !       write(*,*)'write hydroibm',iint,time
    !        call write_output_pnetcdf
#ifdef free
        call write_hydroibm_pnetcdf(0)!KTSIARAS / write hydro for ibm
#else
        if(imem == dimbasePart+2)then!write hydro only for analysis
            call write_hydroibm_pnetcdf(0)!KTSIARAS / write hydro for ibm
        endif
#endif
    endif

! write restart
    if(mod(iint,irestart) == 0) then
        call exchange2d_mpi(adx2d,im,jm)   !KTSIARAS
        call exchange2d_mpi(ady2d,im,jm)   !KTSIARAS
        call exchange2d_mpi(advua,im,jm)   !KTSIARAS
        call exchange2d_mpi(advva,im,jm)   !KTSIARAS

#ifdef free
        call write_restart_pnetcdf
#else
        if(imem == dimbasePart+2)then!write hydro only for analysis
            call write_restart_pnetcdf
        endif
        call write_state_pnetcdf(imem)
#endif

            
#ifdef prepare_states
        imem=1
        call write_state_pnetcdf(imem)
#endif

    endif
! check CFL condition
    call check_velocity

    return
    end subroutine advance

! ______________________________________________________________________
    subroutine get_time
!! Return the model time
    implicit none
    include 'pom.h'
    time=dti*float(iint)/86400.e0+time0
    if(iint >= iswtch) iprint=nint(prtd2*24.e0*3600.e0/dti)
    if(lramp) then
        ramp=time/period
        if(ramp > 1.e0) ramp=1.e0
    else
        ramp=1.e0
    endif
    return
    end subroutine get_time

! ______________________________________________________________________
    subroutine surface_forcing
!! Calculate time dependent surface boundary conditions
    implicit none
    include 'pom.h'
    integer :: i,j
    real :: tatm,satm
! wind forcing is suplied in subroutine wind
    call wind
! heat fluxes are suplied in subroutine heat
!      call heat
! water fluxes are suplied in subroutine water
!      call water
    return
    end subroutine surface_forcing

! ______________________________________________________________________
    subroutine lateral_viscosity
!! Calculate the lateral viscosity
    implicit none
    include 'pom.h'
    integer :: i,j,k
! if mode=2 then initial values of aam2d are used. If one wishes
! to use Smagorinsky lateral viscosity and diffusion for an
! external (2-D) mode calculation, then appropiate code can be
! adapted from that below and installed just before the end of the
! "if(mode.eq.2)" loop in subroutine advave

! calculate Smagorinsky lateral viscosity:
! ( hor visc = horcon*dx*dy*sqrt((du/dx)**2+(dv/dy)**2
!                                +.5*(du/dy+dv/dx)**2) )
    if(mode /= 2) then
        call advct

        if (npg == 1) then
            call baropg
        else if (npg == 2) then
            call baropg_mcc
        else
            error_status=1
            write(6,'(/''Error: invalid value for npg'')')
        end if

        do k=1,kbm1
            do j=2,jmm1
                do i=2,imm1
                    aam(i,j,k)=horcon*dx(i,j)*dy(i,j) &
                    *sqrt( ((u(i+1,j,k)-u(i,j,k))/dx(i,j))**2 &
                    +((v(i,j+1,k)-v(i,j,k))/dy(i,j))**2 &
                    +.5e0*(.25e0*(u(i,j+1,k)+u(i+1,j+1,k) &
                    -u(i,j-1,k)-u(i+1,j-1,k)) &
                    /dy(i,j) &
                    +.25e0*(v(i+1,j,k)+v(i+1,j+1,k) &
                    -v(i-1,j,k)-v(i-1,j+1,k)) &
                    /dx(i,j)) **2)
                end do
            end do
        end do
        call exchange3d_mpi(aam(:,:,1:kbm1),im,jm,kbm1)
    end if

    return
    end subroutine lateral_viscosity

! ______________________________________________________________________
    subroutine mode_interaction
!! Form vertical averages of 3-D fields for use in external (2-D) mode
    implicit none
    include 'pom.h'
    integer :: i,j,k

    if(mode /= 2) then

        do j=1,jm
            do i=1,im
                adx2d(i,j)=0.e0
                ady2d(i,j)=0.e0
                drx2d(i,j)=0.e0
                dry2d(i,j)=0.e0
                aam2d(i,j)=0.e0
            end do
        end do

        do k=1,kbm1
            do j=1,jm
                do i=1,im
                    adx2d(i,j)=adx2d(i,j)+advx(i,j,k)*dz(k)
                    ady2d(i,j)=ady2d(i,j)+advy(i,j,k)*dz(k)
                    drx2d(i,j)=drx2d(i,j)+drhox(i,j,k)*dz(k)
                    dry2d(i,j)=dry2d(i,j)+drhoy(i,j,k)*dz(k)
                    aam2d(i,j)=aam2d(i,j)+aam(i,j,k)*dz(k)
                end do
            end do
        end do

        call advave

        do j=1,jm
            do i=1,im
                adx2d(i,j)=adx2d(i,j)-advua(i,j)
                ady2d(i,j)=ady2d(i,j)-advva(i,j)
            end do
        end do

    end if

    do j=1,jm
        do i=1,im
            egf(i,j)=el(i,j)*ispi
        end do
    end do

    do j=1,jm
        do i=2,im
            utf(i,j)=ua(i,j)*(d(i,j)+d(i-1,j))*isp2i
        end do
    end do
    do j=2,jm
        do i=1,im
            vtf(i,j)=va(i,j)*(d(i,j)+d(i,j-1))*isp2i
        end do
    end do

!      call exchange2d_mpi(utf,im,jm)   !KTSIARAS
!      call exchange2d_mpi(vtf,im,jm)
!      call exchange2d_mpi(adx2d,im,jm)   !KTSIARAS
!      call exchange2d_mpi(ady2d,im,jm)
!      call exchange2d_mpi(advua,im,jm)   !KTSIARAS
!      call exchange2d_mpi(advva,im,jm)
!      call exchange2d_mpi(drx2d,im,jm)   !KTSIARAS
!      call exchange2d_mpi(dry2d,im,jm)

    return
    end subroutine mode_interaction

! ______________________________________________________________________
    subroutine mode_external
!! Calculate the external (2-D) mode
    implicit none
    include 'pom.h'
    integer :: i,j

    do j=2,jm
        do i=2,im
            fluxua(i,j)=.25e0*(d(i,j)+d(i-1,j)) &
            *(dy(i,j)+dy(i-1,j))*ua(i,j)
            fluxva(i,j)=.25e0*(d(i,j)+d(i,j-1)) &
            *(dx(i,j)+dx(i,j-1))*va(i,j)
        end do
    end do

!      call exchange2d_mpi(fluxua,im,jm) !KTSIARAS
!      call exchange2d_mpi(fluxva,im,jm)

!       CALL PRXY('ELB',TIME,elb(1,1),IM,1,JM,1,1.E-2)
! NOTE addition of surface freshwater flux, w(i,j,1)=vflux, compared
! with pom98.f. See also modifications to subroutine vertvl
    do j=2,jmm1
        do i=2,imm1
            elf(i,j)=elb(i,j) &
            +dte2*(-(fluxua(i+1,j)-fluxua(i,j) &
            +fluxva(i,j+1)-fluxva(i,j))/art(i,j) &
            -vfluxf(i,j))
        end do
    end do
!       CALL PRXY('ELF1',TIME,elf(1,1),IM,1,JM,1,1.E-2)

    call bcond(1)
!      call bcondorl(1)
    call dard(1) !KTSIARAS

    call exchange2d_mpi(elf,im,jm)

!      CALL PRXY('ELF2',TIME,elf(1,1),IM,1,JM,1,1.E-2)
    if(mod(iext,ispadv) == 0) call advave

    do j=2,jmm1
        do i=2,im
            uaf(i,j)=adx2d(i,j)+advua(i,j) &
            -aru(i,j)*.25e0 &
            *(cor(i,j)*d(i,j)*(va(i,j+1)+va(i,j)) &
            +cor(i-1,j)*d(i-1,j)*(va(i-1,j+1)+va(i-1,j))) &
            +.25e0*grav*(dy(i,j)+dy(i-1,j)) &
            *(d(i,j)+d(i-1,j)) &
            *((1.e0-2.e0*alpha) &
            *(el(i,j)-el(i-1,j)) &
            +alpha*(elb(i,j)-elb(i-1,j) &
            +elf(i,j)-elf(i-1,j)) &
            +e_atmos(i,j)-e_atmos(i-1,j)) &
            +drx2d(i,j)+aru(i,j)*(wusurf(i,j)-wubot(i,j))
        end do
    end do

!      CALL PRXY('UAF1',TIME,uaf(1,1),IM,1,JM,1,1.E-2)
    do j=2,jmm1
        do i=2,im
            uaf(i,j)=((h(i,j)+elb(i,j)+h(i-1,j)+elb(i-1,j)) &
            *aru(i,j)*uab(i,j) &
            -4.e0*dte*uaf(i,j)) &
            /((h(i,j)+elf(i,j)+h(i-1,j)+elf(i-1,j)) &
            *aru(i,j))
        end do
    end do
!      CALL PRXY('UAF2',TIME,uaf(1,1),IM,1,JM,1,1.E-2)
    do j=2,jm
        do i=2,imm1
            vaf(i,j)=ady2d(i,j)+advva(i,j) &
            +arv(i,j)*.25e0 &
            *(cor(i,j)*d(i,j)*(ua(i+1,j)+ua(i,j)) &
            +cor(i,j-1)*d(i,j-1)*(ua(i+1,j-1)+ua(i,j-1))) &
            +.25e0*grav*(dx(i,j)+dx(i,j-1)) &
            *(d(i,j)+d(i,j-1)) &
            *((1.e0-2.e0*alpha)*(el(i,j)-el(i,j-1)) &
            +alpha*(elb(i,j)-elb(i,j-1) &
            +elf(i,j)-elf(i,j-1)) &
            +e_atmos(i,j)-e_atmos(i,j-1)) &
            +dry2d(i,j)+arv(i,j)*(wvsurf(i,j)-wvbot(i,j))
        end do
    end do

    do j=2,jm
        do i=2,imm1
            vaf(i,j)=((h(i,j)+elb(i,j)+h(i,j-1)+elb(i,j-1)) &
            *arv(i,j)*vab(i,j) &
            -4.e0*dte*vaf(i,j)) &
            /((h(i,j)+elf(i,j)+h(i,j-1)+elf(i,j-1)) &
            *arv(i,j))
        end do
    end do

    call bcond(2)
!       call bcondorl(2)
    call dard(2) !KTSIARAS

    call exchange2d_mpi(uaf,im,jm)
    call exchange2d_mpi(vaf,im,jm)
!       CALL PRXY('UAF3',TIME,uaf(1,1),IM,1,JM,1,1.E-2)
    if(iext == (isplit-2))then
        do j=1,jm
            do i=1,im
                etf(i,j)=.25e0*smoth*elf(i,j)
            end do
        end do

    else if(iext == (isplit-1)) then

        do j=1,jm
            do i=1,im
                etf(i,j)=etf(i,j)+.5e0*(1.-.5e0*smoth)*elf(i,j)
            end do
        end do

    else if(iext == isplit) then

        do j=1,jm
            do i=1,im
                etf(i,j)=(etf(i,j)+.5e0*elf(i,j))*fsm(i,j)
            end do
        end do

    end if

!      call exchange2d_mpi(etf,im,jm)   !KTSIARAS

! apply filter to remove time split
    do j=1,jm
        do i=1,im
            ua(i,j)=ua(i,j)+.5e0*smoth*(uab(i,j)-2.e0*ua(i,j)+uaf(i,j))
            va(i,j)=va(i,j)+.5e0*smoth*(vab(i,j)-2.e0*va(i,j)+vaf(i,j))
            el(i,j)=el(i,j)+.5e0*smoth*(elb(i,j)-2.e0*el(i,j)+elf(i,j))
            elb(i,j)=el(i,j)
            el(i,j)=elf(i,j)
            d(i,j)=h(i,j)+el(i,j)
            uab(i,j)=ua(i,j)
            ua(i,j)=uaf(i,j)
            vab(i,j)=va(i,j)
            va(i,j)=vaf(i,j)
        end do
    end do

    if(iext /= isplit) then
        do j=1,jm
            do i=1,im
                egf(i,j)=egf(i,j)+el(i,j)*ispi
            end do
        end do
        do j=1,jm
            do i=2,im
                utf(i,j)=utf(i,j)+ua(i,j)*(d(i,j)+d(i-1,j))*isp2i
            end do
        end do
        do j=2,jm
            do i=1,im
                vtf(i,j)=vtf(i,j)+va(i,j)*(d(i,j)+d(i,j-1))*isp2i
            end do
        end do
    end if

    call exchange2d_mpi(utf,im,jm)   !KTSIARAS
    call exchange2d_mpi(vtf,im,jm)   !KTSIARAS

    return
    end subroutine mode_external

! ______________________________________________________________________
    subroutine mode_internal
!! Calculate the internal (3-D) mode
    implicit none
    include 'pom.h'
    integer :: i,j,k

    if((iint /= 1 .OR. time0 /= 0.e0) .AND. mode /= 2) then

    ! adjust u(z) and v(z) such that depth average of (u,v) = (ua,va)
        do j=1,jm
            do i=1,im
                tps(i,j)=0.e0
            end do
        end do

        do k=1,kbm1
            do j=1,jm
                do i=1,im
                    tps(i,j)=tps(i,j)+u(i,j,k)*dz(k)
                end do
            end do
        end do

        do k=1,kbm1
            do j=1,jm
                do i=2,im
                    u(i,j,k)=(u(i,j,k)-tps(i,j))+ &
                    (utb(i,j)+utf(i,j))/(dt(i,j)+dt(i-1,j))
                end do
            end do
        end do

        do j=1,jm
            do i=1,im
                tps(i,j)=0.e0
            end do
        end do

        do k=1,kbm1
            do j=1,jm
                do i=1,im
                    tps(i,j)=tps(i,j)+v(i,j,k)*dz(k)
                end do
            end do
        end do

        do k=1,kbm1
            do j=2,jm
                do i=1,im
                    v(i,j,k)=(v(i,j,k)-tps(i,j))+ &
                    (vtb(i,j)+vtf(i,j))/(dt(i,j)+dt(i,j-1))
                end do
            end do
        end do

    ! calculate w from u, v, dt (h+et), etf and etb
        call vertvl

#ifdef fine_run
        call bcond(5) !Givlartar boundary
    !        call bcondorl(5)
#else
        call bcondorl(5) !How to behave at Givlartar
#endif
        call dard(5) !Dardanelles boundary KTSIARAS

        call exchange3d_mpi(w,im,jm,kb)

    ! set uf and vf to zero
        do k=1,kb
            do j=1,jm
                do i=1,im
                    uf(i,j,k)=0.e0
                    vf(i,j,k)=0.e0
                end do
            end do
        end do

    !        goto 123
    ! calculate q2f and q2lf using uf, vf, a and c as temporary variables
        call advq(q2b,q2,uf)
        call advq(q2lb,q2l,vf)
    !        call exchange3d_mpi(uf(:,:,1:kbm1),im,jm,kbm1) !KTSIARAS MOVED FROM BELOW
    !        call exchange3d_mpi(vf(:,:,1:kbm1),im,jm,kbm1)
        call profq

    !        call exchange3d_mpi(km(:,:,1:kbm1),im,jm,kbm1) !KTSIARAS MOVED FROM BELOW
    !        call exchange3d_mpi(kh(:,:,1:kbm1),im,jm,kbm1)
    !        call exchange3d_mpi(kq(:,:,1:kbm1),im,jm,kbm1)

        call bcond(6)
    !         call bcondorl(6)
        call dard(6) !KTSIARAS

        call exchange3d_mpi(uf(:,:,2:kbm1),im,jm,kbm2)
        call exchange3d_mpi(vf(:,:,2:kbm1),im,jm,kbm2)

        do k=1,kb
            do j=1,jm
                do i=1,im
                    q2(i,j,k)=q2(i,j,k) &
                    +.5e0*smoth*(uf(i,j,k)+q2b(i,j,k) &
                    -2.e0*q2(i,j,k))
                    q2l(i,j,k)=q2l(i,j,k) &
                    +.5e0*smoth*(vf(i,j,k)+q2lb(i,j,k) &
                    -2.e0*q2l(i,j,k))
                    q2b(i,j,k)=q2(i,j,k)
                    q2(i,j,k)=uf(i,j,k)
                    q2lb(i,j,k)=q2l(i,j,k)
                    q2l(i,j,k)=vf(i,j,k)
                end do
            end do
        end do

123 continue
    ! calculate tf and sf using uf, vf, a and c as temporary variables
        if(mode /= 4) then

            call exchange3d_mpi(u(:,:,1:kbm1),im,jm,kbm1) !KTSIARAS
            call exchange3d_mpi(v(:,:,1:kbm1),im,jm,kbm1)
            call exchange2d_mpi(dt,im,jm)   !KTSIARAS

            if(nadv == 1) then
                call advt1(tb,t,tclim,uf,1)
                call advt1(sb,s,sclim,vf,2)
            else if(nadv == 2) then
                call advt2(tb,t,tclim,uf)
                call advt2(sb,s,sclim,vf)
            else
                error_status=1
                write(6,'(/''Error: invalid value for nadv'')')
            end if

            call exchange3d_mpi(uf(:,:,1:kbm1),im,jm,kbm1)
            call exchange3d_mpi(vf(:,:,1:kbm1),im,jm,kbm1)

            call proft(uf,wtsurf,tsurf,nbct)
            call proft(vf,wssurf,ssurf,nbcs)

        !          call exchange3d_mpi(uf(:,:,1:kbm1),im,jm,kbm1) !KTSIARAS
        !          call exchange3d_mpi(vf(:,:,1:kbm1),im,jm,kbm1)

            call bcond(4)
        !         call bcondorl(4)
            call dard(4) !KTSIARAS

            do k=1,kb
                do j=1,jm
                    do i=1,im
                        t(i,j,k)=t(i,j,k) &
                        +.5e0*smoth*(uf(i,j,k)+tb(i,j,k) &
                        -2.e0*t(i,j,k))
                        s(i,j,k)=s(i,j,k) &
                        +.5e0*smoth*(vf(i,j,k)+sb(i,j,k) &
                        -2.e0*s(i,j,k))
                        tb(i,j,k)=t(i,j,k)
                        t(i,j,k)=uf(i,j,k)
                        sb(i,j,k)=s(i,j,k)
                        s(i,j,k)=vf(i,j,k)
                    end do
                end do
            end do

        !          call exchange3d_mpi(t(:,:,1:kbm1),im,jm,kbm1) !KTSIARAS
        !          call exchange3d_mpi(tb(:,:,1:kbm1),im,jm,kbm1)
        !          call exchange3d_mpi(s(:,:,1:kbm1),im,jm,kbm1) !KTSIARAS
        !          call exchange3d_mpi(sb(:,:,1:kbm1),im,jm,kbm1)


        ! restore temperature and salinity
        !          call restore_interior

            call dens(s,t,rho)

        end if

    ! calculate uf and vf
        call advu
        call advv
    !        call exchange3d_mpi(uf(:,:,1:kbm1),im,jm,kbm1) !KTSIARAS
    !        call exchange3d_mpi(vf(:,:,1:kbm1),im,jm,kbm1)

        call profu
        call profv

#ifdef fine_run
        call bcond(3)
    !        call bcondorl(3)
#else
        call bcondorl(3)
#endif
        call dard(3) !KTSIARAS

        call exchange3d_mpi(uf(:,:,1:kbm1),im,jm,kbm1)
        call exchange3d_mpi(vf(:,:,1:kbm1),im,jm,kbm1)

        do j=1,jm
            do i=1,im
                tps(i,j)=0.e0
            end do
        end do

        do k=1,kbm1
            do j=1,jm
                do i=1,im
                    tps(i,j)=tps(i,j) &
                    +(uf(i,j,k)+ub(i,j,k)-2.e0*u(i,j,k))*dz(k)
                end do
            end do
        end do

        do k=1,kbm1
            do j=1,jm
                do i=1,im
                    u(i,j,k)=u(i,j,k) &
                    +.5e0*smoth*(uf(i,j,k)+ub(i,j,k) &
                    -2.e0*u(i,j,k)-tps(i,j))
                end do
            end do
        end do

        do j=1,jm
            do i=1,im
                tps(i,j)=0.e0
            end do
        end do

        do k=1,kbm1
            do j=1,jm
                do i=1,im
                    tps(i,j)=tps(i,j) &
                    +(vf(i,j,k)+vb(i,j,k)-2.e0*v(i,j,k))*dz(k)
                end do
            end do
        end do

        do k=1,kbm1
            do j=1,jm
                do i=1,im
                    v(i,j,k)=v(i,j,k) &
                    +.5e0*smoth*(vf(i,j,k)+vb(i,j,k) &
                    -2.e0*v(i,j,k)-tps(i,j))
                end do
            end do
        end do

        do k=1,kb
            do j=1,jm
                do i=1,im
                    ub(i,j,k)=u(i,j,k)
                    u(i,j,k)=uf(i,j,k)
                    vb(i,j,k)=v(i,j,k)
                    v(i,j,k)=vf(i,j,k)
                end do
            end do
        end do

    end if

    do j=1,jm
        do i=1,im
            egb(i,j)=egf(i,j)
            etb(i,j)=et(i,j)
            et(i,j)=etf(i,j)
            dt(i,j)=h(i,j)+et(i,j)
            utb(i,j)=utf(i,j)
            vtb(i,j)=vtf(i,j)
            vfluxb(i,j)=vfluxf(i,j)
        end do
    end do

! calculate real w as wr
    call realvertvl

    return
    end subroutine mode_internal

! ______________________________________________________________________
    subroutine print_section
!! Print output  
    implicit none
    include 'pom.h'
    real :: atot,darea,dvol,eaver,saver,taver,vtot,tsalt
    integer :: i,j,k

    if(mod(iint,iprint) == 0) then

    ! print time
        if(my_task == master_task) write(6,'(/ &
        ''**********************************************************'' &
        /''time ='',f9.4,'', iint ='',i8,'', iext ='',i8, &
        '', iprint ='',i8)') time,iint,iext,iprint

    ! check for errors
        call sum0d_mpi(error_status,master_task)
        call bcast0d_mpi(error_status,master_task)
        if(error_status /= 0) then
            if(my_task == master_task) write(*,'(/a)') &
            'POM terminated with error'
            call finalize_mpi
            stop
        end if

    ! local averages
        vtot=0.e0
        atot=0.e0
        taver=0.e0
        saver=0.e0
        eaver=0.e0
        do k=1,kbm1
            do j=1,jm
                do i=1,im
                    darea=dx(i,j)*dy(i,j)*fsm(i,j)
                    dvol=darea*dt(i,j)*dz(k)
                    vtot=vtot+dvol
                    taver=taver+tb(i,j,k)*dvol
                    saver=saver+sb(i,j,k)*dvol
                end do
            end do
        end do

        do j=1,jm
            do i=1,im
                darea=dx(i,j)*dy(i,j)*fsm(i,j)
                atot=atot+darea
                eaver=eaver+et(i,j)*darea
            end do
        end do

        taver=taver/vtot
        saver=saver/vtot
        eaver=eaver/atot
        tsalt=(saver+sbias)*vtot

    ! print averages
    ! global averages require to transfer high amounts of data between
    ! processor - therefore, only local average for master_task is printed
        if(my_task == master_task) write(6,'(/''vtot = '',e16.7, &
        ''   atot = '',e16.7,''  eaver ='',e16.7/''taver ='',e16.7, &
        ''   saver ='',e16.7,''  tsalt ='',e16.7)') &
        vtot,atot,eaver,taver,saver,tsalt

    end if

    return
    end subroutine print_section

! ______________________________________________________________________
    subroutine check_velocity
!! Check if velocity condition is violated
    implicit none
    include 'pom.h'
    real :: vamax,atot,darea,dvol,eaver,saver,taver,vtot,tsalt
    integer :: i,j,k
    integer :: imax,jmax

    vamax=0.e0

    do j=1,jm
        do i=1,im
            if(abs(vaf(i,j)) >= vamax) then
                vamax=abs(vaf(i,j))
                imax=i
                jmax=j
            end if
        end do
    end do

    if(vamax > vmaxl) then
        if(my_task == master_task .AND. error_status == 0) write(6,'(/ &
        ''Error: velocity condition violated''/''time ='',f9.4, &
        '', iint ='',i8,'', iext ='',i8,'', iprint ='',i8,/ &
        ''vamax ='',e12.3,''   imax,jmax ='',2i5)') &
        time,iint,iext,iprint,vamax,imax,jmax
        error_status=1
    end if

    return
    end subroutine check_velocity
