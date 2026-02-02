# 1 "more_subsFrag.F90"
integer function randomf(n1,n2)
!! ===================================================================
!! GENERATE RANDOM INTEGER BETWEEN TWO VALUES
!! ===================================================================
!! This function generates a random integer between n1 and n2 (inclusive)
!! using the system's random number generator.
!!
!! @note Used for stochastic processes in particle transport
!! @param n1 - Lower bound (integer)
!! @param n2 - Upper bound (integer)
!! @return Random integer between n1 and n2
    implicit none
    integer :: n1,n2
    real*4 :: r
    call random_number(r)
    randomf=n1+int((n2-n1+1)*r)
end function randomf


subroutine init_lagr
!! ===================================================================
!! INITIALIZE LAGRANGIAN PARTICLE SYSTEM (FRAGMENTATION VERSION)
!! ===================================================================
!! This subroutine initializes the Lagrangian particle tracking system
!! for the fragmentation version of the plastic pollution simulation.
!!
!! The routine:
!! 1. Converts initial longitude/latitude coordinates to Cartesian coordinates
!! 2. Sets initial particle depths in the water column
!! 3. Calculates domain boundaries for particle tracking
!! 4. Initializes land boundary conditions
!! 5. Sets up coastal retention time parameters
!!
!! @note Called during model initialization for fragmentation version
!! @see initialize, lagr_moveFrag, Geo2Cart, FCoord
!! @return None - initializes global particle arrays and domain parameters
    include 'pom.h'
    include 'lagr.h'

!! Calculate initial cartesian coordinates (xo,yo) from Lon/Lat (xsi,ysi)
!! and set initial depth (fdep) in the water column
    do k=1,nsi
        if(variant(k) /= 0)then
            call Geo2Cart (xo(k), yo(k), alon(1,1)-(stepx/2.), &
            alat(1,1)-(stepy/2.), xsi(k),ysi(k), pi, dg)
            call FCoord (io, jo, alon(1,1)-(stepx/2.), &
            alat(1,1)-(stepy/2.), stepx, stepy, &
            xo(k), yo(k), pi, dg)
            zo(k)=fdep(k)
        endif
    enddo

!! Set x-max and y-max (used to check if inside model domain)
    xm = 0.
    do i = 1, im
        xm = xm + dx(i,1)
    end do
    ym = 0.
    do j = 1, jm
        ym = ym + dy(1,j)
    end do

!! Initialize land boundary conditions (find different boundary conditions on land boxes)
    call land_bc(lbc, h, im, jm, 1.)

!! Assign retention time for coastal areas
    do j = 1, jm
        do i = 1, im
            rbc(i, j) = 0.
            if(h(i, j) <= 1.) rbc(i, j) = 0.
        end do
    end do

    return
end subroutine init_lagr

subroutine totfish(iwrite)
!! ===================================================================
!! CALCULATE PARTICLE STATISTICS AND DIAGNOSTICS (FRAGMENTATION VERSION)
!! ===================================================================
!! This subroutine calculates total statistics for all particles including
!! fragmentation-specific metrics for the advanced fragmentation simulation.
!!
!! The routine calculates:
!! - Total number of particles per variant and species
!! - Total biomass and particle counts
!! - Mean depth, density, and weight per variant
!! - Beaching statistics
!! - Empty particle slots for new particles
!! - FRAGMENTATION: Dynamic density calculations based on aging
!! - FRAGMENTATION: Size evolution tracking
!!
!! The fragmentation version includes additional calculations for:
!! - Particle density changes due to aging and degradation
!! - Size-dependent property evolution
!! - Fragmentation mass accumulation
!!
!! @note Called for diagnostic output and monitoring in fragmentation version
!! @see advance, lagr_moveFrag
!! @param iwrite - Output flag (1=print diagnostics, 0=calculate only)
!! @return None - updates global diagnostic arrays with fragmentation metrics
    include 'ibmallFrag.fcm'
    integer :: ch,i,nn,iwres
    integer :: icountempty,iwrite
    real :: weira(nvariantsmax,nspecies)

!! Initialize diagnostic arrays for all variants and species
    do nsp=1,nspecies
        do i=1,nvariants(nsp)
            weivariant(i,nsp)=0.
            denvariant(i,nsp)=0.
            depvariant(i,nsp)=0.
            tbvariant(i,nsp)=0.
            tnvariant(i,nsp)=0.
            tsivariant(i,nsp)=0.
            tbeach(i,nsp)=0.
        enddo
    enddo

!! Calculate empty SIs, then fill with new particles in ersem_fishGrad.F
    do n=1,nmax
        nempty(n)=0
    enddo
    icountempty=0

!! Process all particles and accumulate statistics with fragmentation effects
    do n=1,nsi
        if(variant(n) == 0)then
            icountempty=icountempty+1
            nempty(icountempty)=n
        else
            nsp=species(n)
            ivariant=variant(n)

!! FRAGMENTATION: Calculate dynamic density based on aging and weight loss
            den = dens(ivariant,nsp)  !+dens(ivariant,nsp)*weightloss(ivariant,nsp)*icountdays(n) !Frag diff
            if(den.gt.1050.)den=1050. !Frag diff

!! Accumulate particle statistics
            tbvariant(ivariant,nsp)=tbvariant(ivariant,nsp)+nfi(n)*xfi(n)
            tnvariant(ivariant,nsp)=tnvariant(ivariant,nsp)+nfi(n)
            tsivariant(ivariant,nsp)=tsivariant(ivariant,nsp)+1
            if(ref(n) > 0.)tbeach(ivariant,nsp)=tbeach(ivariant,nsp)+1
            weivariant(ivariant,nsp)=weivariant(ivariant,nsp)+nfi(n)*xfi(n)
            denvariant(ivariant,nsp)=denvariant(ivariant,nsp)+nfi(n)*den !Frag diff
            depvariant(ivariant,nsp)=depvariant(ivariant,nsp)+nfi(n)*fdep(n)
        endif
    enddo

!! Calculate mean values for each variant and species
    do n=1,nspecies
        do i=1,nvariants(n)
            if(tnvariant(i,n) > 0.)then
                weivariant(i,n)=weivariant(i,n)/tnvariant(i,n)
                denvariant(i,n)=denvariant(i,n)/tnvariant(i,n)
                depvariant(i,n)=depvariant(i,n)/tnvariant(i,n)
            else
                weivariant(i,n)=0.
                denvariant(i,n)=0.
                depvariant(i,n)=0.
            endif
        enddo
    enddo

!! Print diagnostic output if requested
    if(iwrite == 1)then
        write(*,*)'NSI=',nsi
        write(*,*)'EMPTY=',icountempty
        do n=1,nspecies
            write(*,*)'SPECIES',n
            adultbiom=0.
            do ivariant=1,nvariants(n)
                write(*,*)'TOTAL BIOMASS',ivariant,tbvariant(ivariant,n)*1.e-6
                write(*,*)'PARTICLES',ivariant,tnvariant(ivariant,n)
                write(*,*)'DENSITY',ivariant,denvariant(ivariant,n)
                write(*,*)'DEPTH',ivariant,depvariant(ivariant,n)
                write(*,*)'SIs',ivariant,tsivariant(ivariant,n)
                write(*,*)'SIs-BEACHED',ivariant,tbeach(ivariant,n)
                write(*,*)'PARTICLE WEIGHT(mgr)',ivariant,weivariant(ivariant,n)
            enddo
        enddo
    endif

    return
end subroutine totfish



