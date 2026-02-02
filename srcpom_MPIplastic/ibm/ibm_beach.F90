!      subroutine beaching(rbt, ref, in, jn, bc, lbc, im, jm)
subroutine beaching(rbt, ref, in, jn, rtime, lbc, im, jm)
!! ===================================================================
!! CALCULATE BEACHING RETENTION TIME AND REFLECTION FLAG
!! ===================================================================
!! This subroutine calculates the retention time for particles that
!! have beached and determines the reflection flag for their return
!! to the sea.
!!
!! The routine:
!! 1. Calculates retention time using exponential distribution
!! 2. Determines reflection direction based on coastal geometry
!! 3. Handles different coastal boundary conditions
!! 4. Manages particle return to water column after beaching
!!
!! The beaching process follows an exponential distribution where
!! particles have a probability of returning to the sea based on
!! their retention time and coastal characteristics.
!!
!! @note Called when particles reach coastal areas
!! @see lagr_move, lagr_moveFrag
!! @param rbt - Output retention time on beach (hours)
!! @param ref - Output reflection flag for return direction
!! @param in - Grid index i of beaching location
!! @param jn - Grid index j of beaching location
!! @param rtime - Mean retention time parameter
!! @param lbc - Land boundary condition array
!! @param im - Number of grid points in x-direction
!! @param jm - Number of grid points in y-direction
!! @return None - updates rbt and ref parameters
    integer :: ref, lbc(im, jm)
!      real    bc(im, jm), rbt
    real :: rtime,rbt
    double precision :: ro

!     Find retention time to the beach. Assume that the particle remaining at 
!     the beach follows an exponential distribution.
    ro = rand(0)
!    ok = -alog(0.5) / bc(in, jn)
    ok = -alog(0.5) / rtime

    do 10 j = 1, 100
        if(ro > exp(-ok * j)) then
            rbt = float(j)
            go to 20
        end if
    10 END DO
20 continue

! Assign a reflection flag according to the way the particle hits the beach
    ref = lbc(in, jn)
    if(lbc(in, jn) <= 0) then
        print *, 'error in ref value occured (not beached)'
    endif

    return
end subroutine beaching

